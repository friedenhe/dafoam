/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

    Description:
        Prism layers on every wall face. See wallLayers.H for the method.

\*---------------------------------------------------------------------------*/

#include "floatTensor.H"
#include <malloc.h>
#include "wallLayers.H"
#include "clockTime.H"
#include "featureChains.H"
#include "prismSubdivision.H"
#include "prismQuality.H"
#include "addPatchCellLayer.H"
#include "snappyLayerDriver.H"
#include "polyTopoChange.H"
#include "localPointRegion.H"
#include "mergePoints.H"
#include "removeCells.H"
#include "mapPolyMesh.H"
#include "syncTools.H"
#include "triSurfaceMesh.H"
#include "unitConversion.H"
#include <algorithm>
#include <deque>

using namespace Foam;

namespace
{

// Directions in which a point may move.
enum motion : char
{
    FIXED,
    LINE, // along axis
    PLANE, // normal to axis
    FREE
};

// Hide what OpenFOAM prints about every mesh change while this exists.
struct silence
{
    const int level = messageStream::level;
    silence()
    {
        messageStream::level = 0;
    }
    ~silence()
    {
        messageStream::level = level;
    }
};

// Remove the part of a vector that the point may not follow.
inline vector allowed(const vector& v, char kind, const vector& axis)
{
    if (kind == FREE)
        return v;
    if (kind == PLANE)
        return v - (v & axis) * axis;
    return kind == LINE ? (v & axis) * axis : vector(Zero);
}

// The aircraft surface: which STL belongs to which patch, and the constraint
// that keeps each wall point on its surface or feature line.
class wallSurface
{
    const fvMesh& mesh_;
    const searchableSurfaces& geometry_;
    const refinementFeatures& features_;

public:
    labelList patches; // wall patches with an STL
    labelList stl; // geometry index per mesh patch, or -1
    labelList owner; // patch that holds each wall point, or -1
    boolList curve; // wall point that follows a feature line
    boolList pinned; // wall point at a corner of a feature line
    boolList bridge; // wall point that closes a slot, with no surface below it
    scalarField size; // local wall cell size at wall points
    vectorField plane; // normal of other boundaries through a point
    labelList planes; // number of different boundary planes through a point

    wallSurface(const fvMesh& mesh, const searchableSurfaces& geometry, const refinementFeatures& features)
        : mesh_(mesh), geometry_(geometry), features_(features), stl(mesh.boundaryMesh().size(), -1)
    {
        forAll(geometry, s) if (isA<triSurfaceMesh>(geometry[s])) for (const word& name : geometry.regionNames()[s])
        {
            const label k = mesh.boundaryMesh().findPatchID(name);
            if (k >= 0)
            {
                stl[k] = s;
                patches.append(k);
            }
        }
    }

    // Collect patch membership, sizes and symmetry planes. The size uses the
    // octree positions so that snapping does not change it.
    void classify(const pointField& octree)
    {
        const label np = mesh_.nPoints();
        // Extrusion can append processor patches.
        stl.setSize(mesh_.boundaryMesh().size(), -1);
        size.setSize(np);
        size = GREAT;
        plane.setSize(np);
        plane = Zero;
        planes.setSize(np);
        planes = 0;
        const auto& pbm = mesh_.boundaryMesh();
        forAll(pbm, k)
        {
            if (stl[k] >= 0)
                for (const face& f : pbm[k])
                    forAll(f, i)
                    {
                        const scalar h = mag(octree[f[i]] - octree[f.nextLabel(i)]);
                        size[f[i]] = min(size[f[i]], h);
                        size[f.nextLabel(i)] = min(size[f.nextLabel(i)], h);
                    }
        }
        syncTools::syncPointList(mesh_, size, minEqOp<scalar>(), GREAT);
        // Points on symmetry or far field boundaries stay in that plane. Two
        // differing planes hold the point on the line between them.
        for (label k = 0; k < pbm.nNonProcessor(); ++k)
            if (stl[k] < 0)
            {
                vectorField normal(np, Zero);
                for (const face& f : pbm[k])
                    for (label p : f)
                        normal[p] += f.areaNormal(octree);
                syncTools::syncPointList(mesh_, normal, plusEqOp<vector>(), vector(Zero));
                forAll(normal, p) if (normal[p] != vector::zero)
                {
                    normal[p].normalise();
                    if (planes[p] == 0)
                        plane[p] = normal[p];
                    else if (mag(plane[p] & normal[p]) < 0.99)
                        planes[p] = 1;
                    ++planes[p];
                }
            }

        owner.setSize(np);
        owner = -1;
        // A point between components belongs to the one with most of the wall
        // around it. On another one it would only have an edge to rest on.
        scalarField most(np, Zero);
        for (label k : patches)
        {
            scalarField area(np, Zero);
            for (const face& f : pbm[k])
                for (label p : f)
                    area[p] += f.mag(octree);
            syncTools::syncPointList(mesh_, area, plusEqOp<scalar>(), scalar(0));
            forAll(area, p) if (area[p] > 1.001 * most[p])
            {
                most[p] = area[p];
                owner[p] = k;
            }
        }
        // Ranks must agree.
        syncTools::syncPointList(mesh_, owner, maxEqOp<label>(), label(-1));
    }

    // Choose the points that follow the feature lines. Move the others off
    // the lines. Return the polygon cuts needed.
    edgeHashSet chooseLines(const pointField& octree, pointField& x)
    {
        featureChains chains(findFeatureChains(
            mesh_, patches, features_, size, planes, octree, [this](const pointField& p, const vectorField& along) {
                return folds(p, along);
            },
            x));
        curve.transfer(chains.onLine);
        pinned.transfer(chains.pinned);
        leaveLines(x);
        return chains.cuts;
    }

    // Move points that lie on a feature line without following it towards
    // their neighbours. Return the number of such points.
    label leaveLines(pointField& x) const
    {
        DynamicList<label> ids;
        forAll(owner, p) if (owner[p] >= 0 && !curve[p]) ids.append(p);
        labelList which;
        List<pointIndexHit> hits;
        vectorField tangents;
        features_.findNearestEdge(pointField(x, ids), sqr(0.1 * scalarField(size, ids)), which, hits, tangents);
        boolList release(mesh_.nPoints(), false);
        // Lines on a flat surface do not matter. Check only the points on a
        // line, since the check searches all surfaces several times.
        DynamicList<label> onLine;
        DynamicList<point> places;
        forAll(ids, i) if (hits[i].hit())
        {
            onLine.append(i);
            places.append(hits[i].point());
        }
        const boolList fold(folds(pointField(places), vectorField(tangents, onLine)));
        label found = 0;
        forAll(onLine, i) if (fold[i])
        {
            release[ids[onLine[i]]] = true;
            ++found;
        }
        syncTools::syncPointList(mesh_, release, orEqOp<bool>(), false);
        vectorField sum(mesh_.nPoints(), Zero);
        scalarField weight(mesh_.nPoints(), Zero);
        for (label k : patches)
            for (const face& f : mesh_.boundaryMesh()[k])
                for (label p : f)
                    if (release[p])
                        for (label q : f)
                            if (!release[q] && !curve[q])
                            {
                                sum[p] += x[q] - x[p];
                                weight[p] += 1;
                            }
        syncTools::syncPointList(mesh_, sum, plusEqOp<vector>(), vector(Zero));
        syncTools::syncPointList(mesh_, weight, plusEqOp<scalar>(), scalar(0));
        forAll(weight, p) if (weight[p] > 0)
        {
            const vector d(0.3 / weight[p] * sum[p]);
            x[p] += planes[p] ? d - (d & plane[p]) * plane[p] : d;
        }
        return returnReduce(found, sumOp<label>());
    }

    // The wall closes slots thinner than a cell with polygons that span the
    // slot, with the surface far below them. A narrow open corner can count as
    // a slot too; the small bump there keeps the cells better than projecting
    // the points into the corner. A point with mostly such polygons
    // around it has only the edges of the slot to rest on, where its polygons
    // would lose their area. Let it follow its neighbours instead. Points can
    // slide to such an edge later, so look again after moving them. For this
    // check all points rest on the surface, or one such point would lift its
    // neighbours and the bridge would spread.
    void findBridges(const pointField& position)
    {
        bridge.setSize(mesh_.nPoints(), false);
        pointField x(position);
        const labelList bridges(findIndices(bridge, true));
        scalarField best(bridges.size(), GREAT);
        for (label k : patches)
        {
            List<pointIndexHit> hits;
            geometry_[stl[k]].findNearest(pointField(position, bridges), sqr(best), hits);
            forAll(bridges, i) if (hits[i].hit() && mag(hits[i].point() - position[bridges[i]]) < best[i])
            {
                x[bridges[i]] = hits[i].point();
                best[i] = mag(x[bridges[i]] - position[bridges[i]]);
            }
        }
        scalarField spanning(mesh_.nPoints(), Zero), all(mesh_.nPoints(), Zero);
        for (label k : patches)
        {
            const auto& patch = mesh_.boundaryMesh()[k];
            pointField centres(patch.size()), below(patch.size());
            scalarField cell(patch.size(), GREAT);
            forAll(patch, j)
            {
                for (label p : patch[j])
                    cell[j] = min(cell[j], size[p]);
                centres[j] = patch[j].centre(x);
                below[j] = centres[j] + 0.01 * cell[j] * normalised(patch[j].areaNormal(x));
            }
            const scalarField d(distance(centres)), dBelow(distance(below));
            forAll(patch, j)
            {
                const scalar area = patch[j].mag(x);
                for (label p : patch[j])
                {
                    all[p] += area;
                    if (d[j] > 0.1 * cell[j] && dBelow[j] < d[j])
                        spanning[p] += area;
                }
            }
        }
        syncTools::syncPointList(mesh_, all, plusEqOp<scalar>(), scalar(0));
        syncTools::syncPointList(mesh_, spanning, plusEqOp<scalar>(), scalar(0));
        forAll(owner, p) if (owner[p] >= 0 && !curve[p] && !bridge[p] && spanning[p] > 2.0 / 3.0 * all[p])
            bridge[p] = true;
        syncTools::syncPointList(mesh_, bridge, orEqOp<bool>(), false);
    }

    // Move the points that close a slot to the mean place of the other points
    // of their wall polygons. They do not move otherwise.
    void smoothBridges(pointField& x, List<char>& kind) const
    {
        for (label pass = 0; pass < 10; ++pass)
        {
            vectorField sum(mesh_.nPoints(), Zero);
            scalarField weight(mesh_.nPoints(), Zero);
            for (label k : patches)
                for (const face& f : mesh_.boundaryMesh()[k])
                    for (label p : f)
                        if (bridge[p])
                            for (label q : f)
                            {
                                sum[p] += x[q] - x[p];
                                weight[p] += q != p;
                            }
            syncTools::syncPointList(mesh_, sum, plusEqOp<vector>(), vector(Zero));
            syncTools::syncPointList(mesh_, weight, plusEqOp<scalar>(), scalar(0));
            forAll(weight, p) if (weight[p] > 0)
            {
                const vector d(sum[p] / weight[p]);
                x[p] += planes[p] ? d - (d & plane[p]) * plane[p] : d;
                kind[p] = FIXED;
            }
        }
    }

    // Follow a change of the mesh topology.
    void updateMesh(const labelList& pointMap)
    {
        curve = boolList(curve, pointMap);
        pinned = boolList(pinned, pointMap);
        if (bridge.size())
            bridge = boolList(bridge, pointMap);
    }

    // Move wall points of x to the surface. Return their motion constraints.
    void project(pointField& x, List<char>& kind, vectorField& axis)
    {
        List<DynamicList<label>> groups(geometry_.size());
        DynamicList<label> lines;
        forAll(owner, p) if (owner[p] >= 0)
        {
            if (curve[p])
                lines.append(p);
            else if (!bridge.size() || !bridge[p])
                groups[stl[owner[p]]].append(p);
        }
        // Alternate between the surface and the symmetry plane so that points
        // on both satisfy the two constraints.
        const pointField origin(x);
        auto onPlane = [&](label p, const point& q) -> point {
            return planes[p] ? q - ((q - origin[p]) & plane[p]) * plane[p] : q;
        };
        for (label pass = 0; pass < 4; ++pass)
        {
            labelList which;
            List<pointIndexHit> hits;
            vectorField tangents;
            features_.findNearestEdge(pointField(x, lines), sqr(2 * scalarField(size, lines)), which, hits, tangents);
            forAll(lines, i)
            {
                const label p = lines[i];
                if (pinned[p] || !hits[i].hit())
                {
                    kind[p] = FIXED;
                    continue;
                }
                const vector along(normalised(tangents[i]));
                // A point of a line in the symmetry plane, such as a sharp
                // trailing edge, slides along it. Lines that leave the plane
                // do not hold it, or it would end up at their crossing.
                if (planes[p] && (planes[p] > 1 || mag(along & plane[p]) > 0.05))
                {
                    groups[stl[owner[p]]].append(p);
                    continue;
                }
                x[p] = onPlane(p, hits[i].point());
                axis[p] = along;
                kind[p] = LINE;
            }
            forAll(groups, s) if (groups[s].size())
            {
                const auto& ids = groups[s];
                geometry_[s].findNearest(pointField(x, ids), scalarField(ids.size(), GREAT), hits);
                vectorField normals;
                geometry_[s].getNormal(hits, normals);
                forAll(ids, i)
                {
                    const label p = ids[i];
                    x[p] = onPlane(p, hits[i].point());
                    kind[p] = PLANE;
                    axis[p] = normals[i];
                    if (planes[p])
                    {
                        kind[p] = planes[p] > 1 ? FIXED : LINE;
                        axis[p] = normalised(normals[i] ^ plane[p]);
                    }
                }
            }
        }
        if (bridge.size())
            smoothBridges(x, kind);
        // Copies of a point on several ranks must agree exactly.
        syncTools::syncPointList(mesh_, x, minMagSqrEqOp<point>(), point::uniform(GREAT));
    }

    // Surface normals at the places nearest to given points.
    vectorField normals(const pointField& x) const
    {
        scalarField d(x.size(), GREAT);
        vectorField n(x.size(), Zero);
        for (label k : patches)
        {
            List<pointIndexHit> hits;
            vectorField found;
            geometry_[stl[k]].findNearest(x, sqr(d), hits);
            geometry_[stl[k]].getNormal(hits, found);
            forAll(x, i) if (hits[i].hit() && mag(hits[i].point() - x[i]) < d[i])
            {
                d[i] = mag(hits[i].point() - x[i]);
                n[i] = found[i];
            }
        }
        return n;
    }

    // True where the surface folds across a line, given places on the line
    // and its directions. The normals are compared close to either side, above
    // and below the surface, so that a corner of either kind shows.
    boolList folds(const pointField& x, const vectorField& along) const
    {
        const scalar beside = 0.03 * gMin(size);
        const vectorField up(normals(x)), side(up ^ along);
        boolList result(x.size(), false);
        for (const vector& at : {vector(1, 1, 0), vector(1, -1, 0), vector(-1, 1, 0), vector(-1, -1, 0)})
        {
            const scalarField cosine(up & normals(x + beside * (at.x() * side + at.y() * up)));
            forAll(x, i) result[i] = result[i] || cosine[i] < Foam::cos(degToRad(15.0));
        }
        return result;
    }

    // Distance from given points to the surface of a patch, or of all patches.
    scalarField distance(const pointField& x, label patch = -1) const
    {
        scalarField d(x.size(), GREAT);
        for (label k : patches)
            if (patch < 0 || k == patch)
            {
                List<pointIndexHit> hits;
                geometry_[stl[k]].findNearest(x, sqr(d), hits);
                forAll(x, i) if (hits[i].hit()) d[i] = min(d[i], mag(hits[i].point() - x[i]));
            }
        return d;
    }
};

// Angle between the two triangles on either side of a polygon diagonal.
scalar foldAngle(const face& f, const pointField& x, label i, label j)
{
    auto normal = [&](label a, label b) -> vector {
        vector n(Zero);
        for (label k = f.fcIndex(a); k != b; k = f.fcIndex(k))
            n += (x[f[k]] - x[f[a]]) ^ (x[f[f.fcIndex(k)]] - x[f[a]]);
        return normalised(n);
    };
    return radToDeg(Foam::acos(clamp(normal(i, j) & normal(j, i), scalar(-1), scalar(1))));
}

// Smallest sine of the polygon corners, negative at a reflex corner. Hanging
// points, which are flat in the undeformed mesh, do not count. A corner with
// both edges in a boundary plane counts as flat, since the prism rail lies in
// the same plane and leaves no volume. A piece of a polygon is compared with
// the normal of the whole, or a piece that is turned over would look good.
scalar cornerSine(const face& f, const pointField& x, const pointField& octree, const wallSurface& wall, const vector& whole = vector::zero)
{
    vector n(normalised(f.areaNormal(x)));
    if ((n & whole) < 0)
        n = -n;
    scalar worst = 1;
    forAll(f, i)
    {
        const label p = f[i], a = f.nextLabel(i), b = f.prevLabel(i);
        const vector ra = octree[a] - octree[p], rb = octree[b] - octree[p];
        if (mag(ra ^ rb) < 0.2 * mag(ra) * mag(rb))
            continue;
        if (wall.planes[p] && wall.planes[a] && wall.planes[b] && mag(wall.plane[a] & wall.plane[b]) > 0.99)
        {
            worst = min(worst, scalar(0));
            continue;
        }
        const vector u = x[a] - x[p], v = x[b] - x[p];
        worst = min(worst, ((u ^ v) & n) / (mag(u) * mag(v) + VSMALL));
    }
    return worst;
}

// Change the mesh topology and carry the point data along.
void applyChange(polyTopoChange& change, meshRefinement& refiner, wallSurface& wall, pointField& octree)
{
    fvMesh& mesh = refiner.mesh();
    const auto map = change.changeMesh(mesh, false);
    mesh.updateMesh(map());
    mesh.clearOut();
    octree = pointField(octree, map().pointMap());
    wall.updateMesh(map().pointMap());
    refiner.updateMesh(map(), labelList());
}

// Split wall polygons that fold across a feature line, are badly warped or
// have a corner flattened by snapping. A fold is cut along the feature line.
// If diagonals are given, cut only along those.
label splitWalls(meshRefinement& refiner, wallSurface& wall, pointField& octree, const scalar maxFold, const edgeHashSet* cuts = nullptr)
{
    fvMesh& mesh = refiner.mesh();
    const pointField& x = mesh.points();
    polyTopoChange change(mesh);
    label count = 0;
    const List<labelList> across(facesBeyond(mesh, wall.patches));
    label ppFace = -1;
    for (label k : wall.patches)
    {
        const auto& patch = mesh.boundaryMesh()[k];
        forAll(patch, j)
        {
            const face& f = patch[j];
            ++ppFace;
            const labelList& beyond = across[ppFace];
            const scalar sine = cornerSine(f, x, octree, wall);
            scalar worst = 0, best = -GREAT, bestSine = -1;
            labelPair cut(-1, -1);
            bool forced = false;
            for (label a = 0; a < f.size(); ++a)
                for (label b = a + 2; b < f.size() - (a == 0); ++b)
                {
                    if (forced || !separable(beyond, a, b))
                        continue;
                    if (cuts)
                    {
                        forced = cuts->found(edge(f[a], f[b]));
                        if (forced)
                            cut = labelPair(a, b);
                        continue;
                    }
                    // Skip pieces that are slivers in the undeformed mesh, or
                    // that lie on one line and have no fold angle.
                    face one(b - a + 1), two(f.size() - (b - a) + 1);
                    for (label i = 0; i < one.size(); ++i)
                        one[i] = f[a + i];
                    for (label i = 0; i < two.size(); ++i)
                        two[i] = f[(b + i) % f.size()];
                    if (smallerPiece(f, a, b, octree) < 0.2 || smallerPiece(f, a, b, x) < 0.05)
                        continue;
                    const scalar fold = foldAngle(f, x, a, b);
                    worst = max(worst, fold);
                    const scalar pieces = min(cornerSine(one, x, octree, wall, f.areaNormal(x)), cornerSine(two, x, octree, wall, f.areaNormal(x)));
                    const scalar score = pieces + 0.3 * (fold > maxFold && pieces > 0.1 && wall.curve[f[a]] && wall.curve[f[b]]);
                    if (score > best)
                    {
                        best = score;
                        bestSine = pieces;
                        cut = labelPair(a, b);
                    }
                }
            if (!forced && (cuts || cut.first() < 0 || bestSine <= sine + (worst > maxFold ? -0.2 : 0.05) || (worst < maxFold && sine > 0.2)))
                continue;
            face one(cut.second() - cut.first() + 1), two(f.size() - one.size() + 2);
            for (label i = 0; i < one.size(); ++i)
                one[i] = f[cut.first() + i];
            for (label i = 0; i < two.size(); ++i)
                two[i] = f[(cut.second() + i) % f.size()];
            const label fi = patch.start() + j, c = mesh.faceOwner()[fi];
            change.modifyFace(one, fi, c, -1, false, k, -1, false);
            change.addFace(two, c, -1, -1, -1, fi, false, k, -1, false);
            ++count;
        }
    }
    if (!returnReduce(count, sumOp<label>()))
        return 0;
    applyChange(change, refiner, wall, octree);
    return returnReduce(count, sumOp<label>());
}

// Give each wall face to the patch of the surface that it lies on. The feature
// lines now separate the components, but the faces still have the patches of
// the octree. A point beside a junction would project onto the wrong component.
void assignPatches(meshRefinement& refiner, wallSurface& wall, pointField& octree, const pointField& x)
{
    fvMesh& mesh = refiner.mesh();
    polyTopoChange change(mesh);
    for (label k : wall.patches)
    {
        const auto& patch = mesh.boundaryMesh()[k];
        pointField centres(patch.size());
        scalarField best(patch.size());
        forAll(patch, j) centres[j] = patch[j].centre(x);
        labelList nearest(patch.size(), k);
        best = wall.distance(centres, k) - 1e-3 * sqrt(patch.magFaceAreas());
        // Every rank must take part in each search.
        for (label other : wall.patches)
        {
            const scalarField d(wall.distance(centres, other));
            forAll(d, j) if (d[j] < best[j])
            {
                best[j] = d[j];
                nearest[j] = other;
            }
        }
        forAll(patch, j) if (nearest[j] != k)
        {
            const label fi = patch.start() + j;
            change.modifyFace(patch[j], fi, mesh.faceOwner()[fi], -1, false, nearest[j], -1, false);
        }
    }
    applyChange(change, refiner, wall, octree);
}

// Extrude every wall face by one cell. Return the wall point of each rail,
// indexed by the core point below it (-1 elsewhere).
labelList extrude(meshRefinement& refiner, wallSurface& wall, pointField& octree)
{
    fvMesh& mesh = refiner.mesh();
    const auto ppPtr = meshRefinement::makePatch(mesh, wall.patches);
    const auto& pp = ppPtr();
    const globalIndex globalFaces(mesh.nFaces());
    const labelListList edgeFaces(addPatchCellLayer::globalEdgeFaces(mesh, globalFaces, pp));
    label shared = 0;
    for (const auto& e : edgeFaces)
        shared += e.size() > 2;
    if (returnReduce(shared, sumOp<label>()))
        FatalErrorInFunction << shared << " wall edges have more than two wall faces" << exit(FatalError);
    labelList sidePatch, sideZone, inflate;
    boolList flip;
    snappyLayerDriver::determineSidePatches(refiner, globalFaces, edgeFaces, pp, sidePatch, sideZone, flip, inflate);

    // The direction is irrelevant, since all rails are placed afterwards.
    polyTopoChange change(mesh);
    addPatchCellLayer layer(mesh);
    layer.setRefinement(globalFaces, edgeFaces, scalarField(pp.nPoints(), 1), pp, bitSet(pp.size()), sidePatch, sideZone, flip, inflate, labelList(), labelList(pp.size(), 1), labelList(pp.nPoints(), 1), vectorField(pp.nPoints(), vector::one), change);
    const auto map = change.changeMesh(mesh, false);
    mesh.updateMesh(map());
    mesh.clearOut();
    layer.updateMesh(map(), identity(pp.size()), identity(pp.nPoints()));
    octree = pointField(octree, map().pointMap());
    wall.updateMesh(map().pointMap());

    labelList partner(mesh.nPoints(), -1);
    const auto& added = layer.addedPoints();
    forAll(added, i) if (added[i].size())
    {
        // The core keeps the original point. Addressing of pp is still that
        // of the old mesh, so map it to the new labels.
        const label core = map().reversePointMap()[pp.meshPoints()[i]];
        partner[core] = added[i].last();
    }
    return partner;
}

// Tetrahedra spanned by three edges at a cell corner. The deformation from
// the undeformed octree corner measures its quality.
struct corner
{
    label p[4]; // corner point and the ends of its edges
    label cell; // use the cell centroid instead of the last end, or -1
    // Single precision, since tens of millions of corners fill the memory.
    floatTensor inverse; // inverse of the ideal edge matrix (edges in columns)
    float weight; // number of final cells that share this corner
};

class optimiser
{
    const fvMesh& mesh_;
    DynamicList<corner> corners_;
    labelList cells_; // cells with centroid corners
    labelListList cellPoints_;
    bitSet master_;
    scalar eps_ = 1;
    scalar exponent_ = 1; // above one, poor corners count more

    static tensor columns(const vector& a, const vector& b, const vector& c)
    {
        return tensor(a.x(), b.x(), c.x(), a.y(), b.y(), c.y(), a.z(), b.z(), c.z());
    }

public:
    List<char> kind;
    vectorField axis;
    scalarField scale; // length used to normalise the motion of each point
    scalar worst = 0; // smallest normalised corner volume of the last call
    label inverted = 0;
    DynamicList<label> tangled; // points of the inverted corners on this rank

    explicit optimiser(const fvMesh& mesh)
        : mesh_(mesh), master_(syncTools::getMasterPoints(mesh)), kind(mesh.nPoints(), char(FIXED)), axis(mesh.nPoints(), Zero), scale(mesh.nPoints(), GREAT)
    {
    }

    // Add a corner. The ideal edges a, b, c may have either orientation, which
    // is that of a valid cell.
    void add(label p, label a, label b, label c, vector ea, vector eb, const vector& ec, label cell, scalar weight = 1)
    {
        scalar det = (ea ^ eb) & ec;
        if (mag(det) < 0.2 * mag(ea) * mag(eb) * mag(ec))
            return;
        if (det < 0)
        {
            Foam::Swap(a, b);
            Foam::Swap(ea, eb);
        }
        corner k;
        k.p[0] = p;
        k.p[1] = a;
        k.p[2] = b;
        k.p[3] = c;
        k.cell = cell;
        k.weight = weight;
        const tensor inverse(inv(columns(ea, eb, ec)));
        for (direction d = 0; d < tensor::nComponents; ++d)
            k.inverse[d] = inverse[d];
        corners_.append(k);
    }

    // Points that are not fixed.
    boolList movable() const
    {
        boolList m(kind.size());
        forAll(m, p) m[p] = kind[p] != FIXED;
        return m;
    }

    // Change the ideal height of the layers at each point by a factor.
    void scaleHeight(const scalarField& factor)
    {
        for (corner& k : corners_)
            if (k.weight > 1 && k.cell < 0)
            {
                const scalar f = 1 / factor[k.p[0]];
                k.inverse.zx() *= f;
                k.inverse.zy() *= f;
                k.inverse.zz() *= f;
            }
    }

    // An optimiser with only the corners around the given points. The total
    // energy of the mesh hides small regions, so its minimisation ends before
    // they are good. Copying all corners first could exceed the memory.
    optimiser focus(boolList region, const label rings) const
    {
        optimiser local(mesh_);
        local.eps_ = eps_;
        local.exponent_ = 2;
        local.kind = kind;
        local.axis = axis;
        local.scale = scale;
        for (label ring = 0; ring < rings; ++ring)
        {
            syncTools::syncPointList(mesh_, region, orEqOp<bool>(), false);
            const boolList old(region);
            forAll(mesh_.cells(), c)
            {
                const labelList& cp = mesh_.cellPoints()[c];
                bool touched = false;
                for (label p : cp)
                    touched = touched || old[p];
                if (touched)
                    for (label p : cp)
                        region[p] = true;
            }
        }
        syncTools::syncPointList(mesh_, region, orEqOp<bool>(), false);
        forAll(region, p) if (!region[p]) local.kind[p] = FIXED;
        for (const corner& k : corners_)
        {
            bool moves = local.kind[k.p[0]] != FIXED || local.kind[k.p[1]] != FIXED || local.kind[k.p[2]] != FIXED || local.kind[k.p[3]] != FIXED;
            if (k.cell >= 0)
                for (label p : mesh_.cellPoints()[k.cell])
                    moves = moves || local.kind[p] != FIXED;
            if (moves)
                local.corners_.append(k);
        }
        return local;
    }

    // Energy and its gradient. Shape term |T|^2/det^(2/3) and size term
    // (det^2+1)/det, with det replaced by a positive function of width eps_.
    scalar evaluate(const pointField& x, vectorField& g)
    {
        const scalar lambda = 0.1;
        g = Zero;
        scalar sum = 0;
        worst = GREAT;
        inverted = 0;
        tangled.clear();
        for (const corner& k : corners_)
        {
            const point& o = x[k.p[0]];
            point top(Zero);
            if (k.cell >= 0)
            {
                for (label p : mesh_.cellPoints()[k.cell])
                    top += x[p];
                top /= mesh_.cellPoints()[k.cell].size();
            }
            else
                top = x[k.p[3]];
            tensor inverse;
            for (direction d = 0; d < tensor::nComponents; ++d)
                inverse[d] = k.inverse[d];
            const tensor T = columns(x[k.p[1]] - o, x[k.p[2]] - o, top - o) & inverse;
            const scalar det = Foam::det(T), frob = magSqr(T);
            const scalar root = std::sqrt(eps_ * eps_ + det * det);
            const scalar chi = det >= 0 ? 0.5 * (det + root) : 0.5 * eps_ * eps_ / (root - det);
            const scalar slope = chi / root;
            const scalar power = std::cbrt(1 / (chi * chi));
            worst = min(worst, det);
            if (det < -1e-9) // not a straight edge
            {
                ++inverted;
                for (label i = 0; i < (k.cell < 0 ? 4 : 3); ++i)
                    tangled.append(k.p[i]);
            }
            // Energy of the corner, one for the ideal shape.
            const scalar e = (frob * power + lambda * (det * det + 1) / chi) / (3 + 2 * lambda);
            sum += k.weight * std::pow(e, exponent_);
            // Rows of the cofactor matrix, the derivative of the determinant.
            const vector r1 = T.x(), r2 = T.y(), r3 = T.z();
            const tensor cof(r2 ^ r3, r3 ^ r1, r1 ^ r2);
            const scalar factor = -2.0 / 3.0 * frob * power / chi * slope + lambda * (2 * det - (det * det + 1) / chi * slope) / chi;
            const tensor d = k.weight * exponent_ * std::pow(e, exponent_ - 1) / (3 + 2 * lambda) * ((2 * power * T + factor * cof) & inverse.T());
            const vector da(d.xx(), d.yx(), d.zx()), db(d.xy(), d.yy(), d.zy()), dc(d.xz(), d.yz(), d.zz());
            g[k.p[1]] += da;
            g[k.p[2]] += db;
            g[k.p[0]] -= da + db + dc;
            if (k.cell >= 0)
            {
                const auto& cp = mesh_.cellPoints()[k.cell];
                for (label p : cp)
                    g[p] += dc / cp.size();
            }
            else
                g[k.p[3]] += dc;
        }
        syncTools::syncPointList(mesh_, g, plusEqOp<vector>(), vector(Zero));
        reduce(sum, sumOp<scalar>());
        reduce(worst, minOp<scalar>());
        reduce(inverted, sumOp<label>());
        // Gradient with respect to positions scaled by the local length.
        forAll(g, p) g[p] = kind[p] == FIXED ? vector(Zero) : scale[p] * allowed(g[p], kind[p], axis[p]);
        return sum;
    }

    scalar dot(const vectorField& a, const vectorField& b) const
    {
        scalar s = 0;
        forAll(a, p) if (kind[p] != FIXED && master_[p]) s += a[p] & b[p];
        return returnReduce(s, sumOp<scalar>());
    }

    // Limited memory BFGS from x with a fixed eps_. Return the final energy.
    scalar minimise(pointField& x, label steps, scalar tolerance)
    {
        vectorField g(x.size()), trialG(x.size());
        scalar f = evaluate(x, g);
        std::deque<vectorField> s, y;
        std::deque<scalar> rho;
        for (label it = 0; it < steps; ++it)
        {
            // Two loop recursion for the search direction.
            vectorField d(-g);
            std::vector<scalar> alpha(s.size());
            for (label i = label(s.size()) - 1; i >= 0; --i)
            {
                alpha[i] = rho[i] * dot(s[i], d);
                d -= alpha[i] * y[i];
            }
            if (s.size())
                d *= 1 / (rho.back() * dot(y.back(), y.back()));
            for (label i = 0; i < label(s.size()); ++i)
                d += (alpha[i] - rho[i] * dot(y[i], d)) * s[i];
            // Constraint directions change after a projection.
            forAll(d, p) d[p] = allowed(d[p], kind[p], axis[p]);
            scalar descent = dot(g, d);
            if (descent >= 0)
            {
                d = -g;
                descent = -dot(g, g);
                s.clear();
                y.clear();
                rho.clear();
            }
            // No point moves more than a fraction of its local cell size.
            const scalar longest = Foam::sqrt(gMax(magSqr(d)()));
            scalar step = min(scalar(1), 0.3 / max(longest, VSMALL));
            pointField trial(x.size());
            scalar next = f;
            bool found = false;
            for (label k = 0; k < 12 && !found; ++k, step *= 0.4)
            {
                forAll(x, p) trial[p] = x[p] + step * scale[p] * d[p];
                next = evaluate(trial, trialG);
                found = next < f + 1e-4 * step * descent;
                if (found)
                    break;
            }
            if (!found)
            {
                if (s.empty())
                    break;
                s.clear();
                y.clear();
                rho.clear();
                evaluate(x, g);
                continue;
            }
            const vectorField ds(step * d), dy(trialG - g);
            const scalar curvature = dot(ds, dy);
            if (curvature > VSMALL)
            {
                s.push_back(ds);
                y.push_back(dy);
                rho.push_back(1 / curvature);
                if (s.size() > 6)
                {
                    s.pop_front();
                    y.pop_front();
                    rho.pop_front();
                }
            }
            const scalar gain = (f - next) / f;
            x = trial;
            g = trialG;
            f = next;
            if (gain < tolerance)
                break;
        }
        return f;
    }

    // Reduce the width towards zero as the smallest volume rises, as in
    // Garanzha et al., Foldover-free maps in 50 lines of code (2021).
    void setWidth(scalar gain)
    {
        const scalar sigma = max(1 - gain, scalar(0.1));
        const scalar chi = 0.5 * (worst + std::sqrt(eps_ * eps_ + worst * worst));
        const scalar mu = (1 - sigma) * chi;
        const scalar next = worst < mu ? 2 * std::sqrt(mu * (mu - worst)) : 0;
        eps_ = max(min(next, 0.6 * eps_), scalar(1e-3));
    }
    // One bad corner must not set a width that flattens all other cells.
    void startWidth(scalar least = 1e-4)
    {
        eps_ = max(least, worst > 0 ? scalar(1e-4) : min(scalar(2), std::sqrt(1e-4 + 0.04 * worst * worst)));
    }
};

// Lower a wall point field until it changes by less than 0.3 per unit length.
void limitSlope(const fvMesh& mesh, const wallSurface& wall, const pointField& x, scalarField& h)
{
    bool changed = true;
    while (returnReduceOr(changed))
    {
        changed = false;
        for (label k : wall.patches)
            for (const face& f : mesh.boundaryMesh()[k])
                forAll(f, i)
                {
                    const label a = f[i], b = f.nextLabel(i);
                    const scalar rise = 0.3 * mag(x[a] - x[b]);
                    for (const labelPair& e : {labelPair(a, b), labelPair(b, a)})
                        if (h[e.first()] > 1.001 * (h[e.second()] + rise))
                        {
                            h[e.first()] = h[e.second()] + rise;
                            changed = true;
                        }
                }
        syncTools::syncPointList(mesh, h, minEqOp<scalar>(), GREAT);
    }
}

// Vector from each wall point to the top of its layers. In a concave corner the
// layers of both sides need the same space, so the corner moves out along both
// normals, and the points beside it lean away with it. The sideways part is an
// average of the neighbours that fades over twice the height. Where the wall
// tapers into a boundary plane, as at a sharp trailing edge on the symmetry
// plane, the vector of a point in that plane points away from the wall.
vectorField stackVectors(const fvMesh& mesh, const wallSurface& wall, const pointField& x, const scalarField& height)
{
    const label np = mesh.nPoints();
    vectorField normal(np, Zero), away(np, Zero);
    scalarField count(np, Zero);
    for (label k : wall.patches)
        for (const face& f : mesh.boundaryMesh()[k])
        {
            const vector n(normalised(f.areaNormal(x)));
            const point c(f.centre(x));
            for (label p : f)
            {
                normal[p] -= n;
                away[p] -= normalised(c - x[p]);
                count[p] += 1;
            }
        }
    syncTools::syncPointList(mesh, normal, plusEqOp<vector>(), vector(Zero));
    syncTools::syncPointList(mesh, away, plusEqOp<vector>(), vector(Zero));
    syncTools::syncPointList(mesh, count, plusEqOp<scalar>(), scalar(0));
    forAll(normal, p) if (wall.owner[p] >= 0)
    {
        if (wall.planes[p])
        {
            const vector& n = wall.plane[p];
            normal[p] -= (normal[p] & n) * n;
            if (mag(normal[p]) < 0.5 * count[p])
                normal[p] = away[p] - (away[p] & n) * n;
        }
        normal[p].normalise();
    }
    // Smallest cosine to the normals of the concave faces at a point.
    scalarField cosine(np, 1);
    scalarField spacing(np, GREAT);
    for (label k : wall.patches)
        for (const face& f : mesh.boundaryMesh()[k])
        {
            const vector n(normalised(f.areaNormal(x)));
            const point c(f.centre(x));
            forAll(f, i)
            {
                const label p = f[i];
                if (((c - x[p]) & normal[p]) > 0.1 * mag(c - x[p]))
                    cosine[p] = min(cosine[p], max(-n & normal[p], scalar(0.5)));
                spacing[p] = min(spacing[p], mag(x[f.nextLabel(i)] - x[p]));
            }
        }
    syncTools::syncPointList(mesh, cosine, minEqOp<scalar>(), scalar(1));
    syncTools::syncPointList(mesh, spacing, minEqOp<scalar>(), GREAT);
    vectorField push(np, Zero);
    forAll(push, p) if (wall.owner[p] >= 0) push[p] = height[p] / cosine[p] * normal[p];
    const vectorField straight(push);
    for (label pass = 0; pass < 200; ++pass)
    {
        vectorField sum(np, Zero);
        scalarField weight(np, Zero);
        for (label k : wall.patches)
            for (const face& f : mesh.boundaryMesh()[k])
                forAll(f, i)
                {
                    const label a = f[i], b = f.nextLabel(i);
                    sum[a] += push[b];
                    sum[b] += push[a];
                    weight[a] += 1;
                    weight[b] += 1;
                }
        syncTools::syncPointList(mesh, sum, plusEqOp<vector>(), vector(Zero));
        syncTools::syncPointList(mesh, weight, plusEqOp<scalar>(), scalar(0));
        forAll(push, p) if (weight[p] > 0)
        {
            vector side(sum[p] / weight[p] / (1 + 0.25 * sqr(spacing[p] / (2 * height[p]))));
            side -= (side & normal[p]) * normal[p];
            if (wall.planes[p] == 1)
                side -= (side & wall.plane[p]) * wall.plane[p];
            else if (wall.planes[p] > 1)
                side = Zero;
            push[p] = straight[p] + side;
        }
    }
    return push;
}

// Extend the displacement of the core wall points to the points outside. It
// passes from row to row as an average and fades to zero at five times its
// size, so neighbouring cells shrink by about a fifth and do not fold.
void makeRoom(const fvMesh& mesh, const wallSurface& wall, const labelList& partner, const pointField& x, vectorField& push)
{
    const label np = mesh.nPoints();
    const scalar reach = 5;
    boolList done(np, false), fixed(np, false);
    forAll(partner, p) if (partner[p] >= 0) done[p] = done[partner[p]] = fixed[p] = fixed[partner[p]] = true;
    syncTools::syncPointList(mesh, done, orEqOp<bool>(), false);
    syncTools::syncPointList(mesh, fixed, orEqOp<bool>(), false);
    const bitSet master(syncTools::getMasterEdges(mesh));
    scalarField path(np, Zero); // distance from the wall along the edges
    vectorField full(push); // displacement before fading
    bool more = true;
    while (returnReduceOr(more))
    {
        vectorField sum(np, Zero);
        scalarField length(np, Zero), weight(np, Zero);
        forAll(mesh.edges(), e) if (master[e]) for (label i = 0; i < 2; ++i)
        {
            const label p = mesh.edges()[e][i], q = mesh.edges()[e][1 - i];
            if (done[p] || !done[q] || path[q] >= reach * mag(full[q]))
                continue;
            sum[p] += full[q];
            length[p] += path[q] + mag(x[p] - x[q]);
            weight[p] += 1;
        }
        syncTools::syncPointList(mesh, sum, plusEqOp<vector>(), vector(Zero));
        syncTools::syncPointList(mesh, length, plusEqOp<scalar>(), scalar(0));
        syncTools::syncPointList(mesh, weight, plusEqOp<scalar>(), scalar(0));
        more = false;
        forAll(weight, p) if (weight[p] > 0)
        {
            done[p] = more = true;
            full[p] = sum[p] / weight[p];
            path[p] = length[p] / weight[p];
            push[p] = max(1 - path[p] / (reach * mag(full[p]) + VSMALL), scalar(0)) * full[p];
        }
    }
    // Even out the kinks where fronts meet. Boundary planes keep their points.
    for (label pass = 0; pass < 10; ++pass)
    {
        vectorField sum(np, Zero);
        scalarField weight(np, Zero);
        forAll(mesh.edges(), e) if (master[e])
        {
            const label a = mesh.edges()[e][0], b = mesh.edges()[e][1];
            sum[a] += push[b];
            sum[b] += push[a];
            weight[a] += 1;
            weight[b] += 1;
        }
        syncTools::syncPointList(mesh, sum, plusEqOp<vector>(), vector(Zero));
        syncTools::syncPointList(mesh, weight, plusEqOp<scalar>(), scalar(0));
        forAll(push, p) if (!fixed[p] && push[p] != vector::zero)
        {
            push[p] = 0.5 * (push[p] + sum[p] / weight[p]);
            if (wall.planes[p] == 1)
                push[p] -= (push[p] & wall.plane[p]) * wall.plane[p];
            else if (wall.planes[p] > 1)
                push[p] = Zero;
        }
    }
}

// Read the first height, the growth ratio and the number of layers. Two are
// enough. The third then follows from the largest wall cell: the last layer is
// 0.8 times as high, so the step to the cell outside is 1.25. If all three are
// given, use them as they are. Example: a first height of 0.47 mm, a growth of
// 1.3 and cells of 25 mm give 16 layers.
void chooseLayers(const dictionary& dict, const scalar largest, scalar& first, scalar& growth, label& layers)
{
    const bool hasFirst = dict.readIfPresent("firstLayerThickness", first);
    const bool hasGrowth = dict.readIfPresent("growthRatio", growth);
    const bool hasLayers = dict.readIfPresent("layers", layers);
    if (hasFirst + hasGrowth + hasLayers < 2)
        FatalIOErrorInFunction(dict) << "Give at least two of firstLayerThickness, growthRatio and layers" << exit(FatalIOError);
    const scalar last = 0.8 * largest;
    if (hasFirst && (first <= 0 || first >= last))
        FatalIOErrorInFunction(dict) << "firstLayerThickness " << first << " must be positive and below " << last << ", 0.8 times the largest wall cell" << exit(FatalIOError);
    if (hasGrowth && growth <= 1)
        FatalIOErrorInFunction(dict) << "growthRatio " << growth << " must be above 1" << exit(FatalIOError);
    if (!hasLayers)
        layers = max(label(2), label(std::ceil(1 + Foam::log(last / first) / Foam::log(growth))));
    if (layers < 2 || layers > 64)
        FatalIOErrorInFunction(dict) << "Expected 2 to 64 layers, not " << layers << exit(FatalIOError);
    if (!hasGrowth)
        growth = Foam::pow(last / first, 1.0 / (layers - 1));
    if (!hasFirst)
        first = last / Foam::pow(growth, layers - 1);
    const scalar step = largest / min(last, first * Foam::pow(growth, layers - 1));
    auto source = [](bool given) {
        return given ? " (given)" : " (calculated)";
    };
    Info << "Layers: first height " << first << " m" << source(hasFirst) << ", growth ratio " << growth << source(hasGrowth) << ", " << layers << " layers" << source(hasLayers)
         << ". Largest wall cell " << largest << " m, " << step << " times as high as the last layer" << endl;
    if (growth > 1.5 || step > 5)
        Info << "    WARNING: the cells change size fast. Use more layers or a higher first layer." << endl;
}
}

void Foam::cleanWallTopology(meshRefinement& refiner)
{
    const silence quiet;
    fvMesh& mesh = refiner.mesh();
    // Snappy puts a two-sided wall where the solid is thinner than a cell,
    // and separates its points. Join coincident boundary points first.
    const label start = mesh.nInternalFaces();
    const primitivePatch outer(SubList<face>(mesh.faces(), mesh.nBoundaryFaces(), start), mesh.points());
    labelList toMerged;
    const label unique = Foam::mergePoints(outer.localPoints(), 1e-9 * mesh.bounds().mag(), false, toMerged);
    labelList first(unique, -1), master(mesh.nPoints(), -1);
    forAll(toMerged, i)
    {
        label& m = first[toMerged[i]];
        const label p = outer.meshPoints()[i];
        if (m < 0)
            m = p;
        else
            master[p] = master[m] = m;
    }
    refiner.mergePoints(master);
    // Both sides of such a wall are fluid. Where it has a free edge, as at a
    // thin trailing edge, it only creates flattened cells when snapped, so turn
    // it back into internal faces. Where solid surrounds it, that would open a
    // hole through the solid, so remove the cells on both sides instead.
    for (label pass = 0; pass < 20; ++pass)
    {
        const List<labelPair> flaps(localPointRegion::findDuplicateFacePairs(mesh));
        // Count the faces of each kind at the edges.
        labelList walls(mesh.nEdges(), Zero), twoSided(mesh.nEdges(), Zero), others(mesh.nEdges(), Zero);
        const labelList wallPatches(refiner.meshedPatches());
        const auto& pbm = mesh.boundaryMesh();
        for (label k = 0; k < pbm.nNonProcessor(); ++k)
            forAll(pbm[k], i) for (label e : mesh.faceEdges()[pbm[k].start() + i])++(wallPatches.found(k) ? walls : others)[e];
        for (const labelPair& f : flaps)
            for (label e : mesh.faceEdges()[f.first()])
                twoSided[e] += 2;
        syncTools::syncEdgeList(mesh, walls, plusEqOp<label>(), label(0));
        syncTools::syncEdgeList(mesh, others, plusEqOp<label>(), label(0));
        syncTools::syncEdgeList(mesh, twoSided, plusEqOp<label>(), label(0));
        // Spread from the free edges over the connected two-sided faces.
        boolList free(mesh.nEdges());
        forAll(free, e) free[e] = twoSided[e] == 2 && walls[e] == 2 && !others[e];
        boolList reached(flaps.size(), false);
        for (bool more = true; returnReduceOr(more);)
        {
            more = false;
            forAll(flaps, i) if (!reached[i])
            {
                const labelList& edges = mesh.faceEdges()[flaps[i].first()];
                for (label e : edges)
                    reached[i] = reached[i] || free[e];
                if (reached[i])
                {
                    more = true;
                    for (label e : edges)
                        free[e] = true;
                }
            }
            syncTools::syncEdgeList(mesh, free, orEqOp<bool>(), false);
        }
        DynamicList<labelPair> open;
        labelHashSet inside;
        label patch = wallPatches[0];
        forAll(flaps, i)
        {
            if (reached[i])
                open.append(flaps[i]);
            else
            {
                patch = pbm.whichPatch(flaps[i].first());
                inside.insert(mesh.faceOwner()[flaps[i].first()]);
                inside.insert(mesh.faceOwner()[flaps[i].second()]);
            }
        }
        if (!returnReduceOr(inside.size()))
        {
            refiner.mergeBaffles(open, Map<label>(0));
            break;
        }
        removeCells remover(mesh);
        const labelList removed(inside.sortedToc());
        const labelList exposed(remover.getExposedFaces(removed));
        refiner.doRemoveCells(removed, exposed, labelList(exposed.size(), patch), remover);
    }
    refiner.dupNonManifoldPoints();
    // Every wall edge needs exactly two wall faces to extrude. At an edge with
    // four, remove one of the two cells that touch along it. The snapping
    // later stretches the remaining cells over the small notch.
    for (label pass = 0; pass < 20; ++pass)
    {
        const auto ppPtr = meshRefinement::makePatch(mesh, refiner.meshedPatches());
        const auto& pp = ppPtr();
        const globalIndex globalFaces(mesh.nFaces()), globalCells(mesh.nCells());
        const labelListList edgeFaces(addPatchCellLayer::globalEdgeFaces(mesh, globalFaces, pp));
        // Rank cells by wall faces, then by label, to choose one on all ranks.
        labelList count(mesh.nCells(), Zero);
        for (label f : pp.addressing())
            ++count[mesh.faceOwner()[f]];
        auto rank = [&](label c) {
            return 1e10 * count[c] + globalCells.toGlobal(c);
        };
        scalarField highest(mesh.nEdges(), Zero);
        const labelList meshEdges(pp.meshEdges(mesh.edges(), mesh.pointEdges()));
        label pinched = 0;
        forAll(edgeFaces, e) if (edgeFaces[e].size() > 2)
        {
            ++pinched;
            for (label f : pp.edgeFaces()[e])
                highest[meshEdges[e]] = max(highest[meshEdges[e]], rank(mesh.faceOwner()[pp.addressing()[f]]));
        }
        // A prism needs three sides, and edges that border the same face share
        // one. Two faces back to back, on different ranks, have none.
        labelHashSet cells;
        forAll(pp, i)
        {
            const label facei = pp.addressing()[i], self = globalFaces.toGlobal(facei);
            labelList beyond(pp[i].size(), -1);
            forAll(beyond, k) for (label g : edgeFaces[pp.faceEdges()[i][k]]) if (g != self) beyond[k] = g;
            label sides = 0;
            forAll(beyond, k) sides += beyond[k] != beyond[beyond.rcIndex(k)];
            if (sides ? sides < 3 : self > beyond[0])
                cells.insert(mesh.faceOwner()[facei]);
        }
        const label open = returnReduce(cells.size(), sumOp<label>());
        if (!open && !returnReduce(pinched, sumOp<label>()))
            break;
        syncTools::syncEdgeList(mesh, highest, maxEqOp<scalar>(), scalar(0));
        label patch = refiner.meshedPatches()[0];
        forAll(edgeFaces, e) if (edgeFaces[e].size() > 2) for (label f : pp.edgeFaces()[e])
        {
            const label facei = pp.addressing()[f], c = mesh.faceOwner()[facei];
            if (rank(c) == highest[meshEdges[e]])
            {
                cells.insert(c);
                patch = mesh.boundaryMesh().whichPatch(facei);
            }
        }
        removeCells remover(mesh);
        const labelList removed(cells.sortedToc());
        const labelList exposed(remover.getExposedFaces(removed));
        refiner.doRemoveCells(removed, exposed, labelList(exposed.size(), patch), remover);
        // Separate points where the remaining cells are disconnected.
        refiner.dupNonManifoldPoints();
    }
}

dictionary Foam::freeSnapQuality(const dictionary& quality)
{
    dictionary d(quality);
    for (const word key : {"maxNonOrtho", "maxConcave"})
        d.set(key, 180);
    for (const word key : {"maxBoundarySkewness", "maxInternalSkewness", "minFaceWeight", "minVolRatio", "minTwist", "minDeterminant", "minTriangleTwist", "minArea"})
        d.set(key, -1);
    d.set("minFlatness", -1);
    d.set("minVol", -1e30);
    d.set("minTetQuality", -1e30);
    d.remove("relaxed");
    return d;
}

void Foam::addWallLayers(meshRefinement& refiner, const searchableSurfaces& geometry, const refinementFeatures& features, const pointField& octreePoints, const dictionary& dict)
{
    fvMesh& mesh = refiner.mesh();
    if (octreePoints.size() != mesh.nPoints())
        FatalErrorInFunction << "Snapping changed the mesh topology" << exit(FatalError);
    pointField octree(octreePoints);
    const label rings = dict.getOrDefault<label>("cellRings", 6);
    const label iterations = dict.getOrDefault<label>("iterations", 300);
    const scalar tolerance = dict.getOrDefault<scalar>("snapTolerance", 1e-3);
    const word instance(mesh.facesInstance());
    // Print the time since the last call, on the slowest rank.
    clockTime timer;
    auto reportTime = [&](const char* step) {
        Info << "    time to " << step << ": " << returnReduce(timer.timeIncrement(), maxOp<double>()) << " s" << endl;
    };

    // Safeguard 1. No wall point may be farther from the surface than the
    // tolerance, whatever stopped the snapping.
    Info << nl << "Wall layers" << nl << "-----------" << endl;
    wallSurface wall(mesh, geometry, features);
    wall.classify(octree);
    scalar largest = 0, thinnest = 0, growth = 0;
    label layers = 0;
    forAll(wall.owner, p) if (wall.owner[p] >= 0) largest = max(largest, wall.size[p]);
    chooseLayers(dict, returnReduce(largest, maxOp<scalar>()), thinnest, growth, layers);
    List<char> kind(mesh.nPoints(), char(FIXED));
    vectorField axis(mesh.nPoints(), Zero);
    auto reportDistance = [&]() {
        DynamicList<label> ids;
        forAll(wall.owner, p) if (wall.owner[p] >= 0 && (!wall.bridge.size() || !wall.bridge[p])) ids.append(p);
        const scalarField d(wall.distance(pointField(mesh.points(), ids)) / scalarField(wall.size, ids));
        label off = 0;
        for (scalar v : d)
            off += v > tolerance;
        Info << "Wall points: max distance to surface " << gMax(d) << " of the cell size, "
             << returnReduce(off, sumOp<label>()) << " above the tolerance" << endl;
    };
    // Polygons can take one cut per pass.
    auto split = [&](const edgeHashSet* cuts) {
        const silence quiet;
        for (label pass = 0, count = 1; pass < 4 && count; ++pass)
            count = splitWalls(refiner, wall, octree, dict.getOrDefault<scalar>("maxFoldAngle", 30), cuts);
    };
    {
        pointField x(mesh.points());
        // Snapping can pull points out of the symmetry plane, so put them back.
        forAll(x, p) if (wall.planes[p]) x[p] -= ((x[p] - octree[p]) & wall.plane[p]) * wall.plane[p];
        const edgeHashSet cuts(wall.chooseLines(octree, x));
        split(&cuts);
        {
            const silence quiet;
            assignPatches(refiner, wall, octree, x);
        }
        wall.classify(octree);
        wall.project(x, kind, axis);
        // The nearest place on the surface can be the feature line itself. A
        // wall polygon with such a point has no area, so move the point into
        // the side of its polygons, which now lie on one side of each line.
        for (label pass = 0, count = 1; pass < 5 && count; ++pass)
        {
            count = wall.leaveLines(x);
            wall.project(x, kind, axis);
        }
        wall.findBridges(x);
        wall.project(x, kind, axis);
        mesh.movePoints(x);
        mesh.moving(false);
        mesh.movePoints(x);
        mesh.moving(false);
    }
    // Safeguard 2. Split polygons that cannot follow the surface.
    split(nullptr);
    reportTime("fit the wall");

    labelList partner;
    {
        const silence quiet;
        partner = extrude(refiner, wall, octree);
    }
    const label np = mesh.nPoints();

    // Place the wall on the surface and start from a thin seed.
    pointField x(mesh.points());
    labelList core(np, -1);
    forAll(partner, p) if (partner[p] >= 0)
    {
        core[partner[p]] = p;
        x[partner[p]] = x[p];
    }
    mesh.movePoints(x);
    mesh.moving(false);
    wall.classify(octree);
    // The side faces of the seed have no thickness and no normal yet.
    forAll(core, w) if (core[w] >= 0)
    {
        wall.planes[w] = wall.planes[core[w]];
        wall.plane[w] = wall.plane[core[w]];
    }
    optimiser opt(mesh);
    wall.project(x, opt.kind, opt.axis);
    // The stack thickness follows from the first height and the growth ratio.
    // On small cells the growth is lower, so that the cell outside is about 1.5
    // times as high as the last layer. No layer is higher than that. The growth
    // is at least 1.1, so where that needs it the first layer is lower. Layers of
    // equal height would give very tall stacks on the smallest cells. The height
    // varies gradually.
    scalarField height(np, Zero);
    forAll(core, p) if (core[p] >= 0)
    {
        const scalar last = 0.8 * wall.size[p];
        const scalar r = clamp(Foam::pow(last / thinnest, 1.0 / (layers - 1)), min(scalar(1.1), growth), growth);
        height[p] = min(thinnest, last / Foam::pow(r, layers - 1)) * (Foam::pow(r, layers) - 1) / (r - 1);
    }
    limitSlope(mesh, wall, x, height);

    // Make room by moving the cells outside away first. At a knife edge the
    // wall is several cells away from the octree, and the cells beyond the edge
    // must give way to that too. So start again from the octree, and spread
    // the motion of the wall and the height of the layers together.
    boolList moved(np, false);
    const vectorField rails(stackVectors(mesh, wall, x, height));
    {
        vectorField push(np, Zero);
        forAll(core, w) if (core[w] >= 0) push[core[w]] = x[w] - octree[w] + rails[w];
        forAll(core, p) if (core[p] < 0) x[p] = octree[p];
        makeRoom(mesh, wall, partner, octree, push);
        forAll(push, p) moved[p] = push[p] != vector::zero;
        x += push;
    }

    // Select cells near the wall. A point moves only if all its cells do.
    boolList seed(mesh.nCells(), false), active(mesh.nCells(), false);
    for (label k : wall.patches)
        for (label c : mesh.boundaryMesh()[k].faceCells())
            seed[c] = active[c] = true;
    forAll(moved, p) if (moved[p]) for (label c : mesh.pointCells()[p]) active[c] = true;
    for (label ring = 0; ring < rings; ++ring)
    {
        boolList touched(np, false);
        forAll(active, c) if (active[c]) for (label p : mesh.cellPoints()[c]) touched[p] = true;
        syncTools::syncPointList(mesh, touched, orEqOp<bool>(), false);
        forAll(touched, p) if (touched[p]) for (label c : mesh.pointCells()[p]) active[c] = true;
    }
    boolList still(np, false);
    forAll(active, c) if (!active[c]) for (label p : mesh.cellPoints()[c]) still[p] = true;
    syncTools::syncPointList(mesh, still, orEqOp<bool>(), false);
    forAll(still, p) if (!still[p] && core[p] < 0)
    {
        opt.kind[p] = wall.planes[p] == 0 ? FREE : wall.planes[p] == 1 ? PLANE
                                                                       : FIXED;
        opt.axis[p] = wall.plane[p];
    }

    // Collect the edges at each point of a cell. Three edges form a corner.
    // Hanging points use the corners of their faces and the cell centroid.
    forAll(active, c) if (active[c])
    {
        const labelList& cp = mesh.cellPoints()[c];
        Map<label> local(2 * cp.size());
        forAll(cp, i) local.insert(cp[i], i);
        List<DynamicList<label, 6>> ends(cp.size());
        for (label fi : mesh.cells()[c])
        {
            const face& f = mesh.faces()[fi];
            forAll(f, i)
            {
                auto& list = ends[local[f[i]]];
                for (label q : {f.nextLabel(i), f.prevLabel(i)})
                    if (!list.found(q))
                        list.append(q);
            }
        }
        point centre(Zero);
        for (label p : cp)
            centre += octree[p];
        centre /= cp.size();
        forAll(cp, i)
        {
            const label p = cp[i];
            const auto& e = ends[i];
            for (label q : e)
                if (octree[q] != octree[p])
                    opt.scale[p] = min(opt.scale[p], mag(octree[q] - octree[p]));
            if (seed[c])
            {
                // Ideal seed corners have a rail normal to the wall polygon.
                // They count once per layer, or the cells outside would print
                // their staircase on the stack.
                label side[2], n = 0, rail = -1;
                const label mate = core[p] >= 0 ? core[p] : partner[p];
                for (label q : e)
                {
                    if (q == mate)
                        rail = q;
                    else if (n < 2)
                        side[n++] = q;
                }
                if (e.size() != 3 || rail < 0 || n != 2)
                    continue;
                const vector a = octree[side[0]] - octree[p], b = octree[side[1]] - octree[p];
                const bool flat = mag(a ^ b) < 0.2 * mag(a) * mag(b);
                // Take the orientation from the wall polygon of this cell.
                const label w = core[p] >= 0 ? p : partner[p];
                vector n0(Zero), middle(Zero);
                for (label fi : mesh.cells()[c])
                    if (!mesh.isInternalFace(fi) && wall.stl[mesh.boundaryMesh().whichPatch(fi)] >= 0)
                    {
                        const face& f = mesh.faces()[fi];
                        middle = f.average(octree, octree) - octree[p];
                        n0 = normalised(a ^ (flat ? middle : b));
                        if ((n0 & f.areaNormal(octree)) * (core[p] >= 0 ? 1 : -1) > 0)
                            n0 = -n0;
                        break;
                    }
                if (wall.planes[w] && mag(n0 & wall.plane[w]) > 0.7)
                {
                    // The wall tapers into a boundary plane. The rail stays in
                    // the plane and is almost opposite to the wall, so only
                    // the side of the cell in the plane has a proper corner.
                    const vector up = height[w] * n0;
                    for (label q : side)
                    {
                        if (!wall.planes[core[p] >= 0 ? q : partner[q]])
                            continue;
                        const vector e = octree[q] - octree[p];
                        vector out = rails[w] - (rails[w] & e) * e / magSqr(e);
                        out *= (core[p] >= 0 ? height[w] : -height[w]) / (mag(out) + VSMALL);
                        // Both ends of the rail see the cell on the same side.
                        const vector centre = core[p] >= 0 ? middle + 0.5 * up : middle + out - 0.5 * up;
                        opt.add(p, q, rail, p, e, out, centre, c, layers);
                    }
                    continue;
                }
                if (flat)
                {
                    // A hanging point on an edge of the polygon. Both halves
                    // must face the cell centroid, or it bends inwards.
                    const vector up = height[w] * n0;
                    for (label q : side)
                        opt.add(p, q, rail, p, octree[q] - octree[p], up, middle + 0.5 * up, c, layers);
                    continue;
                }
                opt.add(p, side[0], side[1], rail, a, b, height[w] * n0, -1, layers);
                continue;
            }
            bool regular = e.size() == 3;
            if (regular)
            {
                const vector a = octree[e[0]] - octree[p], b = octree[e[1]] - octree[p], d = octree[e[2]] - octree[p];
                regular = mag((a ^ b) & d) > 0.2 * mag(a) * mag(b) * mag(d);
                if (regular)
                    opt.add(p, e[0], e[1], e[2], a, b, d, -1);
            }
            if (!regular)
                for (label fi : mesh.cells()[c])
                {
                    const face& f = mesh.faces()[fi];
                    const label at = f.find(p);
                    if (at < 0)
                        continue;
                    const label a = f.nextLabel(at), b = f.prevLabel(at);
                    opt.add(p, a, b, p, octree[a] - octree[p], octree[b] - octree[p], centre - octree[p], c);
                }
        }
    }
    syncTools::syncPointList(mesh, opt.scale, minEqOp<scalar>(), GREAT);

    reportTime("grow the prisms");

    // Untangle and smooth. Wall points slide on the surface between
    // projections and stay fixed for the last quarter of the steps.
    vectorField g(np);
    opt.evaluate(x, g);
    opt.startWidth();
    // A wall point without a rail lies between the same two wall faces and no
    // others. Keep it and its core point on the straight line between their
    // neighbours, since the thin cells next to them follow that line.
    auto straighten = [&]() {
        for (label pass = 0; pass < 20; ++pass)
            forAll(core, w) if (core[w] >= 0 && mesh.pointEdges()[w].size() == 2)
            {
                const labelList& e = mesh.pointEdges()[w];
                const label a = mesh.edges()[e[0]].otherVertex(w), b = mesh.edges()[e[1]].otherVertex(w);
                x[w] = 0.5 * (x[a] + x[b]);
                x[core[w]] = 0.5 * (x[core[a]] + x[core[b]]);
                opt.kind[w] = opt.kind[core[w]] = FIXED;
            }
    };
    List<char> wallKind;
    const label batch = 15, batches = max(label(4), iterations / batch);
    for (label i = 0; i < batches; ++i)
    {
        const bool slide = i < 3 * batches / 4;
        if (slide)
            wall.project(x, opt.kind, opt.axis);
        else
        {
            if (wallKind.empty())
                wallKind = opt.kind;
            forAll(core, w) if (core[w] >= 0) opt.kind[w] = FIXED;
        }
        straighten();
        const scalar before = opt.evaluate(x, g);
        const scalar energy = opt.minimise(x, batch, 1e-6);
        if ((i + 1) % 5 == 0)
            Info << "    optimising, step " << (i + 1) * batch << " of " << batches * batch << ": " << opt.inverted << " inverted corners left" << endl;
        opt.setWidth(energy / before);
        if (slide)
        {
            wall.project(x, opt.kind, opt.axis);
            wall.findBridges(x);
        }
    }
    straighten();
    reportTime("optimise the prisms");

    // Cut the layers, count the faces that violate the quality targets, and
    // optimise the seed around all of them together. Where optimising is not
    // enough, there is no room for the layers, so the later passes also lower
    // their height gradually around it, to half at most. The optimiser only
    // sees the shape of the corners, so the count decides which version stays.
    forAll(core, w) if (core[w] >= 0) opt.kind[w] = wallKind[w];
    straighten();
    const scalarField wanted(height);
    const label passes = dict.getOrDefault<label>("repairPasses", 3);
    pointField bestX;
    labelList origin;
    autoPtr<qualityCheck> best;
    auto cut = [&]() {
        mesh.movePoints(x);
        mesh.moving(false);
        // Cutting needs the most memory. Return what earlier steps have freed.
        malloc_trim(0);
        return cutLayers(mesh, core, wall.patches, layers, thinnest, growth, origin);
    };
    boolList bad; // points of seed cells with bad faces, in the best version
    for (label pass = 0; pass <= passes; ++pass)
    {
        if (pass)
        {
            // Start from the best version.
            x = bestX;
            if (pass > 1)
            {
                scalarField lower(height);
                forAll(core, w) if (core[w] >= 0 && (bad[w] || bad[core[w]])) lower[w] = max(0.7 * lower[w], 0.5 * wanted[w]);
                syncTools::syncPointList(mesh, lower, minEqOp<scalar>(), GREAT);
                limitSlope(mesh, wall, x, lower);
                scalarField factor(np, 1);
                forAll(core, w) if (core[w] >= 0) factor[w] = factor[core[w]] = lower[w] / height[w];
                opt.scaleHeight(factor);
                height = lower;
            }
            opt.evaluate(x, g);
            const label inverted = opt.inverted;
            optimiser local(opt.focus(bad, 2));
            const boolList inside(local.movable());
            for (label i = 0; i < 6; ++i)
            {
                // The wall slides, except at the end of a pass.
                forAll(core, w) if (core[w] >= 0 && i == 4) local.kind[w] = FIXED;
                scalar before = local.evaluate(x, g);
                if (i == 0)
                    local.startWidth(0.1);
                before = local.evaluate(x, g);
                const scalar energy = local.minimise(x, 2 * batch, 1e-5);
                local.setWidth(energy / before);
                if (i < 4)
                {
                    pointField moved(x);
                    List<char> kinds(local.kind);
                    wall.project(moved, kinds, local.axis);
                    wall.findBridges(moved);
                    forAll(core, w) if (core[w] >= 0 && inside[w]) x[w] = moved[w];
                    straighten();
                }
            }
            // Where this left an inverted corner, go back to the best positions
            // there and keep the rest.
            opt.evaluate(x, g);
            for (label i = 0; i < 30 && opt.inverted > inverted; ++i)
            {
                boolList back(np, false);
                for (label p : opt.tangled)
                    back[p] = true;
                syncTools::syncPointList(mesh, back, orEqOp<bool>(), false);
                forAll(back, p) if (back[p]) x[p] = bestX[p];
                opt.evaluate(x, g);
            }
        }
        // Do not keep the cut mesh, since two of them may not fit in memory.
        auto quality = autoPtr<qualityCheck>::New(cut()());
        const bool better = !best || quality().better(best());
        if (pass)
            Info << "    after repair " << pass << ": ";
        else
            Info << "    before repair: ";
        Info << quality().bad() << " bad faces (inverted " << quality().inverted << ", non-orthogonal " << quality().angle
             << ", skewed " << quality().skewness << ", volume jump " << quality().ratio << "), max angle " << quality().maxAngle << ", skewness " << quality().maxSkewness
             << ", volume ratio " << quality().maxRatio << (better ? ", kept" : ", dropped") << ", time " << mesh.time().elapsedClockTime() << " s" << endl;
        if (!pass)
            reportTime("cut and check the first time");
        if (better)
        {
            bestX = x;
            bad = boolList(np, false);
            forAll(quality().cells, c) if (quality().cells[c]) for (label p : mesh.cellPoints()[origin[c]]) bad[p] = true;
            syncTools::syncPointList(mesh, bad, orEqOp<bool>(), false);
            best = std::move(quality);
        }
        if (!best().bad())
            break;
    }
    reportTime("repair the bad faces");
    x = bestX;
    mesh.movePoints(x);
    mesh.moving(false);
    mesh.setInstance(instance);
    wall.classify(octree);
    reportDistance();
    writeLayers(cut()(), wall.patches, origin, layers, instance);
    reportTime("cut and write the best mesh");
}
