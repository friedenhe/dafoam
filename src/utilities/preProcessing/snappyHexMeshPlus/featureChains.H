/*---------------------------------------------------------------------------*\

    DAFoam  : Discrete Adjoint with OpenFOAM
    Version : v5

Function
    findFeatureChains

Description
    Choose the wall points that represent each feature line, so that every line
    is followed by one continuous chain of wall edges.

    Snapping attracts points to the nearest line one by one. Several points
    may then share a place, and a wall polygon can end up with all its points
    on one line, without area. Here each line between two corners is a
    shortest path along wall edges or polygon diagonals. A shortest path takes
    the third edge of a triangle rather than the other two, and each point
    belongs to one line only. Lines shorter than the local cell cannot be
    resolved, so their corners are merged.

    The search runs on the master rank with the wall points close to a line.

SourceFiles
    featureChains.C

\*---------------------------------------------------------------------------*/

#ifndef featureChains_H
#define featureChains_H

#include "fvMesh.H"
#include "refinementFeatures.H"
#include "HashSet.H"
#include <functional>

namespace Foam
{

struct featureChains
{
    boolList onLine; // points that follow a line
    boolList pinned; // points at a corner of a line
    edgeHashSet cuts; // polygon diagonals used by a line, in mesh points
};

// Global label of the wall face across each edge of each wall face, or -1. The
// faces are in the order of the patches.
List<labelList> facesBeyond(const fvMesh&, const labelList& patches);

// True if a polygon may be cut between its points a and b. Each piece needs
// two neighbours besides the other piece to be the base of a prism.
bool separable(const labelList& beyond, label a, label b);

// Area of the smaller piece of a polygon cut between its points a and b,
// relative to the whole. It is zero behind a hanging point.
scalar smallerPiece(const face&, label a, label b, const pointField& x);

// Inputs are the wall patches, points of the undeformed octree, snapped points
// x, the local cell size and the
// number of boundary planes at each point. folds tells if the surface folds
// at given places of a line with given directions. The points of x that
// represent a line are moved onto it.
featureChains findFeatureChains(const fvMesh&, const labelList& patches, const refinementFeatures&, const scalarField& size, const labelList& planes, const pointField& octree, const std::function<boolList(const pointField&, const vectorField&)>& folds, pointField& x);

}

#endif
