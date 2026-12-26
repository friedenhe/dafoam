#!/usr/bin/env python
"""
Mesh a wing with a blunt trailing edge and a symmetry plane on four ranks, and check the prism layers and the quality.

Run this test from the tests folder, with the DAFoam environment loaded:
    ./Allrun runSerialRegTests_SnappyHexMeshPlus

The case is also an example of how to use snappyHexMeshPlus:
    1. Put the closed surface in constant/triSurface. With a symmetry plane, the surface must cross the plane.
    2. Set up system/snappyHexMeshDict as for snappyHexMesh, with addLayers true and mergePatchFaces false.
    3. Add two sections to it. wallLayers sets the prism layers: give two of firstLayerThickness, growthRatio and
       layers, and the third is calculated. thinEdgeCapture (optional) refines thin edges, such as trailing edges.
       The comments in reg_test_files-main/SnappyHexMeshPlus/system/snappyHexMeshDict explain how to set the options.
    4. Run the commands listed below, from surfaceFeatureExtract to checkMesh.
"""

import math
import os
from pathlib import Path
import re
import subprocess

LAYERS = 8


def airfoil(n=60, cut=0.95):
    """Points of a NACA 0012 airfoil cut at x = 0.95, from the upper trailing edge around the nose to the lower one."""
    xs = [cut * 0.5 * (1 + math.cos(math.pi * i / n)) for i in range(n + 1)]
    ys = [
        0.6 * (0.2969 * math.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1015 * x**4) if x > 0 else 0.0
        for x in xs
    ]
    return list(zip(xs, ys)) + [(x, -y) for x, y in zip(xs[-2::-1], ys[-2::-1])]


def write_wing(name, span=1.0, stations=20):
    """Write a closed straight wing from y = -span to span as STL. Return the volume of the half with y > 0."""
    loop = airfoil()
    n = len(loop)
    ys = [span * (2 * j / stations - 1) for j in range(stations + 1)]
    triangles = []
    for y0, y1 in zip(ys, ys[1:]):
        for i in range(n):
            # The last edge of the loop closes the blunt trailing edge.
            (xa, za), (xb, zb) = loop[i], loop[(i + 1) % n]
            a, b, c, d = (xa, y0, za), (xb, y0, zb), (xb, y1, zb), (xa, y1, za)
            triangles += [(a, b, c), (a, c, d)]
    # Close the tips with strips between the upper and the lower side.
    for y, order in ((ys[0], -1), (ys[-1], 1)):
        p = [(x, y, z) for x, z in loop]
        for i in range(n // 2):
            j = n - 1 - i
            quad = [(p[i], p[i + 1], p[j - 1]), (p[i], p[j - 1], p[j])]
            triangles += [t[::order] for t in quad if len(set(t)) == 3]
    with open(name, "w") as f:
        f.write("solid wing\n")
        for t in triangles:
            f.write("facet normal 0 0 0\nouter loop\n")
            f.writelines("vertex %.12g %.12g %.12g\n" % v for v in t)
            f.write("endloop\nendfacet\n")
        f.write("endsolid wing\n")
    area = 0.5 * abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(loop, loop[1:] + loop[:1])))
    return area * span


def number(pattern, text):
    """Return the number that the group of the pattern finds in the text."""
    found = re.search(pattern, text, re.M)
    assert found, f"{pattern} not found in\n{text}"
    return float(found[1].rstrip("."))


# Allrun extracts a fresh case from the regression data archive.
os.chdir("./reg_test_files-main/SnappyHexMeshPlus")
Path("constant/triSurface").mkdir(parents=True, exist_ok=True)
wing_volume = write_wing("constant/triSurface/wing.stl")
commands = [
    ["surfaceFeatureExtract"],
    ["blockMesh"],
    ["decomposePar", "-force", "-no-fields"],
    ["mpirun", "--oversubscribe", "-np", "4", "snappyHexMeshPlus", "-parallel", "-overwrite"],
    ["reconstructParMesh", "-constant"],
    ["checkMesh"],
]
logs = {}
for command in commands:
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        raise RuntimeError(f"{' '.join(command)} failed\n{result.stdout}")
    logs[command[0]] = result.stdout
mesher, check = logs["mpirun"], logs["checkMesh"]

# The blunt trailing edge is found, and every wall face carries all layers.
assert "Thin-edge capture added 1 refinement surfaces" in mesher, mesher
full = re.search(rf"Verified {LAYERS}-prism columns:\s+full columns\s+(\d+)/(\d+)", mesher)
assert full and int(full[1]) == int(full[2]) > 0, mesher
# All wall points lie on the STL. The distance is relative to the cell size.
assert number(r"Wall points: max distance to surface (\S+)", mesher) < 1e-3, mesher
# No inverted cells. The fluid fills the domain around the wing.
assert number(r"Min volume = (\S+)", check) > 0, check
volume = number(r"Total volume = (\S+)", check)
assert math.isclose(volume, 8 * 4 * 8 - wing_volume, rel_tol=1e-4), volume
metrics = {
    "cellCount": number(r"^\s*cells:\s+(\d+)", check),
    "wallFaces": number(r"^\s*wing\s+(\d+)", check),
    "volume": volume,
}
quality = {
    "maxNonOrtho": number(r"Mesh non-orthogonality Max:\s+(\S+)", check),
    "maxSkewness": number(r"Max skewness = (\S+)", check),
    "maxVolumeRatio": number(r"Adjacent cell volume ratio.*\n\s+max\s+(\S+)", mesher),
}
assert quality["maxNonOrtho"] < 80 and quality["maxSkewness"] < 4 and quality["maxVolumeRatio"] < 100, quality

# testFuncs initializes MPI. Import it after the external four-rank mesher exits.
from testFuncs import reg_write_dict

reg_write_dict(metrics, rel_tol=1e-8, abs_tol=1e-8)
# The optimiser amplifies round-off, so the quality can differ slightly between machines.
reg_write_dict(quality, rel_tol=1e-2, abs_tol=1e-8)
