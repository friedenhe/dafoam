/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    Report of the mesh size and quality.

SourceFiles
    prismQuality.C

\*---------------------------------------------------------------------------*/

#ifndef prismQuality_H
#define prismQuality_H

#include "fvMesh.H"

namespace Foam
{
// Faces that violate the quality targets of the final mesh.
struct qualityCheck
{
    label inverted = 0, angle = 0, skewness = 0, ratio = 0; // number of bad faces
    scalar maxAngle = 0, maxSkewness = 0, maxRatio = 0;
    boolList cells; // cells of the bad faces

    // Targets: 80 degrees non-orthogonality, skewness 4, volume ratio 100.
    explicit qualityCheck(const fvMesh&);

    label bad() const
    {
        return inverted + angle + skewness + ratio;
    }
    // Fewer inverted faces first, then fewer bad faces, then lower worst values.
    bool better(const qualityCheck& other) const;
};

// Report the final geometry and topology. Full histograms are optional.
void reportMeshStatistics(const fvMesh&, const char* stage, bool detailed = false);
}
#endif
