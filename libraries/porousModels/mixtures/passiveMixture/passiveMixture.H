/*---------------------------------------------------------------------------*\
_______  ____    ____  ________
          |_   __ \|_   \  /   _||_   __  |
              | |__) | |   \/   |    | |_ \_|
              |  ___/  | |\  /| |    |  _|
              _| |_    _| |_\/_| |_  _| |_
            |_____|  |_____||_____||_____|
            Copyright (C) Toulouse INP, Pierre Horgue

License
    This file is part of porousMultiphaseFoam, an extension of OpenFOAM
    developed by Pierre Horgue (phorgue@imft.fr) and dedicated to multiphase
    flows through porous media.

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

Class
    Foam::passiveMixture

Description
    Phreeqc mixture for reactive porous transport.
    Some part of this code has been derived from the work or the GeoChemFoam
    Group at Heriot-Watt University.
    Website for more information <https://github.com/GeoChemFoam>.

SourceFiles
    passiveMixture.C

\*---------------------------------------------------------------------------*/

#include "multiscalarMixture.H"


namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class PhreeqcMixture Declaration
\*---------------------------------------------------------------------------*/

class passiveMixture
:
    public multiscalarMixture
{

    public:
    //- Run time type information
    TypeName("passiveMixture");

    //- Construct from dictionary, species names, mesh and phase name
    passiveMixture
    (
        const dictionary& dict,
        const wordList& speciesNames,
        const fvMesh& mesh,
        const word& phaseName,
        List<sourceEventFile*>* sourceEventFileRegistry = nullptr,
        const word& sourceEventDtFieldNameOverride = "",
        const dimensionSet& sourceTermDimFactor = dimless,
        const word& porousRegion = ""
    );

    //- Update mixture properties
    void correct
    (
        const volVectorField& U,
        const volScalarField& theta
    );

    void correct
    (
        const volVectorField& U,
        const volScalarField& saturation,
        const volScalarField& eps
    );
};

}
