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

\*---------------------------------------------------------------------------*/

#include "passiveMixture.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

namespace Foam
{
defineTypeNameAndDebug(passiveMixture, 0);
addToRunTimeSelectionTable
(
    multiscalarMixture,
    passiveMixture,
    dictionary
);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::passiveMixture::passiveMixture
(
    const dictionary& dict,
    const wordList& speciesNames,
    const fvMesh& mesh,
    const word& phaseName,
    List<sourceEventFile*>* sourceEventFileRegistry,
    const word& sourceEventDtFieldNameOverride,
    const dimensionSet& sourceTermDimFactor,
    const word& porousRegion
)
    :
    multiscalarMixture(
        dict, speciesNames, mesh, phaseName, sourceEventFileRegistry,
        sourceEventDtFieldNameOverride, sourceTermDimFactor, porousRegion
        )
{}

// * * * * * * * * * * * * * * * * Members * * * * * * * * * * * * * * * * * //

void Foam::passiveMixture::correct
(
    const volVectorField& U,
    const volScalarField& theta
)
{
    forAll(Y(), speciesi)
    {
        dispersionModels_[speciesi].correct(Y(speciesi), U, theta);
        R_[speciesi].primitiveFieldRef() = 1 + (1-epsTotal_[speciesi]) * rs_[speciesi] * Kd_[speciesi] / theta;
        if(auto event = sourceEvents_.get(speciesi))
        {
            sourceTerms_.set(speciesi, event->dtValuesAsField());
        }
    }
}

void Foam::passiveMixture::correct
(
    const volVectorField& U,
    const volScalarField& saturation,
    const volScalarField& eps
)
{

    forAll(Y(), speciesi)
    {
        dispersionModels_[speciesi].correct(Y(speciesi), U, saturation, eps);
        R_[speciesi].primitiveFieldRef() = 1 + (1-epsTotal_[speciesi]) * rs_[speciesi] * Kd_[speciesi] / (eps*saturation);
        if(auto event = sourceEvents_.get(speciesi))
        {
            sourceTerms_.set(speciesi, event->dtValuesAsField());
        }
    }
}
// ************************************************************************* //