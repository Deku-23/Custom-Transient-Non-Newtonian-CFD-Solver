/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "convectionDiffusionEqn.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::convectionDiffusionEqn<Type>::convectionDiffusionEqn
(
    const word fieldName,
    fvMesh& mesh,
    volScalarField& diffusivity
)
:
mesh_(mesh),
psi_(solverSetup::readVolField<Type>(mesh, fieldName)),
diffusivity_(diffusivity),
fvOptions_(fv::options::New(mesh))
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class Type>
Foam::convectionDiffusionEqn<Type>::~convectionDiffusionEqn()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
template<class Type>
tmp<fvMatrix<Type>> Foam::convectionDiffusionEqn<Type>::operator()()
{
    const surfaceScalarField& phi = mesh_.lookupObject<surfaceScalarField>("phi");

    return tmp<fvMatrix<Type>>
    (
        new fvMatrix<Type>
        (
            fvm::ddt(psi_)
          + fvm::div(phi, psi_)
          - fvm::laplacian(diffusivity_, psi_)
          ==
            fvOptions_(psi_)
        )
    );  
}

// ************************************************************************* //
