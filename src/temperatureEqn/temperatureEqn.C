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

#include "temperatureEqn.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

volScalarField& Foam::temperatureEqn::getAlpha(fvMesh& mesh)
{
    autoPtr<IOdictionary> transportPropertiesPtr = solverSetup::transportProperties(mesh);

    if(transportPropertiesPtr().found("alphaField"))
    {
        return solverSetup::readVolField<scalar>
        (
            mesh,
            transportPropertiesPtr().get<word>("alphaField") 
        );
    }

    autoPtr<volScalarField> p
    (
        new volScalarField
        (
            IOobject
            (
                "alpha",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar 
            (
                dimViscosity,
                transportPropertiesPtr().get<scalar>("alpha") 
            )
        )
    );
    p->store(p);

    return mesh.lookupObjectRef<volScalarField>("alpha");
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::temperatureEqn::temperatureEqn
(
    fvMesh& mesh
)
:
alpha_(getAlpha(mesh)),
TEqn_("T", mesh, alpha_),
fvOptions_(fv::options::New(mesh))
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::temperatureEqn::~temperatureEqn()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::temperatureEqn::solve()
{
    TEqn_().ref().relax();
    TEqn_().ref().solve();

    fvOptions_.correct(TEqn_.psi());
}

void Foam::temperatureEqn::write()
{
    Switch write = TEqn_.psi().mesh().time().outputTime();
    if(write){ TEqn_.psi().write(); }
}
// ************************************************************************* //
