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

Class
    Foam::temperatureEqn

Description
    

SourceFiles
    temperatureEqn.C

\*---------------------------------------------------------------------------*/

#ifndef temperatureEqn_H
#define temperatureEqn_H

#include "fvCFD.H"
#include "solverSetup.H"
#include "convectionDiffusionEqn.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class temperatureEqn Declaration
\*---------------------------------------------------------------------------*/

class temperatureEqn
{
private:

protected:
    volScalarField& alpha_;
    convectionDiffusionEqn<scalar> TEqn_;
    fv::options& fvOptions_;
    
    volScalarField& getAlpha(fvMesh& mesh);

public:
    // Constructors
    temperatureEqn(fvMesh& mesh);

    //- Destructor
    virtual ~temperatureEqn();

    void solve();
    void write();

    volScalarField& alpha(){return alpha_;}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
