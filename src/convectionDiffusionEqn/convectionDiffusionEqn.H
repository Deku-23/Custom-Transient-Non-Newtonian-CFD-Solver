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
    Foam::convectionDiffusionEqn

Description
    

SourceFiles
    convectionDiffusionEqn.C

\*---------------------------------------------------------------------------*/

#ifndef convectionDiffusionEqn_H
#define convectionDiffusionEqn_H

#include "fvCFD.H"
#include "solverSetup.H"
#include "fvOptions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class convectionDiffusionEqn Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class convectionDiffusionEqn
{
private:

protected:
    typedef GeometricField<Type, fvPatchField, volMesh> fieldType;
    const fvMesh& mesh_;
    fieldType& psi_;
    volScalarField& diffusivity_;
    
    fv::options& fvOptions_;

public:
    // Constructors
    convectionDiffusionEqn(const word field,  fvMesh& mesh, volScalarField& diffusivity);

    //- Destructor
    virtual ~convectionDiffusionEqn();

    tmp<fvMatrix<Type>> operator()();

    fieldType& psi(){ return psi_; }
    volScalarField& diffusivity(){ return diffusivity_; }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

template class Foam::convectionDiffusionEqn<scalar>;
template class Foam::convectionDiffusionEqn<vector>;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
