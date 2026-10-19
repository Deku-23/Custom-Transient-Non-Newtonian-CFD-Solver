/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019-2021 OpenCFD Ltd.
    Copyright (C) YEAR AUTHOR, AFFILIATION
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

#include "mixedFvPatchFieldTemplate.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "unitConversion.H"
#include "PatchFunction1.H"

//{{{ begin codeInclude

//}}} end codeInclude


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

//{{{ begin localCode

//}}} end localCode

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

// dynamicCode:
// SHA1 = b7e370c2ebb49038ee8b4088e66443458c11c08d
//
// unique function name that can be checked if the correct library version
// has been loaded
extern "C" void heaterWall_b7e370c2ebb49038ee8b4088e66443458c11c08d(bool load)
{
    if (load)
    {
        // Code that can be explicitly executed after loading
    }
    else
    {
        // Code that can be explicitly executed before unloading
    }
}

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

makeRemovablePatchTypeField
(
    fvPatchScalarField,
    heaterWallMixedValueFvPatchScalarField
);

} // End namespace Foam


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::
heaterWallMixedValueFvPatchScalarField::
heaterWallMixedValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    parent_bctype(p, iF)
{
    if (false)
    {
        printMessage("Construct heaterWall : patch/DimensionedField");
    }
}


Foam::
heaterWallMixedValueFvPatchScalarField::
heaterWallMixedValueFvPatchScalarField
(
    const heaterWallMixedValueFvPatchScalarField& rhs,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    parent_bctype(rhs, p, iF, mapper)
{
    if (false)
    {
        printMessage("Construct heaterWall : patch/DimensionedField/mapper");
    }
}


Foam::
heaterWallMixedValueFvPatchScalarField::
heaterWallMixedValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    parent_bctype(p, iF, dict)
{
    if (false)
    {
        printMessage("Construct heaterWall : patch/dictionary");
    }
}


Foam::
heaterWallMixedValueFvPatchScalarField::
heaterWallMixedValueFvPatchScalarField
(
    const heaterWallMixedValueFvPatchScalarField& rhs
)
:
    parent_bctype(rhs),
    dictionaryContent(rhs)
{
    if (false)
    {
        printMessage("Copy construct heaterWall");
    }
}


Foam::
heaterWallMixedValueFvPatchScalarField::
heaterWallMixedValueFvPatchScalarField
(
    const heaterWallMixedValueFvPatchScalarField& rhs,
    const DimensionedField<scalar, volMesh>& iF
)
:
    parent_bctype(rhs, iF)
{
    if (false)
    {
        printMessage("Construct heaterWall : copy/DimensionedField");
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::
heaterWallMixedValueFvPatchScalarField::
~heaterWallMixedValueFvPatchScalarField()
{
    if (false)
    {
        printMessage("Destroy heaterWall");
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void
Foam::
heaterWallMixedValueFvPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    if (false)
    {
        printMessage("updateCoeffs heaterWall");
    }

//{{{ begin code
    #line 41 "/home/viraj/AOF_Exam_Task/AOF_Exam_Case/0/T/boundaryField/bottomWall"
const fvPatch& p = this->patch();
            const vectorField& Cf = p.Cf();
            
            scalarField& vFrac = this->valueFraction();
            scalarField& refV = this->refValue();
            scalarField& refG = this->refGrad();

            scalar L_heater = 0.1;
            scalar T_heater = 400.0;

            forAll(Cf, faceI)
            {
                scalar x = Cf[faceI].x();
                scalar f_x = Foam::sin(Foam::constant::mathematical::pi * x / L_heater);

                if (f_x > 0.0)
                {
                    vFrac[faceI] = 1.0;
                    refV[faceI] = T_heater;
                }
                else
                {
                    vFrac[faceI] = 0.0;
                    refG[faceI] = 0.0;
                }
            }
//}}} end code

    this->parent_bctype::updateCoeffs();
}


// ************************************************************************* //

