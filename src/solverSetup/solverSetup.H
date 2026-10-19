#ifndef solverSetup_H_
#define solverSetup_H_

#include "fvCFD.H"

namespace solverSetup
{
    void doRootCaseCheck(const argList& args);

    fvMesh& createMesh(const Time& runTime, const argList& args);

    autoPtr<IOdictionary> transportProperties(const fvMesh& mesh);
    dimensionedScalar readTransportProperties(const fvMesh& mesh);
    dimensionedScalar readTransportProperties(const fvMesh& mesh, const word diffusivity);

     //GeometricField<scalar, fvPatchField, volMesh> = volScalarField
     //GeometricField<vector, fvPatchField, volMesh> = volVectorField
    template<class T>
    GeometricField<T, fvPatchField, volMesh>& readVolField
    (
        const fvMesh& mesh,
        const word fieldName
    );

    volScalarField& readPressureField(const fvMesh& mesh, const word fieldName="p");
    volVectorField& readVelocityField(const fvMesh& mesh, const word fieldName="U");

    surfaceScalarField& createFluxField
    (
        const fvMesh& mesh, 
        const volVectorField& U, 
        const word fieldName="phi"
    );

    void setRefPressure
    (
        const fvMesh& mesh, 
        const volScalarField& p, 
        label pRefCell=0,
        scalar pRefValue=0.0
    );

    scalar& createCumulativeContErr(const fvMesh& mesh, const word name="cumulativeContErr");
}

#endif
