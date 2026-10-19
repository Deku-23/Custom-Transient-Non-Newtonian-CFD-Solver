#ifndef timeLoop_H_
#define timeLoop_H_

#include "fvCFD.H"
#include "pisoControl.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "fvOptions.H"

namespace timeLoop
{
    void setReferencePressure
    (
        fvScalarMatrix& pEqn,
        label pRefCell=0,
        scalar pRefValue=0.0
    );  

    void updateContinuityErrs
    (
        scalar& cumulativeContErr,
        const fvMesh& mesh,
        const surfaceScalarField& phi
    );

    scalar computeSumOfLocalContErr
    (
        const fvMesh& mesh,
        const volScalarField& contErr
    );

    scalar computeGlobalContErr
    (
        const fvMesh& mesh,
        const volScalarField& contErr
    ); 
    
    autoPtr<fvVectorMatrix> composeUEqn
    (
        const volVectorField& U, 
        const surfaceScalarField& phi
    );

    void computeMomentumPredictor
    (
        Foam::pisoControl& piso,
        fvVectorMatrix& UEqn,
        const volScalarField& p
    );

    void runPisoLoop
    (
        const fvMesh& mesh,
        Foam::pisoControl& piso,
        fvVectorMatrix& UEqn,
        volScalarField& p,
        volVectorField& U,
        surfaceScalarField& phi,
        scalar& cumulativeContErr,
        label pRefCell=0,
        scalar pRefValue=0.0
    );

    void runCorrectorLoop
    (
        const fvMesh& mesh,
        Foam::pisoControl& piso,
        volScalarField& p,
        surfaceScalarField& phi,
        volScalarField& rAU,
        surfaceScalarField& phiHbyA
    );
}

#endif
