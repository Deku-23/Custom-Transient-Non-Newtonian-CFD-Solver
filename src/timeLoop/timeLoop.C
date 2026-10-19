#include "timeLoop.H"

void timeLoop::setReferencePressure
(
    fvScalarMatrix& pEqn,
    label pRefCell,
    scalar pRefValue
)
{
    pEqn.setReference(pRefCell, pRefValue);
}

void timeLoop::updateContinuityErrs
(
    scalar& cumulativeContErr,
    const fvMesh& mesh,
    const surfaceScalarField& phi
)
{
    volScalarField contErr(fvc::div(phi));

    scalar sumLocalContErr = computeSumOfLocalContErr(mesh, contErr);
    scalar globalContErr = computeGlobalContErr(mesh, contErr);
    cumulativeContErr += globalContErr;

    Info<< "time step continuity errors : sum local = " << sumLocalContErr
        << ", global = " << globalContErr
        << ", cumulative = " << cumulativeContErr
        << endl;
}

scalar timeLoop::computeSumOfLocalContErr
(
    const fvMesh& mesh,
    const volScalarField& contErr
)
{
    return mesh.time().deltaTValue()*mag(contErr)().weightedAverage(mesh.V()).value();
}

scalar timeLoop::computeGlobalContErr
(
    const fvMesh& mesh,
    const volScalarField& contErr
)
{
    return mesh.time().deltaTValue()*contErr.weightedAverage(mesh.V()).value();
}

autoPtr<fvVectorMatrix> timeLoop::composeUEqn
(
    const volVectorField& U, 
    const surfaceScalarField& phi
)
{
    const singlePhaseTransportModel& transport = U.mesh().lookupObject<singlePhaseTransportModel>("transportProperties");
    const incompressible::turbulenceModel& turbulence = U.mesh().lookupObject<incompressible::turbulenceModel>("turbulenceProperties");

    fv::options& fvOptions(fv::options::New(U.mesh()));
    
    autoPtr<fvVectorMatrix> pUEqn(
        new fvVectorMatrix(
            fvm::ddt(U)
          + fvm::div(phi, U)
          - fvm::laplacian(transport.nu(), U)
          - fvm::laplacian(turbulence.nut(), U)
          ==
            fvOptions(const_cast<volVectorField&>(U))
        )
    );

    pUEqn.ref().relax();
    fvOptions.constrain(pUEqn.ref());

    return pUEqn;
}

void timeLoop::computeMomentumPredictor
(
    pisoControl& piso,
    fvVectorMatrix& UEqn,
    const volScalarField& p
)
{
    fv::options& fvOptions(fv::options::New(p.mesh())); 

    if (piso.momentumPredictor())
    {
        solve(UEqn == -fvc::grad(p));
        fvOptions.correct(const_cast<volVectorField&>(UEqn.psi()));
    }
}

void timeLoop::runPisoLoop
(
    const fvMesh& mesh,
    pisoControl& piso,
    fvVectorMatrix& UEqn,
    volScalarField& p,
    volVectorField& U,
    surfaceScalarField& phi,
    scalar& cumulativeContErr,
    label pRefCell,
    scalar pRefValue
)
{
    while (piso.correct())
        {
            volScalarField rAU(1.0/UEqn.A());
            volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p));
            surfaceScalarField phiHbyA
            (
                "phiHbyA",
                fvc::flux(HbyA)
              + fvc::interpolate(rAU)*fvc::ddtCorr(U, phi)
            );

            adjustPhi(phiHbyA, U, p);

            // Update the pressure BCs to ensure flux consistency
            constrainPressure(p, U, phiHbyA, rAU);

            runCorrectorLoop
            (
                mesh, 
                piso, 
                p, 
                phi, 
                rAU, 
                phiHbyA
            );
            
            updateContinuityErrs(cumulativeContErr, mesh, phi);

            U = HbyA - rAU*fvc::grad(p);
            U.correctBoundaryConditions();
        }
}

void timeLoop::runCorrectorLoop
(
    const fvMesh& mesh,
    Foam::pisoControl& piso,
    volScalarField& p,
    surfaceScalarField& phi,
    volScalarField& rAU,
    surfaceScalarField& phiHbyA
)
{
    while (piso.correctNonOrthogonal())
    {
        // Pressure corrector

        fvScalarMatrix pEqn
        (
            fvm::laplacian(rAU, p) == fvc::div(phiHbyA)
        );

        timeLoop::setReferencePressure(pEqn);

        pEqn.solve(mesh.solver(p.select(piso.finalInnerIter())));

        if (piso.finalNonOrthogonalIter())
        {
            phi = phiHbyA - pEqn.flux();
        }
    }
}
