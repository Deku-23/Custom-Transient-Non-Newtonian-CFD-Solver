/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

Application
    icoFoam

Group
    grpIncompressibleSolvers

Description
    Transient solver for incompressible, laminar flow of Newtonian fluids.

    \heading Solver details
    The solver uses the PISO algorithm to solve the continuity equation:

        \f[
            \div \vec{U} = 0
        \f]

    and momentum equation:

        \f[
            \ddt{\vec{U}}
          + \div \left( \vec{U} \vec{U} \right)
          - \div \left(\nu \grad \vec{U} \right)
          = - \grad p
        \f]

    Where:
    \vartable
        \vec{U} | Velocity
        p       | Pressure
    \endvartable

    \heading Required fields
    \plaintable
        U       | Velocity [m/s]
        p       | Kinematic pressure, p/rho [m2/s2]
    \endplaintable

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "pisoControl.H"
#include "solverSetup.H"
#include "CoNum.H"
#include "temperatureEqn.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    
    Foam::argList args(argc, argv);   //parses terminal comands
    if (!args.checkRootCase())
    {
        Foam::FatalError.exit();
    }

    // Replaces createTime.H
    Foam::Info<< "Create time\n" << Foam::endl;
    Foam::Time runTime(Foam::Time::controlDictName, args); //creates mathamatical model (mesh and grids) from constant , polymesh 
    Foam::fvMesh& mesh = solverSetup::createMesh(runTime, args); //creates simulation time from controldict 

    pisoControl piso(mesh);
    
    // --- FIX: Promote nu to a 3D spatial field ---
    dimensionedScalar nu_const = solverSetup::readTransportProperties(mesh); 
    volScalarField nu
    (
        IOobject("nu", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        nu_const
    );
    
    volScalarField& p = solverSetup::readPressureField(mesh);
    volVectorField& U = solverSetup::readVelocityField(mesh);
    surfaceScalarField& phi = solverSetup::createFluxField(mesh, U);

    label pRefCell = 0;
    scalar pRefValue = 0.0;
    solverSetup::setRefPressure(mesh, p, pRefCell, pRefValue);

    scalar& cumulativeContErr = solverSetup::createCumulativeContErr(mesh);
    
    // This class creates and holds T and alpha!
    temperatureEqn TEqn(mesh);
    
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;
    CoNum Co(mesh);
    singlePhaseTransportModel laminarTransport(U, phi);

    while (runTime.loop())
    {
       laminarTransport.correct();
       volScalarField nu = laminarTransport.nu();
       volScalarField& alpha_field = mesh.lookupObject<volScalarField>("alpha");
       dimesionedScalar Pr("Pr", dimless, 0.7);
       alpha_field = nu / Pr;


        Info<< "Time = " << runTime.timeName() << nl << endl;

        Co.update(); 
        
        // Momentum predictor
        fvVectorMatrix UEqn
        (
            fvm::ddt(U)
          + fvm::div(phi, U)
          - fvm::laplacian(nu, U)
        );

        if (piso.momentumPredictor())
        {
            solve(UEqn == -fvc::grad(p));
        }

        // --- PISO loop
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

            // Non-orthogonal pressure corrector loop
            while (piso.correctNonOrthogonal())
            {
                // Pressure corrector
                fvScalarMatrix pEqn
                (
                    fvm::laplacian(rAU, p) == fvc::div(phiHbyA)
                );

                pEqn.setReference(pRefCell, pRefValue);
                pEqn.solve(p.select(piso.finalInnerIter()));

                if (piso.finalNonOrthogonalIter())
                {
                    phi = phiHbyA - pEqn.flux();
                }
            }
            
            // Solving the energy equation using the updated alpha
            TEqn.solve();    

            

            U = HbyA - rAU*fvc::grad(p);
            U.correctBoundaryConditions();
        }
        
        TEqn.write();
        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
