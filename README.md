# Custom-Transient-Non-Newtonian-CFD-Solver
# aofSolver: Transient Thermally-Coupled Bingham Fluid Solver

## Overview
`aofSolver` is a custom transient OpenFOAM solver built on the PISO algorithm, designed to simulate the highly coupled momentum and thermal dynamics of non-Newtonian Bingham plastic fluids. 

This project was developed to resolve complex viscoplastic flow physics, including solid plug formation and localized thermal softening. It features a highly modular, object-oriented C++ architecture, separating the core application, the thermodynamic matrix formulations, and the dynamic rheology library.

## Key Features
* **Custom Rheology Library (`Viscosity_Model`):** A dynamically linked library (using OpenFOAM's Run-Time Selection) that computes temperature-dependent kinematic viscosity and applies Papanastasiou regularization to stabilize Bingham yield stress singularities.
* **Dynamic Thermal Coupling:** Computes thermal diffusivity dynamically at each time step ($\alpha = \nu / Pr$ with $Pr=0.7$) to directly couple the unyielded solid plug zones to the scalar energy transport equation.
* **Dynamic Boundary Conditions (`codeStream`):** 
  * `codedFixedValue`: Applies a continuous analytical velocity parabola at the inlet.
  * `codedMixed`: Acts as a spatial Robin boundary condition, mathematically alternating between a Dirichlet heating source (400 K) and a Neumann adiabatic wall.
* **Optimized Matrix Solvers:** Utilizes PCG with a DIC preconditioner for symmetric pressure matrices, and `smoothSolver` with `symGaussSeidel` for asymmetric velocity and temperature advection matrices.
* **Transient Numerical Stabilization:** Implements bounded first-order Gauss upwind schemes to inject controlled numerical diffusion, preventing Courant number explosions near sharp transient viscosity gradients.
* **Runtime Steady-State Monitoring:** Utilizes `topoSet` and `surfaceFieldValue` to compute in-memory area-averages, eliminating volumetric disk I/O bottlenecks and generating lightweight convergence metrics.

## Repository Structure
```text
.
├── aofSolver.C                   # Main transient PISO application
├── Make/                         # Compiles the main solver executable
│
├── src/                          # Thermodynamics & Setup (libaof.so)
│   ├── solverSetup/              # Field and dictionary initialization
│   ├── CoNum/                    # Courant number calculation
│   ├── convectionDiffusionEqn/   # Universal finite-volume matrix template
│   ├── temperatureEqn/           # Energy equation binding T and alpha
│   ├── timeLoop/                 # Transient clock management
│   └── Make/                     # Compiles libaof.so
│
├── Viscosity_Model/              # Custom Rheology Library
│   ├── Viscosity_Model.H / .C    # Bingham strain and thermal softening physics
│   └── Make/                     # Compiles libViscosity_Model.so
│
└── AOF_Exam_Case/                # Simulation Setup
    ├── 0/                        # Boundary conditions (codedFixedValue, codedMixed)
    ├── constant/                 # Mesh and transportProperties (Pr and yield parameters)
    ├── system/                   # controlDict, fvSchemes, fvSolution, blockMeshDict
    └── postProcessing/           # Runtime steady-state monitoring CSV data
