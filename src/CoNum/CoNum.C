#include "CoNum.H"


// Constructor
CoNum::CoNum(const fvMesh& mesh, const word fluxName)
:
mesh_(mesh),
phi_(mesh_.lookupObject<surfaceScalarField>(fluxName)),
CoNum_(0),
meanCoNum_(0),
maxCo_(mesh.time().controlDict().getOrDefault<scalar>("maxCo", 1)),
maxDeltaT_(mesh.time().controlDict().getOrDefault<scalar>("maxDeltaT", GREAT))
{
}

void CoNum::update()
{
    scalarField sumPhi
    (
        fvc::surfaceSum(mag(phi_))().primitiveField()
    );

    computeCo(sumPhi);
    computeMeanCo(sumPhi);
    print();
}

scalar CoNum::max() const
{
    return CoNum_;
}

scalar CoNum::mean() const
{
    return meanCoNum_;
}

void CoNum::computeCo(const scalarField& sumPhi)
{
    CoNum_ = 0.5*gMax(sumPhi/mesh_.V().field())*mesh_.time().deltaTValue();
}

void CoNum::computeMeanCo(const scalarField& sumPhi)
{
    meanCoNum_ = 0.5*(gSum(sumPhi)/gSum(mesh_.V().field()))*mesh_.time().deltaTValue();
}


Switch CoNum::adjustTimeStep()
{
    return mesh_.time().controlDict().getOrDefault("adjustTimeStep", false);
}

scalar CoNum::deltaT()
{
    scalar maxDeltaTFact = maxCo_/(CoNum_ + SMALL);
    scalar deltaTFact = min(min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);

    return min
    (
        deltaTFact*mesh_.time().deltaTValue(),
        maxDeltaT_
    );
}

void CoNum::print()
{
    Info<< "Courant Number mean: " << meanCoNum_
    << " max: " << CoNum_ << endl;
}
