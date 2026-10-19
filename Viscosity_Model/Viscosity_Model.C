#include "Viscosity_Model.H"
#include "addToRunTimeSelectionTable.H"
#include "fvc.H"

namespace Foam
{
namespace viscosityModels
{
defineTypeNameAndDebug(Viscosity_Model, 0);
addToRunTimeSelectionTable(viscosityModel, Viscosity_Model, dictionary);

Viscosity_Model::Viscosity_Model
(
    const word& name, const dictionary& viscosityProperties,
    const volVectorField& U, const surfaceScalarField& phi
)
:
    viscosityModel(name, viscosityProperties, U, phi),
    tau0_("tau0", dimViscosity*dimTime, viscosityProperties),
    nuRef_("nuRef", dimViscosity, viscosityProperties),
    Tref_("Tref", dimTemperature, viscosityProperties),
    nuDot_("nuDot", dimViscosity/dimTemperature, viscosityProperties),
    gammaMin_("gammaMin", dimless/dimTime, viscosityProperties),
    nuMax_("nuMax", dimViscosity, viscosityProperties),
    nu_
    (
        IOobject(name, U_.time().timeName(), U_.db(), IOobject::NO_READ, IOobject::AUTO_WRITE),
        U_.mesh(), dimensionedScalar("nu0", dimViscosity, 0.0)
    )
{
    correct();
}

bool Viscosity_Model::read(const dictionary& viscosityProperties)
{
    viscosityModel::read(viscosityProperties);
    viscosityProperties_.readEntry("tau0", tau0_);
    viscosityProperties_.readEntry("nuRef", nuRef_);
    viscosityProperties_.readEntry("Tref", Tref_);
    viscosityProperties_.readEntry("nuDot", nuDot_);
    viscosityProperties_.readEntry("gammaMin", gammaMin_);
    viscosityProperties_.readEntry("nuMax", nuMax_);
    return true;
}

void Viscosity_Model::correct()
{
    volScalarField gammaDot(mag(symm(fvc::grad(U_))));
    volScalarField gammaDotEff(max(gammaDot, gammaMin_));
    const volScalarField& T = U_.db().lookupObject<volScalarField>("T");

    volScalarField nu0 = nuRef_ - (T - Tref_) * nuDot_;
    volScalarField nuUnbounded = nu0 + tau0_ / gammaDotEff;
    nu_ = max(min(nuUnbounded, nuMax_), dimensionedScalar("nuMin", dimViscosity, 1e-6));
}
}
}
