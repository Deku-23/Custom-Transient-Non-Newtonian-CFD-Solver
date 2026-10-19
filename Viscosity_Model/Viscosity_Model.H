#ifndef Viscosity_Model_H
#define Viscosity_Model_H

#include "viscosityModel.H"
#include "dimensionedScalar.H"
#include "volFields.H"

namespace Foam
{
namespace viscosityModels
{
class Viscosity_Model : public viscosityModel
{
    dimensionedScalar tau0_;
    dimensionedScalar nuRef_;
    dimensionedScalar Tref_;
    dimensionedScalar nuDot_;
    dimensionedScalar gammaMin_;
    dimensionedScalar nuMax_;
    volScalarField nu_;

public:
    TypeName("Viscosity_Model");

    Viscosity_Model(const word& name, const dictionary& viscosityProperties, const volVectorField& U, const surfaceScalarField& phi);
    virtual ~Viscosity_Model() = default;
    virtual bool read(const dictionary& viscosityProperties);
    virtual tmp<volScalarField> nu() const { return nu_; }
    virtual tmp<scalarField> nu(const label patchi) const { return nu_.boundaryField()[patchi]; }
    virtual void correct();
};
}
}
#endif
