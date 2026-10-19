#include "solverSetup.H"

void solverSetup::doRootCaseCheck(const argList& args)
{
    if (!args.checkRootCase())
    {
        FatalError.exit();
    }
}

fvMesh& solverSetup::createMesh(const Time& runTime, const argList& args)
{
    autoPtr<fvMesh> meshPtr(nullptr);
    word regionName(polyMesh::defaultRegion);

    if (args.readIfPresent("region", regionName))
    {
        Info << "Create mesh " << regionName;
    }
    else
    {
        Info << "Create mesh";
    }
    Info << " for time = " << runTime.timeName() << nl;

    meshPtr.reset
    (
        new fvMesh
        (
            IOobject
            (
                regionName,
                runTime.timeName(),
                runTime,
                IOobject::MUST_READ
            ),
            false
        )
    );

    meshPtr.release();

    return runTime.lookupObjectRef<fvMesh>(regionName);
}

autoPtr<IOdictionary> solverSetup::transportProperties(const fvMesh& mesh)
{
    Info<< "Reading transportProperties\n" << endl;

    return autoPtr<IOdictionary>
    (
        new IOdictionary
        (
            IOobject
            (
                "transportProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ_IF_MODIFIED,
                IOobject::NO_WRITE
            )
        )   
    );
}

dimensionedScalar solverSetup::readTransportProperties(const fvMesh& mesh)
{
    return readTransportProperties(mesh, "nu");
}

dimensionedScalar solverSetup::readTransportProperties(const fvMesh& mesh, const word diffusivityName)
{
    autoPtr<IOdictionary> transportPropertiesPtr = transportProperties(mesh);

    return dimensionedScalar 
    (
        diffusivityName,
        dimViscosity,
        transportPropertiesPtr()
    );
}

template<class T>
GeometricField<T, fvPatchField, volMesh>& solverSetup::readVolField
(
    const fvMesh& mesh,
    const word fieldName
)
{
    // from now on, we can type fieldType instead of GeometricField<.....>
    // within this function
    typedef GeometricField<T, fvPatchField, volMesh> fieldType;

    if(!mesh.objectRegistry::foundObject<fieldType>(fieldName))
    {
        Info<< "Reading field " << fieldName << "\n" << endl;

        autoPtr<fieldType> p(
            new fieldType
            (
                IOobject
                (
                    fieldName,
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );
        p->store(p);
    }
    return mesh.lookupObjectRef<fieldType>(fieldName);
}

volScalarField& solverSetup::readPressureField
(
    const fvMesh& mesh,
    const word fieldName
)
{
    return readVolField<scalar>(mesh, fieldName);
}

volVectorField& solverSetup::readVelocityField
(
    const fvMesh& mesh,
    const word fieldName
)
{
    return readVolField<vector>(mesh, fieldName);
}

surfaceScalarField& solverSetup::createFluxField
(
    const fvMesh& mesh, 
    const volVectorField& U, 
    const word fieldName
)
{
    Info<< "Reading/calculating face flux field " << fieldName << "\n" << endl;

    autoPtr<surfaceScalarField> p
    (
        new surfaceScalarField
        (
            IOobject
            (
                fieldName,
                mesh.time().timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            fvc::flux(U)
        )
    );
    p->store(p);

    return mesh.lookupObjectRef<surfaceScalarField>(fieldName);
}

void solverSetup::setRefPressure
(
    const fvMesh& mesh, 
    const volScalarField& p, 
    label pRefCell,
    scalar pRefValue
)
{
    setRefCell(p, mesh.solutionDict().subDict("PISO"), pRefCell, pRefValue);
    mesh.setFluxRequired(p.name());
}

scalar& solverSetup::createCumulativeContErr
(
    const fvMesh& mesh,
    const word name
)
{
    autoPtr<uniformDimensionedScalarField> p
    (
        new uniformDimensionedScalarField
        (
            IOobject
            (
                name,
                mesh.time().timeName(),
                "uniform",
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            dimensionedScalar(dimless, Zero)
        )
    );
    p->store(p);

    return mesh.lookupObjectRef<uniformDimensionedScalarField>(name).value();
}
