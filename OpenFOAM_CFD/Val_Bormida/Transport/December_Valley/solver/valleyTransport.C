// SPDX-License-Identifier: GPL-3.0-or-later
// Passive scalar on an immutable, previously solved OpenCFD v2512 flux field.
#include "fvCFD.H"
#include "simpleControl.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    simpleControl simple(mesh);
    volScalarField T(IOobject("T",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::AUTO_WRITE),mesh);
    const surfaceScalarField phi(IOobject("phi",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    const volScalarField nut(IOobject("nut",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    const volScalarField source(IOobject("source",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    const IOdictionary props(IOobject("transportProperties",runTime.constant(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE));
    const dimensionedScalar molecular("Dm",dimViscosity,props);
    const scalar schmidt=props.get<scalar>("ScT");
    if (schmidt <= 0) FatalErrorInFunction << "ScT must be positive" << exit(FatalError);
    tmp<volScalarField> diffusivity = molecular + nut/schmidt;
    if (phi.dimensions() == dimMass/dimTime)
    {
        const volScalarField temperature(IOobject("carrierTemperature",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
        const volScalarField pressure(IOobject("p",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
        const dimensionedScalar R("R",dimEnergy/dimMass/dimTemperature,props);
        diffusivity = (pressure/(R*temperature)) * diffusivity();
    }
    else if (phi.dimensions() != dimVolume/dimTime)
    {
        FatalErrorInFunction << "Unexpected flux dimensions " << phi.dimensions() << exit(FatalError);
    }
    const volScalarField DT("DT",diffusivity);
    const bool scaleLidDiffusion=props.found("lidDiffusivityFraction");
    surfaceScalarField faceDT("faceDT",fvc::interpolate(DT));
    if (scaleLidDiffusion)
    {
        const label lid=mesh.boundaryMesh().findPatchID("top");
        if (lid < 0) FatalErrorInFunction << "Open lid patch top is required" << exit(FatalError);
        const scalar fraction=props.get<scalar>("lidDiffusivityFraction");
        if (fraction < 0 || fraction > 1) FatalErrorInFunction << "Invalid lid diffusivity fraction " << fraction << exit(FatalError);
        faceDT.boundaryFieldRef()[lid] *= fraction;
    }
    mesh.setFluxRequired(T.name());
    while (simple.loop())
    {
        Info << "Time = " << runTime.timeName() << nl;
        while (simple.correctNonOrthogonal())
        {
            fvScalarMatrix transport
            (
                fvm::div(phi,T) - (scaleLidDiffusion ? fvm::laplacian(faceDT,T) : fvm::laplacian(DT,T)) == source
            );
            transport.solve();
            if (simple.finalNonOrthogonalIter() && runTime.writeTime())
            {
                surfaceScalarField tracerFlux("tracerFlux",transport.flux());
                tracerFlux.write();
            }
        }
        runTime.write();
    }
    Info << "End" << endl;
    return 0;
}
