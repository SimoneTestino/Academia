// SPDX-License-Identifier: GPL-3.0-or-later
// One hour of passive scalar transport on a prescribed conservative volume flux.
// The caller carries T into the next hour. Time zero is an interval boundary.
#include "fvCFD.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const surfaceScalarField phi(IOobject("phi",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    volScalarField T(IOobject("T",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::AUTO_WRITE),mesh);
    const volScalarField nut(IOobject("nut",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    const volScalarField source(IOobject("source",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    const IOdictionary props(IOobject("transportProperties",runTime.constant(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE));
    const dimensionedScalar molecular("Dm",dimViscosity,props);
    const scalar schmidt=props.get<scalar>("ScT");
    const label corrections=props.getOrDefault<label>("corrections",2);
    const scalar fraction=props.getOrDefault<scalar>("lidDiffusivityFraction",1);
    const label lid=mesh.boundaryMesh().findPatchID("top");
    if (schmidt<=0 || phi.dimensions()!=dimVolume/dimTime ||
        fraction<0 || fraction>1 || lid<0 || corrections<0 || corrections>8)
    {
        FatalErrorInFunction << "Bad tracer or boundary setup" << exit(FatalError);
    }
    const volScalarField DT("DT",molecular+nut/schmidt);
    surfaceScalarField faceDT("faceDT",fvc::interpolate(DT));
    faceDT.boundaryFieldRef()[lid]*=fraction;
    if (min(DT).value()<0) FatalErrorInFunction<<"Negative diffusivity"<<exit(FatalError);
    const scalar input=fvc::domainIntegrate(source).value();
    if (mag(input-1)>1.e-9 || min(source).value()<0)
        FatalErrorInFunction << "Expected unit continuous injection, found "<<input<<exit(FatalError);
    // Re-evaluate the inletOutlet mask when an interval starts with a new phi.
    T.correctBoundaryConditions();
    mesh.setFluxRequired(T.name());
    const scalar dt=runTime.deltaTValue();
    const scalarField sumPhi(fvc::surfaceSum(mag(phi))().primitiveField());
    const scalarField co(0.5*dt*sumPhi/mesh.V());
    Sout.precision(15);
    Info<<"flowCheck "<<dt<<" "<<gMax(co)<<" "<<gSum(co*mesh.V())/gSum(mesh.V())
        <<" "<<input<<" "<<min(DT).value()<<" "<<max(DT).value()<<nl;
    volScalarField timeMean(IOobject("timeMean",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),T);
    timeMean.primitiveFieldRef() = scalar(0);
    forAll(mesh.boundary(),p) timeMean.boundaryFieldRef()[p] == scalar(0);
    label count=0;
    while (runTime.loop())
    {
        const scalar before=fvc::domainIntegrate(T).value();
        for (label i=0;i<=corrections;++i)
        {
            fvScalarMatrix transport
            (
                fvm::ddt(T) + fvm::div(phi,T) - fvm::laplacian(faceDT,T) == source
            );
            transport.solve();
            if (i==corrections)
            {
                const surfaceScalarField tracerFlux("tracerFlux",transport.flux());
                scalar outward=0;
                forAll(mesh.boundary(),p)
                {
                    const scalar flux=gSum(tracerFlux.boundaryField()[p]);
                    outward+=flux;
                    Info<<"boundaryRate "<<mesh.boundary()[p].name()<<" "<<flux<<nl;
                }
                const scalar after=fvc::domainIntegrate(T).value();
                Info<<"budget "<<runTime.value()<<" "<<before<<" "<<after<<" "
                    <<outward<<" "<<(after-before)/dt+outward-input<<" "
                    <<min(T).value()<<" "<<max(T).value()<<nl;
            }
        }
        // Right endpoints are consistent with the implicit Euler update.
        timeMean.primitiveFieldRef() += T.primitiveField();
        forAll(mesh.boundary(),p) timeMean.boundaryFieldRef()[p] == timeMean.boundaryField()[p] + T.boundaryField()[p];
        ++count;
        if (runTime.writeTime())
        {
            timeMean.primitiveFieldRef()/=scalar(count);
            forAll(mesh.boundary(),p) timeMean.boundaryFieldRef()[p] == timeMean.boundaryField()[p]/scalar(count);
            timeMean.write();
        }
        runTime.write();
    }
    if (mag(runTime.value()-3600.)>1.e-8 || mag(dt*count-3600.)>1.e-8)
        FatalErrorInFunction<<"Expected exactly one hour"<<exit(FatalError);
    Info<<"Finished hourly transport"<<endl;
    return 0;
}
