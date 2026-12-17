// SPDX-License-Identifier: GPL-3.0-or-later
// One ten-minute period on the registered face order, conditions and clock.
// Input: phi, T at t0, vertical-profile K, unit-source density and kg/s per step.
// Output: ground-adjacent cells each step, then the state of all cells at t1.
#include <iostream>
#include "fvCFD.H"

using namespace Foam;

static void readField(scalarField& x)
{
    const std::size_t n=x.size()*sizeof(Foam::scalar);
    std::cin.read(reinterpret_cast<char*>(x.data()), n);
    if (!std::cin || static_cast<std::size_t>(std::cin.gcount()) != n)
        FatalErrorInFunction << "Incomplete input" << exit(FatalError);
}

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    static_assert(sizeof(Foam::scalar)==8,"Use WM_PRECISION_OPTION=DP");
    surfaceScalarField phi
    (
        IOobject("phi",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),
        mesh,dimensionedScalar("zero",dimVolume/dimTime,0)
    );
    readField(phi.primitiveFieldRef());
    forAll(mesh.boundary(),p)
    {
        scalarField tmp(mesh.boundary()[p].size());
        readField(tmp);
        phi.boundaryFieldRef()[p]==tmp;
    }
    const label ground=mesh.boundaryMesh().findPatchID("ground");
    if (ground<0 || gMax(mag(phi.boundaryField()[ground]))>1.e-7 ||
        max(mag(fvc::div(phi))).value()>=1.e-7)
        FatalErrorInFunction << "Flux check" << exit(FatalError);
    const labelUList& owners=mesh.boundary()[ground].faceCells();
    volScalarField T(IOobject("T",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    volScalarField K(IOobject("K",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    volScalarField unitSource
    (
        IOobject("unitSource",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),
        mesh,dimensionedScalar("zero",dimless/dimVolume,0)
    );
    readField(T.primitiveFieldRef());
    readField(K.primitiveFieldRef());
    readField(unitSource.primitiveFieldRef());
    T.correctBoundaryConditions();
    K.correctBoundaryConditions();
    mesh.setFluxRequired(T.name());
    if (min(K).value()<=0 || min(unitSource).value()<0 ||
        mag(fvc::domainIntegrate(unitSource).value()-1)>1.e-9)
        FatalErrorInFunction << "Diffusivity or unit source" << exit(FatalError);

    const scalar dt=runTime.deltaTValue();
    const label n=static_cast<label>(600/dt+0.5);
    if (n<1 || n>160 || mag(n*dt-600)>1.e-9)
        FatalErrorInFunction << "Unsupported time step" << exit(FatalError);
    scalarField rates(n);
    readField(rates);
    if (gMin(rates)<0 || gMax(rates)>1)
        FatalErrorInFunction << "Unsupported source strength" << exit(FatalError);
    scalarField series(n*owners.size(),0);
    const scalarField co(0.5*dt*fvc::surfaceSum(mag(phi))().primitiveField()/mesh.V());
    Sout.precision(16);
    Info<<"flowCheck "<<dt<<" "<<gMax(co)<<" "<<gSum(co*mesh.V())/gSum(mesh.V())
        <<" "<<owners.size()<<" "<<mesh.nCells()<<nl;
    label j=0;
    while (runTime.loop())
    {
        if (j>=n) return 7;
        const scalar before=fvc::domainIntegrate(T).value();
        const dimensionedScalar q("sourceRate",dimMass/dimTime,rates[j]);
        fvScalarMatrix transport
        (
            fvm::ddt(T) + fvm::div(phi,T) - fvm::laplacian(K,T) == q*unitSource
        );
        transport.solve();
        surfaceScalarField edge("edge",transport.flux());
        scalar out=0;
        forAll(mesh.boundary(),p)
        {
            const scalar flux=gSum(edge.boundaryField()[p]);
            out+=flux;
            Info<<"boundaryRate "<<mesh.boundary()[p].name()<<" "<<flux<<nl;
        }
        const scalar after=fvc::domainIntegrate(T).value();
        Info<<"budget "<<runTime.value()<<" "<<before<<" "<<after<<" "<<out<<" "
            <<(after-before)/dt+out-rates[j]<<" "<<min(T).value()<<" "<<max(T).value()<<nl;
        forAll(owners,f) series[j*owners.size()+f]=T[owners[f]];
        ++j;
    }
    if (j!=n) return 8;
    Info<<flush;
    std::cout << "BTEX-DP-BEGIN" << std::endl;
    std::cout.write(reinterpret_cast<const char*>(series.cdata()),series.size()*sizeof(Foam::scalar));
    std::cout.write(reinterpret_cast<const char*>(T.primitiveField().cdata()),mesh.nCells()*sizeof(Foam::scalar));
    std::cout.flush();
    return std::cout ? 0 : 9;
}
