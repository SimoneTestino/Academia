// SPDX-License-Identifier: GPL-3.0-or-later
// Air-volume flux projection retaining the spatially variable input velocity.
#include "fvCFD.H"
using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    volVectorField imported(IOobject("Uwrf",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    imported.correctBoundaryConditions();
    surfaceScalarField rawFlux("rawFlux",fvc::flux(imported));
    surfaceScalarField phi(IOobject("phi",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::AUTO_WRITE),rawFlux);
    volScalarField potential(IOobject("correctionPotential",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE), mesh);
    const volScalarField divergenceBefore("divBefore", fvc::div(rawFlux));
    for (int iter=0; iter<12; ++iter)
    {
        fvScalarMatrix eq(fvm::laplacian(dimensionedScalar("one",dimless,1.0),potential)==divergenceBefore);
        eq.solve();
        if (iter==11) phi -= eq.flux();
    }
    volVectorField U(IOobject("U",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::AUTO_WRITE),imported);
    U += fvc::reconstruct(phi-rawFlux);
    U.correctBoundaryConditions();
    const volScalarField divergenceAfter("divAfter", fvc::div(phi));
    Info << "meanAbsDivergenceBefore " << mag(divergenceBefore)().weightedAverage(mesh.V()).value() << nl
         << "meanAbsDivergenceAfter " << mag(divergenceAfter)().weightedAverage(mesh.V()).value() << nl
         << "maxAbsDivergenceAfter " << gMax(mag(divergenceAfter)().primitiveField()) << nl
         << "volumeWeightedRmsWindCorrection " << Foam::sqrt(magSqr(U-imported)().weightedAverage(mesh.V()).value()) << nl;
    forAll(mesh.boundary(),p)
    {
        Info << "boundaryFlux " << mesh.boundary()[p].name() << " "
             << gSum(rawFlux.boundaryField()[p]) << " " << gSum(phi.boundaryField()[p]) << nl;
    }
    U.write();
    phi.write();
    return 0;
}
