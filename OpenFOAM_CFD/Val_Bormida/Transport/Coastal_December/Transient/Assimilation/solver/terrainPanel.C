// SPDX-License-Identifier: GPL-3.0-or-later
// Same terrainProject equation, iteration count and boundary conditions. Only
// input and output change. Exchange packed native doubles with one local driver.
#include <iostream>
#include "fvCFD.H"
using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    volVectorField imported(IOobject("Uwrf",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    static_assert(sizeof(Foam::scalar) == 8, "Compile WM_PRECISION_OPTION=DP");
    static_assert(sizeof(Foam::vector) == 24, "Expected contiguous vectors");
    const auto inputBytes = mesh.nCells()*sizeof(Foam::vector);
    std::cin.read(reinterpret_cast<char*>(imported.primitiveFieldRef().data()), inputBytes);
    if (!std::cin || static_cast<std::size_t>(std::cin.gcount()) != inputBytes) return 4;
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
    Info << "panelDimensions " << mesh.nCells() << " " << mesh.nFaces() << nl << flush;
    std::cout << "PANEL-DP-BEGIN" << std::endl;
    std::cout.write(reinterpret_cast<const char*>(U.primitiveField().cdata()),inputBytes);
    // Divergence supplies an independently testable residual for each cell.
    std::cout.write(reinterpret_cast<const char*>(divergenceAfter.primitiveField().cdata()),mesh.nCells()*sizeof(Foam::scalar));
    std::cout.write(reinterpret_cast<const char*>(phi.primitiveField().cdata()),mesh.nInternalFaces()*sizeof(Foam::scalar));
    forAll(mesh.boundary(),p)
    {
        const auto& patch = phi.boundaryField()[p];
        std::cout.write(reinterpret_cast<const char*>(patch.cdata()), patch.size()*sizeof(Foam::scalar));
    }
    std::cout.flush();
    if (!std::cout) return 5;
    return 0;
}
