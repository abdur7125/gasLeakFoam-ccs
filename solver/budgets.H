// budgets.H -- called once per time step, after the G, C and T solves.
// Fluxes are counted positive when they LEAVE the domain, using the new
// time-level values (the same values the implicit solve used).
{
    const scalar dt = runTime.deltaTValue();

    scalar massFluxOut = 0;   // kg/s: gas + dissolved, advection + diffusion
    scalar heatFluxOut = 0;   // W:    advection + conduction

    forAll(mesh.boundary(), patchi)
    {
        const scalarField& phiGp  = phiG.boundaryField()[patchi];
        const scalarField& phiLp  = phiL.boundaryField()[patchi];
        const scalarField& Gp     = G.boundaryField()[patchi];
        const scalarField& Cp     = C.boundaryField()[patchi];
        const scalarField& Tp     = T.boundaryField()[patchi];
        const scalarField& DEp    = DEf.boundaryField()[patchi];
        const scalarField& kapp   = kapf.boundaryField()[patchi];
        const scalarField& magSfp = mesh.magSf().boundaryField()[patchi];

        // normal gradient at the boundary faces
        const scalarField snC(C.boundaryField()[patchi].snGrad());
        const scalarField snT(T.boundaryField()[patchi].snGrad());

        massFluxOut += gSum(phiGp*Gp + phiLp*Cp - DEp*magSfp*snC);

        heatFluxOut += rhoCp.value()
          * gSum(phiLp*(Tp - Tref.value()) - kapp*magSfp*snT);
    }

    // Gas fed in through the crack inlet (inflow = negative outward flux)
    const scalarField& phiGc = phiG.boundaryField()[crackPatch];
    const scalarField& Gc    = G.boundaryField()[crackPatch];
    const scalar gasFed = -gSum(phiGc*Gc)*dt;

    // Inventories and the amount transferred this step
    const scalar M = fvc::domainIntegrate(G + C).value();
    const scalar E = fvc::domainIntegrate(rhoCp*(T - Tref)).value();
    const scalar transferred = fvc::domainIntegrate(R).value()*dt;

    cumGasFed   += gasFed;
    cumMassOut  += massFluxOut*dt;
    cumHeatOut  += heatFluxOut*dt;
    cumTransfer += transferred;
    cumHeatGen  += q.value()*transferred;

    // Closure: both should be zero up to the linear-solver tolerance
    massImb = (M - M0) + cumMassOut;
    heatImb = (E - E0) + cumHeatOut - cumHeatGen;

    budgetFile
        << runTime.value() << ',' << M << ',' << E << ','
        << cumGasFed << ',' << cumMassOut << ',' << cumTransfer << ','
        << cumHeatOut << ',' << cumHeatGen << ','
        << massImb << ',' << heatImb << nl;

    if (runTime.writeTime())
    {
        Info<< "  inventory G+C   = " << M << " kg" << nl
            << "  gas fed (cum.)  = " << cumGasFed << " kg" << nl
            << "  mass imbalance  = " << massImb << " kg" << nl
            << "  heat imbalance  = " << heatImb << " J" << nl << endl;
    }
}
