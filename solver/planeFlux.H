// planeFlux.H -- once per step, after the G, C and T solves.
// Upward-positive fluxes (kg/s) through the plane y = yIface,
// using the new-time fields and the same upwind / harmonic-Dₑ face values
// as the equations.
{
    const scalar dt = runTime.deltaTValue();

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    const scalarField& Gi     = G.primitiveField();
    const scalarField& Ci     = C.primitiveField();
    const scalarField& phiGi  = phiG.primitiveField();
    const scalarField& phiLi  = phiL.primitiveField();
    const scalarField& DEi    = DEf.primitiveField();
    const scalarField& magSfP = mesh.magSf().primitiveField();
    const scalarField& dCoef  = mesh.deltaCoeffs().primitiveField();

    scalar gasUp = 0;
    scalar cAdvUp = 0;
    scalar cDiffUp = 0;

    forAll(planeFaces, k)
    {
        const label fi = planeFaces[k];
        const scalar s = planeSign[k];
        const label P = own[fi];
        const label N = nei[fi];

        const scalar Gface = (phiGi[fi] >= 0) ? Gi[P] : Gi[N];
        const scalar Cface = (phiLi[fi] >= 0) ? Ci[P] : Ci[N];

        gasUp   += s*phiGi[fi]*Gface;
        cAdvUp  += s*phiLi[fi]*Cface;
        cDiffUp += s*(-DEi[fi]*magSfP[fi]*dCoef[fi]*(Ci[N] - Ci[P]));
    }

    cumGasUp   += gasUp*dt;
    cumCAdvUp  += cAdvUp*dt;
    cumCDiffUp += cDiffUp*dt;

    planeFile
        << runTime.value() << ','
        << gasUp << ',' << cAdvUp << ',' << cDiffUp << ','
        << cumGasUp << ',' << cumCAdvUp << ',' << cumCDiffUp << ','
        << cumCAdvUp + cumCDiffUp << nl;
}
