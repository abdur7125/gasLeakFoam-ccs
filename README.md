# gasLeakFoam: CO₂ leakage through a seabed crack

A small OpenFOAM project that models CO₂ gas leaking up through a vertical crack in the seabed. As the gas rises it dissolves into the water, and the dissolving releases heat. The solver tracks the gas, the dissolved CO₂ and the temperature so we can ask a practical question: if you wanted to monitor a leak like this, what would you watch, the temperature or the dissolved CO₂?

I built it for my Year 3 Heat and Mass Transfer open-ended lab at UET Lahore. The solver is a deliberately simple extension of `scalarTransportFoam`, and the numerical method is written out by hand so I could understand every step of it.

## The model

The domain is a 2D slice, 1.0 m × 0.8 m (0.01 m thick), with the seabed at y = 0.40 m. Gas rises in a band 0.46 ≤ x ≤ 0.54 m, and the part of that band below the seabed is the crack. Velocities are prescribed, so **no momentum equation is solved**: gas moves upward at a fixed speed inside the band, and water drifts upward everywhere at 2×10⁻⁴ m/s.

Three fields are solved, each in kg of CO₂ per m³ of bulk volume (G and C) or in K (T):

- **G**: gas-phase CO₂
- **C**: dissolved CO₂
- **T**: temperature

$$
\begin{aligned}
\frac{\partial G}{\partial t} + \nabla\cdot(\vec u_g G) &= -R \\
\frac{\partial C}{\partial t} + \nabla\cdot(\vec u_L C) &= \nabla\cdot(D_e \nabla C) + R \\
\frac{\partial T}{\partial t} + \nabla\cdot(\vec u_L T) &= \nabla\cdot(\kappa \nabla T) + \frac{q}{\rho c_p} R
\end{aligned}
$$

The three equations are coupled through the transfer rate R, which moves mass from gas to dissolved and releases heat in proportion to it:

$$
R = \lambda \,\max(G,0)\,\max\!\left(0,\,1-\frac{C}{C_{sat}}\right), \qquad
C_{sat}(T) = 0.50\,\exp[-0.030\,(T-283.15)]\ \text{kg/m}^3
$$

Here q = 4.0×10⁵ J/kg is the heat released per kg of CO₂ that dissolves, and ρcₚ = 4.0×10⁶ J/(m³ K) is held constant. The diffusivity, conductivity and rate coefficient λ change by region (sand, water, open crack, mud-filled crack).

## Numerical method

I used the finite-volume method on a uniform mesh of cubic cells (side 0.01 m):

| Piece | Scheme |
|-------|--------|
| Time | Implicit Euler |
| Advection | First-order upwind |
| Diffusion | Harmonic interpolation of face diffusivity (two half-cells as resistances in series) |
| Coupling | R is taken from the old time level, so each equation stays linear and all three see the same R |

With Δt = 0.5 s, the Courant numbers are 0.01 (liquid) and 0.2 (gas). The coupling makes the scheme first-order in time and needs λΔt ≪ 1, which holds here (λΔt = 2×10⁻³). Each step builds a strictly diagonally dominant matrix, so the linear solves are well behaved.

At each step the solver computes C_sat and R from the old fields, solves G, C and T in that order, and adds the boundary fluxes to running mass and energy budgets.

Boundary conditions: the prescribed gas inlet at the bottom of the crack; C = 0 and T = 283.15 K fixed on the bottom boundary; zero gradient on the top and sides.

## Repository layout

```
gasLeakFoam-ccs/
├── solver/    gasLeakFoam source
├── cases/     case setups (0/, constant/, system/ only)
├── scripts/   Python scripts used for the contour and flux plots
└── results/   figures from the runs
```

Only case setups are stored, not output. Run a case and the time directories are generated on your machine.

## Build and run

Tested with **ESI OpenFOAM v2312** on Ubuntu under WSL.

```bash
# build the solver
cd solver
wmake

# run a case
cd ../cases/CaseA
blockMesh
checkMesh
gasLeakFoam
```

Fields are written every 20 s. Open the results in ParaView with `paraFoam`.

## Cases

| Case | What it represents | Notes |
|------|--------------------|-------|
| A | Open crack, unheated | Run to 2000 s |
| B | <!-- TODO: describe --> | Run to 2000 s, peak ΔT ≈ 0.1085 K |
| D | <!-- TODO: describe, e.g. mud-filled crack --> | Used for the mesh and time-step study |

<!-- TODO: add or remove rows to match the folders you copied into cases/ -->

## Checks

**Conservation.** Summing the discrete G and C equations over all cells, every interior face cancels and only boundary fluxes remain, so the total CO₂ mass (G + C) should change only by what flows through the boundaries. The heat budget works the same way. The solver accumulates the boundary terms every step and compares them against the change in stored mass and energy, so the imbalance should be limited only by the linear-solver tolerance.

**Two sanity tests.**

1. *Nothing in, nothing out:* a single material with zero velocity and a uniform start (G = C = 0, T = 283.15 K). G, C and T − 283.15 all stayed at exactly 0.
2. *Gas only, no flow:* a uniform start with G = 1. G settled at about 0.5007 and C at about 0.4993, with temperature rising about 0.0499 K. Mass was conserved to within 4×10⁻¹² kg/m³, and the heat balance (ρcₚ·ΔT − q·C) matched to about 2.4×10⁻³ J/m³.

## Mesh and time-step convergence

I tested case D on three meshes, plus the medium mesh with half the time step. Percentage differences are measured against the fine mesh.

| Run | Cells | Peak ΔT (K) | Cumulative total CO₂ up (kg) | Peak ΔT diff | Dissolved CO₂ diff | Total CO₂ diff |
|-----|-------|-------------|------------------------------|--------------|--------------------|----------------|
| Coarse (50×40) | 2,000 | 0.125 | 1.00×10⁻² | 4.81% | −10.71% | 0.74% |
| Medium (100×80) | 8,000 | 0.120 | 9.99×10⁻³ | 1.29% | −3.98% | 0.37% |
| Fine (200×160) | 32,000 | 0.119 | 9.96×10⁻³ | 0 | 0 | 0 |
| Medium, Δt = 0.25 s | 8,000 | 0.120 | 9.99×10⁻³ | 1.30% | −4.04% | 0.37% |

What this shows:

- Halving the time step barely changes anything (peak ΔT moves by about 0.01 percentage points), so the results are effectively independent of Δt at 0.5 s.
- The 100 × 80 mesh is within about 1.3% on peak temperature and 0.4% on total CO₂, so I used it for the main runs.
- The dissolved CO₂ is the most mesh-sensitive quantity, still about 4% off at the medium mesh. It is a small part of the total, but treat it with more caution.

## Results

<!-- TODO: add figures, e.g.
![G, C and T contours at 400, 800 and 2000 s](results/contours.png)
Plots to consider: dissolved CO₂ inventory vs time, peak temperature rise vs time, fluxes through y = 0.40 m, cumulative gas / dissolved / total mass, open vs mud-filled crack. -->

## Limitations

This is a coursework model, not a validated reservoir simulator. Velocities are prescribed rather than solved, the geometry is a simple 2D slice, properties are constants, and the time integration is only first-order accurate. The numbers show how the method behaves rather than predicting a real leak.

## Author

Abdur Rehman Akhtar, Mechanical Engineering, UET Lahore
