# CALBM: Dendrite Growth Simulation with Cellular Automaton and Lattice Boltzmann Methods

A 2D solidification solver written from scratch in **modern Fortran (F90)**. It simulates **dendritic growth of binary alloys under convective flow**. A **Cellular Automaton (CA)** tracks the solid/liquid interface, and three coupled **Lattice Boltzmann (LBM)** solvers compute the fluid flow, solute transport and heat transfer.

> Developed during my M.Sc. in Mechanical Engineering at the University of Akron.
> A complete technical manual (`LBM_Code_Manual.doc`) covers the theory, numerical methods, implementation details and validation of the code.

---

## Demo: Dendrite growth under forced convection

https://github.com/user-attachments/assets/702cfeb8-4156-4838-ab83-92797e948096

A single equiaxed dendrite grows from a nucleus at the centre of an undercooled Al–Cu melt while liquid flows in from the left. The incoming flow carries rejected solute downstream, so the upstream arms grow faster and longer while the downstream arms are slowed by solute build-up. The result is the asymmetric morphology typical of solidification under convection, which comes from the full two-way coupling between the CA interface tracking and the LBM flow, solute and heat solvers.

## Physics and numerical methods

| Component | Method |
|---|---|
| Fluid flow | D2Q9 lattice BGK (single-relaxation-time) model, which recovers the incompressible Navier–Stokes equations |
| Solute transport | Separate D2Q9 distribution, with a source term for solute rejected at the S/L interface |
| Heat transfer | Third D2Q9 distribution for the energy equation |
| Interface tracking | Cellular Automaton driven by the difference between the local and the equilibrium liquid concentration |
| Interface physics | Gibbs–Thomson curvature undercooling, four-fold surface-tension anisotropy, solute partitioning |
| Nucleation | Continuous Gaussian nucleation model with stochastic (random-number) nucleation per cell |

**Key features**

- **Physical-to-lattice unit conversion.** Viscosity, length, velocity and time ratios are derived automatically from physical inputs (SI units). The solute and thermal relaxation rates are set from the Schmidt and Prandtl numbers.
- **Boundary conditions.** Zou/He velocity (Dirichlet) conditions at the inlet and outlet, bounce-back no-slip conditions on walls and the evolving solid/liquid interface, zero-flux conditions for solute, and a Poiseuille inlet profile.
- **Multi-time-stepping.** Solute diffusion is several orders of magnitude slower than heat diffusion. The CA/solute and LBM time steps are therefore decoupled (`tr_CA_to_LB`), which greatly reduces run time while keeping the scheme stable.
- **Two interface-capture rules.** You can choose either solid-fraction-based capture or the decentred growing-square algorithm, which reduces grid-anisotropy artefacts in the dendrite shape.
- **Switchable coupling.** Flags (`tp_u`, `cl_u`) turn convective coupling on or off for the temperature and solute fields independently. This lets you compare purely diffusive growth with convection-affected growth.
- **Tecplot output** of the velocity, concentration, temperature and solid-fraction fields at user-defined intervals.

---

## Code structure

The code is organized into Fortran modules, with one module per physical field and a clear separation between setup, solvers and output.

```
CALBM/
├── simParam.f90        # MODULE simParam: physical inputs, grid, and lattice unit conversion (ComputeParam)
├── D2Q9Const           # Lattice velocities, weights, opposite-direction map
├── cellConst           # Cell-type flags (fluid, wall, inlet, outlet)
│
├── Fluid flow (LBM)
│   ├── initMacro       # Initialise density/velocity fields
│   ├── computeFeq      # Equilibrium distribution
│   ├── computeMacros   # Density and velocity moments
│   ├── stream          # Streaming step (in place, no temporary array)
│   ├── collide         # BGK collision (fluid cells only, fs < 1)
│   ├── bounceback      # No-slip on walls and S/L interface
│   ├── boundariesU     # Zou/He inlet/outlet (inletZou, outletZou)
│   └── uProf           # Poiseuille velocity profile
│
├── m_solute / m_temp   # Solute and temperature LBM solvers
│
├── Dendrite growth (CA)
│   ├── m_dengrowth     # Alloy properties and CA state variables
│   ├── dendgrowth_init # Initialise fields and nuclei
│   ├── dendgrowth_CA   # Growth kinetics, curvature, anisotropy, solid fraction
│   └── growInterface   # Solute rejection/redistribution at the interface
│
└── writeOutput         # Tecplot output
```

**Solution loop (per time step):** stream → apply boundary conditions → compute macroscopic fields → collide (flow, solute, temperature) → every `tr_CA_to_LB` steps, run CA growth and solute redistribution → write output every `kPlot` steps.

---

## Default case

The default case grows a single equiaxed dendrite from a nucleus at the domain centre into an undercooled Al–Cu melt (3 wt%) with a forced cross-flow:

- Domain: 90 µm × 90 µm on a 300 × 300 lattice
- Inlet velocity: 2.3 mm/s
- Undercooling: 4.53 K
- Anisotropy coefficient: 0.4
- Partition coefficient k = 0.17, liquidus slope m = −2.6 K/wt%

All parameters are set in `simParam.f90` and `dendgrowth_init`.

---

## Build and run

```bash
gfortran -O3 -o calbm *.f90
./calbm
```

The results are written as Tecplot `.dat` files. They can also be opened in ParaView or loaded into Python for post-processing.

---

## Documentation

The accompanying **technical manual** includes:

1. Unit conversion between physical and lattice variables
2. Lattice Boltzmann formulation and boundary conditions
3. A line-by-line explanation of the fluid-flow implementation
4. The Cellular Automaton growth model and time-step selection
5. The dendrite-growth code, solute redistribution and nucleation theory
6. **Validation** of the model

---

## Author

**Mohammad Hashemi**, PhD, Mechanical Engineering
Computational fluid dynamics · heat and mass transfer · multiphase and solidification modelling
