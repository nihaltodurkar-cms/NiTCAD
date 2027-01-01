# NiTCAD — Architecture

**CURRENT ARCHITECTURE, updated for Units 1–15b, 18–24 and 28–30.** Units 1–10 established the validated
drift-diffusion foundation; Units 11–15b added band-gap narrowing and Auger, gate contacts (the MOS capacitor and the
MOSFET), field mobility, Fermi–Dirac statistics, heterojunctions and meshed insulators with interface traps; Units
18–22 and 24 added the PARDISO backend, impact ionization with arc-length continuation, band-to-band tunnelling,
transients, AC small-signal analysis and the extraction engine; Unit 23 added electrothermal coupling, Unit 28 bias
step cutting, Unit 29 the io layer (files and checkpoint/restart) and Unit 30 a Newton line search. All of these are
on `main` (Unit 23 merged as `7300b67`, PR #30; Unit 28 as `06b708d`, PR #31; Unit 30 as `f3e2811`, PR #32; Unit 29
as `f69a7a8`, PR #33; sections 11 and 11.3). The architecture below keeps the implemented layers and numerical
contracts intact while adding a long-term north-star for a general multiphysics semiconductor equation engine.
Sections distinguish implemented design from target architecture: the north-star material (2.1, 2.2, 6.12, 11.1, 11.2,
14.6) is future target architecture, not a new layer and not a claim about the current implementation. The dependency
architecture of sections 3 and 4 is authoritative.

The owner accepted the original architectural decisions D1–D6, D8 and R1–R5. Section 14 records their status.
This document must continue to be rewritten to describe what actually exists as units land; the north-star sections are
design direction, not permission to build features without an owner-named unit.

Naming: **NiTCAD** is this project. **NT-SemTCAD** is the legacy reference repository
(`C:\Users\disha\OneDrive\Desktop\NT-SemTCAD-claude-zealous-ritchie-kuuwr9\NT-SemTCAD`), used only as a
source of science, algorithms, tests and benchmarks. Legacy paths below are relative to its `pytcad/`
directory. Legacy facts in this document are tagged **[verified]** (checked against the legacy files named),
**[derived]** (computed here from verified inputs) or **[unverified]** (not checked; do not rely on it).
Section 12 lists them.

---

## 1. Fixed constraints (already decided by the owner)

| Item | Decision |
|---|---|
| Platform | Windows only; x64 target |
| Languages | C++23 (primary); C and Fortran only where technically justified |
| C++ standard | C++23, enforced by the build system, not by compiler defaults |
| Desktop layer | Native Windows desktop via Win32 API + Direct3D 12 + Direct2D; x64 target. No Qt, VTK, Python GUI or other GUI framework |
| Runtime | No Python |
| Tests | Written in C/C++ |
| Git | One branch per architectural unit; no auto-merge; `main` stays clean |
| Scope | Feature freeze: only explicitly requested things are built |
| Physics | Preserved: equations, units (cm, cm⁻³, V, A·cm⁻², s), constants, sign conventions |

## 2. Design principles

1. One responsibility per file; explicit dependencies; no global state; no circular dependencies.
2. Dependencies point one way (section 3). A lower layer never includes a higher one.
3. **Physics, discretization, solving and device description are separate.** The legacy
   `device.py`, `device2d.py` and `device3d.py` are large per-dimension classes (80 K, 120 K and 123 K) that
   hold geometry, scaling, physics, assembly and solve together. [verified: file sizes]
4. **Dimension is a parameter, not a code path.** The mesh is one node/edge/control-volume graph (box
   method) valid for 1D, 2D and 3D, so no unit is written for one dimension and later rewritten.
   Dimensional-reduction identities (uniform 3D → 2D → 1D) are test gates.
5. The solver core knows nothing about the UI. The UI knows nothing about physics. They meet only
   through plain data (device description in, results out).
6. Architecture changes do not change physics. Tolerances, not bit-identity, define agreement (section 6.8).
7. **NiTCAD is a general equation engine, not a collection of device-specific solvers.** A diode, MOS capacitor,
   MOSFET, heterojunction device, power device or future multiphysics device must be assembled from the same
   concepts: regions, interfaces, contacts, fields, equations, constitutive models and solver infrastructure.
8. **Physics is composable.** Adding a model should add or activate equations/terms and their derivatives; it should
   not require a new device solver or duplicate Newton, linear-algebra, mesh or result code.
9. **Interfaces are first-class physical objects.** Region-to-region and region-to-contact interfaces carry their
   own boundary conditions, displacement conditions, offsets, charge, recombination, transport or other interface
   models as required by the requested physics.
10. **Fields and equations are explicit concepts even when their current implementation is specialized.** The present
    code may expose `n`, `p` and `psi` through specialized result/system types, but future units should move toward
    reusable field and equation descriptors without breaking the existing numerical contracts.
11. **Numerical robustness has priority over feature count.** Every new physical capability needs convergence,
    conservation, Jacobian and dimensional/mesh gates appropriate to the equations it introduces.
12. **The north-star is additive.** The target architecture may introduce equation graphs, adaptive meshes, automatic
    differentiation and multiple nonlinear/linear solver strategies, but none is treated as implemented until an
    owner-named unit builds and verifies it.

### 2.1 North-star architecture: the equation graph

The long-term abstraction is an **equation graph** spanning `device`, `physics` and `assemble`. It is a conceptual
architecture, not a new dependency layer. The graph connects:

```text
Device description
  Regions ───────────────┐
  Interfaces ────────────┤
  Contacts / boundaries ─┤
                         ↓
                     Fields
          (unknown, fixed, derived)
                         ↓
                    Equations
      ┌──────────────────┼──────────────────┐
      ↓                  ↓                  ↓
   local terms       edge terms       interface/boundary terms
      └──────────────────┼──────────────────┘
                         ↓
                 Global F(x) and J(x)
                         ↓
                  Nonlinear solver
                         ↓
                   Linear solver
```

The key rule is that a new device type should normally be a new **composition of existing concepts**, not a new
solver implementation.

### 2.2 First-class concepts

| Concept | Long-term role | Current status |
|---|---|---|
| Region | geometry, material, doping and applicable equations | Implemented in `device`; a region is of a semiconductor or, since Unit 15b, of an insulator (Poisson only) |
| Interface | shared boundary between regions with interface laws | Semiconductor heterointerfaces since Unit 15 (band offsets through the band shift, permittivity steps, thermionic emission); semiconductor-insulator interfaces since Unit 15b (fixed charge, traps, surface recombination); the Unit 12 gate is a lumped oxide on a boundary patch |
| Contact / boundary | named boundary set plus physical boundary condition | Ohmic contacts, gate contacts on a lumped oxide (Unit 12), electrodes on a meshed insulator (Unit 15b) and Schottky contacts (Unit 48; no image-force lowering or tunnelling) implemented; tunnelling through the gate insulator on gates and electrodes, opt-in (Unit 51) |
| Field | named physical quantity with location, units and applicability | Unknown fields since Unit 40 and derived fields since Unit 57 (6.12.1): `Field` descriptors (name, units, kind `unknown`/`fixed`/`derived`, location node/edge/interface edge, region applicability), the `DofMap` that places the unknowns, and the derived-field table (`derived.hpp`); face and cell fields, vector and tensor shapes are target |
| Equation | residual/Jacobian contribution associated with fields and domains | Equation terms since Unit 40 (6.12.2): every row is a term with declared fields and domains, composed by equation set from the device and the models, internal to `assemble`; since Unit 57 one `assemble::System` holds every formulation (drift-diffusion, electrothermal, energy balance and equilibrium Poisson from the same terms), and a test-only field and term join a composition without changing `System` (GG8) |
| Model | pure constitutive law with exact derivatives | Implemented for current local physics |
| Mesh | geometric graph supporting 1D/2D/3D and future unstructured producers | Implemented graph abstraction; unstructured 2D and 3D generators and the simplex import (Unit 16); adaptive refinement with goal-adjoint certificates (Unit 17, 6.12.4) |
| Solver | nonlinear/linear algorithms independent of device type | Newton + backend-neutral linear solve implemented; more strategies deferred |
| Result | fields, terminals, convergence, provenance and diagnostics | Implemented plain-data results; richer scientific data model is target |

This table is a design direction. It does not add code to the current dependency graph until a unit requests it.

## 3. Layers and dependency diagram

Each layer may depend only on layers drawn below it. Layers on the same row do not depend on each other.

```text
 L8   app         Win32 application: windows, input, run control UI
 L7   render      Direct3D 12 / Direct2D drawing of meshes, fields, plots
 L6   analysis    quantities extracted from results (Unit 24); reads results, never solves
 L6   deck        the text input deck, its meaning (device, options, plan) and the batch runner (Unit 31)
 L5   solve       Newton, damping, continuation, sweeps; produces results; cancellation + progress
 L4   assemble    scaling; discretization (SG flux and extensions); contacts/BC handling;
                  residual + Jacobian; nonlocal models (tunnel paths since Unit 20)
 L4   io          files: meshes, sweeps, checkpoints (Unit 29); solve does not use it
 L3   device | results      device = problem description (regions, doping, materials, contacts)
                            results = plain result data (fields, terminal quantities, run record)
 L2   physics     materials and local models; value + exact partial derivatives; no mesh, no matrices
 L1   linalg | mesh         linalg = sparse matrix + direct solve   mesh = node/edge/control-volume graph
 L0   base        constants (CODATA 2018), units, error types
```

Allowed dependencies (everything not listed is forbidden):

| Layer | May depend on |
|---|---|
| base | nothing |
| linalg | base |
| mesh | base |
| physics | base |
| device | base, mesh, physics (material parameters only) |
| results | base, mesh |
| assemble | base, linalg, mesh, physics, device |
| solve | base, linalg, assemble, device, results |
| io | base, mesh, device, results (Unit 29; device files Unit 31) |
| analysis | base, mesh, results |
| deck | base, mesh, physics, device, results, solve (with the option types of linalg and assemble it carries), io (Unit 31) |
| render | base, mesh, results, analysis, device (read-only: regions, materials, contacts, doping; VQ8, Unit 25a) |
| app | all of the above except physics and assemble (io and deck included) |

`results` sits below `solve` so that `analysis`, `render` and `app` can read results without including any
solver header.

The layer names above are decided (D5). The root namespace is `NiTCAD`. Nesting each layer as
`NiTCAD::<layer>` is the working assumption and is provisional (Q1).

The **equation graph is not an additional layer**. It is a cross-layer design concept: `device` describes where
equations apply, `physics` provides constitutive models and derivatives, and `assemble` turns the active equations
and boundary/interface laws into the global residual and Jacobian. This preserves the existing one-way dependency graph.

## 4. Layer responsibilities

| Layer | Owns | Does NOT own |
|---|---|---|
| base | physical constants, unit convention, error types | physics |
| linalg | sparse matrix storage, backend-neutral solver interface (6.10), Eigen SparseLU backend (D3), residual check | meshes, Newton |
| mesh | node/edge/control-volume graph, per-edge length and coupling area, per-node volume; tensor-grid constructors for 1D/2D/3D; the unstructured 2D and 3D generators and the simplex import with checked duals (Unit 16); no tensor-grid indexing in its public interface (6.11) | doping, materials, linear algebra |
| physics | material parameters and constitutive models; node/edge/interface-local laws and exact derivatives | meshes, matrices, bias, solving |
| device | regions, material assignment, doping, interfaces and contact/boundary descriptions (data only) | solving, assembling |
| results | field/terminal data, convergence history, diagnostics and run record | solving |
| io | file formats: the container, records, atomic writes, checkpoints (Unit 29); device files (Unit 31) | solving; the in-memory types (they know nothing of it, R2) |
| deck | the input deck's syntax and meaning, the run plan, the batch runner (Unit 31) | physics, assembling, solving (it calls `solve`) |
| assemble | equation contributions, scaling, Scharfetter–Gummel flux (and its extensions), contact/interface residuals, F(x) and J(x), gathering model inputs | Newton iteration, UI |
| solve | Newton, damping, continuation, sweeps, cancellation, progress | assembly, rendering |
| analysis | quantities derived from results | solving |
| render / app | pixels, windows, user interaction | numerics |

The legacy placed the SG flux inside discretization together with physics hooks. Here it is an assembly
concern, because its extensions couple to physics (legacy handles heterojunction band offsets and
thermionic emission through per-edge arrays in the `Inputs` struct, `core/include/tcad/device1d/inputs.hpp`
[verified]).

## 5. Physics model contract

1. A model is a pure function of explicit inputs. It holds no mesh, no matrix and no global state.
2. A model returns its **value and the exact partial derivatives** with respect to each input the Newton
   system differentiates by. The legacy `RecombinationResult` in `core/include/tcad/physics/kernels.hpp`
   follows this pattern: `recombination_boltzmann()` returns R, dR/dn and dR/dp [verified: struct and function opened]. Every model's derivatives are
   validated against finite differences.
3. **Node-local models** (SRH, Auger, bulk Caughey–Thomas, band-gap narrowing) take values at one node.
4. **Edge-local models** (field-dependent mobility, impact-ionization driving field) take values gathered
   by the assembler for one edge, or for one node from its incident edges. The legacy local impact
   ionization does exactly this: per node it averages the incident edges per axis
   (`pytcad/ii_grid.py` docstring [verified]). The assembler gathers inputs and scatters the chain rule; the
   model never sees the mesh.
5. **Interface-local and boundary-local models** may consume values gathered from the adjacent regions or boundary
   state, but they still return only their physical value and exact partial derivatives. The model does not own mesh
   traversal or Newton iteration.
6. **Nonlocal models** (path-integrated band-to-band tunnelling, nonlocal ionization) need paths across the
   mesh, so they live in `assemble`, not `physics`. Nonlocal band-to-band tunnelling exists since Unit 20
   (`assemble/tunnel_paths.hpp`; the rates stay in `physics/band_to_band.hpp`); nonlocal ionization is deferred.
7. A new physics feature must be expressible as one or more reusable models/equation contributions. It must not
   create a device-specific nonlinear solver, duplicate contact handling, or duplicate linear-algebra infrastructure.
8. The first physics unit contained only what the first diode needed; later units may extend the model library without
   changing existing callers.
9. **Carrier statistics (R4):** Boltzmann statistics initially; Fermi–Dirac for parabolic bands since Unit 14 (an
   addition beside Boltzmann, below); others are deferred. Statistics stay isolated inside `physics`, so adding
   Fermi–Dirac was an addition, not a signature break for callers.
   Evidence from the legacy: `recombination_fd()` additionally takes the equilibrium product `np_eq` and its
   partials `dnpq_dn`, `dnpq_dp`, which `recombination_boltzmann()` does not
   (`core/include/tcad/physics/kernels.hpp` [verified]). Unit 5 was designed with that in mind.

**As built (Unit 5, `include/NiTCAD/physics/`):**
- `Semiconductor::create(SemiconductorParameters)` validates a parameter set once (`invalid_input` naming the parameter:
  non-finite values; non-positive permittivity, Eg0, Nc300, Nv300, mu_max, N_ref, alpha or lifetime; negative Varshni
  alpha/beta or mu_min; mu_min > mu_max), so the model functions rely on it. `silicon_parameters` holds the legacy `SILICON`
  values that the first diode uses; electron affinity, saturation velocity, Auger, band-gap narrowing, effective masses and the
  other legacy material sets come with the units that use them. `band_gap_eV`, `conduction_band_dos`, `valence_band_dos` and
  `intrinsic_density` are the legacy Varshni, (T/300)^1.5 and sqrt(Nc Nv) exp(−Eg/2kT) formulas, with kT from
  `base::thermal_voltage`. Successful validation does not allocate (messages are built only on failure).
- `check_temperature(m, T)` returns `invalid_input` unless T is finite and positive, Eg(T) > 0, and for both carriers
  mu_max(T) = mu_max (T/300)^T_exponent is finite and ≥ mu_min. Past either limit the formulas still evaluate but stop
  meaning anything: n_i exceeds sqrt(Nc Nv), or mobility rises with doping (silicon: holes from about 857 K, electrons from
  about 953 K; Eg reaches zero near 2998 K). The legacy checks neither. Unit 6 (or whichever layer takes T as input) calls it.
- `caughey_thomas_mobility(m, carrier, N_total, T)` and `scharfetter_lifetime(m, carrier, N_total)` take the total ionised
  impurity N_A + N_D. Both depend only on doping and temperature, so they return values without partials (item 2).
- `srh_recombination(n, p, EquilibriumProduct, n_ie, tau_n, tau_p)` returns R, dR/dn and dR/dp. It is `constexpr` and
  inline, as it runs per node and Newton iteration. The equilibrium product carries its own partials with respect to n and p,
  so it is the legacy `recombination_fd` form; with the Boltzmann product (n_ie², partials zero) it is
  `recombination_boltzmann` operation for operation. That is the R4 hook: Fermi–Dirac adds a producer of
  `EquilibriumProduct`, and no caller changes.
- `statistics.hpp` holds every place statistics enter: `boltzmann_density(n_ie, eta)` (density and d/deta from the reduced
  potential), `boltzmann_equilibrium_product(n_ie)`, and `boltzmann_neutral_equilibrium(C, n_ie)` (n, p and eta of a
  charge-neutral node, for ohmic contacts and the initial guess; majority carrier from the square root, minority from mass
  action, eta = asinh(C/2n_ie), as in the legacy `contact_value` and initial guess, but arranged so that no intermediate
  overflows or underflows where the result is representable, see OLD / NEW below). Assembly (Unit 7) must call these and not
  write a statistics formula itself. All of them are homogeneous in the concentrations, so the assembler may pass values
  already divided by Ns.
- Errors and preconditions: parameter sets and the temperature range are user input (`std::expected`, `create` and
  `check_temperature`); temperature, doping and n_ie in the once-per-problem functions are `NITCAD_EXPECTS` preconditions
  (the device or solve layer validates them first; the temperature precondition lives in one private helper,
  `src/physics/temperature.hpp`, beside the one mu_max(T) formula); the per-iteration kernels (`srh_recombination`,
  `boltzmann_density`) have no checks. Limit: `boltzmann_equilibrium_product` returns n_ie², which underflows for n_ie below
  about 1.5e-154 (cryogenic, or divided by Ns); Boltzmann results there are not meaningful anyway.
- Changed from the legacy (OLD / NEW / REASON):
  - OLD `N = max(N, 1)` in mobility and lifetime. NEW: N ≥ 0 is a precondition, with no clamp. REASON: the clamp changed
    mu(0) by about 1e-15 and silently accepted negative input (6.7).
  - OLD: `bernoulli` and `clip_700` were in `kernels.hpp` beside the recombination. NEW: not in physics; `boltzmann_density`
    does not clip. REASON: the Bernoulli function belongs to the Scharfetter–Gummel flux (Unit 7), and bounding a Newton
    overshoot belongs to the solver (6.7). exp overflows above eta ≈ 709.78.
  - OLD: kB in eV/K was the rounded 8.617333262e-5. NEW: `base::k_B_eV_per_K`, the exact ratio k_B/q. REASON: Unit 2
    already pins it. Effect on n_i(300 K): about 4e-10 relative.
  - OLD neutral equilibrium `0.5 (C + sqrt(C² + 4 n_ie²))`, `n_ie² / n`, `asinh(C / 2 n_ie)` (scaled units). NEW
    `0.5 |C| + hypot(0.5 C, n_ie)`, `n_ie (n_ie / n)`, and ln|C| − ln n_ie when C / 2n_ie overflows. REASON (PR #9 review):
    the old forms overflow for |C| near DBL_MAX and return p = 0 once n_ie² underflows. In the normal range the values
    agree to rounding.
- **For Unit 9:** the legacy J(0.5 V) fixture (`_build` in `tests/test_device1d_native_gates.py` [verified]) runs with
  `auger=True` and band-gap narrowing on. BGN is exactly zero there, because the doping (1e17) is below `bgn_N0` = 1.3e17.
  Auger is not in Unit 5. An estimate [derived, not run]: at 1e17, Auger adds about 0.3% to the bulk recombination rate, and
  bulk recombination is a small part of this short-base diode's current, so Auger's effect on J should be far below the 1%
  gate. Unit 9 must confirm this by measurement, or the owner must add Auger. (Measured at Unit 9: Auger moves J(0.5 V) by
  4.3e-7 relative, 6.2 "As built (Unit 9)".)

**As built (Unit 11, band-gap narrowing and Auger; owner request after the Unit 10 review):**
- `SemiconductorParameters` gains `auger{Cn, Cp}` and `bandgap_narrowing{E0_eV, N0}`, with the legacy silicon values
  (2.8e-31 and 9.9e-32 cm⁶/s; 6.92 meV and 1.3e17 cm⁻³). Validation: the Auger coefficients and E0 must be ≥ 0, and N0 > 0.
  Setting them to zero switches the model off through the material.
- `bandgap_narrowing.hpp`: `bandgap_narrowing_eV(m, N_total)`, the legacy Slotboom form E0[ln(N/N0) + sqrt(ln²(N/N0) + ½) −
  sqrt(½)] above N0 and 0 at or below it (so there is no step at N0); `effective_intrinsic_density(m, N_total, T)` =
  n_i exp(ΔEg/2kT). OLD / NEW / REASON: the legacy clamped N to at least 1 cm⁻³; NEW requires N ≥ 0; REASON: as for
  mobility (Unit 5).
- `auger_recombination(n, p, EquilibriumProduct, Cn, Cp)` returns (Cn n + Cp p)(np − E) with exact partials through E (the
  legacy form). It is cubic, so it is called with physical densities, not scaled ones.
- `assemble::PhysicsModels{doping_mobility, srh, auger, bgn}` replaces `DriftDiffusionModels`; all four are on by default,
  as in the legacy. Both assemblers take it:
  - With `bgn`, every node's n_ie is the effective one. That changes the statistics, the SRH and Auger equilibrium
    product, the ohmic contact values and the charge-neutral guess.
  - The SG driving term becomes δn = Δψ + Δln n_ie for electrons and δp = Δψ − Δln n_ie for holes (the legacy `delta`,
    `delta_p`), so equilibrium carries no current where n_ie varies.
  - `EquilibriumOptions` gains `models` (only `bgn` matters there), and the run record lists `models.auger` and
    `models.bgn`.
- Effect on earlier gates: none at 1e17 (BGN is zero below 1.3e17, and Auger moves J(0.5 V) by 4.3e-7). The Unit 8
  peak-field gate at 1e18 now uses V_bi from the effective n_ie of each side, and the Unit 9 "no recombination" check now
  switches off both SRH and Auger.
- **Finding, BGN regimes:** BGN multiplies the diffusion current by exp(ΔEg/kT), measured 8.5908 against 8.5932 for
  1e19/1e19 at 0.5 V with SRH off. With SRH the low-bias current of such a junction is depletion-region recombination,
  which scales with n_ie, not n_ie²: measured 3.14 at 0.3 V, against √8.59 = 2.93.
- **Finding, current resolution in heavily doped devices:** extracted currents below about 1e-8 A/cm² are rounding noise
  in a 1e19 device. The majority one-sided fluxes reach 5e6 A/cm² even on 1e-6 cm cells, and the total current varies by
  5e-8 to 1e-7 A/cm² from edge to edge. This is the same cancellation as the Unit 9 electron-current floor and is
  inherent to the (ψ, n, p) unknowns the legacy also uses. Low-current analyses of heavily doped devices (leakage,
  sub-threshold) will need either a quasi-Fermi-potential formulation or current extraction from the minority side; this
  is not done here.

**As built (Unit 14, Fermi–Dirac statistics; owner request, roadmap item 14):**
- `physics/fermi_dirac.hpp`: `fermi_half(η)` returns F₁/₂ and F₋₁/₂ = dF₁/₂/dη (normalised to e^η as η → −∞);
  `log_degeneracy(η)` returns ln γ = ln F₁/₂ − η and its slope; `inverse_fermi_half(ν)`. Everything is evaluated
  through ln γ, so nothing overflows or underflows where the result is representable:
  - η ≤ −2: the exact series, summed for ln γ and its slope directly (no cancellation; at most 22 terms);
  - −2 < η ≤ 40: quintic Hermite interpolation of ln γ on a table of step 0.025;
  - η > 40: the Sommerfeld expansion with ten terms (residual 3.7e-18 at 40, falling like e^−η).
  The table holds ln γ and its first two derivatives at 1681 nodes. They come from 32-point Gauss–Legendre quadratures of
  F₁/₂, F₋₁/₂ and F₋₃/₂: t = s² on [0, 1], then panels of width ≤ 2 up to max(η, 0) + 40, summed with Neumaier
  compensation (naive sums left 4e-15). It is built once per process, on first use, as a function-local static (C++
  makes that initialisation thread-safe). It is immutable, a cached constant, and is the one exception to item 1's "no
  global state". Measured against double-double references computed in C++ (`tests/physics/references.hpp`: the
  polylogarithm series for η < −1, Gauss–Legendre quadrature after t = u² above, checked against each other and
  against F₁/₂(0) = (1 − 2^−½) ζ(3/2), ζ by Euler–Maclaurin):
  - F₁/₂ is within 1.5e-15 everywhere.
  - F₋₁/₂ is within 1.3e-13 up to η = 15 and 3e-12 up to 40 (the slope F₋₁/₂/F₁/₂ falls to 0.04 there), and 1e-14
    above.
  F₋₁/₂ is the derivative of the function evaluated (the interpolant's own), so Jacobians built from it match finite
  differences of the residual. The inverse is safeguarded Newton on ln F₁/₂ = ln ν (private `increasing_root.hpp`,
  shared with the neutral equilibrium), 2–5 evaluations, and recovers η to 1e-14 relative from −700 to 1000.
- `statistics.hpp` adds the Fermi–Dirac producers beside the Boltzmann ones (the R4 hook), in the same gauge: η is
  measured from the intrinsic level, and with g = ln(N/n_ie) for the carrier's band,
  n = N F₁/₂(η − g) = n_ie e^η γ(η − g), which tends to n_ie e^η. With band-gap narrowing n_ie is the effective one,
  and g_n + g_p is the narrowed gap over kT. The producers:
  - `fermi_dirac_density(n_ie, g, η)`: the density and dn/dη, from the correctly rounded e^η times γ.
  - `Degeneracy` and `fermi_dirac_degeneracy(n_ie, g, density)`: ln γ at the density's own reduced energy, and
    d ln γ / d density. This is the legacy L and w of `fd_node_factors`.
  - `fermi_dirac_equilibrium_product(n_ie, Degeneracy_n, Degeneracy_p)`: n_ie² γ_n γ_p with its partials (legacy
    `npq_args`).
  - `fermi_dirac_neutral_equilibrium(C, n_ie, g_n, g_p)`: safeguarded Newton on ln(majority) = ln(|C| + minority),
    from the Boltzmann root; the majority is then |C| + minority, so neutrality holds to rounding.
  The degeneracy is a per-iteration kernel with no checks: a non-finite density gives NaN, so a diverging Newton
  iterate surfaces as a non-finite residual (6.7). Against double-double roots for silicon at 300 K, the neutral equilibrium
  is within 1e-13 in η and 1e-12 in n and p at ±1e20, 1e19, −3e19, 1e17 and 0. At 1e20 the Fermi level is 2.43 kT
  inside the band (legacy G7(a): > 2).
- OLD / NEW / REASON:
  - OLD (`fermi.py`, `fermi.hpp`): cubic Hermite tables of ln F₁/₂ and ln F₋₁/₂ on [−10, 40], step 0.005, with
    ln F₋₁/₂'s slope by an 8th-order finite difference, so F₋₁/₂ was not exactly the derivative of F₁/₂. Both
    functions refused outside [−40, 40], and the equilibrium solve clamped η at 40.
  - NEW: one quintic table of ln γ, with the series below it and Sommerfeld above it. Every η is valid; nothing is
    clamped or refused.
  - REASON: the derivative Newton uses is then exactly that of the residual; a parabolic band is an approximation
    near 5e21 cm⁻³, not a wall; and the bound on Newton overshoot belongs to the solver (6.7).

  - OLD (`fd_node_factors`): for η ≤ −30, L = w = 0 exactly, to keep `fd=True` bit-identical to Boltzmann there;
    densities were clamped at 1e-300.
  - NEW: no threshold. Below density/N = 1e-6, ln γ = −log1p(a v + b v²), with v = density/N, a = 2^−3/2 and
    b = ¼ − 3^−3/2. This avoids an inversion, its error is below 1e-18, and it is analytic through v = 0, so it also
    accepts a density at or just below zero (as a finite-difference probe of a minority density produces).
  - REASON: the threshold made w jump from −0.35/N to 0. Boltzmann results stay bit-identical through
    `models.fermi_dirac = false`, a separate path (6.2, Unit 14).

  - OLD (`inputs.cpp:83-88`, `device2d.py`, `device1d.cpp:303-316` [verified]): the contact neutrality used
    eg_kt = E_g/kT, the un-narrowed gap, while the bulk densities used ln_gn = ln(Nc/n_ie,eff). With band-gap
    narrowing on, the contact's minority density did not satisfy the bulk relation at the contact potential.
  - NEW: contact and bulk both use g_n and g_p.
  - REASON: one statistics relation. The two forms are the same without narrowing.

  - Not carried: incomplete ionization, which the legacy M13 phase 2 also had. It is independent of Fermi–Dirac,
    hydrogenic, and invalid above the Mott transition near 4e18 cm⁻³; it is deferred until requested (14.3). Also not
    carried: the legacy `ni_fd`, since ψ stays referenced to the Boltzmann intrinsic level, so n_ie keeps its meaning
    and the Unit 12 gate offset is unchanged. The legacy `band_diagram` is not carried either, as there is no
    band-diagram output.

**As built (Unit 15, materials and interface-local models; owner request, roadmap item 15):**
- `semiconductor.hpp` adds the other legacy material sets: `germanium_parameters`, `gallium_arsenide_parameters`,
  `indium_gallium_arsenide_parameters` (In0.53Ga0.47As), `silicon_carbide_4h_parameters`, and
  `algaas_parameters(x)` for Al_x Ga_1−x As, valid for 0 ≤ x ≤ 0.45 (`invalid_input` outside, where the gap is
  indirect). Every field a legacy set left at its dataclass default keeps the silicon value, as in the legacy:
  lifetimes and, where not given, Auger and the Canali exponents. All six sets validate; E_g, n_i and the depth below
  match double-double values at 300 K to 1e-12–1e-14. (Changed in the Unit 15 follow-up below: no Slotboom narrowing
  outside silicon, and AlGaAs built on GaAs.)
- `intrinsic_level_depth_eV(m, T)` = χ + (E_c − E_i), with E_c − E_i = E_g/2 + (kT/2) ln(Nc/Nv). Its step between two
  materials is the step of the potential at which each holds n = n_i, so it defines the band shift (6.3, Unit 15).
- `thermionic_emission.hpp`: `emission_velocity_cm_s(N, T)` = (kT/h)(2/N)^(1/3). This is the legacy
  sqrt(kT/(2π m)) with m recovered from N, simplified. Silicon's Nc gives the legacy 2.575e6 cm/s, matching 40
  digits to 1e-14. The legacy records it as about a factor 1.92 below the tabulated Richardson constant for silicon,
  because the density-of-states mass and the Richardson mass differ.
- Findings in the legacy sets, ported unchanged:
  - The 4H-SiC comment says E_g(300 K) ≈ 3.23 eV; its own Varshni numbers give 3.201 eV.
  - The AlGaAs comment says the conduction band takes about 85% of the gap step; its χ and E_g0 slopes give
    0.85/1.247 = 68%.

**As built (Unit 15 follow-up, materials; owner request "finish the follow-up" after the Unit 15 review):**
- `SemiconductorParameters` gains `radiative_cm3_s` (B), `ionization` (`IonizationParameters`: donor depth below E_c,
  acceptor height above E_v, degeneracies) and `richardson` (`RichardsonParameters`: effective Richardson constants, 0 =
  the density-of-states velocity). Validation: B, the levels and the Richardson constants ≥ 0, the degeneracies > 0.
- Values (not in the legacy, sourced): radiative B for Ge 6.4e-14, GaAs 7.2e-10, In0.53Ga0.47As 0.96e-10, 4H-SiC 1.5e-12
  (the bimolecular value), AlGaAs 1.8e-10 cm³/s (Ioffe; nextnano for GaAs); silicon 0 as in the legacy (its 1e-14 is
  negligible against SRH), so silicon results do not change. Dopant levels: silicon the legacy hydrogenic 45 meV (M13),
  GaAs Si donor 5.8 and C acceptor 26.3 meV, Ge P 12.0 and B 10.4 meV, 4H-SiC N 70 and Al 220 meV; InGaAs and AlGaAs 0
  (complete ionization; AlGaAs donors form DX centres, which one shallow level does not describe). Richardson constants
  0 everywhere (the legacy's choice); the legacy's Schottky table values are quoted in the header for users who set
  them.
- OLD / NEW / REASON, material defaults:
  - OLD: every non-silicon set carried silicon's Slotboom band-gap narrowing, and AlGaAs took silicon's defaults for
    every field it did not set (μ_min 92 and 47.7, silicon Auger and saturation).
  - NEW: no narrowing outside silicon (`no_bandgap_narrowing`), and AlGaAs is built on the GaAs set.
  - REASON: the Slotboom form and numbers are a silicon fit; a GaAs-alloy built on silicon's fields mixes two materials.
- `algaas_parameters(x, conduction_share)`: the conduction band takes `conduction_share` of the gap step (default
  0.85/1.247 = 0.68, the legacy χ slope; measured GaAs/AlGaAs offsets are nearer 0.62–0.65).
- `ionization.hpp`: `ionized_density(N, η, E/kT, g)` = N/(1 + g e^(η + E/kT)) and its η-derivative, overflow-free
  (legacy `ionized_eta_doping`); `ionized_neutral_equilibrium` solves n − p = N_D+ − N_A− by safeguarded Newton from the
  completely ionized root, under either statistics. Boron in silicon at 77 and 300 K and the 4H-SiC dopants at 300 K
  match double-double roots (legacy G7(b,c)).
- `radiative_recombination(n, p, E, B)` = B(np − E) with the partials of E; `emission_velocity_cm_s(m, carrier, T)` = A*
  T²/(q N) when the material sets A*, else the density-of-states velocity.

**As built (Unit 15b, insulators and interface traps; owner request, scope approved by the owner):**
- `physics/insulator.hpp`: `InsulatorParameters{eps_r}` and `Insulator::create` (eps_r finite and positive). Built-in
  set: SiO₂, 3.9 (the legacy `EPS_OX_R`); any other insulator is given by its permittivity (the owner chose this over
  sourced Si₃N₄, Al₂O₃ and HfO₂ sets).
- `physics/interface_traps.hpp` (not in the legacy, whose only trap model is `moscap`'s lumped q D_it, M14):
  - `TrapLevel` (donor- or acceptor-like, sheet density N_t, energy E_t − E_i, σ_n, σ_p), `TrapBand` (uniform D_it
    between two energies), `InterfaceTraps` (levels, bands, thermal velocities, default 1e7 cm/s);
    `check_interface_traps` against the semiconductor's gap at the device temperature.
  - Steady-state SRH occupancy f = (c_n n + c_p p1)/(c_n(n + n1) + c_p(p + p1)) and rate
    U/N_t = c_n c_p (np − n1 p1)/(…), c = σ v_th, with n1 = γ_n n_ie e^τ and p1 = γ_p n_ie e^−τ (γ the degeneracy factor
    of the node's own density, 1 under Boltzmann). At equilibrium n1/n = p/p1 = e^(τ − η), so f is exactly the Fermi
    function under either statistics (measured within 1.9e-15 over 1134 equilibrium states) and U vanishes.
    `trap_kinetics` returns f, 1 − f (computed directly, no cancellation) and U/N_t with exact partials, including the
    density dependence of n1 and p1.
  - Charge signs (owner's constraint): a donor-like trap is +q when empty, an acceptor-like trap −q when occupied.
  - Trap bands: composite 6-point Gauss–Legendre on panels no wider than kT (`trap_band_levels`). The occupancy's poles
    lie π kT off the real axis, so the rule converges fast: on a 1.08 eV band at 300 K (252 levels) the equilibrium
    occupied density is within 7.1e-16 of the band's density of the closed-form integral (double-double references).
  - `fermi_occupancy(x)`: f and 1 − f from the exponential that cannot overflow, within 4 ulp of double-double values from
    x = −40 to 45.
  - The surface recombination velocity form is SRH with a mid-gap level per unit area (`srh_recombination` with
    τ = 1/s); a mid-gap trap with N σ v = s gives the same rate to 8 ε.

## 6. Cross-cutting design

### 6.1 de Mari scaling

The legacy solves in scaled variables. Its `Inputs` struct carries `VT, ni, Ns, LD, J0, R0, eps`, with a
doping scale `Ns` that defaults to `max(|doping|, ni)` unless overridden
(`inputs.hpp`; `Device1D` comment on `Ns` [verified]). The legacy `Device3D` derives its scaling from the
maximum |doping| of whatever array it was built with, so two devices covering different slices silently
disagreed on units until an `Ns_override` was added (`CLAUDE.md`, "Physics/model conventions" [verified]).

Proposal: scaling is an explicit `assemble` input derived once per problem, never recomputed per slice
or hidden inside a device.

**Legacy scaling definitions (V3, read from `core/src/device1d/inputs.cpp:41-65` and
`core/src/device1d/device1d.cpp:175-192`, 29 [verified]):**

| Quantity | Definition |
|---|---|
| V_T | k·T/q |
| ε | ε_r(node 0) · ε₀, in F/cm (other nodes enter through the relative permittivity `et`, below) |
| Ns (concentration scale) | the override if one is given (> 0), else max(max over nodes of \|doping\|, n_i), with n_i of node 0's material at T |
| L_D (length scale) | sqrt(ε · V_T / (q · Ns)) |
| D0_REF | 1.0 (`kD0Ref`, commented "kernels.D0_REF"); its unit is not stated in the file |
| J0 (current scale) | q · D0_REF · Ns / L_D |
| R0 (rate scale) | D0_REF · Ns / L_D² |

Scaled quantities (same files):

- Coordinates `xs = x / L_D`; edge length `h[k] = xs[k+1] − xs[k]`; node control volume
  `dV[i] = (h[i−1] + h[i]) / 2`, with `dV[0] = h[0]/2` and `dV[N−1] = h[N−2]/2`.
- Doping `C = doping / Ns`; per-node `nie_s = nie / Ns`, where `nie` includes band-gap narrowing when enabled.
- Unknowns per node, in this interleaved order: ψ (in units of V_T, so ψ = φ/V_T), n/Ns, p/Ns
  (`F[3i]`, `F[3i+1]`, `F[3i+2]` at `device1d.cpp:1129,1144,1164`).
- Equilibrium carriers `n = nie_s · exp(ψ + s)`, `p = nie_s · exp(−ψ − s)` (`s` is a band-offset gauge shift, zero for
  a single material). Ohmic contact: `n0 − p0 = C`, `n0·p0 = nie_s²`, `psi0 = V/V_T + ln(n0/nie_s) − s`
  (`device1d.cpp:322-340`).
- Poisson row: `et[e]·(ψ[i+1] − ψ[i])/h[e] − et[e−1]·(ψ[i] − ψ[i−1])/h[e−1] − dV[i]·(n − p − C) = 0`
  (`device1d.cpp:597-599`), with `et` the harmonic mean of the relative permittivity ratio ε_i/ε_0 on edges
  (`inputs.cpp:152-153`); `et = 1` for one material.
- Continuity rows: edge diffusivity `dn_edge = hmean(μ_n0) · V_T / D0_REF`, flux
  `Jn = (dn_edge/h) · (n[k+1]·B(δ) − n[k]·B(−δ))` with `B` the Bernoulli function, and the row
  `Jn[eR] − Jn[eL] − R_s · dV = 0`, with `R_s = R / R0` (`device1d.cpp:1007,1031,1095,1144`).
- Scaled currents are converted with `J0` (for example `device1d.cpp:1222-1223`).

**Findings relevant to later units:**

- The Newton update cap and tolerance are in scaled ψ: `max_dpsi = 5.0`, `tol_update = 1e-8`. In the
  equilibrium Boltzmann loop the correction is clipped to ±`max_dpsi` and the convergence test
  `max|Δψ| < tol_update` is then measured on the clipped value (`device1d.cpp:613-627`). The legacy lesson that
  convergence must be judged on the full correction, not the damped one, is recorded in the legacy
  `ARCHITECTURE.md` (M34) for the stiff paths [verified, quoted]; whether this equilibrium loop is exposed to it
  is not analysed here. Unit 8 must decide the criterion explicitly. (Decided at Unit 8: the full correction, see 6.2.)
- `tol_residual = 1e-10` is declared in the options (`device.py`); where the C++ solver uses it was not read.
- The legacy `Device3D` scales from whatever array it was built with (described earlier in this section); the explicit
  `Ns` input of the new design is the fix.
- The constants used by the C++ core (`core/include/tcad/physics/materials.hpp`: `kQ = 1.602176634e-19`,
  `kKB = 1.380649e-23`, `kEPS0 = 8.8541878128e-14`) are the same values as `pytcad/constants.py`.

**As built (Unit 7, `include/NiTCAD/assemble/`):**
- `make_scaling(device, Ns_override)` returns `Scaling` with the definitions above. The reference material is node 0's, as
  in the legacy. D0 is taken as 1 cm²/s: the legacy file states no unit, and cm²/s is the one that makes its scaled edge
  diffusivity μ V_T / D0 dimensionless. In D dimensions a control volume is divided by L_D^D and an edge's coupling area
  over length by L_D^(D−2), which reproduces the legacy 1D row exactly (tested against it written out by hand).
- `bernoulli` and `bernoulli_derivative` (inline). For |x| < 1e-2 they use a Taylor series; otherwise B = x/expm1(x) and
  B' = (1 − x − B)/expm1(x). The second form follows from B(−x) = B(x) + x, and it avoids dividing by x (MSVC Release
  reported C4723 for that). B is within 4 ulp and B' within 1e-13 of double-double references.
  OLD / NEW / REASON: the legacy clipped x to ±700, so B(−1000) was 700; NEW has no clip (expm1 gives B(x) = −x and
  B(x) = 0 at the extremes) because the clip was a silent clamp (6.7). The legacy switched to the series only below 1e-4,
  where its derivative formula lost about 4 digits; NEW switches at 1e-2 with a longer series.
- `sg_electron_flux` and `sg_hole_flux` return the legacy Jn = a(n₂B(δ) − n₁B(−δ)) and Jp = −a(p₂B(−δ) − p₁B(δ)), with
  δ = ψ₂ − ψ₁, together with exact partials with respect to both potentials and both densities. The edge factor a is the
  assembler's (continuity rows are Unit 9). Both fluxes vanish at Boltzmann equilibrium, and reversing an edge negates them
  exactly.
- `ohmic_contact_value(C, n_ie, V/V_T)` returns ψ0 = V/V_T + η and n0, p0 from `physics::boltzmann_neutral_equilibrium`.
- `EquilibriumPoisson::create(device, scaling)` precomputes the scaled volumes, couplings (times ε_r/ε_r,ref, the legacy
  `et`), doping, n_ie and contact values.
  - Contact rows are Dirichlet, ψ − ψ0.
  - The Jacobian pattern is the diagonal plus both directions of every edge, built once. Contact rows keep their
    off-diagonal entries as explicit zeros. `evaluate` only rewrites values, so a `LinearSolver` analyzes once over a
    Newton run (tested: three iterations, `analyses() == 1`).
  - `charge_neutral_potential()` is the legacy initial guess.
  - Heterojunctions (an edge between regions whose material parameters differ) were rejected as `invalid_input`
    until Unit 15 (6.3), which added band offsets and permittivity steps. Disconnected regions could already differ.
- Not in Unit 7: the Newton loop, its damping and `min_pivot_ratio` (Unit 8); continuity rows and bias (Unit 9). On an
  accepted device every connected part has a Dirichlet contact row (6.4, "As built"), so Unit 8 may set
  `min_pivot_ratio = 0` for this system.

### 6.2 Scaled Newton variables and tolerances

Newton works on scaled unknowns (ψ, then n and p in the form the legacy uses). Legacy defaults:
`tol_update = 1e-8` (maximum scaled update), `tol_residual = 1e-10`, `max_dpsi = 5.0` (damping cap on the
scaled potential update) (`pytcad/device.py`, solver options dataclass [verified]). Tolerances are stated in
scaled units. The public API stays in the cm/V convention; scaling is internal to `assemble`/`solve`.
Whether the new solver reproduces these exact defaults is to be confirmed unit by unit.

**As built (Unit 8, `include/NiTCAD/solve/`):**
- `newton_solve(system, x, NewtonOptions, LinearSolver&)` is a template over any system with `unknowns()`, `make_jacobian()`
  and `evaluate(x, F, J)`. Each iteration solves J dx = −F, clips every component of dx to ±`max_update`, and adds it to x.
  Defaults are the legacy ones: `max_iterations = 100`, `tol_update = 1e-8`, `max_update = 5`.
- **Convergence criterion (the 6.1 question, decided):** the largest component of the full correction, before clipping,
  must be below `tol_update`. The legacy tested the clipped correction. With a componentwise clip and `tol_update` <
  `max_update` the two tests agree, so the legacy equilibrium loop was not exposed, but the new test does not depend on that.
  A test pins the difference (a tolerance between the clipped and the full step does not stop the iteration).
- `tol_residual` is not used. The legacy 1D options declare 1e-10, but its 1D Newton never reads it; only `device2d.py` and
  `device3d.py` test a residual (`residual_ok`, 1e-7, in their own routine) [verified]. The final max|F| is reported.
- Errors: a non-finite residual or no convergence within `max_iterations` is `non_convergence` (context: iteration and
  last full correction); linear-solver errors pass through with the iteration prefixed to the message; bad options are
  `invalid_input`. x keeps the last iterate.
- `solve_equilibrium(device, EquilibriumOptions)` builds the scaling and `EquilibriumPoisson`, starts from the
  charge-neutral potential and returns the result in V and cm⁻³ (6.2); since Unit 10 that is
  `results::EquilibriumResult` (6.6). The linear solver keeps its default configuration, including the
  pivot-ratio check: every equilibrium Poisson row has a Dirichlet anchor or a strong charge term, so there is no reason to
  turn it off (6.10; Unit 9 revisits it for continuity rows). Cancellation and progress are Unit 10.
- **Finding, built-in potential gate:** the legacy gate takes ψ(last) − ψ(first); both are Dirichlet contact values, so it
  checks the boundary values, not the solve. Unit 8 keeps it and adds the peak field of symmetric abrupt junctions against
  the depletion approximation with the 2 V_T correction (0.01–0.17% at 1e16–1e18, gate 0.5%; without the correction about 3%).
  Asymmetric junctions are outside that approximation: at 1e18/1e16, majority holes spill about 4 nm (a few Debye lengths)
  into the light side, about 1e11 cm⁻² against a depletion charge of 3e11 cm⁻², and the junction field is 39% above it.

**As built (Unit 9, `assemble/drift_diffusion.hpp`, `solve/bias.hpp`):**
- `assemble::DriftDiffusion` is the coupled system with unknowns (ψ, n, p) per node, interleaved 3i, 3i+1, 3i+2, as in the
  legacy. The rows are those of `Device1D::residual_jacobian` (baseline models), generalised to the mesh graph:
  - Poisson, as in `EquilibriumPoisson`, but with n and p as unknowns.
  - Electron and hole continuity: the sum of the SG fluxes over the node's edges, ∓ V·R.
  - SG edge factor: the harmonic mean of the two nodes' Caughey–Thomas mobilities, times V_T/D0, times the scaled
    coupling (the legacy `dn_edge/h`).
  - R: `physics::srh_recombination` on scaled densities, times Ns/R0 (SRH is homogeneous of degree one).
  - Contact rows: Dirichlet ψ − ψ0, n − n0, p − p0, at each contact's bias.
  - Jacobian pattern: a 3×3 block per node plus 5 entries per edge direction, built once.
- Jn and Jp are the conventional electron and hole currents along each edge. Their sum is divergence-free at every
  non-contact node, so a contact's terminal current is the total current on the edges leaving it, in A·cm^(D−3) (A/cm² in
  1D). The currents through all contacts sum to zero.
- Newton hooks (`update_size`, `apply_update`):
  - ψ is clipped to ±`max_update`; n and p are clamped to [0.1, 10]× their current value (legacy).
  - Convergence is judged on the full correction: max(|dψ|, |dn|/n, |dp|/p). The legacy measured the clamped one.
  - The convergence record (Unit 10: `results::ConvergenceRecord`) keeps the smallest pivot ratio.
- `DriftDiffusionModels{doping_mobility, srh}` (Unit 11: `PhysicsModels`, with `auger` and `bgn`) are the legacy `Models`
  flags of the baseline diode. OLD / NEW / REASON:
  with `doping_mobility` off, the legacy used `mu_max` at 300 K whatever the temperature; NEW uses Caughey–Thomas at N = 0,
  so μ_max(T); REASON: the same model at all temperatures (identical at 300 K).
- `solve_bias(device, bias_V, options, initial)` starts from the given state (a sweep's previous point) or from the
  equilibrium solution, sets the contact nodes to their biased values (legacy) and returns the potential and densities,
  terminal currents, edge currents and the convergence history; since Unit 10 that is `results::BiasPoint` (6.6), and
  `solve_bias` is a sweep of one point (6.9).
- Not carried from the legacy solver: the line search and generation-strength stages (impact ionization and BTBT only),
  Robin contacts with surface recombination velocity, the energy-balance block, and lagged field mobility. (The ln(n_ie)
  term in δ was added with band-gap narrowing at Unit 11, section 5; field mobility, not lagged, at Unit 13, below.)
- **Auger (the Unit 5 question): not needed.** Measured with a temporary local patch adding the legacy Auger term (removed
  afterwards): J(0.5 V) on the gate fixture goes from 1.280076828e-2 to 1.280077381e-2 A/cm², 4.3e-7 relative.
- **Pivot ratio on reverse bias (the 6.10 gate): not flagged.** The smallest pivot ratio over −0.5, −2 and −8 V is 2.1e-3,
  against the 1e-11 threshold, so the default check stays on.
- **Finding, FD-Jacobian gate:** normalizing each column by its largest entry hides small terms. Dropping dR/dn from the
  Jacobian still passes the gate, because in a density column the SG coefficients (about D/h²) dwarf it. Unit 9 checks the
  recombination part separately (J(srh) − J(no srh) against FD of F(srh) − F(no srh), at a uniform state where every flux
  vanishes) and checks the 1D rows against the legacy formulas written out by hand on an asymmetric diode.
- **Finding, current continuity:** the total current is the same on every edge to 7.3e-8 (legacy gate 1e-6). The electron
  current alone, with SRH off, varies by up to 4.9e-6 along the device. That is rounding, not convergence: in the neutral
  n region the electron flux is the difference of one-sided terms 2.7e9 times larger.

**As built (Unit 13, field-dependent mobility; owner request, roadmap item 13):**
- `SemiconductorParameters` gains `electron_saturation` and `hole_saturation`, `CanaliParameters{v_sat_cm_s, beta}`,
  with the legacy silicon values (1.07e7 cm/s, β = 2; 8.37e6 cm/s, β = 1), temperature independent as in the legacy.
  Validation: v_sat > 0 and β ≥ 1.
  - OLD: the legacy required β > 0.
  - NEW: β ≥ 1.
  - REASON: below 1 the derivative dμ/dE is infinite at E = 0, and the Jacobian needs it. The legacy's own values are 1
    and 2.
- `physics/field_mobility.hpp`: `canali_mobility(mu0, E, CanaliParameters)` returns the legacy μ0/[1 +
  (μ0E/v_sat)^β]^(1/β) and its exact derivative in E (the right-hand one at E = 0: 0 for β > 1, −μ0²/v_sat for β = 1).
- `PhysicsModels::field_mobility` (off by default, as in the legacy), in the drift-diffusion assembler only. The run
  record lists it (not in the quasi-static sweep, which has no transport).
- OLD / NEW / REASON, the field-mobility coupling:
  - OLD (legacy `Device1D`, `field_mobility`): per edge |E| from ψ, averaged to the nodes, Canali applied per node, then
    the harmonic mean on the edges. The mobility was lagged: recomputed from the iterate before each Newton step, with
    no Jacobian term. Legacy `Device2D/3D` refused the model.
  - NEW: an edge-local model (section 5, item 4). Each edge's low-field mobility (the harmonic mean, as before) is
    scaled by the Canali factor of the edge's own field E = V_T|ψ_b − ψ_a|/length, the field component along the edge
    and hence parallel to the edge's current. dE/dψ enters the Jacobian, which stays inside the edge pattern, so Newton
    stays quadratic. It works unchanged on the mesh graph in 1D, 2D and 3D.
  - REASON: a lagged mobility costs the quadratic convergence and is not checked by the FD-Jacobian gate. The node
    average mixes the fields of edges in different directions on a 2D/3D graph. On a uniform field the two forms agree.
  - The driving field stays the electrostatic one, as in the legacy. Using the quasi-Fermi gradient instead was tried
    and rejected: with it, Newton on a 1e19/1e17 diode failed at the first forward and reverse step, where the
    electrostatic form converges. The minority quasi-Fermi potentials (ln of densities near 1e-14) make the edge factors
    erratic during the iteration.
- **Finding, damping with field mobility in 2D:** on the legacy MOSFET at V_G = 1 V, the first 50 mV drain step diverges
  under the legacy cap of 5 V_T on the ψ correction (the corrections pass 1e15 within 13 iterations). It converges under
  1 V_T, in 10–24 iterations per point of a 0.1 V sweep. Gate ramps at V_D = 0 converge with the default cap. The
  mechanism was not isolated. The defaults are not changed (they are the legacy ones); a line search or a field-aware
  damping are candidate fixes, when a unit asks for one.
- Measured effect: J(0.5 V) of the legacy 1e17 diode is 0.77% lower with the model on (the Unit 9 gate, with the model
  off, is unchanged). The MOSFET drain current at V_G = 1 V falls to 0.968 of the constant-mobility value at V_D = 0.1 V
  and to 0.735 at 1 V.

**As built (Unit 14, Fermi–Dirac statistics in the assemblers; section 5 for the physics):**
- `PhysicsModels::fermi_dirac` is off by default, like the legacy `fd`. Both assemblers read it, and the run record
  lists it for both equation sets.
- `EquilibriumPoisson` takes n, p and dn/dψ from the selected statistics; its contact values and charge-neutral guess
  are the Fermi–Dirac root. It is the legacy `solve_equilibrium_fd` without the η clamp.
- `DriftDiffusion` uses the legacy ν-factor scheme (M13 plan 3.2bis). δ_n gains ln γ_n,b − ln γ_n,a and δ_p loses
  ln γ_p,b − ln γ_p,a, each node's γ taken from its own density by `fermi_dirac_degeneracy`:
  - Then n_b/n_a = e^δn at equilibrium, so the flux vanishes there.
  - In the continuum limit the flux is μ n ∇φ_n: the generalized Einstein relation is implicit.
  - The Jacobian's density columns gain d flux/dδ times d ln γ/d density.
  - SRH and Auger drive n p towards n_ie² γ_n γ_p, with partials. Auger takes physical densities, so E = Ns² E′
    and dE/dn = Ns dE′/dn′.
  - `state_from_potential`, the contacts and the gate rows go through the same statistics. The gate's intrinsic-level
    offset (6.4) is unchanged, because the gauge is.
- **Boltzmann path bit-identical:** the same probe was built against `main` and against this unit (a scratch test, not
  committed). It hashes every potential, density, current and Newton record of an equilibrium solve and a nine-point
  sweep (0–0.8 V and −2 V) for four configurations: 1e17/1e17 with default models; 1e19/1e18; 1e18/1e16 with field
  mobility; and 1e17/1e17 with every model off. All four hashes are equal.
- Measured gates:
  - FD-Jacobian:
    - Poisson: 7.6e-10 / 6.9e-9 / 9.9e-9 in 1D / 2D / 3D on a 1e20/1e17 diode.
    - Drift-diffusion with every model on: 2.5e-7 / 2.2e-6 / 5.3e-6.
    - The degeneracy part alone (J(FD) − J(Boltzmann) against FD of the residual difference, majority columns):
      1.5e-7.
    - The Fermi–Dirac recombination part alone, at a near-equilibrium uniform 1e20 state where E's partials are
      comparable to p: 2.2e-11.
  - Detailed balance: every edge of the 1e20/1e17 junction, with band-gap narrowing, is within 1.3% of its rounding
    bound at the equilibrium state.
  - Legacy G7(a), uniform 1e20 in 1D and 2D: n = N_D and p = 0.3496, matching the double-double root to 1e-11. That is a
    third of the Boltzmann minority density.
  - Legacy G4(d), 1e20/1e17 without narrowing: V_bi = 1.03688 V, the root pair to 1e-13, and 28.3 mV above
    Boltzmann.
  - Legacy G4(c), generalized mass action at every node: 6e-15.
  - Legacy G6(b), 1e16/1e16: densities deviate by 1.24e-4 = δ (gate 3δ); currents at 0.5 V by 1.1e-4 (gate 20δ).
  - p+ 1e20 / n 1e17 forward sweep, all models: the electron current injected into the degenerate p+ side falls by its
    hole degeneracy factor γ_p = 0.3350 (measured 0.33538–0.33545 at 0.2–0.7 V). The hole current into the n side is
    unchanged to 7e-4, within that side's own δ = 1.2e-3. The diode current falls 1.7–2.4%; Newton takes 5–6
    iterations per point.
  - Legacy G7(d), the quasi-static MOS-C at N_A = 1e18 and 5 nm: C_max falls from 0.981 C_ox to 0.960 C_ox, −2.1%
    (legacy band 2–30%, so near its lower edge).
- **Finding, the zero-bias drift-diffusion step:** from the Fermi–Dirac equilibrium, the zero-bias solve takes one
  Newton step of 1e-10 (relative) and stops.
  - Cause: the equilibrium potential leaves a few ulp of charge per node, since ψ ≈ 22 resolves e^ψ only to 22 ε.
  - The minority electrons of the 1e20 region absorb that step at up to 2e-11 relative. That is solver accuracy, not
    the scheme, which is why detailed balance is gated at the equilibrium state itself.
- **Finding, test design:**
  - Relative-step differences cannot resolve the minority-density columns: rows that also carry majority fluxes of
    order 1 change by less than their rounding (the Unit 13 finding). The degeneracy-part check therefore uses the
    majority columns, and the full gate covers the rest with its absolute step.
  - Neither the full gate nor the degeneracy-part check sees the equilibrium product's partials (the Unit 9 finding),
    hence the separate near-equilibrium recombination check.
  - A mutation that dropped those partials survived until that check was added; it also exposed a physics test that
    skipped its comparison based on the analytic partial under test.
- Mutation checks: each of the nine below fails at least one test.
  - Dropping the electron density chain of the degeneracy term.
  - Dropping ln γ from δ_n.
  - The wrong sign of the hole degeneracy term.
  - A Boltzmann charge derivative in the Fermi–Dirac Poisson Jacobian.
  - The equilibrium product without its partials.
  - The degeneracy derivative without its 1 + d ln γ factor.
  - Boltzmann contacts under Fermi–Dirac.
  - The table's curvature dropped.
  - Sommerfeld cut to two terms.

**As built (Unit 15, heterojunctions in the assemblers; 6.3 for the model):**
- `make_scaled_device` no longer rejects heterojunctions. It adds the band shift per node, the harmonic-mean edge
  permittivity, an interface flag per edge, and the shift in each gate node's offset.
- `EquilibriumPoisson` and `DriftDiffusion` evaluate the statistics at ψ + s, and set contacts and the neutral guess
  to η₀ − s. The SG driving terms are δ_n = Δψ + Δs + Δln n_ie (+ Δln γ_n) and δ_p = Δψ + Δs − Δln n_ie
  (− Δln γ_p).
- `PhysicsModels::thermionic_emission` is off by default and applies to drift-diffusion only. On an interface edge
  the fluxes are those of `thermionic_flux.hpp` (legacy M33-S2):
  - Jn = K(n₂g₂ − n₁g₁), with g₁ = min(1, e^u), g₂ = (Nc₁/Nc₂) min(1, e^−u), u = δ_n − ln(Nc₂/Nc₁); holes mirror
    this.
  - K is the harmonic mean of the ends' emission velocities times the scaled interface area.
  - Detailed balance holds exactly for either step sign, and with Fermi–Dirac too, because δ carries Δln γ.
  - The run record lists the switch for drift-diffusion.
- `DriftDiffusion::create` refuses field mobility on a device with an interface edge.
- **Newton measure floor (changes the Unit 9 criterion):**
  - OLD (Unit 9): max(|dψ|, |dn|/n, |dp|/p).
  - NEW: each density is measured against max(n, 10⁻²⁰ × the largest density of the state).
  - REASON, measured:
    - A GaAs/AlGaAs junction at 300 K has minority electrons of 2e-11 cm⁻³ in the AlGaAs, 2e-30 of the largest
      density. Newton's residual converged (1e-13) while |dn|/n wandered between 0.01 and 0.1 for 100 iterations,
      with every model combination, plain Boltzmann included.
    - The linear solve resolves a density correction only to about ε max|dx|, and near convergence max|dx| ≈
      ε n_max. So densities below about 5e-24 n_max cannot reach 1e-8 relative to themselves.
    - With the floor, all five combinations converge through 0.6 V forward in 1–21 iterations per point.
    - Silicon at 300 K stays near 1e-14 of its largest density, above the floor, so its iterates are unchanged
      (6.3, bit-identity).
- Measured gates:
  - FD-Jacobian on a Si / Si(χ + 0.3, ε_r + 1.3, E_g0 + 0.1) p-n junction, every column, in 1D / 2D / 3D: 1.2e-9 /
    3.3e-9 / 1.8e-9, also with thermionic emission, and 1.9e-9 / 2.5e-9 / 4.9e-9 with Fermi–Dirac as well.
  - The same junction under Poisson alone: 1.9e-9.
  - The thermionic part alone (J(TE) − J(SG) against FD of the residual difference): 2.0e-9.
  - The thermionic edge current equals hmean(v) L_D/D0 × (g₂ − g₁) to 1e-13.
  - The 1D Poisson row across a χ and ε step, written out, to 1e-12.
  - Contacts and the neutral guess move by exactly the step, while the carriers at the guess equal the
    homojunction's.
- **Thermionic emission, measured:**
  - On the legacy isotype fixture (n-Si / n-Si(χ), 1e17, 0.1 V), J(TE)/J(DD) is 1, 0.192 and 0.034 for steps of 0,
    0.15 and 0.30 eV. The legacy S2 gates hold: emission limits the current, and the limit deepens with the step.
  - At no step the two materials are one, so there is no interface and the ratio is exactly 1.
- Mutation checks: each of the ten below fails at least one test.
  - The band-shift sign flipped in Poisson.
  - Drift-diffusion contacts without −s.
  - The SG driving term without Δs.
  - An arithmetic instead of harmonic edge permittivity.
  - The thermionic g₂ without its Nc ratio.
  - The thermionic slope of g₁ dropped.
  - The gate offset without s.
  - No density floor in the Newton measure.
  - The emission velocity with (1/N)^(1/3).
  - The field-mobility refusal removed.

**As built (Unit 15b, insulators in the assemblers; 6.4 for the device data, section 5 for the models):**
- An insulator node has no carriers. In `DriftDiffusion` its continuity rows are F = n and F = p (identity rows, n = p
  = 0 held exactly, owner's constraint) and its Poisson row the box row with no charge; in `EquilibriumPoisson` the box
  row with no charge. An edge with an insulator end carries Poisson flux only (`ScaledEdge::carriers`), so no carrier
  crosses a semiconductor-insulator edge: its edge currents are 0 and no semiconductor row reads an insulator density.
  The edge permittivity is the harmonic mean, as at a heterointerface; the interface lies at the edge's midpoint and
  each control volume is of one material (`mesh::straddle_interface`), so no mesh change was needed.
- An electrode node's Poisson row is Dirichlet, ψ − ψ_E, ψ_E = V/V_T + (depth of the reference material − φ_m)/V_T
  (the vacuum level is −ψ V_T + depth). It is the lumped gate's ψ_G with the oxide meshed. The electrode's charge is
  the displacement flux leaving its nodes along the edges to other nodes, reported in `gate_charge` with the gates'.
- `assemble/interface_edges.hpp` (`InterfaceEdges`, shared by both assemblers as `GateNodes`): each mesh edge joining
  the insulator and semiconductor regions of a declared interface with charge, traps or recombination is two half-edges
  in series (g_i = 2 et_i c, g_s = 2 et_s c), and the interface potential ψ_I between them obeys Gauss's law on the
  edge's interface patch (area A, a = A/L_D^(D−1)): g_i(ψ_I − ψ_i) + g_s(ψ_I − ψ_s) = a/(Ns L_D) (Q_f + Σ N_k q_k). The
  insulator row takes g_i(ψ_I − ψ_i) and the semiconductor row g_s(ψ_I − ψ_s) in place of the edge's flux (with no
  charge this is the harmonic-mean flux); the semiconductor's continuity rows take ∓ a Ns/(R0 L_D)(Σ N_k r_k + r_s). In
  `EquilibriumPoisson` the occupancy is the Fermi function of τ − (ψ_I + s); in `DriftDiffusion` the carriers keep their
  quasi-Fermi levels across the semiconductor half-cell (Boltzmann: n_I = n_s e^(ψ_I − ψ_s), p_I = p_s e^(ψ_s − ψ_I);
  Fermi–Dirac through the node's reduced energy), and the occupancy is the SRH one at (n_I, p_I). Q falls as ψ_I rises
  and lies between the fixed charge with every trap charged one way or the other, so ψ_I is the one root of a monotone
  equation in a known bracket, found by safeguarded Newton to rounding on each evaluation. ψ_I is eliminated (the global
  unknowns are unchanged); its partials in the edge's end unknowns follow from the local equation (implicit function),
  so the Jacobian is exact. In drift-diffusion the insulator node's Poisson row then reads the semiconductor node's n
  and p: the pattern gains those two entries on interface edges only. A Dirichlet end (electrode, ohmic contact) takes
  no terms; an electrode at an interface edge's end has the half-edge flux as its charge.
- OLD / NEW / REASON, where the interface terms act (within Unit 15b, owner's request after the first commit `daf4de7`):
  - OLD: the fixed charge and traps acted at the first semiconductor node, h/2 from the interface, at its own n, p and ψ.
  - NEW: at the interface potential ψ_I and the interface densities, per interface edge.
  - REASON: the node placement was first order in h, about q D_it E_s h/2 in the trapped charge and (h/2)/ε_si in the
    fixed charge's shift, while the rest of the MOS solution is second order. Measured with D_it = 2e12 against the
    exact solution: 3.8e-4 V (1200 nodes) halving with h, now 1.77e-5 V falling by 4.04–4.08 per halving.
- Newton: an insulator node's densities are neither measured nor updated (they stay 0).
- The reference material (scaling, band shift) is the lowest semiconductor node's (`Device::reference_node`): node 0
  when there is no insulator, so nothing changes for existing devices.
- Band diagram: NaN on insulator nodes (the model has no insulator bands).
- Gates (all measured):
  - FD Jacobian in 1D, 2D and 3D, Boltzmann and Fermi–Dirac, electrode biased, fixed charge, two trap levels, a trap
    band and surface recombination: at most 1.7e-7 (Poisson) and 1.2e-7 (drift-diffusion); the interface part on its
    own (difference of the Jacobians with and without the terms) at most 2.0e-8.
  - On an equilibrium state the drift-diffusion interface terms are the equilibrium ones: trapped charges equal, Poisson
    rows equal to rounding, continuity rows at most 1.9e-14, in 1D/2D/3D under either statistics.
  - A mid-gap trap with N σ v = s (N small, so its charge does not move ψ_I) gives the velocity form's continuity rows
    exactly (0 difference measured).
  - Meshed MOS-C (legacy fixture: N_A = 1e17, 5 nm SiO₂, n+ poly) against the exact first-integral solution, gate charge
    over −2 to 2 V: second order, 5.0e-4, 1.24e-4, 3.07e-5, 7.6e-6 V for 300 to 2400 silicon nodes; the lumped oxide
    6.6e-4 to 1.08e-5; meshed against lumped 1.16e-3 to 1.8e-5.
  - Fixed charge: the flat-band shift equals −q Q_f/C_ox to 6e-13 (Q_f = 5e11 and −1e12 cm⁻²); the curve's error
    2.4e-5 and 3.5e-5 V (it was 9.4e-5 and 2.1e-4 V with Q_f at the node).
  - Uniform D_it = 2e12 cm⁻² eV⁻¹ neutral at flat band: against the exact solution 2.94e-4, 7.20e-5, 1.77e-5, 4.39e-6 V
    for 300 to 2400 nodes (second order, ratio 4.04–4.08); the trapped charge within 1.1e-12 C/cm² of the exact Fermi
    integral; the legacy M14 stretch-out (the ported legacy solve with its D_it term) within 0.17 mV of surface
    potential where the surface Fermi level is mid-gap, against 236 mV without traps.
  - Gauss's law with electrode, fixed charge and traps (bound 1e-9 relative), quasi-static and drift-diffusion, also with
    a one-cell oxide whose electrode is the interface edge's end; y-uniform 2D and 3D reproduce 1D (bound 1e-10);
    drift-diffusion equals the quasi-static state below threshold; a metal electrode moves the curve rigidly by φ_m − χ.
  - Surface recombination: a 2D p+n diode under oxide with s = 0, 1e3 and 3e3 cm/s against the analytic current (lowest
    transverse mode, k tan(k w) = s/D) within 8.3e-4 (2.7e-4 at s = 0).
  - MOSFET (legacy fixture, `[.mosfet]`): meshed oxide against lumped, thresholds 0.21 mV apart, currents from V_G =
    −0.4 V up within 0.58%.
  - Without interface charge, traps or recombination nothing changed: devices without insulators hash identically to
    `main` (seven runs), meshed-oxide devices without interface terms identically to `daf4de7` (1D and 2D, quasi-static
    and drift-diffusion).
  - Cost (Release, best of three; run-to-run noise on this machine is 10–20%): with traps, a 1D quasi-static sweep of 81
    points 0.067 → 0.077–0.083 s, 1D drift-diffusion 16 points 0.151 → 0.159–0.180 s, 2D (8 columns) quasi-static 21
    points 0.86 → 0.88–1.03 s, 2D drift-diffusion 7 points 3.81 → 4.49–4.66 s; Newton iterations 350 → 350, 116 → 114,
    121 → 121, 65 → 68. The sparse factorization still dominates.
- Known limits:
  - Trap occupancy is steady state in a bias solve; the transient run follows its dynamics (Unit 21, below).
  - A coarse semiconductor half-cell at the interface makes the interface densities steep in ψ_I (n_I = n_s e^(ψ_I − ψ_s)):
    with a one-cell 5 nm oxide (a 5 nm half-cell) in accumulation, the drift-diffusion Jacobian's pivot ratio falls to
    1.2e-10 (6.9e-5 with the terms at the node), near the default singularity check of 1e-11; on the legacy mesh
    (0.0125 nm half-cell) it is 1.5e-5. Accuracy needs a fine interface mesh anyway.
  - Not in 15b (owner's exclusions): tunnelling through insulators, poly-gate depletion, bare-surface recombination
    velocity, per-cell regions in the mesh.
- Mutation checks, each caught (26, after the interface-potential change): the donor charge as occupied, the trap
  charge's n partial, the trap rate's p partial, p for p1 in the occupancy, the half-edge conductance without its
  factor 2, the interface area halved, carrier flux across semiconductor-insulator edges, the electrode potential's
  sign, the electrode charge's sign, the charge of an electrode at an interface edge's end (equilibrium and
  drift-diffusion), the fixed charge missing in drift-diffusion, the band quadrature weight, semiconductor parts joined
  through oxide in the topology check, insulator doping unchecked, the recombination weight without Ns, the thermal
  velocity ignored (missed at first: the trap-against-velocity test compared rows on their own scale, and now compares
  the recombination term on its), the run record without the electron thermal velocity (missed in the first commit; the
  run-identity test was extended), a charge on insulator rows, the occupancy's sign of τ − η, ψ_I's implicit
  derivative dropped, its denominator without dQ/dψ_I, the interface electron density shifted the wrong way, the local
  solve stopped after one step, an interface edge also taking its own flux, the insulator row without its n column.

**As built (Unit 21, transient drift-diffusion; owner request, scope approved by the owner; legacy `transient.py`,
`transient2d.py`, `transient3d.py`):**
- **Time steps in the assembler** (`DriftDiffusion::TimeStep`, `evaluate`/`residual` with a step). A BDF step from
  earlier states to t_new solves the steady rows plus a storage term on each semiconductor node off the ohmic contacts:
  electrons − V_i r (S_n − c_n), holes + V_i r (S_p − c_p), r = 1/(β h) with h in units of t₀ = Ns/R0 = L_D²/D0 (the
  time scale of the scaled rates, the legacy `_time_scale`), c the step's combination of the earlier storages. Poisson,
  contact, electrode and insulator rows have no storage. Every steady model carries over: SG and thermionic fluxes,
  field mobility, Fermi–Dirac, band-gap narrowing, lumped gates, meshed insulators.
- **What a node stores.** S_n = n and S_p = p; with incomplete ionization S_n = n − N_D⁺ and S_p = p − N_A⁻, the
  carriers bound to the dopants counted with the free ones. Ionization is instantaneous in the model, so storing n
  alone would create or destroy charge whenever N_D⁺ moves; with S the charge balance is exact (measured: the total
  currents sum to 1e-11 of the largest with the model on, and the model changes the current).
- **Interface trap dynamics** (the 15b exclusion). Per level, df/dt = occ − f D (occ = c_n n_I + c_p p1,
  D = c_n(n_I + n1) + c_p(p_I + p1)); a BDF step f − c = β h (occ − f D) is linear in f, so
  f = (c + k occ)/(1 + k D), k = β h Ns, is eliminated in closed form inside the per-edge ψ_I solve: the global
  unknowns stay as they are and the Jacobian stays exact. f is a weighted mean of c and the steady occupancy occ/D, so
  it lies in [min(c, 0), max(c, 1)] and the trapped charge within the bounds of those, which keep the local solve
  bracketed; as k grows it is the 15b steady state. The electron row takes the net electron capture
  c_n(n_I(1 − f) − n1 f) and the hole row the net hole capture c_p(p_I f − p1(1 − f)); they differ by N df/dt. The
  history of each (interface edge, level) is a trap slot (`InterfaceEdges::slot_offset`).
- **Contact charges** (`DriftDiffusion::contact_charges`): the displacement flux leaving each contact's nodes along the
  edges to nodes outside it (an electrode as 15b, a gate as 12, now also an ohmic contact). Gauss's law makes the
  contact charges balance the charge inside the device (carriers, dopants, fixed and trapped interface charge); the
  residuals of the Poisson rows are exactly that balance (assemble test, 1e-12).
- **Conduction current** of a contact (`conduction_currents`): the steady `terminal_currents` plus, on an interface edge
  whose semiconductor node is on an ohmic contact, the current that charges its traps from the contact (rate_p − rate).
- **Integrators** (`solve/transient.hpp`): backward Euler (the legacy's) and variable-step BDF2, the default:
  y_{n+1} − ((1+ω)² y_n − ω² y_{n−1})/(1+2ω) = h (1+ω)/(1+2ω) F(y_{n+1}), ω = h_n/h_{n−1}; second order, L-stable, one
  Newton solve per step. The run starts, and restarts after every waveform breakpoint, with two backward-Euler steps (the
  second with an error estimate), then BDF2. TR-BDF2 was considered and not used: its trapezoidal stage has an explicit
  half that rings on stiff modes (dielectric relaxation is about 1e-13 s; fast traps likewise), which can take densities
  negative or occupancies far outside [0, 1] within a step.
- **Step control.** Milne's device: the local error is C/(P − C) times the difference between the solution and the
  polynomial through the earlier states (linear for backward Euler, C = −h²/2; quadratic for BDF2,
  C = −(1+ω)² h³/(6ω(1+2ω))), measured as |e_ψ| (units of kT/q), |e_n|/(n + n_ref), |e_p|/(p + p_ref) and |e_f| on trap
  occupancies, against rtol (default 1e-3; n_ref 1e10 cm⁻³). A step whose estimate exceeds rtol is retried at
  h (0.9/ratio)^(1/(order+1)) (at least 0.2 h); an accepted one sets the next h by the same rule within [0.2 h, 2 h]
  (2 is below BDF2's zero-stability limit 1 + √2). A step whose Newton solve fails is retried at h/4. Below dt_min the
  run stops with non_convergence and keeps its steps. Steps land exactly on waveform breakpoints, output times and
  t_end; the first step after a start or a breakpoint is at most dt_initial and has no estimate. Fixed steps
  (`adaptive = false`) take dt_initial throughout.
  - OLD / NEW / REASON: OLD, the legacy grew the step by 1.5 after a Newton solve of few iterations and halved it on
    failure; NEW, error-controlled steps; REASON, the number of Newton iterations says nothing about the time error.
- **Terminal currents.** Total = conduction + displacement, the displacement current being the step's own BDF
  difference of the contact charge, (Q_c − c_Q)/(β h). Every quantity stored (carriers, bound carriers, trapped and
  contact charge) is differenced by the same formula, so the total currents of all contacts sum to zero to the solve's
  tolerance, and under backward Euler Σ h I_disp telescopes to the change of each contact's charge.
  - OLD / NEW / REASON: OLD, the legacy reported Jn + Jp on the contact edge only; NEW, conduction plus displacement
    current; REASON, the conduction current alone is not conserved in a transient (a gate carries only displacement
    current).
- **Waveforms** (`solve/waveform.hpp`): piecewise linear (two corners at one time are a jump; the waveform is
  right-continuous, and a step ending on the jump uses the left value), with the legacy step, ramp and pulse built on
  it (a pulse may have rise and fall times), and sine (SPICE SIN, with delay and phase). Corners and the sine's delay
  are breakpoints. Every contact, gate and electrode included, takes one.
- **Starting state:** the steady state at the waveforms' values at t = 0 (left side), from thermal equilibrium or a
  given guess; the traps start at their steady occupancy, so the initial state is consistent.
- Gates (all measured):
  - FD Jacobian of the time-step system (steps of 1 ps and 1 ns, histories off the state, trap histories in
    [−0.05, 1.05]), 1D/2D/3D, Boltzmann and Fermi–Dirac, with incomplete ionization: at most 1.7e-7; the trap part on
    its own at most 3.5e-7 (difference step 1e-6: at 1 ps the house step's rounding shows, 3e-6, falling as the step
    grows, so it is rounding, not the Jacobian).
  - A step of 1e12 s gives the steady rows and occupancies (difference 0 and 2.2e-16); the capture imbalance of the two
    rows equals r ΔQ_trap to 1e-6 (rounding).
  - Constant bias from steady state: the current stays the steady one to 1.9e-15, no displacement current, 22 steps
    from 1 ps to 1 µs, each at most twice the one before. A diode stepped to 0.5 V ends at sweep_bias's state
    (bounds: current 1e-8, potential 1e-9 V, densities 1e-7; the current agrees to the eleven digits printed).
  - Conservation: a 2D MOS structure with an electrode, two ohmic contacts (one on an interface edge), fixed charge,
    a trap level, a trap band and surface recombination under a gate ramp and a pulse on a contact: the total currents
    sum to 3.1e-10 (backward Euler) and 2.3e-10 (BDF2) of the largest current; under backward Euler Σ h I_disp equals
    each contact's charge change to rounding. The diode turn-on: 4.1e-8. Traps on an ohmic node (a 1D oxide whose one
    silicon node is the contact): under backward Euler the contact's conduction current integrates to the trapped
    charge's change within 1e-9, and the currents sum to 3.8e-12.
  - Order (fixed steps, turn-on ramp, against BDF2 at 5120 steps): backward Euler error ratios 1.92–1.99 per halving,
    BDF2 3.33, 3.60, 3.78, 3.90 (its two backward-Euler starting steps fade from the ratio).
  - Error control: over a trapezoid with a jump, the charge error falls from 4.1e-3 to 9.9e-4 between rtol 1e-3 and
    1e-4 and the step count grows 2.0 times (10^(1/3) = 2.15); the jump's two sides are steps' ends and the integrator
    restarts there.
  - MOS-C RC response (10 nm oxide, 100 µm of 1e16 p-silicon, accumulated, 1 mV step): the gate charge relaxes with
    τ = R(C + C_g), R = L/(q μ_p N_A), C the quasi-static capacitance, C_g = ε_si/L: 0.092% (meshed oxide) and 0.093%
    (lumped gate) short, the local rate constant to 1e-4 over 0.05–3 τ.
  - Dielectric relaxation (100 µm oxide over 10 µm of 1e16 silicon, τ 1.03 times ε/(q μ_p N_A) = 1.59 ps): 0.34% short.
  - Trap emission: an acceptor level 0.3 eV below midgap (1e9 cm⁻²) after a gate step to weak inversion fills at
    B = c_p(p_I + p1) + c_n(n_I + n1) within 3.2e-4; its charge ends at the steady value to 2.2e-8.
  - The legacy diode turn-off (its p+n fixture, fixed steps of t_t/100), against a C++ port of the legacy 1D diode and
    backward-Euler loop (`tests/solve/legacy_turnoff.hpp`: residual, Jacobian, merit line search, clamps and
    convergence measure as in `device1d.cpp` and `transient.py`), computed in the test: the anode conduction current
    agrees to 3.7e-5 at worst (where it has fallen to 1.7e-4 of the forward current; both Newtons stop at 1e-8 of the
    densities, at different iterates). Legacy finding: near equilibrium the legacy loop's merit stops decreasing at
    rounding level, its line search shrinks λ to 0, and a step with λ = 0 is reported as converged, so the current
    freezes though the diode relaxes to equilibrium at 0 V. The step where it starts depends on rounding: the legacy
    run froze from step 184 (−1.4174e-6 A/cm²), the port from step 190 (−1.2497e-6 A/cm², λ collapsing from 186).
    NiTCAD keeps decaying (1.6e-14 A/cm² at 3 t_t). (Until the no-Python cleanup the reference was the legacy run's
    own output, generated with Python; replaced by the port, which reproduces it to the same 3.7e-5.)
  - y-uniform 2D and 3D reproduce the 1D transient to 2.3e-13; the meshed-oxide MOSFET (`[.mosfet]`, 45 × 25) after a
    gate step 0 → 1 V at V_DS = 0.1 V reaches the Id–Vg sweep's drain current within 1e-6, currents summing to 1.3e-12.
  - Steady paths unchanged: devices without insulators, meshed oxides without interface terms and meshed oxides with
    fixed charge and a D_it band (1D and 2D, quasi-static and drift-diffusion) hash identically to `main`, run digests
    included.
  - Cost: the steady paths are unchanged (a null-pointer test per node). A step costs one Newton solve under backward
    Euler and BDF2 alike. The 1D runs of the tests take 22 to 2948 steps; the 2D MOS structure 795 (backward Euler)
    and 331 (BDF2) steps, 4.5 s for both; the 45 × 25 MOSFET gate step 146 steps, about 50 s with its Id–Vg sweep
    (Release). The five slowest transient tests (81–280 s each in Debug, 16 s together in Release) carry the hidden
    tag `[.transient]` and run in Release only (ctest `solve_transient`), as the MOSFET gates do.
- Known limits:
  - The first step after a start or breakpoint has no error estimate; it is taken at dt_initial (default t_end/1e6),
    which the caller should keep small after a jump.
  - BDF2's history combination may leave a trap occupancy slightly outside [0, 1] (2.1e-8 measured); the bounds of the
    local solve allow for it.
  - Not in Unit 21 (owner's exclusions): AC small-signal (22), circuits and mixed mode, optical or external generation,
    dopant ionization dynamics, bulk trap dynamics, thermal transients (23), tunnelling, transient runs of the
    quasi-static equations.
- Mutation checks, each caught (27): the storage term's sign, its Jacobian, the bound donor electrons not stored, the
  trap history ignored, the occupancy's n partial, the hole capture without p1, the hole row taking the electron
  capture, the trap bounds without the history (missed at first: a random history never takes the whole interface
  charge out of the [0, 1] bounds; a test with every history at 1.2 and −0.2 was added), the trap weight without Ns,
  BDF2's β, its history sign, BDF2 never used, the displacement current's sign, the displacement current differenced by
  backward Euler under BDF2, the charge sign of an ohmic node on an interface edge, the ohmic contacts' charge left out,
  the traps' charging current at an ohmic node dropped (missed at first: in the 2D structure it is below the sum's
  bound; the ohmic-node test was added), backward Euler's error constant, BDF2's predictor on two points, the density
  error not relative, no restart at breakpoints, no landing on output times, the steady trap occupancy stored for the
  step's, the right side of a jump as a step's end bias, the waveform's exact left value at a jump (missed at first:
  the test's corner values interpolate exactly; one that rounds was added), the run record without the waveforms, the
  step growth unlimited (missed at first: the constant-bias test bounded the step count from above only; it now checks
  each step's growth).

**As built (Unit 22, AC small-signal analysis; owner request, scope approved by the owner; legacy `ac.py`, `ac2d.py`,
`ac3d.py`):**
- **The system.** About a steady state x₀, a perturbation δV e^(st) of the biases gives
  (J + sC + T(s)) δx = −∂F/∂V δV (`DriftDiffusion::small_signal_matrix`, `bias_derivative`), s in units of 1/t₀
  (s = iωt₀). J is the steady Jacobian with every steady model; C the storage term's Jacobian (electron row −V_i dS_n/dn,
  hole row +V_i dS_p/dp, the dopant-bound carriers included under incomplete ionization); T(s) the interface traps'
  terms with their occupancy's dynamics, replacing the steady ones. The matrix has J's pattern. Backward Euler is exact
  for e^(st) when h = 1/s, so at a real s the matrix is Unit 21's step Jacobian with rate s from the history x₀ and its
  steady occupancies: the check that pins it, the matrix being rational in s.
- **Traps in the frequency domain** (`InterfaceEdges::small_signal`). Each level's occupancy obeys
  (s/N_s + D) δf = δocc − f δD (Unit 21's step with weight N_s/s and history f), so its partials are complex; ψ_I is
  still eliminated per edge by the implicit-function rule, now in complex arithmetic. The global unknowns are unchanged.
  At s = 0 the partials are the steady ones.
- **Forcing.** ∂F/∂V_j per volt: −1/V_T on the Dirichlet ψ rows of an ohmic contact or electrode (an ohmic node's
  densities do not depend on the bias), +G_i/V_T on a lumped gate's Poisson rows.
- **Currents** (`small_signal_currents`). The total current of a contact is its conduction current plus s times its
  charge, Unit 21's `conduction_currents` and `contact_charges` linearized exactly into sparse rows; a lumped gate's
  charge also depends on its own bias directly (the row's `bias` term). Y_ij = δI_i/δV_j with every other contact held,
  in S/cm^(3−D).
  - OLD / NEW / REASON: OLD, the legacy read the particle current only, through a central finite difference of the edge
    current (and its own reciprocity check missed by 1.2% at 1e10 Hz for want of the displacement current); NEW, the
    displacement current is included and the partials are exact; REASON, conservation and gauge invariance then hold
    (every column and row of Y sums to zero).
- **Resolution.** The currents of all contacts sum to the residual the linear solve leaves in the continuity rows and,
  times s, in the Poisson rows (Gauss). Each frequency and driven contact reports that sum (its moduli) plus 8ε times
  the terms that cancel in each current, as `SmallSignalPoint::resolution` (as `BiasPoint::terminal_current_resolution`
  for DC currents). An admittance far below it is not resolved by the (ψ, n, p) state. The DC conductances of a reverse
  biased junction or a gate at f = 0 sit there; the conservation and reciprocity checks are judged against it.
- **Runs** (`solve/small_signal.hpp`). `solve_small_signal(device, points, options)` solves the operating points as
  `sweep_bias`, then at each frequency builds the matrix, factorizes it once (the pattern is analyzed once per run) and
  solves one right-hand side per contact. With `Equations::equilibrium_poisson` the operating point is the quasi-static
  one (the carriers in equilibrium at its potential) and the small-signal system is still drift-diffusion: a MOS
  capacitor in inversion, which drift-diffusion DC cannot reach (Unit 12), gets its high-frequency response. The run
  record hashes the transport settings even then (the small-signal system reads them) and the frequencies. Fields
  (δψ, δn, δp per volt) are kept at the requested frequencies.
- Gates (all measured):
  - Assembler, against Unit 21 and differences, 1D/2D/3D, Boltzmann and Fermi–Dirac, incomplete ionization, field
    mobility, traps, a lumped gate, an electrode (also on a one-cell oxide) and an ohmic contact on an interface edge: at
    s = 0 the matrix is the steady Jacobian (9.8e-16 of the column scale); at a real s, the backward-Euler step's
    Jacobian (1.6e-15; the trap part on its own 2.1e-13); holomorphic in s (Cauchy–Riemann, 1.7e-8 with differences);
    ∂F/∂V against differences of the residual (3.2e-14); the current rows against differences of the step's total
    current, unknowns and bias (2.6e-8).
  - Complex solver: see 6.10.
  - Conservation: the 2D MOS structure with traps, an electrode and two ohmic contacts (one on an interface edge), biased
    and in equilibrium, f = 0 to 1e13 Hz: every column sum within its resolution (at most 0.43 of it), every row sum
    likewise; where the displacement current dominates the sums vanish to 3e-15 of the entries. Reciprocity in
    equilibrium within the resolution (0.06 of it); biased, it fails by up to 114 times the resolution (not reciprocal).
  - Low frequency: Y(0) is the derivative of the DC current (fourth-order differences: 4.1e-8 at 0.5 V, 2.6e-10 at
    0.7 V; below about 0.3 V the DC current itself is resolved only to 1e-4 of its derivative). The MOSFET (`[.mosfet]`,
    the legacy fixture at V_G = 1 V, V_DS = 0.05 V): g_m to 6.9e-10, g_ds to 1.0e-11, C_gg to 8.7e-13, Y_gd = 0 (not
    reciprocal), columns within 0.061 of their resolution.
  - MOS capacitor RC (Unit 21's fixture, meshed and lumped): Y = 1/(1/(iωC) + R/(1 + iωRC_g)) from ωτ = 1e-4 to 100
    within 6.7e-4; at ωτ = 1e-4, Im Y/ω is the quasi-static C to 6e-9. Dielectric relaxation behind a thick oxide:
    1.3e-4.
  - Inversion (quasi-static operating point, 1D lumped MOS-C at 1.5 V): at 1 MHz C is the frozen-minority capacitance
    (holes following, electrons conserved with a uniform quasi-Fermi level, solved in the test on the same mesh) to
    3.1e-9. A 2D gated diode (an n+ source beside the gate) gives the quasi-static dQ/dV from 10 Hz to 100 kHz in
    accumulation, depletion and inversion, to below 1e-6.
  - Junction: an abrupt p+n (1e19/1e16) at −2 V within 0.88% of the depletion approximation with the 2V_T correction.
    Long diode (1 µs, 300 µm n side, 0.5 V): Re Y/Re Y(0) = Re √(1 + iωτ) from ωτ = 0.01 to 3 within 3.2e-3.
  - Traps (conductance method): a single acceptor level near flat band, G_p/ω = C_it ωτ/(1 + ω²τ²) from ωτ = 0.01 to 3
    within 2.5e-3 of the peak (0.09% at the peak), with the analytic τ and C_it = qN_t f(1 − f)/V_T; the capacitance falls
    by C_it to 2.1e-4.
  - Against transient runs: a 1 mV sine through `solve_transient` (eight periods, fixed BDF2 steps), the fundamental of
    the last period converges to Y at second order: the RC case 2.3e-4, 5.8e-5, 1.5e-5 and the trap level at ωτ = 1
    3.1e-4, 7.8e-5, 2.1e-5 at 200, 400, 800 steps per period.
  - y-uniform 2D and 3D diodes reproduce 1D within the runs' resolutions; the fields are 1 V/V on the driven contact and
    0 on the others; cancellation keeps completed points; progress is monotonic; the run record covers the frequencies,
    the operating-point equations and the transport settings.
  - Steady and transient paths bit-identical to `main` (V26).
- Known limits:
  - The low-frequency response of an isolated inversion layer (a MOS capacitor with no minority-carrier contact) is the
    minority current across the depleted region, a tiny difference of large fluxes in the (ψ, n, p) state, and is not
    resolved (|Y| below the reported resolution below about 1 Hz on the test fixture), as the DC current there is not
    (Unit 12). The quasi-static sweep gives the low-frequency C-V; a resolved small-signal one needs a source of minority
    carriers (the gated diode) or quasi-Fermi-potential unknowns.
  - The resolution is a bound, dominated by the conduction terms: a capacitive current below it can still be accurate
    (the gated diode at 10 Hz).
  - Each frequency costs one complex factorization; the numeric factorization is not reused across frequencies.
    Measured (Release, 2D diode, 30,753 unknowns, best of five): a complex factorization 0.48 s against 0.19 s for the
    real Jacobian (2.5 times); building the small-signal matrix 2 ms. The real paths' cost is unchanged.
  - Not in Unit 22 (owner's exclusions): circuits and mixed mode, harmonic balance, noise, large-signal analysis, AC of
    the quasi-static equations alone, f_T / f_max and S/Z/h conversions (Unit 24), thermal (23), tunnelling, bulk-trap
    and dopant dynamics.
- Mutation checks (33, applied by a small C++ string-replacement tool and a shell loop, no Python): 31 caught. Caught:
  the complex finiteness test ignoring the imaginary part, equilibration on the real part, the storage term's sign, its
  dS_p/dp, the trap weight without N_s, a conjugate s, the insulator row of an electrode taking the interface terms
  (missed at first: no fixture had an electrode on an interface edge's end; a one-cell oxide was added to the assembler
  cases), the ohmic and the gate bias derivatives' signs, the conduction into an edge's second contact, the trap current
  at an ohmic node reversed, the interface-edge and the edge displacement signs, the gate charge's bias term, the trap
  occupancy without its dynamics, its hole partial without dp1, the hole capture without its p1 partial, the electron
  capture's n partial, the interface potential's denominator, the interface density without its direct partial, the
  surface recombination left out, the forcing's sign, the frequency without t₀, the admittance without the bias term,
  the resolution without the currents' rounding, Y transposed, the fields without V_T, the run record without the
  frequencies or without the transport settings, the progress frequency, the cancellation check. Not caught: the
  resolution without the Poisson rows' residual (in every fixture that term is below the others, so the bound still
  holds), and the operating point not stamped (equivalent: the reported fields hold the contact values to rounding).

**As built (Unit 19, impact ionization and breakdown-oriented continuation; owner request, scope approved by the owner;
legacy `ionization.py`, `continuation.py` `arc_length_sweep`):**
- **Coefficients** (`physics/impact_ionization.hpp`). van Overstraeten–de Man, α(E) = γA exp(−γB/E) per carrier, with
  a low- and a high-field pair switched at E₀ (holes 4e5 V/cm; electrons one pair), and the temperature factor
  γ = tanh(ħω/2kT₀)/tanh(ħω/2kT), ħω = 0.063 eV, T₀ = 300 K (γ > 1 above 300 K, so α falls with temperature). Per
  region in `SemiconductorParameters::impact_ionization` (silicon set; A = 0 turns a carrier off). α is zero at E = 0
  and where γB/E > 700 (below the smallest double).
- **Generation** (`DriftDiffusion`, `models.impact_ionization`, off by default). At each semiconductor node, the field
  and both current densities are reconstructed as vectors from the node's edges: v = P Σ_k t_k v_k, with t_k the edge
  directions, v_k the edge components and P the pseudo-inverse of Σ t_k t_kᵀ (eigenvalues below 1e-12 of the largest
  dropped, so a 1D or extruded node has no transverse part). Each carrier generates
  G = α(E_∥)|J|²/(m q), E_∥ = |E·J|/m, m = sqrt(|J|² + ε²): the field along the current, the current's magnitude,
  with ε² = (1e-12 A/cm²)² + (ρR)². As |J| → 0, G ≤ α(E_∥)|J|²/(εq) → 0 and E_∥ → 0, so the direction of a vanishing
  current cannot create ionization; R is the node's mean edge current scale and ρ = `models.impact_current_resolution`
  (default 0) an optional floor relative to it. The Jacobian is exact, ε's dependence on R included (FD gate 6.6e-7;
  the generation part on its own, isotropy at 0/30/45°, a field across the current, zero current, γ and ρ partials
  tested on their own). The pattern gains (n-row, p) and (p-row, n) entries only when the model is on.
  - OLD / NEW / REASON: OLD, the legacy took |E| and |J| per edge (1D) or the field magnitude (2D/3D); NEW, the field
    component along the reconstructed current; REASON, owner's choice: the carriers are accelerated along their path,
    and a field across the current (a MOSFET's gate field) must not ionize.
- **Off is bit-identical.** With the model off the assembler, Newton floor, sweep and run record follow the previous
  paths exactly (the 14 probe runs of Unit 22, run digests included, hash identically to `main`); the run record
  lists `models.impact_ionization`, the resolution and the coefficients only when on.
- **Newton with generation.** The update-size density floor is 1e-8 of the largest density with the model on (1e-20
  off; legacy precedent): generation driven by currents below the state's resolution made Newton cycle between
  states. `sweep_bias` with the model on retries a failed point from the stamped state through a generation-free solve
  (the legacy 0.0 stage), not reported to progress.
- **Continuation** (`solve/trace.hpp`, `trace_bias`). Pseudo-arclength in one contact's bias: Euler predictor along the
  unit tangent, Newton on the bordered system [J dF/dλ; cᵀ], regular at a fold. The dense arc row is solved through a
  sparse B₀ (its largest entry only, pivot kept within 0.3 of the largest) and Sherman–Morrison (a dense row cost 50
  times the factorization: 47 s against 1.2 s on the 1D gate). B₀ is regular only where c_k v_k ≠ 0 (its determinant
  is c_k times a minor proportional to v_k), and the current term can cancel c_k on the contact's columns, so an entry
  whose share c_k v_k of |v|² is below 1e-12 of the largest is never chosen (found in review after the first commit:
  the unguarded choice hit such an entry 55 times across the gates and was rescued by Sherman–Morrison; every
  measured value is unchanged to the digits quoted). The arc metric is in volts: the bias, the swept
  contact's current at 1 V per decade of |I| + I₀ (I₀ ten times the starting resolution) and 0.1 of the state's root
  mean square; a tangent turning by more than acos 0.9 rejects the step (near a fold the corrector can land on the
  other branch). Steps grow ×1.5 after at most 7 iterations, shrink ×0.7 after 12 or more, halve on failure. Ends at
  end_V (landing on it), current_limit, max_points, or a step below min_step_V (non_convergence, points kept).
- **Breakdown is read from the ionization integral, not from the trace stalling.** The gates take the bias where
  ∫α_n exp(−∫(α_n−α_p)) on the simulated field reaches 1; the trace defines no breakdown voltage of its own.
- **Gates** (`tests/physics`, `tests/assemble`, `tests/solve/impact_ionization_test.cpp`; `[.breakdown]` runs in
  Release only, ctest `solve_breakdown`):
  - The reverse current follows the local model's balance J(1 − I_n) = J_n0 + J_p0 e^{−φ(W)} + q∫g e^{−φ} (10 ps
    lifetimes: below 1e-6 up to I_n = 0.25, 2.6e-4 at multiplication 18, 0.97% at 500, where 1/(1 − I_n) amplifies
    the integral's discretization error).
  - Trace options and errors, its stops (end_V landed exactly, current_limit, max_points, cancellation keeping the
    completed points) and progress; the run record (the model's settings and coefficients only when on).
  - One-sided junctions with 10 ps lifetimes: the integral crosses 1 at 55.34 V (analytic one-sided 55.26) for 1e16
    and 35.95 V (35.86) for 2e16, the current there over ten times its value at 90% of the bias. The legacy fixture
    (legacy lifetimes) traced to 1e-4 A/cm²: integral 0.99965, bias within 1% of the analytic value.
  - The trace's points are steady states within their resolution; an open-base transistor snaps back (fold at 17.27 V;
    α_T·M = 1 on the high-current branch to 1.6e-4; a sweep agrees on the low branch to 2.2e-4).
  - 2D: a cylindrical junction edge (radius about 1 µm) breaks down first: swept to −27 V its current grows 5.7 times over
    its −10 V value against 2.2 for the planar junction (traced, 100 times at 27.8 V against 55.4 V).
  - y-uniform 2D and 3D reproduce 1D (0 and 2.2e-16); transient runs hold the multiplied steady current (6.1e-11) and
    the small-signal conductance equals the DC derivative (4.7e-6, the differences' own scatter about 3e-6).
- **Known limits.**
  - Below the state's current resolution the generation is noise, and a trace crawls (many short steps) where the
    current is unresolved; the legacy-lifetime gate caps its corrector at 25 iterations. ρ > 0 suppresses that noise
    but delays the start of an open-base trace, so it stays 0 by default.
  - A 2D trace costs about 3 s per point on the 2D junction (minutes per trace); the 2D gate uses sweeps.
  - Not in Unit 19 (owner's exclusions): nonlocal ionization, tunnelling, thermal effects, other coefficient models.
- Mutation checks (36, applied by the C++ string-replacement tool and a shell loop, no Python; the per-mutation run
  is the non-hidden impact-ionization tests): 34 caught. Caught: the temperature factor inverted or left out, the
  high-field branch never taken, α' without its exponent, γ left out of the exponent or the prefactor, B_low allowed
  to vanish with A_low (missed at first; a validation case was added), the field magnitude instead of the component
  along the current, either generation sign, |j| for |j|²/m, the current floor dropped (first a build failure, an
  unused constant), ρ not squared (missed at first: the partials were consistent with the wrong ε; a value check was
  added), the resolution's partial dropped, dG/dj without 2ε², dG/dE without the sign, the pseudo-inverse not
  inverted, the n-row p partial in the wrong entry, the R ψ partial's sign, the field partial's sign, contact nodes
  generating (missed at first: every solve fixture has a low field at its contacts, where α is exactly 0; the
  isotropy case now checks the contact rows), the resolution not validated, the Newton floor without the generation,
  the settings or the coefficients missing from the run record, the trace's max_step or current_limit missing from
  it, the current-limit stop, the Sherman–Morrison denominator or its kept entry, dF per volt, the progress point,
  max_points 0 or the step order accepted. Not caught, both equivalent: the end bias not set in the landing
  predictor (the landing row λ − λ_prev = λ_end − λ_prev puts the corrector there anyway), and the stop token not
  checked between steps (the corrector checks it at every iteration). The continuation's own strategy (the
  generation-free retry, the tangent-turn check, the current in the arc metric, the pivot hysteresis) is exercised by
  the breakdown gates, not by mutation: one such run takes about five minutes.

**As built (Unit 20, band-to-band tunnelling and nonlocal path machinery; owner request, scope approved by the owner
after two review rounds; legacy `btbt.py`, `btbt_grid.py`, `nonlocal_path.py`, `core/src/nonlocal/`):**
- **Owner's decisions.** Local Kane with the legacy silicon pair; no Hurkx D factor and no occupancy factor (pure
  generation, as the legacy); a calibrated nonlocal Kane rate for silicon; the Esseni direct-gap WKB rate only for
  materials with a direct gap and cited tunnelling masses, never silicon; a tensor-grid locator; frozen geometry with
  live evaluation, relocation with cycle protection, transient re-tracing, semiconductor-only tracing, path-span band
  extrema, one SI boundary; the review's Jacobian, equilibrium, pair, 1D, transient, AC, relocation, uniform-field and
  cost gates. Excluded: phonon-assisted nonlocal tunnelling, trap-assisted tunnelling (Hurkx since Unit 67), tunnelling through insulators,
  paths across heterointerfaces, temperature dependence of A and B, an unstructured locator (Unit 16).
- **Rates** (`physics/band_to_band.hpp`). Kane G = A F² exp(−B/F), silicon A = 3.5e21 cm⁻³s⁻¹, B = 1.03e8 V/cm (Hurkx,
  Klaassen and Knuvers 1992, Table I, the legacy pin), 0 where B/F > 700. Per material `BandToBandParameters`: (A, B), a
  direct-gap flag and the conduction- and valence-band tunnelling masses (both 0 or both positive, only on a direct gap,
  m_r < m₀/2). Silicon: indirect, no masses; GaAs, In0.53Ga0.47As and AlGaAs: direct, no masses (none verified; the
  user supplies cited ones); germanium and 4H-SiC: none. The Esseni functions (κ, its antiderivatives, the exact segment
  integrals, eq. (11), eq. (8)) are SI and keep the legacy's three transcription fixes.
- **Local** (`models.btbt_local`, off by default). At each semiconductor node off the ohmic contacts, F = |E| of the field
  reconstructed as for impact ionization (Unit 19). OLD / NEW / REASON: OLD, the legacy's per-axis mean of |E| combined
  by norm; NEW, the reconstructed vector; REASON, one field definition with impact ionization (the two agree wherever the
  field keeps its sign at a node).
- **Nonlocal** (`models.btbt_nonlocal` = `kane` | `direct_wkb`, off by default). Needs the device's cells
  (`DeviceDescription::cells`, a `mesh::TensorCells` checked against the mesh); refused with `btbt_local`, on a device
  with an edge between two different semiconductors, and (`direct_wkb`) where a semiconductor region lacks a direct gap
  or masses.
  - Tracing (`assemble/tunnel_paths.hpp`; ψ in V_T, lengths in cm). Node i starts a path if and only if it is a
    semiconductor node off the ohmic contacts, its material has the model's parameters, some semiconductor node j within
    ℓ_max + the largest cell diagonal has E_end(j) ≤ E_v(i) (a superset of the reachable crossings), and ∇ψ(i) ≠ 0. The
    path follows +∇ψ (multilinear interpolation of nodal central differences, components below 1e-12 of the largest
    dropped so a transverse-uniform state traces exactly as 1D), step to the nearer of the cell's next face (landing on
    it, also when the step falls short by 1e-6 of itself, so the geometry does not depend on rounding) and half the
    cell's smallest width. Only all-semiconductor cells are traced; other faces are Neumann (the outward component is
    dropped). With Δ(s) = E_v(i) − E_end(s) the crossing is the first segment where Δ reaches 0; the path continues to
    Δ = E_g/2 (the legacy margin) and stops before a sample with weight on a contact, when its direction vanishes, after
    64 steps without a new maximum of ψ, or after 100000. A path with no crossing within ℓ_max (where the rate falls to
    exp(−690) of its scale: E_g B/690 for kane) is dropped. E_end is E_c (kane) or E_v + E_g (direct_wkb, δ = 1); both
    band edges include band-gap narrowing and the band shift.
  - Live evaluation. The crossing segment (a, b) is frozen; t = Δ_a/(Δ_a − Δ_b) is extrapolated along it while the
    crossing moves (smooth in ψ, and the Jacobian reads only the start and the two stencils). kane: ℓ = (segments before
    a) + t L_ab, F̄ = (ψ_f − ψ_i)/ℓ in V/cm with ψ in V (scaled: (V_T/L_D)(ψ̂_f − ψ̂_i)/ℓ̂), ψ_f = (1 − t)ψ_a + tψ_b;
    with band-gap narrowing off in one material ψ_f − ψ_i = E_g/q, and in a uniform field F̄ = F. G_p = A F̄² exp(−B/F̄).
    direct_wkb: eq. (11) from the exact integrals over the forward samples, |dE_v/dx| over the first segment, k_m² from
    E_vmax over the start and a backward polyline (from the start along −∇ψ) and E_cmin = min(E_v + E_g) over the forward
    samples, both polylines run to the end of the band bending (field below 1e3 V/cm, or ten ℓ_max). The consolidated
    proposal said "path-span extrema"; from the start to the crossing E_v is largest at the start itself, so k_m² would
    be 0 there: the span runs past both ends, still local (OLD, the legacy's whole-device extrema).
  - Pairs. P = V_i G_p / R0: holes from the start's hole row, electrons into the electron rows of the crossing segment's
    stencils, (1 − t) and t times the stencil weights; electrons and holes balance to rounding. The Jacobian is exact for
    the frozen geometry; `set_paths` rebuilds the pattern (no paths, no change).
  - Which paths. `trace_paths(x)` keeps the paths whose rate at x is at least 1e-10 (`DriftDiffusion::matters`) of the
    largest: a start deep in a neutral region crosses only after the whole depletion width, at a negligible rate, but
    would couple distant nodes in the factors (the 2D cost gate: 3536 paths without, 444 with).
- **Relocation** (`src/solve/relocation.hpp`, private). After Newton converges the paths are re-traced; while the traced
  set does not agree with the frozen one at the solution, the system takes it and Newton runs again. Agreement
  (`paths_agree`): every path that matters in either set has a twin from the same start with the same geometry (nonzero-
  weight stencil nodes and positions within 1e-9 cm up to the later crossing segment's end; crossing segments at most one
  apart, and then the crossing at their shared sample to 1e-6). At most 8 re-tracings; a set agreeing with one used
  before (a cycle) or the limit is `non_convergence`. Found while building the gates: comparing every path made the
  Zener sweep cycle (starts at the edge of the criterion, carrying exp(−690) of the scale, flip with rounding), and a
  half-cell step stopping 1e-15 short of a face shifted every later sample (hence the landing tolerance); a y-uniform 2D
  state cycled on rounding-level transverse gradients (hence the 1e-12 cut).
- **Solves.** `sweep_bias` relocates each point (the paths carry over); the generation-free retry covers any generation
  model. Transient: the starting state relocates; after each step the paths are re-traced, a changed set repeats the
  step once and a second change is accepted with the paths lagging (`Transient::retraced_steps`, `lagged_steps`).
  Small-signal: the paths of each operating point, frozen (the geometry's dependence on the state is not in the
  matrix). `trace_bias`: the starting point's paths, re-traced after each accepted point (lagging one step). The Newton
  update floor is 1e-8 of the largest density with any generation model on. Results: `BiasPoint::tunnel_paths` (start,
  length, mean field, rate, reached) and `path_relocations`. The run record lists the switches and hashes the
  coefficients, masses and cells only when on.
- **Off is bit-identical**: the 14 Unit 22 probe runs, run digests included, hash identically to `main`.
- **Gates** (`tests/physics/band_to_band_test.cpp`, `tests/mesh/tensor_cells_test.cpp`,
  `tests/assemble/band_to_band_test.cpp`, `tests/solve/btbt_test.cpp`; `[.btbt]` in Release only, ctest `solve_btbt`):
  - Coefficients pinned; κ = 0 at both band edges; antiderivatives against Simpson (1e-10); segment partials against
    differences; eq. (11) over 1 to 200 segments of a uniform field equals eq. (8) to 1e-11; the parameter refusals.
  - Uniform field at 0, 30 and 45° in 1D/2D/3D: local Kane at every node to 1e-9; nonlocal kane per path equal to the
    local rate at its start and direct_wkb to eq. (8) (worst 2.1e-13 over all cases), the mean field equal to the field.
  - Finite-difference Jacobian, every column, local, kane and direct_wkb in 1D, 2D and 3D with noise: worst 5.4e-8.
  - Pairs balance (electrons against holes) to 1e-16 relative; transverse-uniform 2D and 3D generation equal to 1D
    (assembler 0; solves 3.3e-16 and 2.2e-16 of the current density); paths never enter an oxide and start beside it.
  - Silicon Zener diode (p⁺ and n⁺ 5e19, 100 nm, 0.5 nm spacing; the current resolution is 5e-4 A/cm² at this
    doping): local, the current is the generated pairs' within the resolution at every point, ln(I/F⁴) against 1/F has
    slope −1.019 B (−1.5 to −3 V), 2.1 times over the last 0.25 V to −3 V. Nonlocal kane: every point settles in at most
    two re-tracings, its paths reach their crossings, the current is the paths' pairs; against local 33 times smaller at
    −1 V and 1.9 at −3 V (the mean field over a path is below the peak field). With recombination off the current is
    the pairs' to 5.7e-6 and 9.3e-7.
  - Equilibrium (no D factor): at 0 V the current is the pairs' within the resolution; the pairs are 2.9e-9 A/cm²
    (2.9e-6 of the −1 V current) at 5e19 and 3.4e-4 A/cm² (7.7e-5) at 1e20.
  - Relocation: −2 V in one step and by a ramp agree to rounding (0); a cycle and a set that never settles are reported
    (a stand-in system). A trace to −2 V (388 points, 28 re-tracings) ends at the sweep's current; from −1 V
    every point carries its paths.
  - Transient: a constant −2 V holds the steady current (0 drift, no re-tracing); a 1 ns ramp to −2.5 V re-traces 14
    steps (none lagged) and ends at the steady −2.5 V current, fixed steps of 20 and 10 ps alike.
  - Small signal at −2 V, f = 0: Y against the DC differences 3.7e-5 (local) and 9.5e-5 (nonlocal; the differences
    themselves scatter by −3e-5 to 1.3e-4 between h = 0.1 and 0.0125 V).
  - 2D corner junction (100 by 50 nm, 1 nm): per junction length the curved junction's current exceeds the planar one's
    from −1 V and reaches 1e-3 A/cm per cm at −1.25 V against −1.5 V.
  - GaAs with a test's masses (m_c 0.067, m_v 0.5 m₀; no set ships them): direct_wkb sweeps to −2 V (the current reaches
    5e5 A/cm²: a direct gap tunnels far more readily) with the current the paths' pairs.
  - Cost (the 2D corner junction at −2 V): 444 paths; Jacobian entries 1.033 times, evaluation and factorization 1.14
    times the model off.
- **Known limits.**
  - Pure generation: the junction field generates at equilibrium (above: negligible at 5e19, 7.7e-5 of the −1 V current at
    1e20). A D factor or occupancy factor needs a verified source (owner's decision).
  - The calibrated nonlocal rate uses the local (A, B) at the path's mean field; it is not a phonon-assisted nonlocal
    model, and it differs from the local rate by the factors above.
  - The tracer reads the tensor grid's axes and cell indices (`mesh::TensorCells`), an exception to 6.11 item 1 scoped
    to the nonlocal model; an unstructured locator (Unit 16) needs a cell-walk interface for it.
  - The geometry's own dependence on the state is outside the Jacobian and the small-signal matrix; transient and trace
    runs can lag the paths by one step (counted).
  - At heavy doping the current resolution (5e-4 to 1e-3 A/cm² here) bounds how small a tunnelling current is resolved.
- Mutation checks (46, applied by the C++ string-replacement tool and a shell loop, no Python; the per-mutation run is
  the band-to-band and tensor-cell tests, hidden gates included): 44 caught, two after a test was added (the flat
  segment's partials, now against the derivative of L κ(midpoint); a trace that starts without paths, now traced from
  −1 V with every point required to carry paths). Caught: the Kane derivative, cut-off and F²; the WKB antiderivatives,
  eq. (11)'s prefactor and its I_ik partial, eq. (8)'s exponent (the legacy's √2 bug); the parameter checks (B with A,
  masses on an indirect gap, the reduced-mass bound); the stencil weights and the cells-to-mesh check; the gradient,
  the start criterion, the Neumann projection, the landing tolerance, the direction cut, the crossing index, samples
  on contacts; the local field partial and hole sign; the mean field's V_T and length partial, the deposit shares, the
  hole sign, dt, the WKB slope and k_m² partials, the pruning, the shared-sample rule, the generation flag, the
  heterointerface and local-with-nonlocal refusals; relocation that never re-traces, without cycle detection or
  limit; the transient repeat, the small-signal paths, the trace's starting paths and re-tracing; the run record's
  switch and coefficients. Not caught: ℓ_max at exp(−100) instead of exp(−690) (it drops only paths at or below
  exp(−100) of the rate scale, which no gate resolves; practically equivalent), and the generation-free retry keeping
  the nonlocal model (no tunnelling fixture fails a point, so the retry never runs).

**As built (Unit 67, Hurkx trap-assisted tunnelling, opt-in; DECISIONS.md TAD1–TAD9, TAQ1–TAQ7, TAC1–TAC11):**
- `physics/trap_tunnelling.hpp`: the Hurkx field-enhancement factor (as in the Atlas manual, eqs 3-71 to 3-75; the
  1992 paper was not read). SRH's lifetimes become τ/(1 + Γ) with Γ = a∫₀¹ exp(a u − K u^{3/2}) du, a = ΔE/kT,
  K = (4/3)√(2 m m₀ ΔE³)/(q ħ F). `hurkx_enhancement(a, m, T, F)` returns Γ and dΓ/dF, evaluated with u = v² by
  8-point Gauss–Legendre on at least 16 panels over [0, v_max] (more where the exponent moves fast; v_max where it
  has fallen 50 below its peak). Checked against Simpson with 2¹⁶ intervals (5.7e-14), the low-field limit
  a Γ(5/3) K^{−2/3}, and the Laplace form 2√(3π)(F/F_Γ) exp((F/F_Γ)²) (0.6 % to 0.09 % for a = 40 … 200).
- Per carrier a is the node's own ln(Nc/n_ie) or ln(Nv/n_ie) (the trap at the intrinsic level, as SRH's n₁ = p₁ =
  n_ie); F is the least-squares node field of local band-to-band tunnelling (Unit 20), shared with it.
- `[models] trap_assisted_tunnelling = off | hurkx`, `tat_mass_n`, `tat_mass_p` (default 0.25 each). On, the
  `Srh` term is replaced by `TrapTunnellingSrh`, a global term over all three columns (ψ of the node and its field
  neighbours); contact nodes, nodes without carrier edges and F = 0 keep plain SRH. Run records 1 plus the masses,
  only when on. Refused without srh, and with electrothermal, energy balance and density gradient (follow-ups);
  a ln(N/n_ie) above 700 is refused.
- Recorded on the deck tests' 1D diode (1e17/1e17, 300 K), the leakage read as the weighted current (Unit 32;
  the terminal current's own resolution is far above it): with TAT over plain SRH 2.98× at −1 V rising to
  5.11× at −5 V; forward +2.95 % at 0.3 V to +0.001 % at 0.7 V.
- Found and fixed with it: a doping profile's window on its depth axis was dropped, so in 1D a constant profile
  could not be bounded (the deck tests' diode was a compensated resistor). A constant is now bounded on every axis;
  a Gaussian or erfc window on its depth axis is refused (6.3).

**As built (Unit 23, electrothermal coupling; owner request, scope approved by the owner, DECISIONS.md T1–T14; legacy
`thermal.py`, `thermal_grid.py`, `thermal2d.py`, `thermal3d.py`, `core/src/thermal/grid.cpp`, `tests/test_m19_thermal.py`):**
- **The unknown** (T1; `assemble/drift_diffusion.hpp`, "Electrothermal coupling"; `src/assemble/electrothermal.cpp`).
  With `PhysicsModels::electrothermal` every node has a fourth Newton unknown, the scaled temperature rise
  τ = (T − T₀)/T₀ (θ = T/T₀ = 1 + τ, T₀ the device's temperature), interleaved as x[4i + 3]; the node and edge Jacobian
  blocks are full 4 × 4 and the Jacobian is exact. Off, the stride stays 3 and every result is that of `main`
  (the stride became a member: index arithmetic only, the full suites unchanged).
  - OLD / NEW / REASON: OLD, the legacy iterated an outer Gummel loop between an isothermal device at a uniform peak T
    and a separate heat solve; NEW, one monolithic Newton system with a per-node T; REASON, a uniform T misses local
    heating, and an outer loop hides thermal runaway behind its own non-convergence (T1).
  - τ, not θ, is the unknown (DECISIONS.md U1, accepted): a double near 1 is spaced 2.2e-16, so θ resolves T only to
    6.7e-14 K at 300 K; the heat reaching a sink is the flux κΔT/h through the edge next to it, resolved with θ to
    κ·6.7e-14 K/h, 4e-8 W/cm² for h = 25 nm. Measured on a diode at 0.3 V (3.7e-6 W/cm²): with θ the energy balance
    missed by 9.0e-9 W/cm² (0.24%); with τ by 2.4e-12 (6.4e-7), the rounding floor of the energy flows (U8).
- **Material data** (section 5; `physics/semiconductor.hpp`, `physics/insulator.hpp`, `physics/thermal.hpp`, T11):
  κ(T) = κ₃₀₀ (T/300)^(−a), a constant ρc and the thermopower scattering exponents r_n, r_p per material, every value
  cited (silicon the legacy 1.48 W/(cm K) and a = 1.33; 4H-SiC 3.7; SiO₂ 0.014, a = 0); a material without them is
  refused, none is invented. `physics/thermal.hpp` adds the T-derivatives of the band, mobility and impact-ionization
  laws and F₋₁, F₀, F₁ with the Fermi–Dirac thermal diffusion factor h(η) = 2F₁/F₀ − 3/2 (r = −1/2), against
  double-double references.
- **Carrier fluxes** (T2, T3). Wachutka's thermodynamic model with Nc, Nv ~ T^(3/2) and τ_m ~ E^r:
  J_n = μ_n (n ∇E_c′ + kT ∇n + k(1 + r) n ∇T). With w = θ^(1+r) n this is μ_n k T^(−r)(∇w + w ∇E_c′/kT); the
  Scharfetter–Gummel flux in w with T frozen at the edge's mean θ_e in the coefficients,
  Jn = A (w_b B(δ) − w_a B(−δ)), A = μ_e (V_T/D₀) g_e θ_e^(−r), δ = (ψ_b − ψ_a + shift_n − L_c)/θ_e + L_c, and the
  mirror for holes with the valence band moving by −(Eg(T) − Eg(T₀)) (the electron affinity is T-independent, so E_c
  does not move with T). At θ = 1 these are the isothermal fluxes (round-off), at any uniform θ they vanish at
  equilibrium, and between two temperatures the open-circuit voltage is the Seebeck voltage.
  - Fermi–Dirac (T3; r = −1/2 only, else refused): δ gains Δ ln γ (Unit 14's ν-factor) and −h̄_excess Δθ/θ_e, h̄ the
    ends' mean of h − 1/2, all partials exact.
  - Field mobility: Canali of the T-dependent low-field mobility; ∂μ/∂μ₀ = (μ + E ∂μ/∂E)/μ₀ as μ = μ₀ f(μ₀E).
  - Thermionic emission is refused with the model (DECISIONS.md U3, deferred): no non-isothermal emission form is
    justified or benchmarked yet.
- **Heat** (T4, T5). Each carrier carries e_n = E_c + (r + 5/2 + h_excess) kT (electrons) or e_p = E_v − (…) kT; the heat
  a box receives is the energy flowing into it along its edges, ±(ē_n Jn + ē_p Jp) (ē the ends' mean), plus on an ohmic
  node the metal's (V/V_T)(Jn + Jp): the discrete divergence of the energy flux, so Joule, recombination, Peltier and
  Thomson heat are all in it, and in a steady state the heat of all nodes is Σ V_c I_c to round-off (the contact's
  Peltier heat is the metal term, T5). Conduction along an edge of one material is (g_e/κ_ref)(u(θ_a) − u(θ_b)), u the
  Kirchhoff transform (exact for steady 1D conduction); between materials the harmonic mean of the ends' κ at their T
  (U4, accepted with the two-layer refinement gate below: second order).
  The heat rows are divided by K₀ = κ_ref T₀/(V_T J₀ L_D) so conduction is O(1). Transients and AC subtract the carriers'
  stored energy e_n dS_n/dt − e_p dS_p/dt and add ρc dT/dt (T4's local form).
- **Thermal contacts** (T6; `device/contact.hpp`): isothermal (Dirichlet τ) or R_th per boundary area to an ambient,
  each with its own temperature, swept per bias point (`BiasOptions::thermal_bias_K`); every other boundary adiabatic.
- **T elsewhere** (T9): n_ie(T) (BGN included) in SRH (n₁ = n_ie), Auger and radiative recombination and their FD
  product; the Caughey–Thomas mobility; an ohmic contact's neutral equilibrium and ψ₀ = V/V_T + c_n + θ x_n at the node's
  T, its θ-derivative by the implicit-function rule on the neutrality equation; a
  p-polysilicon gate's or electrode's work function χ + Eg(T) (metal and n-poly ones do not move); the impact-ionization
  factor γ(T), ∂α/∂γ = (α − E α′)/γ; surface recombination at the semiconductor node's T (the interface potential has no
  T dependence without traps). Incomplete ionization is refused with the model (U6) until the energy of the carriers
  bound to dopants is derived and validated. SRH lifetimes, Auger coefficients and v_sat stay T-independent (legacy, T9).
- **Newton** (T10): a step in T is clipped to 50 K and to [θ/2, 2θ]; the convergence measure gains |Δτ| (absolute, in
  units of T₀); a converged T outside `check_temperature`'s range is `non_convergence` (context the node and T).
- **Solve paths** (T12). Steady sweeps: per-point thermal-contact temperatures, the starting equilibrium at T₀
  (uniform), the T7 sink check, results with `NodeFields::temperature_K` and `BiasPoint::thermal_contact_heat` (W/cm^(3−D)).
  `trace_bias`: F stays linear in the swept bias but ∂F/∂λ depends on x (the metal term), so the bordered rows are
  evaluated at λ itself with ∂F/∂λ = `bias_derivative(contact, x)` on the rows `bias_rows` names; τ enters the arc
  metric like ψ in V_T; a thermal-runaway fold is an ordinary turning point. Transients: storage width 3 (S_n, S_p, τ),
  BE/BDF2, the error estimate measures τ (absolute), the sinks' heat per time point. The state at t = 0 (U5): a given
  initial temperature is held everywhere while the electrical rows are solved; otherwise each connected thermal domain
  with a thermal contact (a region without one of its own included, when joined to one) starts from its electrothermal
  steady state, and only a domain with no thermal contact at all is held at T₀: a fully adiabatic device is well posed in
  time (T7). AC: ρc and
  the carriers' energy in sC, a state-dependent forcing, the temperature response field. The run record hashes the
  regions' thermal data, the thermal contacts, `thermal_bias_K` and an initial temperature, only with the model on.
- **Refused** (`invalid_input`): interface traps and band-to-band tunnelling (T8: not frozen at T₀); thermionic
  emission (U3, deferred); incomplete ionization (U6); Fermi–Dirac with
  r ≠ −1/2 (T3); a material without thermal data (T11); a steady sweep, trace or AC operating point on a device with a
  connected part without a thermal contact (T7); `Equations::equilibrium_poisson` (T12).
- Gates (all measured; `tests/physics/thermal_test.cpp`, `tests/device/device_test.cpp`,
  `tests/assemble/electrothermal_test.cpp`, `tests/solve/electrothermal_test.cpp`):
  - Physics: F₋₁, F₀, F₁ and h(η) against double-double references; every T-derivative against differences; the
    material data and its validation; thermal contacts' validation.
  - FD Jacobian of the four-block system, every column at three steps: 1D, 2D (with an oxide) and 3D, two materials,
    Fermi–Dirac (degenerate electrons), field mobility, a p-poly gate and electrode, an interface with fixed charge and
    surface recombination: at most 1.4e-7 of the column scale; a time step's rows likewise; impact ionization at
    3e5 V/cm 1.5e-9; at rises of 1e-7 T₀ 1.5e-10 (U1); across a factor-2.5 temperature jump on one edge 4.4e-9 (U2).
  - The heat rows' energy identity (U1): Σ K₀ f_T = −Σ V I at arbitrary heated states, no sinks, to 1e-13.
  - θ = 1 against the isothermal rows and currents (every case above): 2e-15; uniform θ = 1.25 at equilibrium, Boltzmann
    and Fermi–Dirac, across a material step: zero flux to 7e-15 of the one-sided terms (a T step drives O(1)); the Joule
    part of every edge's heat ≥ 0.
  - Open circuit between 300 and 400 K (U2): no current on any edge within its resolution; the quasi-Fermi rise
    converges at order 2.00 (21 to 321 nodes) and lies within 1e-5 of ∫P dT (the ends' space charge departs from
    n = N_D by about 4e-6 of it).
  - Two conducting layers in series (U4): against the exact Kirchhoff solution, 4.5e-2 to 7.5e-4 K from 10 to 160
    cells, orders 1.91 to 1.99 (the interface edge's harmonic mean the only inexact term).
  - The bordered system's bias column (U7): `bias_derivative(contact, x)` against differences of the residual in each
    contact's bias, 3e-11, every nonzero on `bias_rows`.
  - Transient start (U5): a sinkless oxide joined to a sunk resistor starts from the steady state; of two unconnected
    resistors, the sunk one starts from its own steady state exactly and the sinkless one at exactly T₀.
  - Heat equation alone: the Kirchhoff-transform solution on a graded insulator rod, isothermal and R_th ends, 1e-9 K;
    legacy G-PARABOLA (uniform Joule source, constant κ) to 1.0e-7 of the rise and G-BC (hotter with R_th; the profile
    shifted by the ends' heats through R_th, Peltier included) to 3.1e-6.
  - Consistency: κ × 1e8 against the isothermal device (rise below 1.2e-11 K, currents 3e-12 or within the runs'
    resolution); sinks at a uniform 350 K against the isothermal device at 350 K, with the reference at 300 K (3e-12),
    and a p-poly gate's charge there (5e-16).
  - Energy balance, steady (U8): at every bias and at Newton tolerances 1e-8 and 1e-12, an absolute gate
    |heat − Σ V I| ≤ E_max R_I (the two sides are the same energy flows summed two ways, their currents resolved to
    R_I = `terminal_current_resolution`, E_max the largest carrier or contact energy): measured 1e-4 to 5e-3 of it;
    and a relative gate 1e-9 where that bound is below 1e-9 Σ V I: measured 3.4e-12 (tolerance 1e-8) and 1.3e-14. At
    0.3–0.5 V the imbalance (2.4e-12 W/cm²) is the same at both tolerances (rounding, not the tolerance). Transient
    with the storage terms 2.8e-14 (BE) and 9.4e-13 (BDF2), adiabatic and with sinks; 2D MOSFET 2.3e-13.
  - Thermoelectricity: Seebeck V_oc = ∫P dT at the I = 0 crossing of a sweep, Boltzmann (1e17) 4.4e-7 and Fermi–Dirac
    (1e20) 1.5e-6; Peltier heat at a contact 4.7e-10; at an n⁺/n junction, split between the sinks, 7.2e-4 (the junction
    heat is spread over a Debye length).
  - Self-heated resistor against the reduced model's ODE (κT′)′ = −(J²/σ(T) + 1.5 (k/q) J T′), solved to 2e-9: current
    1.7e-6, centre temperature 2.2e-6 of the 17 K rise; below the isothermal current (the legacy G-ROLLOFF direction).
  - Diode with R_th (κ × 1e3, uniform T) against the exact lumped model: current 3e-10, T 2e-8 of the rise; the
    runaway fold traced by `trace_bias` at 0.6467557622 V against the lumped fold's 0.6467557576 V; past it the branch
    turns back until T leaves silicon's range near 857 K (T10 stops the trace, its error naming the node and T).
  - Transients: the step-heated rod against its series (1.2e-4 K, 101 nodes); time orders 0.91 (BE, 40 → 80 steps) and
    2.03 (BDF2); adaptive steps (rtol 1e-6) 1.4e-3 K from a fine run, only if the estimate measures τ.
  - AC: low frequency Y = dI/dV of the electrothermal sweep (1.5e-7); across the thermal pole against the lumped
    Y = Y_e + I_T Z (I + V Re Y_e)/(1 − Z V I_T) (1.4e-7); at 1e8 Hz the isothermal admittance (1.0e-6).
  - 1D extruded to 2D and 3D: currents, heats, T and ψ to 7e-15. MOSFET self-heating (`[.mosfet]`): hottest at the
    drain edge (301.6 K), I_d 0.75% below the isothermal one.
  - Refusals (T3, T7, T8, T11, T12), the run record's thermal identity, results empty with the model off; the Newton
    update (the 50 K clip and the factor of 2 on θ).
- Known limits:
  - Conditioning: a device far better conducting than its sinks (κ × 1e8 with R_th ends) leaves the heat block singular
    to working precision (the pivot check refuses it), and with κ × 1e3 a single AC solve resolves the uniform mode only
    to about 1.5e-6 (steady Newton iterates it away). Realistic κ and R_th are some 1e3 times better conditioned.
  - The energy balance holds to the rounding of the energy flows (the absolute gate above); at small heating that floor,
    not the Newton tolerance, sets the relative imbalance.
  - The flux across an edge freezes T at the edge's mean in the coefficients (second order, U2).
  - Thermionic-emission interfaces (U3, deferred) and incomplete ionization (U6) cannot be combined with the model.
  - Not in Unit 23 (T14): hydrodynamic carrier temperatures, Kapitza resistance, radiation, T-dependent ρc, unstructured
    meshes; traps and band-to-band tunnelling with electrothermal (T8), deferred to a follow-up unit.
- Cost (Release, the 2D MOSFET gate's 16-point sweep on 861 nodes, best of three): 13.6 s against 4.24 s isothermal,
  in 122 against 115 Newton iterations, so about 3.0 times an iteration: 4/3 the unknowns and full 4 × 4 node and
  edge blocks (against 3 × 3 and 5 edge entries) in the factorization. Off, nothing changes.
- Mutation checks (34, the Unit 22 string-replacement tool and a shell loop, no Python): all caught. Conduction without
  the Kirchhoff form or with an arithmetic mean of κ; w without θ^(1+r); the edge T from one end; δ without the Nc₀
  step; the valence band not moving with T; the transport energy (r + 3/2) kT; no metal Peltier term; R_th halved in
  the rows or doubled in the sink heat; ψ₀ at T₀'s kT; SRH with n₁ = 2n_ie; n_ie without its T slope; the mobility at
  T₀; Eg(T₀) throughout; Fermi–Dirac without the thermal-diffusion excess in the flux or the energies; ρc doubled; the
  carriers' stored energy left in the transient heat; no ρc in AC; the metal term's bias derivative reversed (trace,
  AC); thermionic K₀θ_e; no p-poly gate shift; γ at T₀; the interface band bending over kT₀; ionization levels at T₀;
  the τ history lost; no held transient start; τ read as θ; K₀ doubled; the T7 sink check off. Three were missed at
  first and caught after a test was added for each: the 50 K step cap at 500 K (the update tested directly), the T10
  range check off (the runaway trace then still stopped, for another reason: the stop is now checked to be T10's), and
  the error estimate without τ (an adaptive step-heated rod; the gates used fixed steps). One (δ without the Nc₀ step)
  first failed to build and was rerun in an equivalent form. Two of the 34 (thermionic K₀θ_e, ionization levels at
  T₀) targeted code removed under U3 and U6. After the U1–U8 rulings, five more, all caught: each refusal (U3, U6)
  switched off, the transient start reverted to holding every node when any domain lacks a sink or holding none (U5),
  and the R_th node's heat-row bias derivative dropped (U7).

**As built (Unit 65, heavy-ion (single-event) charge deposition; owner request 2026-11-23; DECISIONS.md HD1–HD10,
HQ1–HQ5, HC1–HC11):**
- **Model** (`physics/heavy_ion.hpp`, `HeavyIonTrack`). A track is a segment from r₀ along the unit direction d, of
  length L. At a point with axial coordinate l = (r − r₀)·d and radial distance ρ it generates electron–hole pairs at
  G = (LET/q) R(ρ) T(t) for 0 ≤ l ≤ L. R is normalised over the cross-section: exp(−ρ²/w²)/(π w²) in 3D,
  exp(−ρ²/w²)/(√π w D) in 2D (D the depth the section stands for, required; HQ1), 1/A in 1D (A the cross-section,
  required; the track along ±x). T(t) = exp(−((t − t₀)/s)²)/(s√π). LET is in C/cm, or given in MeV·cm²/mg and
  converted with silicon's 3.6 eV pair energy and 2.329 g/cm³: 1 MeV·cm²/mg = 0.01036519 pC/µm. Tracks add; pairs
  are generated in semiconductor regions only. No defaults for w, t₀, s (HQ4).
- **Assembly.** One state-independent term, `heavy-ion generation` (terms.cpp, the `Manufactured` pattern: no
  Jacobian entries), +V_i G_i in the electron row and −V_i G_i in the hole row of every semiconductor node off the
  contacts, G point-evaluated at the node. Listed only when a track is given (`PhysicsModels::heavy_ions`, set by
  `solve_transient` from `TransientOptions::heavy_ions`).
- **Time.** Over a step the source is the step average of T, (Φ(t_{n+1}) − Φ(t_n))/h with Φ its exact (erf)
  integral (HQ2; `System::TimeStep::start_time_s`), so the charge a run deposits is exact whatever the steps. The
  steady state at t = 0 has no generation (t₀ ≥ 4s, so the missed fraction is ½ erfc(4) = 7.7e-9). Steps land on
  t₀ − 4s, t₀ and t₀ + 4s (restarting with backward Euler) and no step in that window exceeds s/4.
- **Refused** (`invalid_input`, before solving): t₀ < 4s; a track that reaches no semiconductor node; electrothermal
  and energy balance (HQ3, follow-ups); the dimension's missing or extra `depth`/`area`; `[heavy_ion]` without
  `[transient]`.
- **Resolution report.** Per track, the analytic deposit LET·L (over D in 2D, A in 1D) against the mesh deposit
  q Σ V_i G_i/T (`System::heavy_ion_deposits`); the run record warns when they differ by more than 5%.
- **Results.** Snapshots carry the generation field (`RateFields::heavy_ion`, cm⁻³ s⁻¹, files, `nitcad plot` and
  app field `Gion`); each `TimePoint` carries the deposited charge so far (`heavy_ion_charge`);
  `analysis::collected_charge` integrates each contact's current above its t = 0 value (trapezoidal). Files without
  tracks are byte-identical to before.
- **Deck** (`deck/build.cpp`). Repeatable `[heavy_ion <name>]` sections: `start`, `direction`, `length`, `let` or
  `let_mev` (exactly one), `radius`, `t0`, `sigma`, `depth` (2D), `area` (1D), all required. The transient table
  gains each contact's collected charge and the deposit. Example: `examples/seu_diode_2d.deck` (57 s, Release).
- **Restart.** The tracks are part of the options and the run identity; a resumed run continues bit for bit.
- **Gates.** MeV·cm²/mg conversion to 1e-14 (HC2); mesh against analytic deposit: 1D exact, 2D −2.0e-8, 3D −5.7e-8
  (HC3); a run's deposit exact to 1e-12 for backward Euler and BDF2, fixed and adaptive (HC4); a reverse-biased 1D
  and 2D diode with recombination off collect 1.0027 and 1.0052 of the deposit, with SRH and the track in the
  neutral p side 0.842 (HC5); landings and the s/4 cap (HC6); two tracks on one line equal one of the summed LET to
  2.2e-16 (HC7); restart bit for bit (HC8); deck equal to the C++ call (HC9); field round-trip and the example
  (HC10).
- **Limitations.** The reversed track (start at the far end, −d) agrees to 7.6e-15, not the 1e-15 asked (HC7
  missed: the reversed start's rounding, scaled by ρ²/w²). `Gion`'s default log range reaches the Gaussian's far
  tail, so plots need `--range`. No published SEU data compared (HQ5, open). The pair energy and the carriers'
  energy at creation in electrothermal and energy-balance runs are not built.

**As built (Unit 69, total-dose oxide charge, opt-in; owner request 2026-11-26; DECISIONS.md TDD1–TDD4, TDQ1–TDQ6,
TDC1–TDC6):**
- `physics/total_dose.hpp`: N_ot = f_ot f_y(E) g₀ D t_ox, g₀ = 8.1e12 cm⁻³ rad⁻¹, the Co-60 yield
  f_y(E) = ((E + 0.1 MV/cm)/(E + 1.35 MV/cm))^0.9 (Oldham and McLean 2003, quoted; the paper not read).
- Deck: `dose`, `dose_field`, `hole_trapping` on a gate (t_ox its `oxide_thickness`) or an `[interface]` (with
  `dose_oxide_thickness`, and `interface_trap_yield` k_it). N_ot is added to the fixed charge, as a sheet at the
  interface; ΔN_it = k_it D becomes two trap bands of ΔN_it/1 eV, donor over [−0.5, 0] eV and acceptor over
  [0, 0.5] eV about E_i. Nothing in assembly changes; a deck without the keys builds as before.
- Validation: the yield and N_ot against their closed forms (1e-12); a gate's dose bit-equal to its written-out
  fixed charge, through a solved gate sweep; an interface's dose equal to its written-out fixed charge and bands;
  the refusals at their lines.
- Limitations. The holes are taken to reach the semiconductor interface (positive irradiation bias, the worst
  case); the oxide field is given, not solved; no centroid, annealing, dose-rate or border-trap model; compact
  gates take no interface traps; no published shifts compared.

**As built (Unit 66, Philips unified (Klaassen) mobility, opt-in; DECISIONS.md KD1–KD9, KQ1–KQ9, KC1–KC10):**
- `physics/klaassen_mobility.hpp`: Klaassen's model (Solid-State Electron. 35, 953 and 961 (1992), as reproduced by
  Sandia Charon v2.2 section 7.4, DEVSIM and COMSOL; the papers were not read): lattice, donor/acceptor with
  screening (G, F of P), electron–hole scattering, clustering; silicon's set (phosphorus electrons, boron holes).
  It returns μ and ∂μ/∂n, ∂μ/∂p, ∂μ/∂T by forward differentiation; G's minimiser is solved once per carrier and
  temperature (`klaassen_at`).
- `electron_mobility` / `hole_mobility` = `klaassen_equilibrium` (run records 3 / 4): the node mobilities at each
  node's neutral equilibrium densities from N_D, N_A and n_i; static, so every model takes it (isothermal and
  electrothermal with the total ∂μ/∂T, energy balance, impact ionization); no pattern change.
- `klaassen` (run records 2 / 3): the ends' mobilities at the state's n, p in `SystemData::klaassen_fluxes`; the edge
  factor a = (a0 / μ0) μ(n_a, p_a, n_b, p_b, E) with the harmonic mean and Canali as for fixed mobilities;
  `EdgeFlux::d_other1/2` carry the other carrier's partials, and the carrier-flux term adds 4 entries per edge
  (continuity rows with the other end's other-carrier column) only with the model on. Negative Newton iterates
  continue the mobility linearly from 0. Refused with electrothermal, energy balance, impact ionization, Lombardi
  surface mobility and quantum confinement (follow-ups); both models refuse a region without silicon's mobility sets.
- Recorded: majority mobility within 0.56 % (electrons) and 4.64 % (holes) of Masetti 1e14–1e20; minority/majority
  1.64–2.54 at 1e19–1e20, below 1 at 1e16–1e17; a p+/n⁻ diode at 0.9 V (base holes 191 N_D) carries 22.8 % less
  current with `klaassen` than with `klaassen_equilibrium`.

### 6.3 Device description

A `device` is plain data: regions (geometry in the mesh's coordinates), doping per node or region,
material per region, and contacts (6.4). It contains no solver state and can be built without a solver
present. Per-region materials are in scope from the start of the data model; heterojunction physics came
with Unit 15 (below).

**As built (Unit 15, heterojunctions; owner request, scope chosen by the owner: semiconductor heterojunctions with
thermionic emission, meshed insulators in a later unit):**
- An edge whose two ends are in materials with different parameters is a heterointerface. The interface lies at the
  edge's midpoint, so each node's control volume is of its own material (the legacy's node-material model). The
  edge's permittivity is the harmonic mean of its ends', which is the series permittivity of the two half-edges, so
  D is continuous (legacy `_eps_tilde_edge`).
- **Band shift.** Each node carries s = (depth − depth₀)/V_T, with depth the `intrinsic_level_depth_eV` of the
  node's material and depth₀ that of node 0's material.
  - The carriers see ψ + s: n = n_ie e^(ψ+s) and p = n_ie e^−(ψ+s) under Boltzmann statistics, and η = ±(ψ + s)
    under Fermi–Dirac.
  - Contacts and the neutral guess are η₀ − s.
  - The SG driving terms gain s_b − s_a.
  - A gate's electrode potential becomes ψ_G − s at its nodes.
  - ψ is then the electrostatic (vacuum-level) potential, continuous across the interface, and s carries the band
    offsets.
  - On a device of one material s ≡ 0, and every expression reduces to the previous one operation for operation.
- The legacy M33 gates were ported, plus an analytic one. All measured:
  - **Exact interface:** the first integral of Poisson's equation on each side of an abrupt Boltzmann
    heterojunction, D² = 2qV_T ε (n_b(e^u − 1 − u) + p_b(e^−u − 1 + u)), with D continuous and the bulk potentials
    from a common Fermi level. For n-GaAs/N-Al0.3Ga0.7As, p-GaAs/N-AlGaAs (V_bi 1.524 V), N-AlGaAs/n-GaAs and a
    silicon χ+ε step:
    - V_bi matches to 1e-12.
    - The interface potential is within 1.4e-5 V.
    - D is within 7.6e-4.
  - **Legacy G1, detailed balance per carrier:** for χ steps of −0.3 to +0.3 eV and gap steps of ±0.2 eV, each with
    thermionic emission off and on, every edge at the equilibrium state is within 64 ε of its one-sided terms, and
    the legacy's 1e-7 A/cm² floor holds on the published zero-bias currents.
  - **Legacy G2:** J(0.4 V) of the p-Si/n-Si(χ) diode falls monotonically from 2.74909e-4 to 2.64981e-4 A/cm² for χ
    from 3.85 to 4.25 eV (legacy 2.749e-4 and 2.650e-4). The isotype barrier gives 6419.3, 4344.5 and 3114.4 A/cm²
    at 0 and ∓0.2 eV (legacy 6.42e3, 4.34e3, 3.11e3). Without band-gap narrowing the band shift is algebraically
    the legacy affinity gauge, so these are reproductions, not new numbers.
  - **Gate on a heterostructure:** the gate sits on silicon while node 0 is silicon with χ + 0.3 eV. At the
    silicon's flat-band voltage the gate charge is 3e-23 C/cm², where omitting the shift gives C_ox × 0.3 V =
    2.1e-7.
  - **Fermi–Dirac and band-gap narrowing:** n+ GaAs (1e19) / p-Al0.3Ga0.7As with thermionic emission. The electron
    Fermi level is flat to 8.9e-16 V at equilibrium, and the forward sweep to 0.6 V converges.
  - **Dimension:** a y-uniform 2D GaAs/AlGaAs diode reproduces 1D to 1e-9 at 1.2 V with thermionic emission.
  - **Bit-identity:** the Unit 14 hash probe (four silicon configurations) gives `main`'s hashes with the Newton
    floor (6.2, Unit 15) disabled. With it on, two hashes differ only in the recorded update values at −2 V. Every
    field, current and iteration count is identical to 17 digits.
- OLD / NEW / REASON:
  - **The band gauge.**
    - OLD: the default gauge was "nie", in which χ never reached the equations (a 0.5 eV step moved the solution by
      exactly 0). A "band_offset='affinity'" option gave the physical band edges with
      s = ln(Nc/n_ie,eff) + χ/V_T.
    - NEW: one gauge, always physical, with s taken from the un-narrowed depth.
    - REASON: the χ-blind gauge was kept only for legacy bit-identity. Built from the narrowed n_ie, the legacy
      affinity shift put all of the band-gap narrowing into the valence band and changed homojunction physics with
      the gauge. The un-narrowed depth keeps the narrowing split as in Unit 11, and it equals the legacy affinity
      gauge when narrowing is off.
  - **Compositions.**
    - OLD: the affinity gauge refused Fermi–Dirac (and incomplete ionization).
    - NEW: they compose.
    - REASON: the shift only moves η, so every statistics function applies unchanged.
  - **What counts as an interface.**
    - OLD: thermionic emission keyed interfaces on the material object, needed the affinity gauge, and refused a
      homojunction.
    - NEW: an interface is a parameter difference, and the model does nothing on a device of one material.
    - REASON: two equal parameter sets are one material; a model switch should not fail by device.
  - Kept from the legacy at first: field mobility on a heterointerface edge was refused. Superseded in the follow-up
    below.
- Not carried, or deferred:
  - Meshed insulator regions with a Si/SiO₂ interface, interface charge and traps, and interface recombination:
    track 15b, which the owner deferred (built in Unit 15b, 6.4).
  - The legacy's velocity-scaling knob, which its test used for the K → ∞ limit (a test hack, not an API).

**As built (Unit 15 follow-up, interfaces and outputs):**
- **Interfaces as device data (principle 9).** `device::Interface{region_a, region_b, transport}` with
  `InterfaceTransport::drift_diffusion` (the default for any edge) or `thermionic_emission`. `Device::create` rejects an
  unknown region, a region joined to itself, a pair declared twice (either order), a pair no mesh edge joins, and an
  unknown transport. `Device::transport(a, b)` looks a pair up.
- OLD / NEW / REASON, thermionic emission:
  - OLD: `PhysicsModels::thermionic_emission`, a global switch applying emission to every edge between two materials.
  - NEW: the transport is chosen per declared interface; undeclared material steps are drift-diffusion.
  - REASON: a graded composition described as many regions put emission on every step. With 10 steps the current fell to
    0.554 of the graded device's and depended on the step count. Now J(0.1 V) for 10, 20 and 40 steps is 33762.8,
    33901.3 and 33928.4 A/cm² (the 20-step value within 8e-4 of the 40-step one).
- Emission limits checked at device level: a declared interface without a step adds the series resistance V_T/(q v n)
  (measured 6.2575e-7 against 6.2654e-7 Ω cm²), and as A* grows (DOS, 1e4, 1e6, 1e8) J(TE)/J(DD) goes 0.034, 0.73,
  0.99947, 1.
- **Field mobility on a material step** (replacing the refusal): the edge mobility is the harmonic mean of each end's
  Canali mobility at the edge's field, each with its own material's parameters, with the exact Jacobian. On a
  one-material edge it is Unit 13's form.
- **Incomplete ionization** (`PhysicsModels::incomplete_ionization`, off by default as the legacy flag): the Poisson
  rows use N_D+ − N_A− at the electrons' and holes' own reduced energies (from n and p out of equilibrium, legacy), with
  the n, p (drift-diffusion) or ψ (equilibrium) derivatives; contacts and the neutral guess use
  `ionized_neutral_equilibrium`. The solved bulk's ionized fraction equals the double-double roots to 1e-10. A 4H-SiC p-n
  diode (aluminium 10% ionized) sweeps to 3 V.
- **Radiative recombination** (`PhysicsModels::radiative`, on by default since silicon's B is 0): R gains B(np − E) on
  physical densities, as Auger. A 200 µm-a-side GaAs diode with radiative recombination alone matches the long-base
  ideal-diode current with τ = 1/(B N) to 0.9% at 0.6–1.0 V, and with no recombination the short-base current q n_i²(D_n
  + D_p)/(N W) to 2.7e-4.
- **Band diagram** (`results::BandDiagram` in `EquilibriumResult` and `BiasPoint`; `assemble/band_edges.hpp`): E_c, E_v
  and the electron and hole quasi-Fermi levels in eV, measured from the equilibrium Fermi level, by the selected
  statistics; independent of which material node 0 is in. A contact at bias V holds its carriers' Fermi level at −V (to
  1e-9 eV).
- **Current resolution** (`BiasPoint::terminal_current_resolution`): a bound on how far the current through any cut can
  differ from the terminal current, the sum over the nodes of |F_n + F_p| plus 8 ε times the cancelling flux and
  recombination terms. In the Unit 11 1e19/1e18 silicon diode the measured edge-to-edge spread is 1.5e-8 A/cm² and the
  bound 8.9e-6, a factor 600. A first version summed only the contact's edges and fell below the spread (8.3e-9); this
  test caught it.
- `mesh::straddle_interface(axis, position, spacing)` puts two nodes at position ∓ spacing/2 and none between, since an
  interface lies at the midpoint of the edge joining two regions.
- Mutation checks, each caught (14): the radiative term or its dR/dn, either ionization Jacobian term, the degeneracy, a
  declared thermionic interface ignored, the Richardson constant ignored, the resolution without the residual, the hole
  Fermi-level sign, the mixed-edge Canali form, an interface without a joining edge, straddle_interface keeping nodes,
  the interface transport missing from the run record, the AlGaAs share ignored.

### 6.4 Contact description

A contact is a named set of boundary nodes with a type. First unit: ohmic, with the charge-neutral equilibrium boundary
value. Gate contacts on a lumped oxide came with Unit 12 (below); Schottky contacts with Unit 48 (below). Contact boundary
conditions are residual and Jacobian rows, so contact handling lives in `assemble`, and terminal current is computed
from fluxes in `assemble`/`solve`. It is not an `analysis` quantity.

**As built (Unit 6, `include/NiTCAD/device/`, sections 6.3 and 6.4):**
- `Device::create(DeviceDescription)` validates once and owns its parts: the mesh (moved in), a uniform lattice temperature
  (in the device, as in the legacy `Device1D(x, doping, T, …)`), named regions each holding a validated
  `physics::Semiconductor`, the region of every node, the donor and acceptor concentrations of every node, and the contacts.
  Accessors return spans; `net_doping`, `total_impurity` and `material` give per-node values.
- Doping is stored as N_D and N_A, not as net doping. Poisson needs N_D − N_A and the mobility and lifetime need N_D + N_A,
  so a compensated region is described exactly. The legacy took the net doping plus an optional `Ntotal` defaulting to
  |net| (`device.py`, `Device1D.__init__` [verified]); that default is the case where each node has one dopant type.
- `Contact` is a name, `ContactKind::ohmic` and strictly increasing node ids. Each node must be on a mesh boundary patch (6.4:
  boundary nodes) and in no other contact (two Dirichlet values for one node). The applied bias is not device data; it
  belongs to the solve layer.
- Every error is `invalid_input`, and the message and context index name the region, node or contact at fault: missing or
  repeated region names; the temperature, through `physics::check_temperature` for each region's material (the message
  names the region); per-node arrays of the wrong size, a region index out of range, a region with no nodes; doping not
  finite and ≥ 0; contact name, node and boundary errors.
- **Topology (the gate from 6.10):** every connected part of the mesh graph must contain a contact node, otherwise
  `invalid_input` ("floating region") with the lowest node of that part. Ohmic contact rows are Dirichlet rows for all
  three equations, so on an accepted device every connected part of every equation has one. Units 7 and 8 may then set
  `min_pivot_ratio = 0` for device solves, provided their contact rows really are Dirichlet. One contact is enough.
- Not carried from the legacy: `check_mesh` (it prints the worst spacing-to-Debye-length ratio and does not validate
  anything), the warning for doping above 1e19 cm⁻³ under Boltzmann statistics (there is no warning channel; Fermi–Dirac
  statistics are available since Unit 14, `models.fermi_dirac`), and `graded_mesh` (not requested).

**As built (Unit 12, gate contacts and the MOS capacitor; owner request after Unit 11):**
- The legacy never meshes the oxide. Every MOS structure in it (`moscap.MOSCapacitor`, `Device2D/3D.add_gate`,
  `unstructured_dd3d`) treats the oxide as a lumped capacitor: a Robin condition on ψ at the silicon surface nodes. NiTCAD
  does the same. Meshed insulator regions are not built: they would need per-cell regions and permittivities in the mesh
  (the mesh has node regions only), and no legacy gate exercises them. They stay deferred.
- `ContactKind::gate` with a `GateStack`: the boundary patch the gate lies on (its face areas are the gate areas), t_ox,
  the oxide permittivity (3.9, the legacy `EPS_OX_R`), the electrode (n+ poly: φ_m = χ; p+ poly: χ + Eg(T); metal: a given
  φ_m, as the legacy `gate` argument) and the fixed oxide charge Q_f. Validation: the stack's numbers, the patch exists, and
  every node is on it. `SemiconductorParameters` gains `electron_affinity_eV` (silicon 4.05, legacy `chi`).
- The topology check now needs an *ohmic* contact in every connected part: a gate fixes no carrier density.
- `assemble/gate.hpp`: a gate node's Poisson row gains G_i(ψ_G,i − ψ_i) + S_i, with G_i the legacy κ times the node's
  scaled face area, ψ_G = (V_G − Φ)/V_T, Φ = φ_m − χ − (E_c − E_i) with E_c − E_i = Eg/2 + (kT/2) ln(Nc/Nv), and S_i the
  fixed charge on the face. The continuity rows keep zero boundary flux, and a gate carries no current. The gate charge
  (the oxide flux) is reported per bias point (`BiasPoint::gate_charge`, C/cm^(3−D)) and at equilibrium
  (`EquilibriumResult::gate_charge`).
  - Both assemblers share `GateNodes` (gate.hpp: per node the gate, its term and ψ_G; the row term; the charges).
  - Both assemblers' `set_bias` and the sweep's up-front check share `check_contact_bias` (contact_bias.hpp). The sweep's
    error names the point (context index), the contact (message) and the bias (value).
- OLD / NEW / REASON, intrinsic level (after the PR #16 review):
  - OLD: the legacy V_FB uses φ_semi = χ + Eg/2 − ψ_b V_T, i.e. it puts the intrinsic level at midgap.
  - NEW: ψ is referenced to the intrinsic level (n = n_ie e^ψ), which lies (kT/2) ln(Nv/Nc) above midgap. Φ includes
    that term, so every NiTCAD C-V and Id-Vg curve is the legacy one moved to higher gate voltage by 1.04 mV for
    silicon at 300 K. The legacy reproduction gate compares at V_G − 1.04 mV and still agrees to 1e-15.
  - REASON: the midgap form is inconsistent with the ψ both codes use. The error grows with the Nc/Nv asymmetry, e.g.
    about 39 mV for GaAs. Slotboom narrowing moves both band edges by half the narrowing, so it leaves E_i in place.
- OLD / NEW / REASON, gate reference:
  - OLD: the legacy row is κ(V_G − V_FB − (ψ_0 − ψ_b)). V_FB is computed for a substrate doping passed in separately,
    and ψ_b is the neutral potential of the node's own doping (`Device2D`, `psi_b_local`).
  - NEW: κ(V_G − Φ − ψ_0) plus the fixed charge. ψ_b cancels. Apart from the intrinsic-level term, the two forms are
    identical wherever the doping under the gate equals the substrate doping (every legacy MOS-C gate). The hand-written
    rows, with V_FB raised by the 1.04 mV, agree to 4.4e-16.
  - REASON: the electrode's Fermi level does not depend on the doping under it. The legacy form shifted the gate potential
    wherever the source and drain tails reach under the gate.
- OLD / NEW / REASON, gate charge:
  - OLD: the legacy `Qg` = C_ox(V_G − V_FB − φ_s) includes +qQ_f.
  - NEW: `gate_charge` is the charge on the electrode itself (the oxide flux), so Q_G + qQ_f + Q_semiconductor = 0.
  - REASON: it is the physical terminal charge. The capacitance dQ/dV is the same.
- `solve::Equations::equilibrium_poisson`, a `BiasOptions` choice: each point is thermal equilibrium (Poisson alone, every
  ohmic contact at 0 V, gates biased), as the legacy MOS-C solves it. That is the quasi-static C-V. `EquilibriumPoisson`
  gains `set_bias` (ohmic contacts must be at 0 V) and `gate_charges`; the run record lists `equations`. The sweep reads
  only the potential of an initial state, so it accepts one without densities.
- The run identity digests only what the sweep reads. In the quasi-static sweep it leaves out the mobility, SRH and Auger
  switches (and their settings) and the initial densities, and it never digests the work-function field of a
  polysilicon gate. Material parameters are digested whole.
- **Finding, a drift-diffusion MOS-C does not converge above threshold.** On the legacy MOS-C, Newton on (ψ, n, p) converges
  through accumulation and depletion, then stalls at V_G = 0 V, just below threshold (V_th = 0.093 V). The largest
  corrections sit on bulk minority electrons near the depletion edge (n ≈ 6e-14 scaled), and the residual of the surface
  electron row stays at 1e-4 to 1e-9.
  - Cause: the inversion layer has no ohmic contact of its own. Its electrons reach the substrate only through the depleted
    region, where n is some 1e-14 of the inversion density, so the electron subsystem is beyond double precision.
  - This is the physics of the low- versus high-frequency C-V, met as conditioning. The legacy never ran a MOS-C through
    drift-diffusion; its `Device2D` floors the relative density update at 1e-10 (M11-S5), which would not reach this
    (the corrections are 1e-3 relative on 1e-14 densities).
  - The quasi-static solve is the supported path for a MOS-C. A MOSFET, whose channel connects to the source and drain,
    converges through drift-diffusion in 5–7 iterations per point. A test records the stall so that a change is noticed.
- **Finding, subthreshold swing of the legacy MOSFET:** the legacy test records about 59.6 mV/decade for its MOSFET (5 nm
  oxide, N_A = 1e17). That is the thermal limit, with no body effect. NiTCAD gives 68.8 mV/decade on the same fixture,
  which is V_T ln 10 (1 + C_dep/C_ox) with C_dep at φ_s ≈ 0.7 V (68.1–71.7 between 2φ_F and φ_F). The legacy value is not
  consistent with its own parameters; the cause in the legacy code was not investigated (it cannot be run here). The
  legacy band (55–120) is kept and the body-factor bracket added.
- The MOSFET gates (about 9500 nodes, about 50 s in Release with Eigen SparseLU, 0.27 s per factorization) carry the hidden
  Catch2 tag `[.mosfet]` and run as the `solve_mosfet` ctest entry, in the Release configuration only.

**As built (Unit 15b, meshed insulators, electrodes and semiconductor-insulator interfaces; owner request, scope approved
by the owner with constraints on units, signs and exclusions):**
- `Region::material` is `std::variant<physics::Semiconductor, physics::Insulator>` (`device::Material`). `Device`
  gains `is_insulator(node)`, `relative_permittivity(node)`, `reference_node()` and `find_interface(a, b)`;
  `material(node)` requires a semiconductor node.
- `ContactKind::electrode` with `Electrode{kind, work_function_eV}`: electrostatic only (ψ fixed, no carrier rows, no
  current). Its nodes must be insulator nodes on a boundary patch. A polysilicon electrode is silicon's (φ_m = χ or
  χ + Eg of `silicon_parameters`): it has no semiconductor under it to take them from, unlike a lumped gate.
- `Interface` gains `fixed_charge_cm2` (Q_f, a sheet number density; the charge is q Q_f), `traps` and
  `recombination_velocity_n_cm_s` / `_p_cm_s`. They act on the semiconductor side of a semiconductor-insulator
  interface.
- Validation (each with a test): no semiconductor region; doping on an insulator node; an ohmic or gate contact node in
  an insulator, an electrode node in a semiconductor; an unknown electrode kind or a metal work function not positive;
  thermionic emission with an insulator side; charge, traps or recombination on an interface that is not
  semiconductor-insulator; Q_f not finite; a recombination velocity negative or not finite; traps outside the gap, with
  a density, cross-section or thermal velocity out of range.
- OLD / NEW / REASON, topology:
  - OLD: every connected part of the mesh graph needs an ohmic contact.
  - NEW: every connected part of the semiconductor nodes (joined by semiconductor-semiconductor edges) needs an ohmic
    contact, and every connected part of the graph an ohmic contact or an electrode.
  - REASON: carriers do not cross an insulator, so a silicon island enclosed by oxide has undetermined densities even
    when the oxide joins it to a contacted part; an oxide part needs its potential fixed. Without insulators the two
    rules are the old one.
- `results`: `interface_trap_charge` per declared interface in `EquilibriumResult` and `BiasPoint` (C/cm^(3−D), the
  traps' charge without Q_f); `gate_charge` includes electrodes; densities 0 and bands NaN on insulator nodes. The
  sweep's initial state need not have positive densities on insulator nodes. The run record hashes insulators,
  electrodes and interface charge, traps and recombination, only when present, so existing digests are unchanged.
- Bit identity: seven runs without insulators (1D and 2D silicon diodes, field mobility with Fermi–Dirac, a
  GaAs/AlGaAs thermionic junction with ionization, lumped MOS-C quasi-static in 1D and 2D and drift-diffusion) hash every
  field, band, current, charge, convergence record and run digest identically on `main` and on the branch.
- **Finding, legacy D_it charge:** `moscap.cv_sweep` with D_it reports Q_g = C_ox (V_G − V_FB − φ_s) − q D_it φ_s. By
  Gauss, C_ox (V_G − V_FB − φ_s) is already the gate charge and the trapped charge is −q D_it φ_s, so the legacy Q_g is
  −Q_s, the semiconductor charge, and its C = dQ_g/dV_G leaves out the traps' response, which a measured quasi-static
  C-V contains. NiTCAD reports the electrode's own charge. The legacy's φ_s(V_G), which the trap term does shape
  correctly, is the one reproduced (6.2, Unit 15b).

**As built (Unit 48, Schottky contacts; owner request and rulings 2026-10-24; DECISIONS.md SD1–SD9, SC1–SC17):**
- `ContactKind::schottky` with `Contact::schottky` (`SchottkyBarrier`): the boundary patch (its face areas are the
  contact areas), exactly one of a metal work function (Φ_Bn = φ_m − χ of the node's material) or the electron barrier
  Φ_Bn, and effective Richardson constants for electrons and holes (0: the material's emission velocity,
  `physics::emission_velocity_cm_s`, as at thermionic heterointerfaces). The device checks the values and the patch; the
  assembler refuses Φ_Bn outside [0, E_g(T)] at a node. Φ_Bp = E_g − Φ_Bn; band-gap narrowing lowers the hole barrier
  only.
- Rows (Crowell–Sze thermionic emission for both carriers, from Masszi 1983, eqs 35–36): ψ is Dirichlet at
  ψ_S = V/V_T + η_B − s, η_B = ln(N_c/n_ie) − Φ_Bn/kT, and n_B, p_B are the node's own densities at η_B under either
  statistics, so equilibrium carries no current; the continuity rows keep every box term and gain −K_n (n − n_B) and
  +K_p (p − p_B), K = v A in the thermionic edges' scaling. The term `SchottkyRows` (6.12.2) is the last of the isothermal
  table and overwrites the node's Poisson row. Equilibrium Poisson holds ψ_S; thermal equilibrium needs every Schottky
  contact at 0 V. The topology check counts a Schottky contact as a carrier contact.
- Currents: a Schottky contact's conduction current is the edge flux leaving its nodes, as an ohmic contact's (in steady
  state the emission sum); in transients and small signal the nodes' stored charge counts in the contact's charge, so the
  total currents are conserved (DECISIONS.md, Unit 48 as built: the SD5 deviation).
- Refused (invalid_input): with the electrothermal model, with the
  weighted terminal current (Unit 32). (A thermionic-emission interface was refused too until Unit 68 slice 2.)
- Deck `kind = schottky` with `barrier` or `work_function` and `richardson_n`, `richardson_p`; the device file stores
  the contact as a new optional record (no format version change); the run identity hashes the barrier; the CLI and app
  name the kind; render draws it as a metal contact. Example deck: `decks/schottky_diode_1d.deck`.
- Not built (SD9): image-force lowering, thermionic-field emission and tunnelling through the barrier, traps of the
  contact, a temperature-dependent work function. Without them the reverse current of a Schottky diode stays flat.

**As built (Unit 51, gate tunnelling; owner request and rulings 2026-10-28, GR1–GR11; DECISIONS.md GD1–GD10,
GC1–GC17):**
- Physics (`physics/gate_tunnelling.hpp`): the WKB transmission through piecewise-linear barrier segments, each
  segment's action in closed form with exact partials; the Tsu–Esaki current with a Fermi–Dirac supply on both sides,
  a fixed composite 4-point Gauss–Legendre rule (panels ≤ kT/2), the range cut at the barrier top or 40 kT above the
  highest level, and exact partials in the levels, the range ends and every barrier end.
- Insulator band data (`InsulatorParameters`): affinity, band gap, electron, hole and EVB tunnelling masses, 0 meaning
  absent. SiO₂'s are built in (χ 1.05 eV, E_g 9.0 eV, 0.50 m₀ for both carriers; owner ruling); any other insulator
  must give its own, and a path through an insulator without them is refused.
- Barriers (`assemble/gate_tunnels.cpp`): a lumped gate (Unit 12) tunnels through one t_ox segment with the stack's
  band data (SiO₂'s by default, or the contact's `oxide_*` keys); an `electrode` on a meshed insulator (Unit 15b)
  through a straight tensor-grid path from each semiconductor node with an insulator face, node to node through
  insulator nodes to the electrode, one segment per edge with its region's band data (stacks such as HfO₂ on SiO₂).
  A node with insulator faces on several axes has one path per face, each with its face's area. Paths are frozen
  geometry. No image-force lowering.
- Processes, per contact (`tunnelling = off | on | ecb, hvb, evb`): conduction-band electrons (ECB), valence-band
  holes (HVB) and valence-band electrons (EVB, polysilicon gates only). Self-consistent: the semiconductor node's
  electron and hole rows carry the fluxes with an exact Jacobian over the path's columns; the terminal current is
  their sum (per-process currents in `BiasPoint::tunnelling_ecb`, `_hvb`, `_evb`). Equilibrium carries none.
- Cost (GR11): each assembly computes the tunnel fluxes on worker threads alongside the other terms, bit-identical
  at any thread count; on the FinFET, evaluation costs 1.2× and the residual 1.4× those without tunnelling.
- Refused (invalid_input): with the electrothermal model, with quantum confinement (MLDA, Unit 47: not validated
  together; GR12), with the weighted terminal current (Unit 32), an electrode path on a mesh without tensor cells,
  tunnelling on an ohmic or Schottky contact.
- Deck keys on the contact and insulator region; the device file stores them as optional records (no format version
  change); the run record hashes them when present; the CLI table and app name the per-process currents.
- Validated analytically (no measured J–V source was accessible): Fowler–Nordheim and direct-tunnelling slopes; the
  self-consistent capacitor's current against the integral on its own bands to 1e-12 of the one-way flux, also on a
  germanium surface; meshed against lumped oxide within 2%; 2D and 3D against 1D and 2D within 1e-9; small-signal
  conductance and a transient's charge balance; the FinFET sweep converges at every point with tunnelling as without
  it, with I_G/I_D from 2e-6 near threshold to 1.2e-4 at 0.8 V. 23 hand mutants, all caught.
- Not built (owner exclusions): electrothermal tunnelling, a tunnelling term in the weighted current, paths on
  unstructured meshes, image-force lowering.

### 6.5 Input representation

The authoritative input is the in-memory C++ `device` description plus a solver-options struct. An
on-disk input format is **deferred** (R2) until concrete requirements exist. The input types must not depend on
any file format: no serialization types or format concepts inside them, and any future reader or writer depends on
them, never the reverse. The legacy wire format was a Python JSON `DeviceSpec` and is not carried over.

**As built (Unit 31, device files, the input deck and the batch runner; owner rulings 2026-10-15; R2 met for
inputs; DECISIONS.md DK1–DK11):**
- `io/device_file.hpp`: `save_device` / `load_device`, content kind 4 in the Unit 29 container. Every field of the
  description: the mesh, temperature, regions with every material parameter under its own key (absent keys take the
  parameter struct's defaults), node regions, doping, contacts (gate stacks, electrodes), interfaces (traps, charge,
  surface recombination), tensor cells (as their axes), thermal contacts and the P4 certificate. A loaded description
  goes through `Device::create`. `Device` gained `interface_certificate()` so a device can be written back.
- `deck/syntax.hpp`: the deck's grammar (DK1): `[kind name]` sections of `key = value` entries, comments, quoted
  values, line continuations; syntax errors name file and line.
- `deck/build.hpp`: the deck's meaning (the reference list of sections and keys is the header's comment): `[device]`,
  `[mesh]` (tensor axes from lists and `linspace` pieces, `straddle` interfaces, the 2D and 3D generators with
  patches, size boxes and planar interfaces, a `cuboid` shorthand, or a mesh file), `[region]` (a built-in material,
  parameter overrides by member path, boxes, polygons or seeds), `[doping]` (the Unit 16 analytic profiles),
  `[contact]`, `[interface]`, `[thermal_contact]`, `[models]`, `[solver]` (Newton, line search, step cutting, linear
  backend), `[equilibrium]` or `[sweep]` (series per contact and thermal contact, restart), `[output]`. Strict: an
  unknown section or key is an error (DK3); every error names its line (DK4). Lengths take `cm`, `um`, `nm` (DK5).
- `deck/run.hpp`: `run(plan)` solves the analysis and writes the outputs (device, mesh, sweep, a CSV table of the
  bias and terminal currents, the last completed point as a checkpoint), also for a sweep that stopped early; a
  restart continues after the checkpoint's point (DK9).
- `nitcad check|run <deck>` (`src/cli/main.cpp`, DK10): exit status 0, 1 (error), 2 (stopped early), 64 (usage);
  Ctrl+C stops the solver at its next check and the completed points are written.
- Gates (`tests/io/device_file_test.cpp`, 3 cases; `tests/deck`, 14 cases):
  - a 2D device using every part of a description (three regions, AlGaAs, an oxide with a one-ulp permittivity,
    an electrode, a thermionic interface, trap levels and bands, cells, two thermal contacts) and a 1D graph-mesh
    device with a gate and a P4 certificate round-trip bit for bit, and saving the loaded device reproduces the file
    byte for byte; foreign, damaged and invalid files are refused (a material or `Device::create` rejection
    included); absent parameter keys take their defaults, unknown keys are skipped;
  - the diode deck gives the hand-built diode's run identity (every input the solver reads equal), and its run
    equals the hand-built sweep bit for bit; the 2D generated deck equals the hand-built generator call (mesh
    digest and node regions), and the same deck on the saved mesh file gives the same run identity; a `cuboid` deck
    meshes the unit cube (volume and face areas exact to 1e-12);
  - a 2D tensor deck with an oxide box, a straddled interface, an electrode, contacts limited by boxes and a patch
    reaching into the oxide, material overrides, a Gaussian profile and interface traps builds what it says;
  - 29 mistakes each give their message and line (syntax errors separately, 10 more);
  - every output reads back (sweep, device, mesh, checkpoint, table with 17-digit values); a restart from a
    checkpoint at 0.3 V reaches the uninterrupted 0.4–0.6 V points to 1e-9 relative; a restart from a bias that is
    not a point, or from the last point, is refused; the equilibrium analysis equals `solve_equilibrium` bit for
    bit; a sweep stopped by its iteration limit writes its completed point;
  - the `nitcad` executable: `check` describes and writes nothing, `run` converges and writes, a bad deck exits 1
    with `file:line`, a stopped sweep exits 2, misuse exits 64.
- Mutation checks (23, the shell loop of Unit 28, no Python), all caught: device files (9: a parameter, the thermal
  record, a gate work function, the cells, a thermal velocity, a thermal resistance not written or read, absent keys
  not defaulted); the deck (14: repeated axis join points kept, the exponent `+` split, the contact region filter
  removed, box order reversed, the doping error's line, insulator thermal overrides, held series values, the
  series' exact last value, the `um` scale, quoted comments, the restart's skipped count, the checkpoint's point,
  bit-exact restart matching, the stopped exit status).
- Not in Unit 31: transient, small-signal and `trace_bias` decks and their results on disk (owner ruling, the next
  io unit); 2D structured boundary layers and per-region sizes in the deck; general 1D graph meshes; variables,
  expressions and includes.

**As built (Unit 43, transient, small-signal and trace analyses in the deck; approved and accepted by the owner
2026-10-17; DECISIONS.md AN1–AN8, AQ1–AQ5, AG1–AG8):**
- `[transient]`, `[small_signal]` and `[trace]` join `[equilibrium]` and `[sweep]`; a deck has exactly one of the
  five (`deck::Analysis`). Each key sets one option of `solve::TransientOptions`, `SmallSignalOptions` or
  `TraceOptions` (held in `Plan`); absent keys keep the C++ defaults; the run takes `Plan::options` (models,
  solver) as their `steady` options.
  - `[transient]`: `contact <name> = <waveform>`, a call of one `solve::Waveform` factory: `constant(v)`,
    `step(v0, v1, t)`, `ramp(v0, v1, t0, t1)`, `pulse(base, pulse, t_start, width[, rise, fall])`,
    `pwl(t v, ...)`, `sine(offset, amplitude, f[, delay, phase])` (AQ1); a contact not named is held at 0 V.
    `t_end` is required; times are in seconds (DK5 kept, AQ2).
  - `[small_signal]`: the operating points as `[sweep]` (one reader for both); `frequencies` required.
  - `[trace]`: `contact` and `end` required; `start <name>` per contact.
  - `thermal <name>` everywhere the run takes thermal-contact temperatures (one list for a transient or a trace).
  - `logspace(a, b, n)` is a series form (AQ5), with exact bounds.
- **Outputs:** `transient =` and `small_signal =` (Unit 42's files); a trace writes `sweep =`. Each analysis
  takes only what it writes; `checkpoint =` with `[transient]` is refused (AQ4); a small-signal checkpoint is its
  last operating point, a trace's its last point. CSV tables (AQ3): transient, per accepted step, time, step,
  order and per contact bias, total, conduction and displacement current; small signal, per point and frequency,
  the bias and G and C for every contact pair; trace, the sweep table. `restart` stays `[sweep]`'s (DK9).
- **The runner:** `check` describes each analysis; `run` prints progress per accepted step, per operating point
  and frequency, or per traced point; exit 2 when any run stops early, its completed part written.
- The message for a deck without exactly one analysis lists the five sections (the one change to existing
  behaviour).
- Gates (`tests/deck/analyses_test.cpp`, 6 cases; `analyses_run_test.cpp`, 3; 2 more in `run_test.cpp`):
  - every key reaches its option, the defaults are C++'s, every waveform form equals its factory, every mistake
    names its line;
  - each analysis run from a deck equals the C++ call on the hand-built diode bit for bit, run identity included;
    its files reload equal; its table's header, rows and a whole small-signal row;
  - the CLI for each analysis, a stopped transient and small-signal run (exit 2), a stopped transient's file;
  - existing decks unchanged: `main`'s deck and validation assembly traces byte-identical (AG1).
- Mutation checks (25), all caught (DECISIONS.md, Unit 43).
- Not in Unit 43: restart of the new analyses, a transient or small-signal run from a checkpoint (`initial`),
  harmonic balance, unit suffixes on times. (All but harmonic balance came in Unit 61, below.)

**As built (Unit 61, restart of transient, trace and small-signal runs, `initial`, unit suffixes; DECISIONS.md
RD1–RD7, RG1–RG9):**
- Units (RD1): a time is in s or carries `s`, `ms`, `us`, `ns`, `ps`, `fs`; a frequency is in Hz or carries `Hz`,
  `kHz`, `MHz`, `GHz`, `THz`. The value is read by shifting the decimal exponent in the text, so `2.5ns` is the same
  double as `2.5e-9`. A unit of the other kind, an unknown unit, or a unit on a voltage names its line. Waveform
  arguments are read by position (a pulse's times, a sine's frequency).
- `initial = <checkpoint>` (RD2) in `[sweep]`, `[transient]`, `[small_signal]` and `[trace]`: the checkpoint's fields
  are the first state's starting guess. Its bias need not be the run's. It is never given with `restart`, and a
  transient's checkpoint is refused there (use `restart`).
- Transient resume (RD3, RD4): `results::TransientResume` holds the 1–3 history states (state, storage, traps,
  charges), the last accepted point, its time, the next step, the landing index, the attempt index and the run's
  identity without its initial state. `solve_transient(..., resume)` continues as the uninterrupted run would, bit
  for bit. It refuses another run's state, the final step, a state with `initial`, and nonlocal tunnelling (its paths
  are not in the state). `[transient] checkpoint =` now writes the last accepted step with this state (AQ4 revised),
  and `[transient] restart =` continues from it.
- Trace resume (RD5): `results::TraceResume` (`Sweep::resume`) holds the scaled state with λ, the tangent, `ds`, the
  kept arc-row entry, the attempt and point counts, the metric's current floor, the last accepted point, the identity
  and whether the trace finished. It is taken at each acceptance, so a trace stopped by a later attempt resumes from
  its last point and replays those attempts. `[trace] restart =` and `checkpoint =` work as for the transient.
- Small-signal restart (RD6): `[small_signal] restart =` continues after the checkpoint's operating point, as the
  sweep's (DK9).
- Checkpoints (6.6): `io::Checkpoint::kind` is steady (absent: every older file), transient or trace, with the
  resume record bit for bit. A trace checkpoint is still a steady point for a sweep or for `initial`. A restarted
  run's files hold the steps after the checkpoint, the first being the checkpoint's own (RQ8).

**As built (Unit 62, density-gradient confinement: input, results and restart; DECISIONS.md QP1, QP9, QP11–QP12,
QV11–QV12):**
- **`[models]` keys.**
  - `quantum_confinement = density_gradient` is the third value of the Unit 47 key, so it excludes MLDA by
    construction.
  - `dg_mass_n` defaults to 0.328, `dg_mass_p` to 0.49, and `dg_gamma_n` and `dg_gamma_p` to 1. These are
    QP0's cited defaults.
  - The run record names the model, the masses, γ, each insulator's penetration lengths and the continuation
    rungs used.
- **Results (6.6).**
  - Fields files carry `quantum_potential_n` and `quantum_potential_p` (Λ in eV); small-signal fields files
    carry them too.
  - `analysis::compare` tallies Λ at the potential tolerance.
  - Plot and app fields: `Ln`, `Lp`, `Ec_eff` and `Ev_eff`, listed only when a result has Λ.
  - `results::RunRecord::warnings` holds the QP9 continuation note and the QP15 coarse-mesh scan (|Λ| > 10 kT
    in the bulk). The CLI prints them as `warning: …`.
- **Checkpoints and restart.**
  - A checkpoint holds Λ with the state. A restart whose `[models]` confinement differs from the checkpoint's
    is refused in all four restart paths.
  - A sweep restart meets Unit 61's steady standard, 1e-9 (QV12, ruled (a)). A transient resume is bit for bit.
- **Refused.** Mesh adaptation of a density-gradient run: the field transfer does not carry Λ.

### 6.6 Result representation

`results` holds fields indexed by mesh node, terminal quantities per bias point, and a run record
(inputs hash/identity, options, per-iteration convergence history, converged flag). It is plain data.
An on-disk result format was deferred (R2), under the same independence rule as 6.5; it is met for sweeps and
checkpoints (Unit 29) and for transient and small-signal runs (Unit 42), each with the run's provenance.

**As built (Unit 10, `include/NiTCAD/results/`, header-only, depends on `base` only):**
- `NodeFields`: potential, n and p per node.
- `IterationRecord` and `ConvergenceRecord`: per iteration the full correction and the residual before it; the converged
  flag; the smallest pivot ratio.
- `EquilibriumResult`: fields and convergence.
- `BiasPoint`: the bias per contact, fields, terminal currents, edge currents and convergence.
- `RunRecord`:
  - `input_identity`, a 64-bit FNV-1a digest of the mesh, device, options, bias points and initial state, hashing
    doubles by their bit pattern. It identifies a run on one build; it is not a cross-machine checksum (6.8).
  - `settings`, the options as (name, value) pairs. These are plain pairs because `results` may not depend on `solve`.
- `Sweep`: the run record, the completed points, and `stopped` (the error that ended the run early, if any) with
  `unfinished` (the convergence history of the point being solved then).
- No file format (R2). `results` has no test directory of its own: it is plain data, exercised through the solve tests.
- Later units add fields: the band diagram and current resolution (Unit 15), the interface trap charge (Unit 15b).
- `Transient` (Unit 21, `results/transient.hpp`): the run record, a `TimePoint` per accepted step (time, step, order,
  error ratio, bias, total, conduction and displacement current per contact, contact charges, trapped charges,
  convergence), `TransientSnapshot`s (fields, band diagram, edge currents, trap occupancies) at t = 0, the output times
  and t_end (or every step on request; every step of a large run would be gigabytes), the rejected-step count, and
  `stopped` / `unfinished` as `Sweep`.
- `SmallSignal` (Unit 22, `results/small_signal.hpp`): the run record, the contact count, the frequencies, and per
  bias point the operating point (a `BiasPoint`), the admittance matrix Y_ij (complex, S/cm^(3−D), row-major per
  frequency), the linear solve's pivot ratio and backward error, the resolution of each column, and the small-signal
  fields (δψ, δn, δp per volt on each contact) at the requested frequencies; `stopped` / `unfinished` as `Sweep`.
  Helpers give G = Re Y and C = Im Y / ω.
- Unit 19: `trace_bias` returns a `Sweep`: its points in trace order (the bias may fall back through a fold), each
  `BiasPoint`'s bias the full contact vector and its convergence the corrector's; `stopped` / `unfinished` as a sweep.

**As built (Unit 29, the io layer: files and checkpoint/restart; owner approval of the layer 2026-10-09; R2 met for
meshes, sweeps and checkpoints; DECISIONS.md IO1–IO7):**
- `io/files.hpp`: `save_mesh` / `load_mesh`, `save_sweep` / `load_sweep`, `save_checkpoint` / `load_checkpoint`,
  `mesh_digest`. The in-memory types are unchanged and know nothing of the format; `io` depends on `base`, `mesh` and
  `results` only, and `solve` does not use it.
- **Container:** magic `NiTCADio`, format version (1), content kind, payload length, payload, FNV-1a 64 checksum of
  the payload; all integers little-endian, doubles by IEEE-754 bit pattern, so every value reads back bit for bit
  (NaN, −0, denormals and infinities included). A different version, another content kind, a length or checksum
  mismatch, truncation or appended bytes are `invalid_input` ("corrupt or incompatible file: ...").
- **Records** (`src/io/record.hpp`, private): fields keyed by 16-bit keys with 64-bit lengths, nested records,
  repeated keys as lists. Readers skip unknown keys and default absent ones, so the format can gain fields without a
  version change; removing or retyping a field needs one.
- **Atomic writes:** the file is written as `<name>.tmp`, flushed, closed and renamed over the target
  (`std::filesystem::rename`, which replaces on Windows); a failure removes the temporary and leaves an existing
  target untouched (`resource_exhausted`).
- **Meshes** load through `Mesh::from_parts`, so a loaded mesh is validated like any other.
- **Checkpoint:** the mesh digest and node count, the run identity, the bias, the thermal-contact temperatures and the
  node fields of one converged point. `load_checkpoint` refuses a checkpoint written for another mesh (digest) or
  with fields of the wrong length. A restart is `sweep_bias(device, remaining, options, &c.fields)` with
  `options.step_control.initial_bias_V = c.bias_V` so the first restarted step can be cut (Unit 28).
- Iteration records carry Unit 30's step fraction (convergence key 6); a file without it (written before Unit 30)
  loads with full steps, which is what those runs took (IO2).
- Gates (`tests/io`, 10 cases; `tests/solve/restart_test.cpp`, 2 cases):
  - every record type round-trips bit for bit; the layout is little-endian; unknown keys are skipped, absent keys
    defaulted, malformed records refused;
  - 1D, 2D and 3D graded tensor meshes round-trip exactly with equal digests; a one-ulp coordinate change changes
    the digest;
  - a sweep with every field set (bands with NaN, tunnel paths, thermal quantities, pivot ratio, step fractions, stopping error with
    context, unfinished history) round-trips exactly; a missing file, another kind, a flipped payload byte, a
    truncated file, appended bytes, another version and a text file are refused; a second save replaces the first
    and leaves no temporary; an unwritable path is an error;
  - the legacy diode swept 0–0.6 V equals a sweep stopped at 0.3 V, checkpointed to a file and restarted, to 1e-9
    relative (fields and current; the restart passes the state through physical units, as Unit 10's chain of
    one-point solves); a restart from the loaded checkpoint and from the in-memory state are identical bit for bit,
    run identity included; a solved sweep saved and loaded is unchanged.
- Mutation checks (13, the shell loop of Unit 28, no Python): all caught, one after a test was added (a loosened
  length check accepted appended bytes): the checksum unchecked, the checkpoint's mesh unchecked, the sub-step count,
  the pivot ratio or the error's index not written, a patch name altered, big-endian writes, a copy instead of the
  rename, the length check loosened; and for the step fraction, not written, no default for old files, a wrong
  default (the last two caught by a hand-built pre-Unit-30 file).
- Not in Unit 29: device descriptions on disk and a text input deck (the next io unit), transient and small-signal
  results, compression, a build/version stamp in the file, file locking.

**As built (Unit 32, low-current accuracy: the weighted terminal current; owner rulings 2026-10-15; DECISIONS.md
W1–W8):**
- `BiasOptions::weighted_current` (off by default) gives every steady point (`sweep_bias`, `solve_bias`,
  `trace_bias`) `BiasPoint::weighted_current` and `weighted_current_resolution`, per contact, in the unit and sign of
  `terminal_current`. With it off nothing changes: fields, currents, run identities and files are bit-identical.
- The current (`src/solve/weighted_current.hpp`, private): I_c = Σ over edges of (J_n + J_p)_e (w_a − w_b), w = 1 on
  contact c and 0 on the other ohmic contacts. By summation by parts of the nodes' total-current balances it is the
  contact current for a solved state whatever w is (W1); pair generation and recombination cancel in the total
  (W3). w solves the Laplace problem weighted by each edge's conductance (half its one-sided flux terms,
  `DriftDiffusion::edge_flux_terms`), so it is flat in heavily doped regions, whose edge currents are differences of
  huge fluxes, and varies in depletion regions and channels, where the current is resolved (W2).
- Its resolution: the adjoint estimate of the Newton residual's effect, measured as the change of I_c over one more
  Newton correction with w held fixed, plus the rounding of the weighted edges (W4).
- Refused with nonlocal tunnelling and the quasi-static sweep (W6). `analysis::current_curve` reads it when present
  (W7); sweep files store it (keys 16 and 17, only when on); the deck's `[solver] weighted_current = on` and its
  CSV table carry it (W8).
- Gates (`tests/solve/weighted_current_test.cpp`, 7 cases; `[.mosfet]` case in `mosfet_test.cpp`):
  - the legacy diode: equal to the contact current within both resolutions at 0–0.6 V, J(0.5 V) = 1.280e-2 A/cm²
    within 1%, the currents summing to zero;
  - off, every field, contact current, resolution and iteration count is identical to a sweep with it on, and the
    run record names it only when on;
  - the ideal-diode law below the contact current's resolution: an n⁺ (1e19) / p (1e17) diode without
    recombination follows J₀(e^{V/V_T} − 1) within 0.5% (measured 0.1%) from 0.05 to 0.5 V, each current more than
    100 times its resolution; seven of the points are below the contact current's floor;
  - equal to the contact current (within both resolutions, and 1e-6 relative; 1e-4 at reverse bias, where the
    contact current's own noise is 2e-5) with Fermi–Dirac statistics, incomplete ionization, field mobility,
    reverse generation, impact ionization, local tunnelling, electrothermal coupling, a thermionic heterojunction,
    and an oxide interface with fixed charge, traps and surface recombination under an electrode;
  - a state stopped at `tol_update` = 0.5: the resolution covers its error, and where the error is real (22 times
    the current at 0.1 V) equals it within 1% (measured 3e-6);
  - every traced point carries it; refusals named;
  - the MOSFET (Release, `[.mosfet]`): resolved at every Vg from −1 to 1 V, rising, Kirchhoff to its resolution, equal
    to the contact current where that is resolved; the off-state plateau (3.50e-13 A/cm) independent of Vg within
    2%; the swing narrowing to 70.55 mV/decade at threshold; `on_off_ratio` at −1 V a value (9.0e11); without SRH the
    plateau within 10% (measured 4.8% lower) and the subthreshold current within 1% (diffusion, not generation).
- Mutation checks (14), all caught (DECISIONS.md, Unit 32).
- Not in Unit 32: transient and small-signal weighted currents (displacement-current terms), nonlocal tunnelling (a
  path term), a weighted current per region or cut chosen by the user.

**As built (Unit 42, results and provenance; approved and accepted by the owner 2026-10-17; DECISIONS.md PV1–PV7,
PD1–PD5, PG1–PG8):**
- `results::Provenance`, in every `RunRecord`: the build (version, git revision and a `dirty` flag, build type,
  compiler, Eigen version), the Eigen cache sizes products are blocked by (fixed, 6.8), the loaded MKL runtime's
  version, the OS version, the processor's brand string and logical CPU count, the start (UTC, ISO 8601, to the
  millisecond) and the wall time. No host or user name (PD3). The linear backend and its threads are already
  settings and are not repeated.
- **Not part of the input identity** (PV2): run identities and checkpoints written before Unit 42 stay valid.
- **Where it comes from:** `cmake/build_info.cmake` writes the generated `NiTCAD/build_info.hpp` at every build,
  replacing it only when its text changes, so a build after no change recompiles nothing and a new revision
  recompiles `src/solve/provenance.cpp` alone. Without git the revision is `unknown`. `linalg::eigen_build()` gives
  Eigen's version and sizes; `solve::provenance()` adds the run-time facts. Every `make_run_record` attaches it, and
  the four public runs (`sweep_bias`, `solve_transient`, `solve_small_signal`, `trace_bias`) set `wall_s` when they
  return.
- **Files:** sweeps (run-record key 3) and checkpoints (key 7, `io::Checkpoint::provenance`) carry it, every field
  optional on read (IO2); files without it load with an empty provenance. No format version change. Two runs of
  one deck give files that differ in the start and wall time (PD2).
- **Transient and small-signal files** (content kinds 5 and 6): `io::save_transient` / `load_transient`,
  `save_small_signal` / `load_small_signal`; every field bit for bit, complex values as (real, imaginary) pairs.
  Each point's admittances are one array of frequencies × contacts² values and its resolutions one of
  frequencies × contacts, so a loaded run's `admittance(point, frequency, i, j)` stays in bounds; a snapshot of a
  missing time point, an order outside 0–2 and fields of a missing contact are refused. A trace is a `Sweep` and
  goes through `save_sweep`. R2 is now met for every result type.
- **The runner:** `nitcad --version` prints the build on one line; `nitcad run` prints the build, the platform, the
  start and the wall time after the files it wrote. The CSV table is unchanged (PD4). The version stayed `0.0.0`
  until a release policy existed (PD5); it is 0.1.0 under Unit 60's policy (9).
- Gates (`tests/solve/provenance_test.cpp`, 3 cases; `tests/io/provenance_test.cpp`, 2; `tests/io/run_files_test.cpp`,
  5; ctest `cli_version`):
  - every public run records a true provenance (the revision a commit of the source's history, the cache sizes,
    the MKL version only with a runtime loaded, the CPU count, the start's format, 0 < wall time ≤ the call's);
    two records of one input made at different times share the identity;
  - provenance round-trips in sweeps and checkpoints; `tests/io/fixtures/pre_unit42/` (files written by `nitcad`
    from `main` at `67e8fe5`) load with an empty provenance;
  - transient and small-signal runs with NaN, −0, infinities, denormals, stops and unfinished histories round-trip
    bit for bit; truncation, a flipped byte, appended bytes, other kinds and shapes that do not fit are refused;
  - **no numerical change** (PG1): with `--order decl`, one MKL configuration and P-core pinning, every one of the
    362 test-case blocks of `main`'s assembly traces over the nine traced entries is byte-identical, run
    identities included.
- Mutation checks (29), all caught (DECISIONS.md, Unit 42).
- Not in Unit 42: deck analyses for transient, small-signal and trace runs (PD1: the next unit); visualization
  formats (Unit 25); cross-machine comparison (6.8, Unit 60); compression; file locking.

**As built (Unit 45, generation-recombination rates and the mesh digest in results; approved and accepted by the
owner 2026-10-21; DECISIONS.md RS1–RS6, RQ1–RQ4, RG1–RG8):**
- `results::RateFields` in `BiasPoint` and `TransientSnapshot` (so in sweeps, traces, transient snapshots and
  small-signal operating points): per node, in cm⁻³ s⁻¹, each mechanism's net recombination R − G — SRH, Auger,
  radiative and impact ionization (one vector each), the interfaces and band-to-band tunnelling per carrier (the
  interfaces' as an effective volume rate at interface nodes), and the net per carrier. Read by
  `assemble::DriftDiffusion::rates`, which evaluates each term alone and takes its continuity rows over the node's
  volume, so they are the residual's; stored by default (`BiasOptions::store_rates`, deck `[solver] rates`).
- `RunRecord::mesh_digest` (`mesh::graph_digest` of the device's mesh), outside `input_identity`; files store it and
  the rates in optional records (older files load with neither); `nitcad plot` refuses a result whose digest is not
  the device mesh's and draws `R`, `srh`, `auger`, `radiative`, `surface`, `Gii` and `Gbtbt`.
- Gates: at every node of converged states the stored edge currents' divergence equals q U V per carrier (every
  mechanism, incl. interfaces, nonlocal tunnelling, electrothermal); equilibrium rates vanish; assembly traces
  byte-identical to `main`'s; round trips bit for bit. Cost: no measurable time, sweep files +40–46%. 21 mutants
  caught.

### 6.7 Error policy (R1, decided)

- **Recoverable errors** are returned as `std::expected<T, NiTCAD::base::Error>`: invalid input, a degenerate
  mesh, a singular or inaccurate linear solve, Newton non-convergence, cancellation. The caller decides what
  to do. Loud failure on invalid input is kept: nothing is silently clamped.
- **Exceptions** are used only for exceptional conditions and programmer errors (violated preconditions or
  invariants, allocation failure). Which mechanism enforces programmer-error preconditions (exception,
  assertion or terminate) is open (Q2).
- **No exceptions in hot numerical kernels or Newton iterations.** Model evaluation, assembly loops, the
  Newton loop and the linear-solver interface report failure by value. Where a dependency can throw, the
  layer that calls it converts the exception to an error value at its boundary.
- `Error` is a small typed value: a category (invalid input, degenerate mesh, singular system, inaccurate
  solve, non-convergence, cancelled), a message, and optional context. The category list is a proposal, to be
  confirmed at Unit 2.
- The legacy uses a typed C++ exception hierarchy (`core/include/tcad/base/errors.hpp` [verified]); the new
  design keeps its categories as values, not as exception types. Two legacy rules are kept: a clamp used
  during Newton overshoot must not be applied to the final converged value, and a linear solve whose accuracy
  check fails is an error. The legacy check was relative residual above 1e-6, for PARDISO only [verified, `CLAUDE.md`];
  the new one is the componentwise backward error, for every backend (6.10, "As built", and the review that motivated it).
- `std::expected` needs `<expected>` in the pinned MSVC toolset; verified in V1.
- **Precondition macro (Q2, decided):** one project macro, `NITCAD_EXPECTS(cond)`, always on in debug and release. On
  violation it logs file, line and condition, then fails fast (`std::abort` or `__fastfail`). It never throws.
  Preconditions are tested by testing the predicates, since Catch2 has no death tests. `__fastfail` vs `abort`
  behaviour under a debugger is not tested. Keep the macro thin: C++26 contracts may replace it.
- **Error shape (Q4, decided):** `enum class ErrorCode : std::uint8_t { invalid_input, degenerate_mesh,
  singular_system, inaccurate_solve, non_convergence, cancelled, resource_exhausted }` and
  `struct Error { ErrorCode code; std::string message; std::optional<ErrorContext> context; }`, where `ErrorContext`
  holds an optional index (node, edge, row or bias step) and an optional numeric value (residual or tolerance).
  There is no "internal error" code; internal bugs go through `NITCAD_EXPECTS`. The `std::string` allocates only on
  the error path, never on the success path.

### 6.8 Determinism and reproducibility

- Agreement between runs, machines and implementations is defined by **tolerances**, never by bit-identity
  digests. The legacy found that its bit-identity goldens pin one machine's floating-point summation order
  and must be regenerated per machine (`CLAUDE.md`, "Python/testing" [verified]); they are not carried over.
- Same input, same thread count, same build: results must be reproducible.
- A kernel may use threads only if its result is identical across thread counts (parallelize over the output
  index, never accumulate in thread order). Legacy default is 1 thread for that reason
  (`core/include/tcad/runtime/threads.hpp` [verified]).
- A multithreaded linear solver may differ at round-off between thread counts (legacy `CLAUDE.md` on MKL
  PARDISO [verified]); results then need tolerance-based comparison.
- **The CPU a run executes on must not change its result** (owner decision, Unit 41, 2026-10-17). On a hybrid
  CPU, Eigen used to block its matrix products by the cache sizes of whichever core ran the first product. P and
  E cores report different L1 sizes, so SparseLU results differed in the last bits between P-core and E-core
  runs. That was enough to change Newton iteration counts.
  - The Eigen backend now fixes the cache sizes before its first analysis (`src/linalg/eigen_sparse_lu.cpp`). The
    values are the development machine's P-core ones (L1 48 KiB, L2 3 MiB, L3 20 MiB), which keep its P-core
    results.
  - The blocking therefore no longer depends on the CPU. The probe `nitcad_eigen_blocking_probe` (ctest
    `linalg_eigen_blocking`) runs one pinned process per logical CPU and requires identical bits.
  - Bit-identity across different machines is still not promised. Tolerances stay the contract. Other
    differences between CPUs are unexamined, and MKL PARDISO's CPU dispatch is unverified.
- **Cross-machine comparison (Unit 60; DECISIONS.md XC1–XC6).** OLD: the 11.3 row asked for "cross-machine
  checksums". NEW: a comparison by tolerances. REASON: a digest of rounded values flips whenever a value lies near
  a rounding boundary, and it says nothing about how far apart two results are.
  - `analysis::compare_sweeps` (`analysis/compare.hpp`) first checks structure exactly: points, contacts, nodes, the
    bias per point, which optional quantities exist, and whether the run stopped. A mismatch is `not comparable`,
    with the reason. Then, per quantity, it reports the largest difference, its ratio to the allowance and where it
    occurs. Defaults: currents 1e-6 relative plus the larger of the two runs' resolutions (each run's own floor);
    charges 1e-6 relative plus 1e-30; ψ 1e-6 V; n and p 1e-6 relative against 1e-8 of the point's largest density;
    temperatures 1e-6 K. The input identity and mesh digest are reported, not gated: mesh generation calls CRT
    math that may take other paths on another CPU.
  - `nitcad compare <a> <b> [--rtol] [--potential-tol]` prints one line per quantity and both runs' build and CPU.
    Exit 0 match, 4 differ, 1 unreadable or not comparable, 64 usage.
  - **References:** `tests/cross_machine/` holds the sweeps that `examples/pn_diode_1d.deck` and
    `examples/mosfet_2d.deck` write on the development machine (Eigen SparseLU). The ctests `cross_machine_*` run
    each deck and compare, so every CI run compares two machines. A reference is regenerated only after an
    intended change, which makes the change MINOR (9). Measured: a Debug build against the Release references
    gives a largest ratio of 2.1e-6 (the diode's current; ψ 1.1e-10), and the MOSFET is bit-identical. On the CI
    runner (AMD EPYC 7763; the references come from an Intel Core Ultra 5 225F) Release is bit-identical for both
    decks and Debug gives the same ratios (DECISIONS.md Unit 60, XG4).
  - Not compared yet: transient and small-signal files, edge currents and rates (derived from the compared
    fields), and PARDISO runs.

### 6.9 Threading, worker execution, cancellation, progress

- The numerical core is single-threaded by default (6.8).
- The application runs every solve on a **worker thread**, never on the UI thread. The worker owns the
  solver objects; the UI thread owns the windows.
- **Cancellation:** `solve` accepts a cancellation token (C++20 `std::stop_token` is the candidate) checked
  at safe points: between Newton iterations and between bias steps. A cancelled run returns a typed
  "cancelled" outcome and keeps the partial results. Cancellation is not possible inside a single linear
  factorization or solve. That latency is a stated limit.
- **Progress:** `solve` reports through a callback or observer interface (bias point, iteration,
  residual norm, convergence flag). The solver never calls UI code. The worker forwards progress to the UI
  thread by posting a Win32 message.
- This requires no extra layer: the token and observer types are defined in `solve`; the `app` layer owns the thread.

**As built (Unit 10, `solve/control.hpp`, `solve/bias.hpp`):**
- `RunControl{std::stop_token stop; std::function<void(const Progress&)> progress}`. It is accepted by `solve_equilibrium`,
  `solve_bias` and `sweep_bias`.
- **Safe points:** the token is checked before every Newton iteration, the first included, and between bias points.
- **Progress:** an event after every Newton iteration, with phase (equilibrium or bias), point, point count, iteration,
  update, residual and converged flag. Events are strictly increasing in (phase, point, iteration), and the bias events are
  exactly the points' convergence records. The callback runs on the solving thread; it must not throw or re-enter the solve.
- **`sweep_bias(device, points, options, initial, control)`:**
  - It solves the points in order, each started from the previous one, with one system and one linear solver, so the
    pattern is analyzed once.
  - Invalid input is an `std::expected` error before anything runs.
  - Once running, a cancelled or failed sweep is still a value: it keeps the completed points, with `stopped` (`cancelled`
    and the point or iteration in the context, or `non_convergence`, `singular_system`, ...) and `unfinished`.
  - `solve_bias` is a sweep of one point and returns a stopped run as its error. `newton_solve` fills a
    `ConvergenceRecord` whatever the outcome, and takes the stop token and an iteration observer.
- Not built here: the worker thread and the Win32 message posting belong to `app` (L8). A test runs a sweep on a
  `std::jthread` and cancels it from the main thread deterministically (the worker pauses in a progress event until the
  stop is requested).
- Cancellation latency is at most one residual evaluation, factorization and solve, as stated above; the factorization
  times measured in 6.10 (Known limits) bound it.
- Unit 21: `solve_transient` takes the same `RunControl`. The token is also checked before every step attempt; a
  cancelled run keeps its accepted steps. `Phase::transient` events carry the step attempt as point (point count 0,
  not known in advance) and the step's end time in the new `Progress::time_s`.
- Unit 22: `solve_small_signal` takes the same `RunControl`: the operating points report as a sweep, then one
  `Phase::small_signal` event per frequency of each point (the frequency's index + 1 as iteration, the largest backward
  error as residual, the frequency in the new `Progress::frequency_Hz`). The token is checked before every frequency;
  a cancelled run keeps its completed points.
- Unit 19: `trace_bias` reports its starting point as a sweep (`Phase::bias`, point 0 of 1), then every step attempt
  with `Phase::bias`, the attempt's index + 1 as point and point_count 0 (unknown in advance). The token is checked
  before every step and in the corrector; a cancelled trace keeps its accepted points.

### 6.10 Linear solver interface (D3)

`linalg` exposes a small backend-neutral interface. Eigen SparseLU is the first backend and the default; PARDISO
followed in Unit 18 (opt-in, below), and GMRES-ILUT, the first iterative backend, in Unit 44 (opt-in, below). The
interface must be shaped so adding them
needs no redesign of callers:

1. The input is a sparse matrix in a `linalg`-owned storage type plus right-hand sides. Eigen types are an
   implementation detail of the Eigen backend and do not appear in the interface.
2. Pattern analysis, numeric factorization and solve are separate steps, so a backend can reuse symbolic
   analysis across Newton iterations. The legacy `DirectSession` keeps its symbolic analysis across Newton
   iterations (`CLAUDE.md` [verified]). A backend that cannot reuse it simply repeats the analysis.
3. Backend choice and options (tolerance, iteration limit, preconditioner) are explicit
   configuration values, not environment variables. The legacy used environment variables such as
   `PYTCAD_LINSOLVE_BACKEND` (`CLAUDE.md` [verified]); they are not carried over.
4. Every solve returns `std::expected` with diagnostics (backward error, relative residual, refinement steps, and
   iteration count where it applies). Direct and iterative backends share one result shape. A solve that fails the
   accuracy check is an error even if the backend itself reported success (legacy: PARDISO perturbs tiny pivots
   instead of failing [verified]).
5. Thread count is part of backend configuration and defaults to 1 (6.8).

**Neutrality check (Q5, decided):** Unit 3 adds no second backend. Neutrality is proved mechanically and behaviourally:
a build test compiles the public `linalg` headers in a translation unit with no Eigen include path, so an Eigen type
leaking into the interface fails the build; and all Unit 3 tests are written against the interface only. Whether one
interface fits both direct and iterative backends stays unproven until one is requested.

**As built (Unit 3, `include/NiTCAD/linalg/`):**
- `SparseMatrix`: CSR with `std::int32_t` indices (Eigen's and LP64 PARDISO's index type), built from triplets.
  Duplicates are summed in input order; explicit zeros stay in the pattern; values can be rewritten in place, the pattern
  cannot. Bad dimensions or indices are `invalid_input`. It is `BasicSparseMatrix<Scalar>` for `Scalar` = `double`
  (`SparseMatrix`) or `std::complex<double>` (`ComplexSparseMatrix`), both compiled once in `sparse_matrix.cpp` (A5).
- `LinearSolver::create(SolverConfig)` validates `backend`, `threads` (Eigen SparseLU: exactly 1), `equilibrate`
  (default on), `max_backward_error` (default 1e-8), `max_refinement_steps` (default 1) and `min_pivot_ratio`
  (default 1e-11; must be 0 when not equilibrating).
- `analyze`, `factorize` and `solve` are separate. `factorize` re-analyzes whenever the pattern differs from the analyzed
  one, so a caller is always correct and the `analyses()` and `factorizations()` counters show the reuse. A failed analysis
  or factorization keeps nothing, so the next call analyzes afresh (legacy behaviour). With Eigen SparseLU the reusable part
  is only COLAMD and the elimination tree (2–6% of a 2D factorization, 0.1% of a 3D one, measured); the rest is redone
  every time because row pivoting depends on the values.
- Everything below lives in `LinearSolver`, so every backend gets it identically (linalg hardening, after the Unit 3 review):
  - **Equilibration:** rows, then columns, scaled by powers of two (exact). On a coupled system with rows scaled 1e±20
    and columns 1e±10 it took the forward error from 5.6e-4 to 4.3e-12.
  - **Singularity:** an empty row or column (analysis), an all-zero row or column, an exactly zero pivot, or a
    smallest-to-largest pivot ratio below `min_pivot_ratio` is `singular_system`, with the row or the original column as
    the index. The ratio catches a floating region, whose last pivot is at rounding level rather than zero. It is a
    heuristic. Measured on equilibrated systems: floating regions 1e-16 to 2.3e-14; well-anchored valid systems at
    least 2.7e-8, including graded meshes up to a 1e8 spacing ratio. Weakly anchored valid systems overlap the singular
    range: a region tied to the rest only by a zeroth-order term δ (relative to its couplings) gives about n·δ/2, and one
    joined by a single weak link w about w/2. With n = 1000, δ = 1e-14 or w = 1e-12 is rejected, although both solve
    with backward error 1e-16; an SRH-only floating body on a fine mesh can reach this range. A non-finite pivot
    (overflow during elimination) is `inaccurate_solve`.
  - **Acceptance:** the componentwise backward error max_i |b − Ax|_i / (|A||x| + |b|)_i (Oettli–Prager, with the
    Arioli–Demmel–Duff denominator in column-equilibrated units where that one is at rounding level) must not exceed
    `max_backward_error`, after up to `max_refinement_steps` of iterative refinement (stopping at the first step that
    does not reduce it, keeping the better iterate). It replaced `||Ax − b||₂/||b||₂ ≤ 1e-6`,
    which measured the condition number rather than the solve: it rejected a backward-stable 1D Laplacian with
    n = 600,000 and accepted a solve with 0.06% forward error on a badly scaled system. `||Ax − b||∞/||b||∞` is still
    reported.
  - Non-finite A or b is `invalid_input` and names the row. `std::bad_alloc` is caught at this boundary and becomes
    `resource_exhausted`. Shape mismatches, overlapping b and x, and use of a moved-from solver go through `NITCAD_EXPECTS`.
  - Measured cost of these checks: 1–5% of an Eigen factorization (2D 30k–120k unknowns, 3D 24k), within timing noise.
- Backend: Eigen SparseLU with COLAMD ordering, in `src/linalg/eigen_sparse_lu.*` (private), linked `PRIVATE`. It keeps a
  column-compressed copy of the pattern and a CSR-to-CSC position map, so each factorization only scatters values. It
  `static_assert`s Eigen 5.0.1, because its failure handling depends on that version's internals (message text, `info()`
  unset on allocation failure, the supernodal pivot storage, COLAMD checked only by `eigen_assert`). Eigen sizes COLAMD's
  workspace in 32-bit arithmetic and, when COLAMD fails, writes the permutation out of bounds before returning, so the
  backend refuses matrices whose workspace (about 2.2·nnz + 11·n words, computed in 64 bits) exceeds `INT32_MAX`
  (`resource_exhausted`; about 9.7e8 nonzeros) before calling it. It also checks the resulting ordering is a permutation,
  as a last line of defence.
- Not carried from the legacy `ReusableLU`/`DirectSession`: the subset-scatter and union-pattern re-analysis (only the
  deferred nonlocal models need them), the AMD ordering switch (measured pathological), and the size and instability
  fallbacks to SciPy (no SciPy here).
- **Complex solver (Unit 22, A5):** `LinearSolver` is `BasicLinearSolver<double>`, and `ComplexLinearSolver` is
  `BasicLinearSolver<std::complex<double>>`, both compiled once in `linear_solver.cpp`, with the backend
  `SparseLuBackend<Scalar>` (Eigen SparseLU on the complex scalar). Everything above applies with |·| the modulus:
  power-of-two equilibration scales from the entries' moduli (exact on complex values too), the pivot ratio of the
  pivots' moduli, the Oettli–Prager backward error with moduli; a value is finite when both parts are. The real path is
  unchanged (bit-identical results, V26). Tests: a known nonsymmetric complex system (backward error below 4 ε), agreement
  with the real 2n × 2n block form of G + iωC to 1e-12 over ω = 1e-6 to 1e6, a real matrix giving the real solver's
  solution, a phase-rotated badly scaled system (rejected unequilibrated, backward error 3.3e-12 equilibrated), singular
  and non-finite input, and analysis reuse across frequencies. OLD / NEW / REASON: OLD, the legacy solved
  `J0 + 1j ω Cmat` with SciPy's `spsolve`/`splu`; NEW, the same hardened interface as the real solves; REASON, the
  acceptance checks (6.10, 4) apply to every solve.

**As built (Unit 18, Intel MKL PARDISO; owner request, scope approved with the owner's conditions):**
- **Backends behind one interface.** `BasicLinearSolver` holds a private `detail::Backend<Scalar>` (`src/linalg/backend.hpp`:
  analyze, factorize, solve, and counts of its own work). `SparseLuBackend` (Eigen) and `PardisoBackend` implement it.
  `SolverBackend::mkl_pardiso` is opt-in; **Eigen SparseLU stays the default**, and the default path is unchanged (no
  solver result on it moved: every existing gate passes as before).
- **MKL is loaded at run time, never linked** (`linalg/mkl_runtime.hpp`): `load_mkl_runtime(path)` loads `mkl_rt` with
  `LoadLibraryExW(LOAD_WITH_ALTERED_SEARCH_PATH)` so MKL's own libraries are found next to it, resolves `pardisoinit`,
  `pardiso`, `MKL_Set_Num_Threads_Local`, the layer setters and the version string with `GetProcAddress` (no MKL header;
  the prototypes are declared in `src/linalg/mkl_api.hpp`), selects the LP64 interface (32-bit indices, as
  `SparseMatrix`'s) and the Intel OpenMP threading layer, and checks the runtime with a 1 × 1 solve. Process-wide and
  thread-safe; the first success wins. Without it, `create` with `mkl_pardiso` is `invalid_input`. Paths are explicit
  arguments, never environment variables (6.10, 3). Verified with oneMKL 2026.1 (Intel's NuGet redistributable, as CI
  uses) and the 2026.1 runtime of a local conda environment; since 2026-11-15 CI and the local runtime use oneMKL
  2026.2.1 (Build 20260915; the full Release suite, 219 tests, passes on it, and the measured differences below
  shift within their tolerances: 4 threads against 1 3.7e-11, the coupled system 7.8e-12, complex 1.8e-13). The
  FinFET deck (`decks/finfet_3d.deck`, PARDISO on 6 threads, same build) runs in 481 s on 2026.2.1 and 465 s on
  2026.1; the 17 points' terminal currents agree to 2.3e-11 relative (1e-14 or better from point 4 on), and point 0
  takes one bias substep on 2026.2.1 where 2026.1 takes none.
  NiTCAD stays MIT; MKL is an optional, separately licensed
  external dependency (N6).
- **PARDISO settings:** matrix type 11 (real unsymmetric) or 13 (complex unsymmetric) on the CSR pattern as given
  (zero-based, PARDISO's native layout: no transpose); METIS nested dissection; PARDISO's weighted matching and scaling
  (the unsymmetric defaults) on top of this layer's equilibration; pivots below 1e-13 of the largest perturbed and counted
  (`iparm[13]`); **no iterative refinement of its own** (`iparm[7] = 0`, set after `pardisoinit`, which sets 2; verified:
  0 steps even with a perturbed pivot), so this layer's refinement on the original system is the only one; no matrix
  checker (the input is checked here); phases 11, 22 and 33, released with phase −1.
- **The reuse gate (hard, owner's condition):** one analysis per pattern, one numeric factorization per matrix, one
  triangular solve per right-hand side (and per refinement step). PARDISO's analysis (matching and scaling need values,
  then ordering and symbolic factorization) runs at the first factorization after `analyze()`, and every later
  factorization of the pattern is phase 22 only. `backend_counts()` (new, `BackendCounts`) counts the backend's own work
  where it is called, from the phase numbers for PARDISO (a phase ab runs steps a to b) and from `analyzePattern`,
  `factorize` and `solve` for Eigen. Gates: four factorizations and twelve solves of one pattern give 1 / 4 / 12; a
  Newton run of the Unit 9 diode at 0.5 V gives 1 analysis, 10 factorizations for 10 iterations, and 11 solves (one
  refinement step; Eigen also takes 11).
- **Singularity.** OLD / NEW / REASON: the plan was to read PARDISO's pivots with `pardiso_getdiag` for real matrices.
  NEW: no pivot ratio from PARDISO at all (`FactorizationReport::pivot_ratio` empty). REASON: its factor's diagonal is not
  a singularity measure: PARDISO pivots statically (matching, then pivoting within supernodes), and a valid equilibrated
  system (the coupled 3-per-node test system, rows scaled 1e±20) has a diagonal ratio of 1.8e-13 with no perturbed pivot,
  below the 1e-11 that Eigen's partial-pivoting ratio is calibrated for. Instead, when `min_pivot_ratio` is positive, a
  **perturbed pivot is `singular_system`** (it was below 1e-13 of the largest), for real and complex matrices;
  `FactorizationReport::perturbed_pivots` always reports the count (empty for Eigen). Measured: exact and rounding-level
  floating regions, alone or beside a contacted chain, and a complex one give a perturbed pivot and are rejected; the
  Eigen suite's weakly anchored valid systems (δ = 1e-14, w = 1e-12), which Eigen rejects, are not perturbed and solve
  with backward error 1e-16. Between 1e-13 and 1e-11 PARDISO cannot tell a floating region from a valid one; the
  backward-error acceptance still applies, and device topology is checked in `device` (6.4).
- **Threads:** `threads` 1 to 1024 (default 1), set thread-locally (`MKL_Set_Num_Threads_Local`) around each call and
  restored, so solvers on different threads keep their own counts. Results are compared within tolerances, never bit
  for bit (owner's condition): 4 threads against 1 differ by 2.6e-12 on the coupled system; two solvers on two threads
  agree with a serial run within 1e-10.
- **Agreement with Eigen** (Release, oneMKL 2026.1): the shared linear systems to 5.6e-16 (nonsymmetric), 5.5e-12
  (graded Laplacian), 5.1e-12 (coupled, badly scaled; unequilibrated PARDISO still 6.4e-14 from exact); complex G + iωC
  over ω = 1e-6 to 1e6 to 1.8e-13. Devices: the Unit 9 diode's J(0.5 V) to 11 digits (worst 2.0e-15 over 0 to 0.7 V);
  the MOS-C quasi-static gate charge to 7.9e-17 of its largest; the diode switch-on with fixed BDF2 steps to 2.2e-14;
  the admittance of a p⁺n junction (reverse and forward) and of the trap-level MOS capacitor within max(1e-9 max |Y|,
  the column's resolution) (worst 0.42 and 0.59 of that bound; the reverse junction's conductance is under its
  resolution, where the two backends' rounding noise differs by up to 3.4% of the largest entry); the 2D MOSFET Id-Vg
  (−0.5 to 1 V) within max(1e-8 |I|, resolution), and its Newton step to 3.4e-13.
- **Cost** (Release, 10 logical processors; first factorization with the analysis / numeric refactorization / solve):

  | System | Eigen SparseLU | PARDISO, 1 thread | PARDISO, 8 threads |
  |---|---|---|---|
  | 2D MOSFET, 28,470 unknowns, 273k nonzeros | 199 / 163 / 5.2 ms | 120 / 33 / 3.1 ms | 78 / 10 / 1.6 ms |
  | 3D diode 20³, 24,000 unknowns | 6.09 / 5.92 / 0.026 s | 0.48 / 0.35 / 0.006 s | 0.18 / 0.074 / 0.004 s |
  | 3D diode 30³, 81,000 unknowns | 82.7 / 79.5 / 0.14 s | 5.33 / 4.73 / 0.029 s | 1.45 / 1.07 / 0.018 s |

  A Newton iteration pays the refactorization: PARDISO is 5 times faster on the 2D MOSFET and 17 times on 3D on one
  thread, 16 and 74 times on eight. (`[.pardiso_perf]` in `tests/solve/bias_test.cpp` and the MOSFET gate measure it.)
- **Tests:** `tests/linalg/pardiso_test.cpp` (loader and configuration, agreement, singular systems, weakly anchored
  systems, the reuse gate for both backends, complex systems, threads, invalid input) on the matrices of
  `tests/linalg/fixtures.hpp`, now shared with the Eigen suite; device gates tagged `[pardiso]` in the bias, MOS, small-
  signal and transient tests, and the MOSFET gate under `[.mosfet]`. `REQUIRE_MKL()` (`tests/linalg/mkl_test_runtime.hpp`)
  skips them when no runtime is configured (`NITCAD_MKL_RUNTIME`) and fails them when the configured one does not load;
  CI configures one and requires it (section 9). A process that never loads MKL (`tests/linalg/mkl_absent_probe.cpp`,
  ctest `linalg_mkl_absent`) checks that `mkl_pardiso` refuses to start and a failed load leaves nothing loaded: Catch2
  runs tests in random order, so inside the test executable the runtime may already be loaded.
- **Default path unchanged, bit for bit (owner's condition):** the 14 probe runs of Unit 22 (steady 1D/2D, field
  mobility with Fermi–Dirac, heterojunction, MOS-C quasi-static and drift-diffusion, transients, traps) give the same
  result and run hashes as `main`.
- Mutation checks (20, the C++ string-replacement tool and a shell loop): 18 caught: one-based indices, the real or
  complex matrix type, analysis on every factorization (phase 12), the analysis flag never set, solves not counted, a
  perturbed pivot allowed or rejected with the check off, the perturbed count not reported, the thread limit, the
  runtime check in `create` (caught by the probe, added after it was missed), PARDISO never selected, Eigen's solves not
  counted, no weighted matching, a 1e-8 perturbation threshold, the loader's check solve, the sequential threading layer,
  PARDISO's refinement left on. Missed: counting a release (phase −1) as an analysis (equivalent: the release does not
  pass through the counting wrapper), and a failed phase 33 leaving x as computed (no input reaches it).
- Failure paths: PARDISO's error codes map to `invalid_input` (−1), `resource_exhausted` (−2, −8, −9, −12),
  `singular_system` (−4, −7) or `inaccurate_solve` (others); a failed phase 33 leaves x NaN, reported as
  `inaccurate_solve`. An overflow during factorization is not seen at factorization (no pivots are read) but makes x
  non-finite, so the solve is `inaccurate_solve`. Not exercised: PARDISO's out-of-memory and internal-error codes.
- Not in Unit 18 (owner's scope): iterative and AMG solvers, MUMPS, distributed and GPU solvers, a 64-bit Eigen index,
  changing the default backend.

**As built (Unit 44, GMRES with an ILUT preconditioner; approved and accepted by the owner 2026-10-21;
DECISIONS.md LS1–LS6, LQ1–LQ4, LQ3a, LG1–LG8):**
- `SolverBackend::gmres_ilut`, opt-in, real and complex, behind the same interface: the default backend and its
  results are untouched (every suite unchanged). "Factorize" builds Eigen 5.0.1's `IncompleteLUT` of the equilibrated
  matrix (its own AMD ordering on the pattern of A + Aᵀ, once per pattern; `src/linalg/eigen_ilut.*`, version-asserted;
  a non-finite factor is a failed build). "Solve" runs the in-tree restarted GMRES (`src/linalg/gmres.hpp`, no Eigen):
  modified Gram–Schmidt with one full reorthogonalization pass, Givens rotations, right preconditioning, from x = 0.
- **Acceptance is the layer's own:** GMRES runs on the equilibrated system and stops only when the componentwise
  backward error of the true iterate, on the original system, is at most `max_backward_error`, measured at the end of
  each cycle. A cycle ends early when its residual estimate falls below ½ · β · `max_backward_error` / (current
  backward error); a wrong aim costs a restart, never a wrong answer. No refinement steps.
- `SolverConfig`: `restart` (30, 1–1000), `max_iterations` (1000), `ilut_drop_tolerance` (1e-4, [0, 1)),
  `ilut_fill_factor` (10, 1–1000), `fallback` (`LinearFallback::sparse_lu`), validated for every backend; `threads`
  must be 1. `SolveReport::iterations` counts the products with A, `fell_back` says SparseLU solved the system.
- **Fallback (LQ2):** a solve that does not converge within `max_iterations`, or an ILUT that cannot be built, is
  solved by Eigen SparseLU with the direct checks (pivot ratio included), and so are the later solves of that
  factorization; `fallback = none` makes it `inaccurate_solve`. Running out of memory never falls back.
- **No singularity check:** without pivots, a floating region is not detected; GMRES returns an x of norm about 1e17
  with a rounding-level backward error, as SparseLU does with `min_pivot_ratio = 0`. The device layer's topology check
  (6.4) rejects floating regions before any solve.
- **Small signal (LQ3a, owner ruling):** with `gmres_ilut`, `solve_small_signal` takes its operating points with it and
  solves the complex small-signal systems with SparseLU: GMRES left the admittances a resolution of up to 93% of
  max |Y| at every reachable tolerance (an admittance is a near-cancellation in the continuity rows). The complex
  GMRES path stays tested in `linalg`.
- The deck: `[solver] backend = gmres_ilut`, `restart`, `max_linear_iterations`, `ilut_drop`, `ilut_fill`,
  `linear_fallback = sparse_lu|none`; the run record digests the five settings only with `gmres_ilut`.
- Gates: `tests/linalg/gmres_kernel_test.cpp` (6 cases: at most k iterations for k distinct eigenvalues, real and
  complex; restart and iteration limits; right preconditioning; singular systems) and `gmres_ilut_test.cpp` (12:
  agreement with SparseLU on the shared systems, complex G + iωC, the fallback and strict modes, ILUT build failure,
  reuse counts, bit-identical repeats); `[gmres]` device cases beside Unit 18's `[pardiso]` ones (diode within
  5.7e-9, MOS C-V 1e-16, transient 4e-21, admittances within the PARDISO bound); a 3D deck within 4.4e-16.
  Mutation checks: 31 of 32 caught, the survivor equivalent.
- **Measured (LG4, Release, one thread), one Newton step's linear solve with a fresh solver:**

  | Case | Unknowns | SparseLU | GMRES-ILUT (iterations) |
  |---|---|---|---|
  | 2D MOSFET | 28,470 | 0.23 s, 122 MB | 0.47 s, 48 MB (120) |
  | 3D diode 20³ | 24,000 | 7.1 s, 409 MB | 0.77 s, 50 MB (40) |
  | 3D diode 30³ | 81,000 | 105 s, 3.1 GB | 3.8 s, 174 MB (60) |
  | 3D diode 40³ | 192,000 | 1021 s, 10.9 GB | 14.1 s, 422 MB (90) |

  No fallback in any case. SparseLU stays the default; `gmres_ilut` is the recommended backend for 3D devices.

**As built (Unit 58, solver scale-up; DECISIONS.md Unit 58, slices 0–3):**
- **Deterministic threads (SD2).** `base::ThreadPool` (`include/NiTCAD/base/thread_pool.hpp`) runs `parallel_for` over
  fixed chunks, independent of the thread count. `gmres_ilut` accepts 1 to 1024 threads and runs its matrix
  products and vector updates on the pool. Each output entry is computed in its own serial order and the dot products
  stay serial, so every thread count gives the one-thread bits, which are the pre-Unit-58 bits (6.8). Measured: no
  GMRES-ILUT speedup (its serial ILUT build and triangular solves dominate).
- **Preconditioners (SQ7 a).** `SolverConfig::preconditioner = ilut | amg | cpr` under `gmres_ilut` (Unit 63 adds `cpr_amg`). The deck takes
  `backend = gmres` (`gmres_ilut` kept, the same run identity) with `preconditioner = …`, plus `amg_strength_threshold`
  (0.08), `amg_smoother_degree` (2), `amg_coarse_size` (1000) and `amg_max_levels` (10). The run record digests
  them only when the preconditioner is not ILUT. `amg` and `cpr` are real only. Small signal resets backend and
  preconditioner to SparseLU's (LQ3a). Opt-in; nothing changed by default (SQ6 a).
- **`amg` (SD3, `src/linalg/amg.{hpp,cpp}`):** in-tree smoothed aggregation. Serial greedy aggregation in node order,
  built once per pattern; a damped-Jacobi smoothed prolongator with weighted lumping; Galerkin R = Pᵀ. It is built on
  the symmetric scaling √(RC) A √(RC) of the equilibrated matrix, with Chebyshev smoothing over [λ/10, λ]. The
  coarsest level is SparseLU, and a stalled level is only smoothed. One V-cycle per application, bit-identical for
  every thread count. On equilibrium Poisson systems it is 2.6–3.6× faster than ILUT from 64k unknowns, at half the
  memory, with 9–12 iterations up to 343k. It fails on whole drift-diffusion Jacobians.
- **`cpr` (SD4, `src/linalg/cpr.{hpp,cpp}`):** two-stage, z1 = P AMG(R v), z = z1 + ILUT(v − A z1). The potential
  system is A_p = R A P, each node's other unknowns reduced into its potential by their local response
  e = −B_cc⁻¹ B_cs (n and −p at equilibrium, so A_p is the nonlinear Poisson Jacobian). The fields reach `linalg` as
  plain integer labels (`set_field_labels`; `assemble::field_labels(DofMap)`; set by `newton_solve` and the other
  solve-layer users). Accurate (SG3 met), but on the 3D diode it equals GMRES-ILUT: 138 against 142 products at
  1.03M unknowns, 1.01–1.06× the time, 17–20% more memory. The continuity blocks are elliptic too, and stage 2's
  ILUT does not scale on them. Scaling GMRES past ILUT needs multigrid on the carrier blocks (Unit 58's SQ2 b or c),
  built in Unit 63 (below).

**As built (Unit 63, carrier multigrid; DECISIONS.md Unit 63, slices 0–1 and MD5):**
- **Algebraic symmetrization (MD2, `amg::symmetrize`, `SymmetrizedAmg`).** A Scharfetter–Gummel continuity block has
  a_ij / a_ji = c_i / c_j, so D A D⁻¹ with ln d_j − ln d_i = ½(ln|a_ij| − ln|a_ji|) (a breadth-first forest of the usable
  pairs, each component's mean ln d at 0, |ln d| clamped at 230) is symmetric, found from the values alone. The AMG
  above runs on its symmetric part with near-null vector 1/d; z = D⁻¹ V(D r). Plain AMG fails on these blocks.
- **`preconditioner = cpr_amg` (MD3, MD4).** Stage 1 as `cpr`; stage 2 one forward block Gauss–Seidel sweep over the
  carrier fields, each by its own `SymmetrizedAmg` (strength θ falling by ½ per level), on v − A z1 less the fields
  already swept, then one Gauss–Seidel step for each unknown in no node. The potential block is not swept (stage 1
  owns it; sweeping it diverged from 48² up). A solve GMRES misses is retried once with ILUT as stage 2 (`cpr`), counted
  in `BackendCounts::stage2_retries`. Real only, needs labels and `backend = gmres`; deck `preconditioner = cpr_amg`.
  Bit-identical for every thread count.
- **Measured (MD5).** On the 3D diode at one thread, one Newton step's linear solve takes 0.15–0.26× GMRES-ILUT's time
  from 24k to 1.03M unknowns (21.5 s against 82.1 s at 1.03M) with 0.71× its memory. On `decks/finfet_3d.deck`'s
  17-point sweep at 6 threads, `gmres` + `cpr_amg` takes 224 s against PARDISO's 526 s, with the same currents to
  7.6e-11. **Limits:** GMRES products still grow 3.8× over the diode series (22 → 83; no strength test met 1.5× at
  every size), and six threads give at most 1.98× (70³) because the build is serial; at 30³ six threads are slower,
  unexplained. Strong recombination under bias (h ≫ the diffusion length) raises the iteration count up to 15× on the
  fixture; the FinFET did not reach that regime. A coupled electron–hole stage is not built.
- **Parallel assembly (SD5): not built.** Assembly is at most 2% of a 3D Newton iteration, and CPR does not shorten
  the linear part, so SQ4 (a)'s 10% condition is not met.

**Known limits, recorded for later units (from the Unit 3 review):**
- Eigen SparseLU does not scale to 3D: 81k unknowns (3D, 3 per node) took 70 s per factorization with 123× fill; 2D 270k
  took 6.8 s. A faster backend (PARDISO first; iterative or MUMPS for 3D, per the legacy measurements) is needed before 3D
  device work. **Unit 18:** PARDISO, measured above (81k 3D unknowns: Eigen 79.5 s a refactorization here, PARDISO 4.7 s
  on one thread and 1.07 s on eight). Iterative paths remain for larger 3D systems. **Unit 44:** GMRES-ILUT, measured
  above (192k 3D unknowns: 14.1 s and 0.4 GB against SparseLU's 1021 s and 10.9 GB).
- Eigen stores L and U offsets in the 32-bit index type; extrapolated, that overflows near 5e5 3D unknowns, where a
  factorization would already take over 15 minutes. Fix with the next backend, or a 64-bit index in the private Eigen copy.
- About four copies of A exist during a factorization (caller, solver, CSC copy, Eigen's own), small next to L and U.
- The interface has one right-hand side and an output-only `x`. Terminal admittances and sensitivities need several
  right-hand sides (Unit 22 solves them one after another on one factorization); iterative backends need an initial
  guess and the 3-unknowns-per-node block size. The complex solver came with Unit 22 (below).
- Pattern stability is the assembler's job: skipping a zero entry changes the pattern and forces a re-analysis. Unit 7
  should build the pattern once and assemble values in place; Newton tests should assert `analyses() == 1`.
- The pivot-ratio check cannot tell a floating region from a weakly anchored one (see Singularity above). Gates for later
  units: Unit 6 checks topology (every connected region of each equation has a Dirichlet row or a zeroth-order term),
  after which device solves may set `min_pivot_ratio = 0` (done: every connected part needs a contact, see 6.4 "As built"); Unit 9 must show that reverse-biased diode Jacobians (one-sided
  Scharfetter–Gummel links of order e^-40) are not flagged (done: smallest ratio 2.1e-3 at up to −8 V, 6.2 "As built (Unit 9)").
- Untested failure paths: `std::bad_alloc`, Eigen's out-of-memory messages, the COLAMD size guard (it needs about 1e9
  nonzeros), and a refinement step that increases the backward error.

### 6.11 Mesh generality (R3: unstructured meshes added in Unit 16, no rewrite)

Unstructured meshes are not implemented initially. The mesh architecture must still not assume a tensor grid:

1. The public mesh interface is the graph: nodes (coordinates, control volume), edges (endpoint nodes, length,
   coupling measure) and boundary node sets. No layer above `mesh` uses (i, j, k) indexing, stride arithmetic
   or axis-aligned stencils.
2. Anything the legacy structured kernels compute per grid axis (for example `ii_grid.py` averages incident
   edges per axis [verified]) must be computed from edge direction data supplied by the mesh, not from grid axes.
3. Contacts and boundary conditions reference node (and, if needed, edge or face) sets by index, not index ranges.
4. The tensor grid is one producer of this graph. An unstructured producer later adds a constructor and its
   geometric-validity checks, nothing else. The legacy records one hazard to design against: its unstructured
   stencil gave negative dual-cell areas for clockwise triangles, a quirk pinned by a test and not fixed (legacy
   `ARCHITECTURE.md`, section 5.1, "OPEN DECISION from P2" [verified]).
5. How the coupling measure is defined on general meshes (for example a dual-cell construction) is not decided here.

**As built (Unit 4, `include/NiTCAD/mesh/`):**
- `Mesh` is the graph only: `points()` (x, y, z in cm, zero beyond the dimension), `volumes()`, `edges()` (`first < second`,
  `length`, `coupling_area`; a flux is area · (u_second − u_first) / length) and `boundary()` (named patches: strictly
  increasing node ids with a boundary face area per node). Edge directions come from the coordinates (item 2). Node ids are
  `std::int32_t`. In D dimensions volumes are in cm^D and areas in cm^(D−1) (1D per unit cross-section, 2D per unit depth).
- `Mesh::from_parts` is the single entry for every producer and validates the graph: dimension 1–3; finite coordinates;
  positive control volumes, edge lengths, coupling areas and boundary areas (`degenerate_mesh`, which also rejects the
  legacy negative-dual-area hazard of item 4); edge length equal to the endpoints' distance (relative 1e-12); endpoints in
  range, ordered, not repeated; patch names unique (`invalid_input`). The context index names the offending entry.
- `make_tensor_grid(x[, y[, z]])` is the first producer, following the legacy box method (`mesh2d.control_volume_widths`,
  `device2d.py:875–880`, `device3d.py:212–224`): widths are half of each adjacent spacing, a node's volume is the product of
  its widths, an edge's coupling area is the product of the other axes' widths (1 in 1D), and patches `x_min` … `z_max` carry
  the product of the face's widths. Node order (x fastest) is internal to the producer.
- Not carried from the legacy mesh modules: `graded_mesh` and `merge_mesh` (node placement, to come with the device unit if
  requested) and `check_mesh` (needs doping, so it belongs above `mesh`); the unstructured stencils (`stencil.cpp`) stay
  deferred (R3).
- Unit 20: `mesh::TensorCells` (`tensor_cells.hpp`) carries what a path traced through the device needs and the graph
  does not: the axes, cell indices and the multilinear stencil of a point in a cell, built from the same axes as
  `make_tensor_grid` and checked against the mesh (`matches`). The device holds it optionally
  (`DeviceDescription::cells`); only nonlocal tunnelling reads it. Its tracer (`assemble/tunnel_paths.cpp`) walks
  cells by axis, an exception to item 1 scoped to that model; an unstructured producer (Unit 16) needs a cell-walk
  interface (locate, stencil, exit face, neighbour) for the tracer to use instead.

**As built (Unit 16, on `main` as `a09cf43`, PR #35; DECISIONS.md M1–M16, U1–U18):**
- Exact predicates (`src/mesh/predicates.hpp`, internal): orient2d/3d, incircle, insphere, the diametral circle and
  sphere tests. Each predicate's polynomial is written once and evaluated twice. First comes a double-precision filter
  with a forward error bound carried alongside: the bound is γ_d·M, where M is the polynomial evaluated on absolute
  values and d counts roundings (max + 1 for sums, a + b + 1 for products). The filter defers on product underflow or
  overflow. Otherwise the sign comes from exact integers (`exact_integer.hpp`), with the inputs scaled by a common power
  of two. Exactness holds for any finite doubles, with no range restriction.
- Tie-break: the lifted values are perturbed symbolically. The point with the largest node id is raised most, and the
  sign is the first nonzero cofactor. The orientation predicates are never perturbed, so no flat element can come from a
  tie.
- Tests for the tie-break:
  - antisymmetry of the perturbed incircle and insphere over every permutation;
  - the documented order pinned;
  - brute-force perturbed Delaunay triangulations of all-tie lattices, which are valid triangulations whose dual is the
    tensor grid.
- `make_dual_mesh(SimplexMesh)` (`include/NiTCAD/mesh/simplex_mesh.hpp`) builds the circumcentric dual of given triangles
  or tetrahedra and checks it:
  - P0: no flat cell; negatively oriented cells are reoriented.
  - Manifold, with no folds.
  - P1: locally Delaunay. Ties are allowed.
  - P2: every boundary facet is Gabriel, listed or not.
  - P3: totals are non-negative, with τ = 1e-12 on a scale of the total's own dimension, max(L^(D−1) or l^D, Σ|pieces|).
    Zero couplings and zero patch areas are dropped.
  - P5: every control volume closes to 1e-11.
- Pieces are built from exact dot products and determinants rounded once, so they stay accurate for flat elements.
  Unlisted boundary facets are natural (zero-flux) boundaries.
- Tensor equivalence holds to 1e-13 for split rectangles (both diagonals), Kuhn-split boxes, a box in five tetrahedra,
  and perturbed-Delaunay lattices, all on graded axes. Every diagonal is dropped.
- Unstructured cases pass with closure ≤ 1e-12 and total measures to 1e-12:
  - a 2D square with scattered points and obtuse cells (their negative pieces are accepted);
  - a 3D cube with a boundary lattice and interior points.
- Regular hexagon and tetrahedron duals match closed forms to 1e-13. Every refusal is tested with its code and index.
- Determinism: the same input gives a bit-identical mesh in the same build. Topology decisions are exact, so they don't
  depend on the platform; floating-point measures are not claimed bit-identical across compilers or machines.
- Round 2 (DECISIONS.md "Approval blockers, round 2"):
  - The filter's soundness argument is in `predicates.hpp`. A product whose value underflows by cancellation is now
    flagged as well as one whose magnitude underflows. Tests compare each evaluation with its exact value through a
    probe.
  - The tie-break is checked against the documented lifted perturbation, evaluated directly as a Leibniz determinant.
  - The M2 rule is one function (`dual_tolerance.hpp`), tested at its exact boundaries, under scaling and under
    cancellation.
  - `check_interfaces` (`include/NiTCAD/mesh/interfaces.hpp`) is the only way to establish P4: the dual faces between
    regions measured against declared interface pieces, exact outside corner zones of radius 2 s, within s inside them.
- **Round 3, the 2D generator** (DECISIONS.md "2D generator, round 3"):
  - `mesh::generate_mesh(Geometry2D, MeshOptions2D)` (`include/NiTCAD/mesh/generate.hpp`) turns region polygons and
    boundary patches into a boundary-conforming Delaunay mesh. It returns the box-method graph, node regions, the
    simplices and, with two or more regions, the P4 certificate.
  - Placement, the U12 corner rules, Ruppert refinement with protected bands, determinism, and the explicit
    unsupported cases (interfaces at domain corners, multiple interfaces at one boundary point, sectors below 60°).
  - `Device::create` requires a current P4 certificate for a multi-region device on a 2D or 3D mesh that is not a
    tensor grid. `Mesh::origin()` tags tensor grids, verified by `from_parts` and saved by io.
  - `device::sample` gives analytic doping profiles (a depth shape along one axis times windows; since Unit 67 a
    constant is bounded on its depth axis too, and a Gaussian or erfc window there is refused). `io::save_generated_mesh` and `load_generated_mesh` keep the
    simplices, regions, report and certificate.
  - Gates passed: linear-field exactness; diode convergence (H1, L2 and current orders); the abrupt diode against 1D,
    better than tensor at equal node count; 1.04e5 nodes in 1.70 s.
  - The MOSFET acceptance gate passes (k = 1.5 unchanged) with a structured boundary layer, the hybrid tensor strip
    (`MeshOptions2D::layers`; DECISIONS.md U14); isotropic triangles alone did not pass. No bisector corner nodes
    (U15); 1D meshes need a verified tensor chain or `certify_interfaces_1d` (U16).
  - Unit 49: a layer's columns may be coarser than h. The boundary fill no longer adds nodes between a column at an
    edge or patch end and its neighbour, and those columns' edge nodes are the given points.
- **Commit 6, the 3D generator** (DECISIONS.md "3D generator, commit 6"):
  - `mesh::generate_mesh(Geometry3D, MeshOptions3D)` meshes convex polyhedra. It is built on `Triangulation3D` (exact
    Bowyer–Watson, BRIO order) and Shewchuk-style refinement, where each face keeps a 2D Delaunay triangulation of its
    nodes to define its subfacets.
  - Exact validation; non-convex domains are refused.
  - Extraction is checked (boundary on faces, volume to 1e-12), then `make_dual_mesh`.
  - Face tilings into contact patches (`PolyhedronFace::patches`) conform, so patch areas are exact (M9).
  - Planar interfaces (`Geometry3D::interfaces`, one region per slab, no junction lines) use straddled pair sets,
    trace pairs, edge-crossing nodes and a protected band. The result carries the P4 certificate.
  - Gates passed: linear field to 1e-12; the Kuhn solve equal to the tensor solve to 1e-12; z-uniform diode
    convergence on generated meshes and on sliver-rich perturbed lattices (every order above the predefined gates);
    the 3D io round trip.
  - Speed: 1.29e5 nodes in 15.9 s (target met), after U18 made the exact integers allocation-free up to 24 limbs
    with bit-identical results (23 s before).
- **Unit 53, non-convex 3D meshing** (DECISIONS.md Unit 53, FD1–FD15, FC1–FC14; on `mesh/finfet-geometry`):
  - `mesh::PolyhedralGeometry` (a piecewise linear complex: planar simple facets, each region a closed polyhedron),
    validated exactly; `mesh::extrude` builds one from a sectioned extrusion (cells of a cross-section tiling,
    assigned a region per section), the deck's `extrude3d`. Exact point location by ray parity (FD6).
  - `generate_mesh(PolyhedralGeometry, MeshOptions3D)`: conforming Delaunay refinement extending the convex
    generator; missing boundary is recovered by Steiner points (no constrained faces), so every boundary triangle is
    Gabriel (P2). Extraction is a flood fill from the bounding tetrahedra across non-subfacets. A patch may span
    facets (FD3).
  - Interfaces with bends, junction lines and points, and non-convex pieces: straddled pair sets per piece, corner
    zones on feature lines, the FD7 rules (sectors at least 60°, feature lines at least 6 s, features 4 s apart);
    P4 checks non-convex pieces (FD9). Patch edges may lie on or cross interface traces; the new P6 check certifies
    the patch boundaries (FD8, FD10).
  - io and run record: the generation digest over the complex and options (FD14). The convex generator, the 2D
    generator and the tensor path are unchanged (FC1: pinned digests).
  - Gates: FC1–FC7, FC11 and FC13 met. **FC8 fails** for the flat gate: an error floor of about 5 mV in the
    interfacial oxide at the fin's top corners, only with a permittivity contrast (H1 orders 0.43, −0.04); accepted
    as a limitation (owner, 2026-10-31), the test `[!shouldfail]` with its thresholds unchanged. The wrapped gate's
    266° corner caps any quasi-uniform mesh (SQ7, reported). FC9, FC10 and cost (FC12): 11.3.
- **Unit 54, 3D structured boundary layers by swept meshes** (DECISIONS.md Unit 54, UD1–UD13, UC1–UC13; on
  `mesh/structured-layers-3d`):
  - `generate_swept(ExtrudedGeometry, SweptOptions)`: the cross-section meshed once in 2D and repeated on axis lines
    (stations where a region changes straddled), each prism split into three tetrahedra by the global-index rule.
    The product of a 2D Delaunay mesh and a 1D grid is Delaunay, and its dual is the product of the two duals, so
    the box method is exact by construction (UC3, UC4, UC5 to 1e-12). Extrusions only, no void next to a filled
    cell across a station.
  - 2D structured layers on interfaces: signed lines from a base segment, interfaces parallel to it straddled by
    the generator, crossings straddled by columns; corner blocks where two layers meet, right-angle (one tensor
    lattice, exact) or mitred at the bisector for 60°–120° (P4b judges the bends). U14's layers are unchanged.
  - Deck `extrude3d` with `sweep = on`, `lines`, `straddle`, `layer`; io, run record (the swept digest) and the
    application as for Unit 53. `decks/finfet_3d_swept.deck` (8,300 nodes) and `decks/finfet_3d_shaped_swept.deck`
    (71,188 nodes) mesh in seconds.
  - Gates: UC1–UC6 and UC9–UC12 met (cost 1.17e5 nodes in 8.0 s). **UC7 fails** H1 at one level (0.86 against 0.9:
    the unlayered HfO₂ bends), accepted as a limitation. **UC8 fails** (the reduced FinFET against the tensor
    reference): V_T, max g_m, the swing and the on-current within their bounds, I_D at 5 of 17 points outside
    (subthreshold and two points where the tensor's own error changes sign); accepted as a limitation (owner, 2026-10-31). UC9 (the shaped deck): 11.3.
- **Unit 26l, layered 3D geometry** (DECISIONS.md Unit 26l, SD1–SD7, SE1–SE10; on `app/solid-modeller`):
  - Deck `generate3d` with `layered = on` and `domain = x0 x1 y0 y1 z0 z1`: one region without solids is the
    background; regions give `box = …` or `prism = <axis> <lo> <hi>, u0 v0, …` (a simple polygon across the axis),
    applied in deck order, each replacing what it covers; `patch` boxes name boundary facets as `extrude3d`'s.
    Opt-in: every deck that built before builds to the same bits (SE1).
  - `mesh::layered_partition3d` (`src/mesh/layered3d.cpp`): the layers resolved into a `PolyhedralGeometry` for
    Unit 53's generator. Rectilinear layouts: an overlay of every solid's breakpoints, each cell to the topmost solid,
    cells merged into maximal blocks, facets split where neighbours' faces meet (T-junction vertices inserted), the
    inputs' own doubles, shared vertices bit-identical; `check_complex` passes by construction (SE2: 1000 random
    layouts; SE5: 100 random boxes in 27–44 ms).
  - Slanted prisms (SD6): every slanted prism shares one axis A (two axes are refused). The breakpoints along A cut
    the layout into slabs; one 2D arrangement in (u, v) (Unit 26k's slanted `general_partition`, labelled by each
    point's region in every slab and its patch box on each end plane) is extruded through the slabs by `extrude`,
    which runs `check_complex`. Lateral facets are vertical quads, exactly planar.
  - Limits found: the mesher refused an interface piece with a hole and a trace shorter than 6 s; a slanted sidewall
    crossed by a plane is split at a rounded crossing into two near-coplanar facets, which the generator refused as
    "two interfaces within 4 s" (SQ6; an uncrossed slanted fin meshed). Holes and folds are lifted by Unit 64; the
    6 s trace rule stands.
- **Unit 64, interface pieces the 3D generator refused** (DECISIONS.md Unit 64, IP1–IP5, IC1–IC7; on
  `mesh/interface-pieces`, 2026-11-21):
  - **Holes (IP2):** a piece's boundary is any number of loops, the outer one of largest area and the holes
    clockwise. Every loop is inset (holes grow by 1.5 s) and checked as the outer one (sectors, 6 s, 4 s); the pair
    set cuts a holed inset domain along one line v = c per hole into simple faces for the 2D generator. A
    gate-all-around wire meshes and certifies.
  - **Folds (IP4):** interface facets on one edge, not exactly coplanar, with normals parallel to 1e-12 and on
    opposite sides of the edge, are a fold of about an ulp (a slanted wall cut by a plane). Of one pair they join
    one piece; of two pairs they are a 180-degree junction, skipped by the 4 s clearance as coplanar pieces are. A
    fold vertex straight to 1e-12 is not a corner. 26l's crossed slanted FinFET meshes and certifies.
  - **P4 for oblique non-convex pieces** (owner's ruling): besides the decomposition's bound, the plane distance
    plus a lifted reach when the hull of the faces' orthogonal feet, in the ear clipping's exact projection, lies in
    the polygon grown by 1e-14 X or more (X the largest coordinate magnitude). The smaller bound is kept; the limits
    are unchanged.
  - **Kept and refused:** sectors under 60° (U12), so slanted walls ending on a domain edge (IP3 dropped: an
    axis-aligned piece never ends on one); the 4 s and 6 s rules; pinched pieces.
  - **Limitations:** IC3 missed twice. Holed pieces against the swept generator differ by 64 mV, and that gap is
    there without holes too (an open question between the two generators). The folded FinFET against its exact cut
    differs by 26 mV, as an unfolded layout under the same ulp-level scaling does (23 mV): the generator's node
    placement is not continuous in the geometry. A corner at an ulp angle, which no rule now forms, aborts on a
    contract instead of being refused.
- Not yet: an independent Voronoi-clipping check, layers on curved or crossing boundaries, 3D layers on
  non-extruded geometry, abrupt doping junctions off region boundaries (11.3, item 6).

### 6.12 Long-term computational architecture

The following are **target capabilities**, not currently implemented layers. They are recorded here so future units
do not accidentally make the core device-specific.

#### 6.12.1 Generic fields

A future field abstraction should describe at least: name, units, location (node/edge/face/cell), scalar/vector/tensor
shape, known versus unknown status, region applicability, and storage. Specialized `NodeFields` and solution types
remain valid until a generic representation is actually needed.

**As built (Unit 40, `include/NiTCAD/assemble/fields.hpp`; DECISIONS.md FE1, FG7):**
- `Field` describes one field: id, name, units, location (nodes only so far), whether it is an unknown, and its
  domain (every node, or semiconductor nodes).
- `DofMap::node_interleaved` places the unknowns of a field list node by node. It answers a field's slot, the
  unknown of a (field, node) pair, and the field and node of any unknown.
- `DriftDiffusion::dofs()` returns the system's map: ψ, n, p, then θ with the electrothermal model. The layout is
  the one before the unit, so checkpoints, run identities and the Jacobian pattern are unchanged.
- Insulator nodes keep their n and p unknowns, held at 0. Dropping them would change the layout (FD5, deferred).
- The solve layer reads every field slot through the map (`solve/fields.hpp`).

**As built (Unit 57, slice 3; DECISIONS.md Unit 57, GE4):**
- `Field::unknown` became `Field::kind` (`unknown`, `fixed`, `derived`; no field is `fixed` yet), and
  `FieldLocation` gained `edge` and `interface_edge` (one value per trap slot of the interface edges). `FieldId`
  lists 21 derived quantities after the six unknowns; `DofMap::node_interleaved` takes only node unknowns.
- `assemble/derived.hpp`: the derived-field table, one row per diagnostic, each with its field descriptors and an
  evaluator `(const System&, x)` returning one vector per field (currents, band edges, charges, rates, trap
  occupancies, temperatures). The deck builder, the solve layer's field export and adaptivity read it.
- Not yet: face and cell locations, vector and tensor shapes, `fixed` fields.

#### 6.12.2 Generic equations

A future equation abstraction should identify its unknown fields, domain, residual contribution, Jacobian contribution,
and any boundary/interface terms. The assembler may then activate a set of equations from the device/model description
and build the same global `F(x)` and `J(x)` machinery used by the current drift-diffusion system.

The intended consequence is that these are compositions rather than separate solvers:

```text
Diode     = Poisson + electron continuity + hole continuity
MOS       = diode equations + oxide Poisson + gate/interface conditions
MOSFET    = MOS equations + multiple contacts + transport + requested mobility/statistics models
Thermal   = existing semiconductor equations + heat equation + thermal material/BC models
Hydrodynamic = existing equations + carrier-energy equations + corresponding constitutive models
```

The exact equation sets remain deferred until their units are requested.

**As built (Unit 40, internal to `assemble`: `src/assemble/terms.hpp`, `composition.hpp`; DECISIONS.md FE2–FE4):**
- **Terms.** Each term is one contribution to F and its exact Jacobian. It declares:
  - the fields whose rows it writes and the fields its partials are taken in;
  - its domain (nodes, interface edges, mesh edges, or global);
  - whether it assigns its rows or adds to them;
  - the Jacobian entries it needs beyond the node blocks and the edge stencil.

  `add()` loops over its domain once per evaluation (one virtual call per term per pass).
- **The isothermal terms (15):** ohmic contact rows, insulator rows, Poisson charge, incomplete ionization, gate,
  SRH, Auger, radiative, storage, interfaces, Poisson flux, carrier fluxes, impact ionization, and local and
  nonlocal band-to-band tunnelling.
- **The electrothermal terms (12):** heat sinks, lattice heat storage, the contact, insulator, gate and
  recombination rows at T, carrier storage, interfaces, one edge term (Poisson, carriers and heat), and impact
  ionization with gamma(T).
- **Composition.** A table lists every term in assembly order with its equation sets (Poisson, continuity,
  contacts, oxide, gate, interfaces, generation, heat), an activation rule and a factory. The composition keeps the
  active rows and builds the `DofMap`.
  - Diode = Poisson + continuity + contacts.
  - MOS adds oxide, gate and interfaces.
  - Thermal adds heat and the θ unknown.
  - Energy balance (Unit 52) adds the τ_n and τ_p unknowns after ψ, n, p and three terms: the energy rows
    (relaxation, recombination energy, storage), the edges' particle and energy fluxes with Joule heating (in
    place of the carrier fluxes), and impact ionization at the carrier temperatures.
- **The wrapper.** `DriftDiffusion` keeps every public signature and evaluates through its composition.
- **The order of additions is fixed.** Every entry of F and J receives its contributions in the pre-unit order
  (DECISIONS.md FE3). The refactor was gated bit for bit: pinned traces of every value the suites see, identical
  slice by slice, and the output tables of `nitcad run` identical to `main`'s.

**As built (Unit 57, slices 1, 2, 4 and GG8; DECISIONS.md Unit 57, GE2–GE5, GG8):**
- **The data and the state.** The model data the terms read is in `SystemData` (internal, shared between copies);
  the state a solve changes (biases, contact values, thermal rises, tunnel paths) is in `SystemState` (owned).
- **One system.** `DriftDiffusion` is retired: `assemble::System` (`system.hpp`) has only the generic members
  (evaluate, residual, update size and apply, the layout, counts and step data); everything model-specific is a
  free function in a topic header (`currents.hpp`, `charges.hpp`, `equilibrium.hpp`, ...) over `const System&`.
- **Equilibrium from the same terms.** `System::create(..., Formulation::equilibrium)` composes the Poisson row
  from the same terms (`create_equilibrium`); `EquilibriumPoisson` is removed.
- **Extensibility, measured (GG8).** A test-only node field χ and two test-only terms (its Poisson-like row and a
  k·χ source in the n and p rows) join the drift-diffusion composition through an internal
  `CompositionExtension`, with no change to `System` or an existing term: the DofMap and pattern grow by one
  field, every partial matches finite differences, Newton converges quadratically, ψ, n, p are unchanged at
  k = 0, and a manufactured solution converges at second order.
- Every slice was gated bit for bit (traced suite values, deck outputs) and on the FG4 assembly benchmark.
- Not yet:
  - Exact Jacobians are hand-written (6.12.3).
  - Assembly is sequential: parallel assembly changes the order of additions (FD6).

#### 6.12.3 Automatic or assisted differentiation

The current contract remains explicit value + exact partial derivatives. Long-term, NiTCAD may support automatic or
symbolic differentiation for complex model composition while retaining hand-written kernels on measured hot paths.
Any such mechanism must preserve the existing Jacobian accuracy contract and must not leak into the public layer
dependencies unless a unit requires it.

#### 6.12.4 Adaptive mesh refinement

The existing graph-only mesh interface is the foundation for future unstructured and adaptive meshes. The target loop
is:

```text
solve → estimate error / feature indicator → mark → refine/coarsen → transfer state → solve
```

Refinement should be able to concentrate resolution around junctions, interfaces, high-field regions, tunnelling
regions, impact-ionization regions and other requested features without changing the physics or solver interfaces. Mesh
transfer must preserve the physical units and the conservation/continuity gates appropriate to the active equations.

**As built (Unit 17; `solve/adapt.hpp`, `adapt_indicators.hpp`, `adapt_transfer.hpp`, `adapt_adjoint.hpp`,
`adapt_policy.hpp`; `mesh/size_field.hpp`; DECISIONS.md Unit 17 AD1–AD13, ID1–ID9, AR1–AR10):**
- **The loop** (`solve::adapt`): a `DeviceBuilder` rebuilds the device from a `MeshRefinement` (AQ1: the generators
  take a size field through their existing `size_at`; tensor axes and swept axis lines are refined line by line), the
  sweep is solved on each mesh, indicators mark nodes, the size field is halved at marks and graded (g = 1.5, never
  below `min_size`), the state is transferred, and the sweep is solved again. One mesh per sweep (AQ3): the marks are
  the union over the adaptation points. Tensor, generated 2D and swept 3D meshes (AQ2); no coarsening or anisotropy
  (AQ5). Without `[adapt]` and without a size field every generator, device, result, file and run identity is
  bit-identical (AD10); two runs are bit-identical on one machine and thread count (AD9, AC18).
- **Indicators** (AD2): per edge, the potential step over V_T, the decades of n, p and net doping, and the
  generation integral when a generation model is on; normalized to an excess (0 resolved). **Marking** (AD3): the
  Dörfler-style bulk rule on excess × ω, ω the goal adjoint's node weight (`weighting = adjoint`) or 1.
- **State transfer** (AD5): the potential and the quasi-Fermi levels interpolated at the new nodes by location within
  their own region; the adjoint estimate's prolongation uses the Scharfetter–Gummel profile instead (AR3).
- **Goal adjoint and estimate** (AQ4, AR3): one transposed solve with J's factorization per goal and point
  (`LinearSolver::solve_transposed`; gmres_ilut falls back to SparseLU), the dual-weighted residual on M′ (M refined
  uniformly once) from the prolongated state; the estimate is 2|D|. It costs 2–5% of a factorization (AC11).
- **Stopping, verification, certification** (AD6, AD11, AD13): a proposed stop needs every goal's change and estimate
  within tol · max(|G|, resolution); it is then verified by solving on M′ (Richardson at the observed order, clamped to
  [0.5, 3]); each goal and point gets a certificate (certified only when both the estimate and the verified error are
  within the allowance; budget or pass-limit stops are unverified). `certify = required` exits 3 when a result is not
  certified. The rules are small tested functions (`allowed_error`, `richardson_error`, `certificate_status`, …).
- **Decision layer** (`policy = intelligent`, ID1–ID7; not the default, ID9): an a priori size field from the device
  (depletion widths, Debye lengths, inversion layers), adaptation points chosen from a coarse sweep, a benefit per
  candidate in the goal's units through the adjoint with locally fitted orders, a deterministic work ranking (AR7), a
  greedy allocation to min(1/2, E/2) under a 2.5× growth cap or a DOF/time budget; propose, then verify: a proposal
  that misses twice, makes no progress or has its stop rejected hands the run to the basic loop (AD12), and nothing
  the layer predicts enters the stop rule, the verification or the certificate (OA6, AC21).
- **Deck, results, files, views** (AD7, AD8): the `[adapt]` section (goals are terminal currents only, AR8), the
  adaptation report (`results::AdaptReport`, `.nitadapt`, content kind 8), the final mesh's outputs, each pass's mesh,
  certificate columns in the CSV table, `nitcad plot --view adapt|passes`, and the app's pass list.
- **Measured (slice 7):** on the generated 2D MOSFET the intelligent loop is inside 1% at every point with 98 593
  nodes, against at least 890 k for uniform refinement (AC5); the basic loop does not get there in 12 passes. On the
  tensor MOSFET every certified result is within its tolerance of a per-axis extrapolated reference (AC20, AR9). On
  the swept FinFET within UC8's 9 367-node budget the adaptive decks meet UC8's rule at 9 (basic) and 6 (intelligent)
  of 17 points, against 12 for the hand-tuned deck: the swept adjoint estimate is 9–84 times the actual error (AC8).
- **Cross-run learning** (Unit 17b, ID8–ID10, DECISIONS.md LB1–LB13; opt-in, never the default): `[output]
  adapt_history` saves a run's history (`.nithist`, content kind 9: the deck text, the run record, per pass schema 1's
  17 features of every edge and its label, the refinement the converged run made there, log2(L_e / h_final));
  `nitcad learn manifest` lists histories by file digest, and the same manifest always gives the same training set;
  `nitcad learn train` fits deterministic gradient-boosted trees (200 × depth 4, LB5) and the ridge baseline on the
  training devices, measures both on held-out devices (whole devices, never nodes) and writes `.nitlearn` (content
  kind 10: format and schema versions, refused when they differ; ranges, manifest digest, the build, the held-out
  metrics). `[adapt] predictor = <file>` (with `policy = intelligent`) replaces ID2's a priori field for the start mesh
  only; a device with more than 5% of its edges outside the training range falls back to ID2 and says so; the model's
  digest enters the run identity. Nothing it predicts reaches the estimate, the verification or the certificate (AC21).
  Measured on 8 MOSFETs (AC19): held-out rank correlation 0.40 against ridge's 0.16; on the two held-out devices a pass
  fewer than ID2's field, at 0.66× the DOFs on one and 1.15× on the other (a limitation, 11.3).
- **Derived goals** (Unit 17c, DECISIONS.md DG1–DG12, DR1–DR8):
  - `goal = vt|gm|swing <contact>` adapts for a figure of the contact's transfer curve against the sweep's one swept
    gate or electrode: the threshold at the largest g_m, the largest g_m, or the steepest subthreshold segment.
  - Each figure is an entry after the currents'. Its points are its window on the pass's sweep.
  - Its estimate is its solved difference on M′: the window ±1 points solved on M′, G extracted from them only (DR4,
    DR5), as AD11's Richardson error. V_T and g_m mark by the adjoint's signed weights |Σ c_k ℓ_k(n)| (DR1); the swing
    marks by the solved difference itself, unweighted (DR7). No new adjoint system.
  - `vt_tolerance` (V, default 1 mV) is V_T's absolute allowance; g_m and swing are relative.
  - A stop needs the window unchanged. Verification solves the window ±1 on M′ and again on M″ (M′ refined uniformly
    once more); the verified error is the larger of AD11's and the distance from the three-level extrapolation (DR6),
    and a window that moves on M′ or M″ is never certified.
  - A certificate covers the mesh's error at the sweep's gate step, not the step's own error.
  - The formulas are restated in `solve` (it may not use `analysis`), held equal to `analysis/dc.hpp` by a test (DG12).
  - **Measured** (tensor MOSFET, tol 1e-2, V_T 1 mV, against per-axis extrapolated references): g_m certified at 3036
    nodes (0.29% off), the swing at 10 098 (0.31 mV/dec off), V_T at 12 719 (0.73 mV off), each estimate within 1.4×
    of the actual error (DC3, DC5). V_T uses 0.093× the DOFs of a current goal tightened until it meets the same
    allowance; the swing uses 1.52× (DC4, a limitation, 11.3). Only the g_m gate is in Release ctest (DR8).

#### 6.12.5 Solver hierarchy

The current Newton and backend-neutral linear-solver contracts are the base. Future solver strategies may include damped
Newton, line search, Gummel, pseudo-transient continuation, homotopy/continuation, iterative linear solvers, algebraic
multigrid and block preconditioners. They are alternatives behind solver interfaces, not device-specific algorithms.

#### 6.12.6 Verification and conservation

A future verification layer should report more than `converged`: nonlinear residual, linear-solve accuracy, Jacobian
consistency, current/charge conservation, relevant energy balance, mesh quality and other physics-specific invariants.
It belongs above numerics conceptually and should consume results rather than modifying the solver.

#### 6.12.7 Scientific results and provenance

The current plain-data `results` design should grow toward a scientific data model containing fields, terminal
quantities, sweeps, time/frequency axes when applicable, solver diagnostics, convergence history and provenance. On-disk
formats remain decoupled from internal types (R2).

#### 6.12.8 Device neutrality rule

No future unit may introduce classes whose primary purpose is to hard-code a device family (for example `MOSFETSolver`
or `HEMTSolver`) when the capability can be represented by the existing region/interface/field/equation/model concepts.
A device family may have a convenience builder, example or analysis workflow, but the numerical engine must remain
composable.

### 6.13 Analysis and extraction

**As built (Unit 24, analysis and extraction engine; owner request, scope approved by the owner; legacy
`gui/services/characterization.py`, `gui/services/sweep_derived.py`, `tests/test_validation_2d.py`
`_extract_vth_max_gm`):**
- **The layer.** `nitcad_analysis` depends on `base` and `results` only (the layer table allows `mesh` too; nothing
  needed it). Every extractor is a pure function of results already computed; none solves. Device numbers it needs
  (permittivity, oxide capacitance, doping, temperature, size) are arguments, since `analysis` may not read `device`.
- **Extractions** return `std::expected<Extraction, base::Error>`: the value and its unit, the window (the point or
  frequency indices it came from), `extrapolated` (the value lies outside the data: a tangent's zero, a saturation
  current, f_T past the last frequency) and `below_resolution` (a point used has |I| at or below its
  `terminal_current_resolution`, where it is rounding noise). A curve that cannot give the quantity is an
  `invalid_input` error with the reason; a singular conversion is `singular_system`.
  - OLD / NEW / REASON: OLD, the legacy returned NaN or None without a reason and sorted its input by x, dropping
    non-finite points. NEW, the input is checked and kept in its own order. REASON, a traced curve folds and is not a
    function of its bias; a reason makes a failed extraction actionable.
- **Curves** (`curve.hpp`): the swept bias against a contact's current (with its resolution, when every point has one),
  a gate's charge, or Im Y / ω over the operating points of a small-signal run; `scaled` (a sign or a size),
  `slice` (bounds widened by 1e-9 of their distance: 0.05 · 14 is 0.7000000000000001), the numpy.gradient
  derivative (second order inside on uneven spacing, first order at the ends), `value_at` (a point's own value, and
  only that point in the window, when x is on it) and `crossing`, linear or in
  ln |y|.
- **DC** (`dc.hpp`): the largest g_m and the max-g_m threshold (the legacy's tangent, less V_ds / 2); the
  constant-current threshold, interpolated in ln I (OLD: linearly in I; exact below threshold now); the subthreshold
  swing as the steepest segment below 1e-2 of the largest current and above the resolution (OLD: the 25th percentile
  of the local inverse slopes; REASON: the swing is the steepest part, a percentile depends on the point spacing);
  DIBL from two constant-current thresholds; the on/off ratio at named biases (OLD: the sweep's largest over smallest
  current; REASON: those depend on the sweep's range); g_ds by least squares over the saturation tail; the diode fit
  (ideality and saturation current), the local ideality, and the series resistance from dV/d ln I = n V_T + R_s I
  (dV/d ln I differentiated directly; the curve's end points, first order, left out); the breakdown bias at a current
  limit (in ln |I|) and the first turning point of a traced curve (refined by the parabola V(ln |I|)).
- **C-V** (`cv.hpp`): dQ/dV of a gate charge; the accumulation capacitance; the doping profile
  N(w) = 2 / (q ε |d(1/C_d²)/dV|), w = ε / C_d, with C_d the capacitance less a series (oxide) capacitance; the
  flat-band capacitance from the extrinsic Debye length and the flat-band voltage where C reaches it; the conductance
  method: the oxide removed from Y, G_p / ω over the frequencies, its peak refined by the parabola in ln f through
  ln (G_p / ω) (a single level's ln (G_p / ω) is a parabola to fourth order, G_p / ω itself only to second), and
  D_it = 2.5 (G_p / ω)_max / q.
- **Two-port** (`two_port.hpp`): Y of two contacts with every other contact at AC ground (the 2 × 2 block of the
  admittance matrix, exact); Z, h and S (S needs Y in siemens: the caller scales by the device's size; reference
  impedance 50 Ω by default) and back; h21, Mason's U, Rollett's k, MAG / MSG; the unity-gain frequency of |h21|
  (f_T) or √U (f_max), interpolated in ln f and ln gain, or extrapolated from the last sample at −20 dB/decade and
  flagged (OLD: along the last segment's slope; REASON: that slope is not yet the asymptotic one).
- Not in Unit 24 (owner's exclusions): compact-model fitting, noise, mobility extraction (Y-function), transient
  metrics (switching times, reverse recovery), statistics, plotting (Unit 25), optimization (Unit 27).
- **Gates.** Synthetic curves and networks with exact figures (`tests/analysis`, 22 test cases): a piecewise-linear
  transfer curve (max-g_m threshold to 1e-12), exponential subthreshold currents (constant-current threshold, swing,
  DIBL, on/off to 1e-10 or better), a linear saturation tail, the diode law (ideality to 1e-12; with series
  resistance, n and R_s within 1e-3), a parabolic fold (to 1e-11), a uniform junction alone and behind an oxide (N to
  1e-9), the flat-band capacitance, a trap level behind an oxide (exact on centred samples; 0.31% and 0.41% off
  centre), round trips Y–Z–h–S to 1e-14, S of matched, open and series-resistor ports, U on a unilateral amplifier and
  its invariance under lossless reciprocal embedding, k and MAG of an attenuator, and f_T (1e-4) and f_max (1e-3) of
  the π model with a gate resistance. On solved devices (`tests/solve`, tests named "(Unit 24)" and two breakdown
  tests):
  - the Unit 9 diode: `diode_fit` over 0.3–0.7 V equals the least-squares fit by hand (V16) to 1e-12, ideality
    1.004060; the local ideality within 0.02 of 1 from 0.3 to 0.6 V;
  - the MOS-C: the quasi-static capacitance equals numpy.gradient of the gate charge; C_acc = 0.973 C_ox; V_FB
    −0.9766 V against −0.9773 V analytic;
  - **Finding, doping profile of a MOS-C in weak depletion:** over P5's window (w = 2.8 to 4.3 Debye lengths) the 1/C²
    profile reads 1.48 to 1.27 N_A, falling towards N_A with depth: the depletion approximation's limit, not the
    extractor's. A p⁺n junction in reverse bias (−0.5 to −4 V, w = 10 to 19 L_D) reads 1.9% low at −0.5 V and 0.5% at
    −4 V, approaching N from below;
  - the trap level: the conductance peak 0.22% and its frequency 0.51% from C_it / 2 at ωτ = 1 on quarter-decade
    samples 0.1 decade off centre;
  - the MOSFET (Release-only, `[.mosfet]`): the max-g_m threshold equals the legacy extraction to 1e-12 (0.15197 V);
    the swing 70.55 mV/decade, within the long-channel bounds (68.1 to 71.7); the constant-current threshold at I(V_th)
    returns V_th; on/off 7.0e7 between 1 V and −0.3 V; f_T from h21 between gate and drain (source and body at AC
    ground) 1.750 GHz against the quasi-static g_m / (2π √(C_gg² − C_gd²)) = 1.741 GHz (0.54%);
  - **Finding, the MOSFET's off state is not resolved:** from Vg = −1 to −0.4 V the drain current (|I| ≤ 2e-10 A/cm,
    partly negative) is below its resolution (about 1e-9 A/cm, the 1e19 source and drain's flux cancellation, Unit 11).
    The legacy off-state check (Unit 12: Id(1 V) > 1e6 |Id(−1 V)|) compares with that noise, and so does the steepest
    swing over all points (68.79 mV/decade); `on_off_ratio` at −1 V is an error (the signs differ), and the off state
    is read at the first resolved point, −0.3 V. **Resolved by Unit 32** (6.6): the weighted current is resolved at
    every Vg (3.50e-13 A/cm at −1 V, estimated error 2e-19), and the on/off ratio at −1 V is 9.0e11;
  - breakdown (Release-only, `[.breakdown]`): `breakdown_at_current` at 1e-4 A/cm² within 1% of the analytic one-sided
    value (55.32 V against 55.26 V, 0.11%); `turning_point` on the open-base transistor's trace finds BV_CEO at
    17.2666 V, 0.4 mV past the highest traced bias, between the traced points around the fold.
- Mutation checks (43, applied by the C++ string-replacement tool and a shell loop, no Python): all caught, five
  of them after a rewrite (their first form left a variable unused, which the warnings-as-errors build rejects).
  Caught: the derivative's interior and end formulas, equal x taken as monotone, logarithmic interpolation taken
  linear, the crossing on the first point and on a point equal to the target, a partial resolution kept, the
  resolution flag strict, the scaled resolution signed, a capacitance at zero frequency, window bounds without slack,
  the max-g_m threshold without V_ds / 2 and with the tangent's sign flipped, the constant-current threshold
  interpolated linearly, the swing ignoring the resolution or the ceiling or taking the shallowest segment, the DIBL
  sign, on/off interpolated linearly, a short g_ds tail, the least-squares intercept sign, the ideality without V_T,
  the series resistance's derivative index, breakdown on the signed current, the turning point unrefined or its
  vertex value wrong, the doping without its factor 2, the series capacitance ignored, the depth from C, the Debye
  length with 2 eps, the oxide added rather than removed, the peak parabola in G_p / omega, D_it with 2, h21 from y12,
  h22 over y22, the Cayley map's sign, U's denominator sign, k's numerator sign, the MAG root's sign, the
  extrapolation slope, the unity crossing interpolated linearly in the gain, y12 and y21 swapped, the inverse's sign.

### 6.14 Rendering (Unit 25a; DECISIONS.md VR1–VR9, VQ1–VQ14, VG1–VG7)

**As built (Unit 25a, the core views and `nitcad plot`; approved and accepted by the owner 2026-10-21):**
- `render` (L7) reads base, mesh, results, analysis and device (read-only, VQ8); a ctest (`render_layering`, a CMake
  script) checks its includes. It builds plain CPU scenes, then draws them; drawing never reads results (VR1).
- **Geometry** (`geometry.hpp`): linear elements from `TensorCells` (2 triangles, 6 Kuhn tetrahedra) or a
  `SimplexMesh`, else the graph; outward 3D boundary faces; slices; contours by marching triangles. Regions are drawn
  by control volume, where the box method puts them: a tensor cell split at its mid-planes (exactly its control
  volumes), a simplex by its planes of equal barycentric weight.
- **Scenes** (`scene.hpp`): `FieldScene` (µm, +y up as in 2D, triangles with per-vertex colormap positions or flat
  colors, lines, colorbar, camera) and `PlotScene`; views solid, mesh, field (2D maps, 3D boundary surfaces with the
  semiconductor seen through translucent insulators), slices; contact slabs; the VR8 palette by doping class; plots
  of Unit 24 curves (resolution flags), 1D profiles and band diagrams. Colormaps viridis (`nitcad plot`'s and the
  app's default since Unit 26e; turbo before), turbo, cividis, cool-warm and soft (a `Colorbar` names its map); linear, log10 and signed-log scales; 1-2-5 and decade ticks.
- **Drawing** (`image.hpp`): Direct3D 12 (hardware or WARP), 2 × 2 supersampling, per-pixel colormap lookup,
  two-sided lighting, weighted blended order-independent transparency, screen-space line quads; Direct2D and
  DirectWrite overlays and plots through D3D11On12 (VQ1); HLSL compiled by `dxc` at build time (VQ2); PNG via WIC.
  Errors of the device are `resource_exhausted` with the HRESULT.
- **`nitcad plot`** draws any view or curve from a deck's outputs or a result file with its device (and a generated
  mesh's file); a result not of the device's mesh is refused by node count (until Unit 45 adds the mesh digest).
- Gates: 30 render test cases (exact geometry, values and scenes; 11 WARP reference images within 0.5% of pixels
  differing by more than 24; a clean D3D12 debug layer in Debug), the CLI's plot test, 35 mutants caught in all.
  Measured: 10⁶ triangles redraw in 0.81 ms on an RTX 5060 Ti (88 ms on WARP); a whole image with upload and
  readback 146 ms.
- Not in Unit 25a: |E|, |J|, isosurfaces and streamlines (25b, after Unit 45's rates); vectors, clipping, exploded
  views, filmstrips (25c); windows (26).

**As built (Unit 25b, derived fields, isosurfaces and streamlines; DECISIONS.md DS1–DS8, BQ1–BQ3, BG1–BG9; accepted
by the owner 2026-10-22):**
- **Vectors** (`vectors.hpp`), read from results, nothing solved again: E = −∇ψ per element; Jn and Jp per element by
  least squares on its mesh edges' densities I / A (the solver's Scharfetter–Gummel currents; semiconductor edges with
  a positive coupling area), J = Jn + Jp (conduction current); averaged to the nodes over their control volumes
  (tensor cells exactly: binomial(D, m) / 2^D of a Kuhn simplex for its vertex m steps along the path). Fields `E`,
  `J`, `Jn`, `Jp` (log10) through the `field_values` overload that takes the geometry. `streamline_field` gives the
  lines' field: zero current in insulators and no normal part on no-flux boundaries (semiconductor–insulator
  interfaces for currents, the outer boundary away from contacts).
- **Isosurfaces** (`geometry.hpp` `isosurface`, `scene.hpp` `iso_view`): marching tetrahedra into a watertight
  indexed mesh oriented toward higher values, on the field's scale coordinate (BQ3); 2D draws contours at the levels.
- **Streamlines** (`streamlines.hpp`): point location (hint, neighbours, bucket grid); adaptive Dormand–Prince 5(4)
  at unit speed, steps at most half an element; stops at the boundary, an undefined, vanishing or reversing field,
  the length or step limit; seeds on contacts with an equal current per line (BQ2), along segments, over planes.
  `add_streamlines` (one color, or by \|v\| through a colorbar), `outline_view` for 3D.
- **`nitcad plot`**: `--field E|J|Jn|Jp` (log scale floored ten decades below the maximum; a zero field on 0..1),
  `--view iso --levels`, `--streamlines E|J|Jn|Jp --lines --from --seeds`.
- Gates: exact E and J per element on 1D/2D/3D tensor and generated meshes, a solved resistor's \|J\| = I / area;
  isosurface volume convergence rates 2.03 and 1.99; streamline closure to rounding, a kinked field within the
  tolerance, equal-current seeding; 15 WARP references (4 new); 40 mutants caught. Measured on 1,053,696
  tetrahedra: J 0.50 s, an isosurface 0.014 s, 100 lines 0.054 s after a 0.73 s locator and field.
- Not in Unit 25b: vector glyphs, clipping, exploded views, filmstrips (25c); displacement current; E or J stored in
  results.

**As built (Unit 25c, arrows, the clipping box, the exploded view, filmstrips; DECISIONS.md DC1–DC6, CQ1–CQ4,
CG1–CG9; accepted by the owner 2026-10-22):**
- **Arrows** (`streamlines.hpp` `grid_arrows`, `surface_arrows`; `scene.hpp` `add_arrows`, `exposed_boundary`): sites
  on a centred 2D grid or spread by area over 3D surfaces (the boundary not under contacts, or slices), reading the
  streamline field; an exclusion mask keeps current arrows out of insulators; one length; colored by \|v\| on the
  3D solid, near-black over a field map (CQ1).
- **Clipping box** (`geometry.hpp` `Box`, `outside_box`, `Geometry::clipped_surface`; `ViewOptions::clip`): the
  boundary's parts outside the box and the cut faces inside the device, a closed outward surface; 3D solid and field
  views (CQ4).
- **Exploded view** (`Geometry::region_surfaces`, `scene.hpp` `exploded_view`): each region's closed surface and its
  contacts moved along an axis by rank, 12% of the extent per step by default (CQ3).
- **Filmstrips** (`filmstrip_scenes`, `time_label`, `image.hpp` `tile_images`): up to 12 frames of a transient run on
  one scale (CQ2), frames also as separate PNGs. `nitcad plot` keeps transient snapshots' currents and rates.
- **`nitcad plot`**: `--vectors --arrows`, `--clip`, `--view exploded --axis --gap`, `--view filmstrip --every
  --columns --frames`.
- Gates: closed clipped and region surfaces (volumes to 10⁻¹⁰), exact arrow directions and placement, shared
  filmstrip scale; 20 WARP references (5 new); 40 mutants caught; Release and Debug at every commit. Measured on
  1,053,696 tetrahedra: 400 arrows 0.61 s, a quarter-cut surface 0.67 s, the exploded view 2.0 s.
- Not in Unit 25c: interactive clip handles and animation (26), oblique clip planes, streamtubes, magnitude-scaled
  glyphs, video encoding.

**As built (Unit 26, the Windows application; DECISIONS.md AQ1–AQ4, VA1–VA9, WG1–WG8; accepted by the owner
2026-10-22):**
- **`app` (L8)** reads every layer except `physics` and `assemble`; a ctest (`app_layering`, a CMake script) checks
  its includes. The logic (`NiTCAD::app`, no window): `DeckDocument` (atomic save), `check_deck` and `error_line`;
  `RunController` (one `std::jthread` per check or run, `deck::run` with a `RunControl` on its stop token; events
  queued under a mutex, the wake function called only when the queue was empty; `process()` on the UI thread; a
  stopped run keeps its completed points, 6.9); `Workspace` (from a run, a deck's outputs or a result file, refused
  on another mesh by the digest); `ViewSettings` and `build_scene` (`nitcad plot`'s calls without its code);
  the Device/Mesh/Physics/Simulation menus' sections and keys (`deck_sections.hpp`); commands, layout at a DPI,
  probing, examples, the run monitor's rows and plot; recent files and layout saved per user.
- **`render` additions:** `WindowTarget` (a flip-model swap chain on the renderer's queue; `present` copies exactly
  `draw`'s image), `Camera::zoom` and `pan` (bit-identical at 1 and 0), 2D axes limited to the view,
  `screen_position` for picking.
- **`nitcad-app.exe`** (`app/main.cpp`, a `/SUBSYSTEM:WINDOWS` executable separate from `nitcad`, AQ4): per-monitor
  DPI v2; menus File, Edit, Device, Mesh, Physics, Simulation, View; tabs Start, Device view, Curves, Deck, Run
  monitor, Results; the scene tree, inspector and status bar; the deck editor with errors at their lines; orbit,
  pan, zoom, fit, probe and measure; `--self-test <deck> --out <png>` (exit 77 when no window can be made).
  `examples/`: four decks (1D pn diode, 2D and 3D MOSFETs, MOS-C C-V).
- Gates: the UI thread's longest gap during a run 19–39 ms (WG1); a run identical to `nitcad run` to the bit (WG2);
  the self-test's image equal to `nitcad plot`'s on WARP and the GPU (WG4); a clean D3D12 debug layer and no live
  graphics object after the window (WG5); every menu insertion builds with the deck's meaning unchanged (WG7);
  every example runs (WG8, the 3D one in the Release suite); 50 mutants caught. WG4 on the hosted CI runner is
  unverified until a push.
- Not in Unit 26: the 25b/25c arrows, streamlines, exploded view and filmstrips in the window (in `nitcad plot`),
  per-region visibility, pickers for a C-V curve's frequency and sensed contact; the MOS-C example stops at the
  onset of inversion.

**As built (Unit 26b, the analysis workspace; DECISIONS.md XD1–XD7, XG1–XG8; accepted by the owner 2026-10-22):**
- **Live checking (XD1–XD4):** `LiveChecker` checks the deck on its own thread 400 ms after the last edit (also
  during a run), applying only the newest result; errors underlined at their lines with a "did you mean" from
  `deck_vocabulary.hpp` (every section and key `deck::build` takes, with arity, choices and context); completion
  of sections, keys and values (Ctrl+Space); a deck that builds is shown as a structure preview (device and mesh,
  not solved) unless the results shown are on the same mesh.
- **Cut lines (XD5):** `render/cut_line.hpp` samples a segment at its element crossings (2D and 3D, gaps where it
  leaves the mesh); the profile and band views plot along it, the device views draw it. The window: View > Draw cut
  line (two clicks; in 3D the front-most surface nodes) or typed in the inspector; `nitcad plot --cut`.
- **Run comparison (XD6):** run B is a result file or the previous run of the same deck; curves overlaid, Unit 24's
  figures with B − A (ΔV_th), the run records side by side, and a difference map B − A at a bias point both runs
  have, on one mesh only (`render/compare.hpp`: cool-warm, symmetric; mV, meV or decades); `nitcad plot --compare`.
- **Mesh quality (XD7):** `render/quality.hpp`, each element's minimum angle (2D) or dihedral angle (3D) as a map
  and a histogram, with the minimum, median and count below 20° / 10° in the metrics strip; View > Mesh quality.
- Gates: the window's new views equal `nitcad plot`'s PNGs to the bit (XG3–XG5); exact angles and the generators'
  own reports (XG6); every new command in the menus with an accelerator (XG7); 4 new WARP references; 97 mutants
  caught (one in Debug only). Open: the WG1 gap — a self-test's message loop occasionally stalls past 100 ms during
  a run (GPU and WARP; not introduced by 26b; to be investigated, DECISIONS.md Unit 26b).
- Not in Unit 26b: form editors, more than two runs compared, completion of region parameter paths, band and
  profile curves overlaid for run B.

**As built (Unit 26c, the GUI catch-up; DECISIONS.md YD1–YD6, YG1–YG6; accepted by the owner 2026-10-23):**
- **Arrows, streamlines, the exploded view, the curve pickers (YD1–YD3):** on the field, slice and iso views the
  inspector sets arrows and streamlines (E, J, Jn, Jp; counts; seeds from a contact or a typed segment or plane),
  drawn with `nitcad plot`'s calls and defaults; the exploded view (axis, gap, the field shown or not) in 3D, with
  no probe or cut-line click; the swept and sensed contacts, the C-V frequency and the log axis on the I-V, C-V and
  current views. `nitcad plot <deck>` now loads the results for `--vectors` and `--streamlines` on any view.
- **Region visibility (YD4):** a check box per region in the scene tree; `render::ViewOptions::hidden_regions`
  leaves out a hidden region's control-volume pieces, elements and contacts and closes the shared faces;
  `nitcad plot --hide <region>`.
- **Transient playback (YD5):** on a transient run's field view of a 2D or 3D device, Play/Pause, a snapshot slider
  and First/Previous/Next/Last; one scale fitted over every snapshot (`app::film_scale`) and each frame equal to
  `nitcad plot --view filmstrip --every 1 --frames`'s; a 40 ms timer skips frames drawn late rather than queueing.
- **Clip sliders (YD6):** on the solid and field views of a 3D device, a low and a high slider per axis (1,000
  steps, values to the nanometre) kept in step with the typed box.
- Gates: the window's new views equal `nitcad plot`'s PNGs to the bit (YG1, YG3, YG4); with no region hidden every
  existing reference unchanged (YG2); new commands in the menus with accelerators, new controls tab stops, per-monitor
  DPI (YG5); 2 new render references (the 2D and 3D MOSFETs with the oxide hidden); 97 mutants caught, 1 equivalent. The WG1 fixes (the self-test's window takes no
  input; the run monitor keeps its cells) are in this unit. Open: WG1 spikes — a self-test's message loop holds about
  40 ms but now and then one gap spikes past 100 ms (126–1,096 ms), as before this unit's window changes; cause
  unknown (DECISIONS.md Unit 26c).
- Not in Unit 26c: in-view clip handles, the tiled filmstrip in the window, video export, oblique clip planes,
  streamtubes.

**As built (Unit 26d, GUI quick wins; DECISIONS.md ZD1–ZD8, ZQ1–ZQ4, ZG1–ZG10; on `app/gui-quick-wins`):**
- **No Apply (ZD1, ZQ1):** each inspector text box (arrow and line counts, seeds, gap, slice position, clipping
  box, iso levels, cut line, colour range) takes effect by itself on Enter (`MainWindow::pre_translate`) or when
  focus leaves it changed (`EN_KILLFOCUS` with the edit's change flag). Invalid text puts the reason in the status
  bar and the box shows the setting again (`box_text`). The slice axis list and the clipping-box check commit
  their own box only.
- **Colour range (ZD3):** a Range row (min, max, Auto) on the field, slice, iso and exploded views. Auto shows the
  scale the view was drawn on. Typed values set `ViewSettings::range` as `nitcad plot --range` takes them (min <
  max, finite, both > 0 on a log scale). Unchecking Auto keeps the drawn scale as the range. A new field resets
  it to Auto.
- **Point labels (ZD2, ZQ2):** `app::point_labels`: `k · gate = 1.2 V` for each contact whose bias varies (the
  swept one first, as `swept_contact` takes it), `k · t = 1.25 ns` for a transient, the bare index otherwise.
- **Metrics unit (ZD7):** `app::max_metric` writes `Max ψ 1.714 V` from the field's title (the one the tree and
  colour bar show); the difference view `Max |B − A| <v> <unit>`.
- **Viridis default (ZD8, superseding VQ5 for the app only):** `app::app_colormap`; new views and the Colormap
  list start with viridis, and `plot_arguments` names it (`--colormap viridis`) on the device views. `nitcad plot`
  keeps turbo, and the self-test takes plot's options so it starts at turbo too. On the difference view viridis
  and turbo both mean cool-warm (`app::takes_coolwarm`), so the equivalent command draws the same map; another
  colormap chosen is used. *Superseded by Unit 26e (HD4): `nitcad plot` defaults to viridis too.*
- **Window integration (ZD4–ZD6, ZQ3, ZQ4):** `app/integration` holds the decisions as plain functions. A file
  dropped on the window opens as the recent-files list opens it (`open_target`), after the unsaved-edits prompt;
  two files, a folder, or a drop during a run or check is refused (`dropped_file`). The taskbar button shows a
  run's progress (`ITaskbarList3`, made on `TaskbarButtonCreated`; `taskbar_progress`): normal, indeterminate when
  the length is unknown, the error state after a failed run until the next run or check; a run ending in the
  background flashes the button. The title bar follows the user's app theme (`DWMWA_USE_IMMERSIVE_DARK_MODE`,
  `dark_title_bar`) at creation and on `WM_SETTINGCHANGE` "ImmersiveColorSet"; the client area is unchanged.
- Gates: ZG1–ZG7 and ZG10 by the app and window tests (the window tests press Enter through `pre_translate`,
  send `EN_KILLFOCUS`, and post `WM_DROPFILES` with a built `HDROP`); the app tests that build their own `nitcad
  plot` commands name `--colormap viridis`, nothing else changed (ZG8); 13 hand mutants, at least one per ZD
  item, all killed (ZG9). `docs/images/app.png` refreshed.
- Not in Unit 26d (the larger items of the same review): inspector groups that show only what applies, one
  clipping-box input, image export and copy, TaskDialog errors, toolbar icons, tooltips, context menus,
  tree/inspector consolidation, camera presets, a full dark mode, undo for view settings.

**As built (Unit 26e, hover readout and one default colormap; DECISIONS.md HD1–HD4, HQ1–HQ6, HG1–HG8; on
`app/hover-readout`):**
- **Field views (HD1, HQ2):** a mouse move over a pickable field scene (2D maps, 3D surfaces, slices, iso; not
  exploded) picks the node Probe would (`Prober::pick` with the field's values, 8 px reach) and shows
  `app::hover_text`: `ψ = 0.4123 V`, `x … y … [z …] µm`, `node n` (`<symbol>: no value` off the field; position
  and node only on a view without a field). The status bar's cursor part gains the value.
- **Curves (HD2, HQ3):** the axes' frame is `render::plot_frame` and a data point's pixel `render::plot_position`
  (the layout `render_plot` used, moved out unchanged: every reference image identical). `app::pick_curve` takes
  the nearest solved point of any series within 12 px (points off a log axis skipped); `app::curve_text` gives the
  series (when there are several), `<x label> = x`, `<y label> = y`. The Curves tab and the 1D device views; not
  the run monitor's live plot.
- **The readout (HD3, HQ1, HQ4):** one tracking tooltip (`TOOLTIPS_CLASS`, `TTF_TRACK | TTF_ABSOLUTE`) owned by
  the main window, 16 px right of and below the picked point and kept on the monitor. It hides on
  `WM_MOUSELEAVE` (`TrackMouseEvent`; `Viewport::Host::viewport_leave`), on a button press (drags), on a refresh
  or tab change, and with **View ▸ Display hover readout** off (`AppState::hover_readout`, saved as
  `hover_readout = 0|1`, on when absent). A hidden window keeps the readout's state without activating the tooltip.
- **One default colormap (HD4, HQ5):** `nitcad plot --colormap` defaults to viridis, the app's, so
  `plot_arguments` names a colormap only when it is not viridis. On the difference view the default stands for
  cool-warm in both (`takes_coolwarm`, plot's XD6 sentinel), and turbo is now a choice there. The render layer's
  references name their maps and are unchanged. A `nitcad plot` run without `--colormap` draws viridis where it
  drew turbo: the one user-visible output change.
- Gates: HG1–HG5 by the app, render and window tests (`tests/app/hover_window_test.cpp` sends `WM_MOUSEMOVE`,
  `WM_MOUSELEAVE` and a button press to the view); HG7 median hover 0.067 ms on `examples/mosfet_3d.deck`'s doping
  surface (1,911 nodes; bound 16 ms); 10 hand mutants killed (HG8); the full Release ctest not run by owner ruling (DECISIONS.md Unit 26e).

**As built (Unit 26f, enhanced 3D look; DECISIONS.md KD1–KD6, KQ1–KQ6, KG1–KG8; on `app/visual-prototype`):**
- **The look (KD1, KQ1):** `render::Look { classic, enhanced }` on `FieldScene::look`, classic by default in the
  render layer, so every existing reference draws as before (byte-identical on the GPU). 2D scenes ignore it.
- **Lighting (KD2, KQ6):** with `enhanced` on a 3D scene, `scene.hlsl` lights with a key (classic's light, from the
  upper left over the viewer's shoulder), a fill from the lower right, a rim `(1 − n·v)³`, a hemisphere ambient
  from the camera's up and a Blinn–Phong highlight `(n·h)⁴⁰` (0.22 on solids, 0.08 on field maps), all two-sided,
  with the normal turned toward the eye. Powers are by multiplication. The eye is `-forward` in orthographic (and
  the half vector is computed once), and per pixel from the camera's position in perspective (the mesh shader
  passes world positions). `render::frame_lighting(scene, aspect)` gives those vectors (zero for classic and 2D).
- **Feature edges (KD3, KQ2–KQ4):** `render/edges.hpp`: `feature_edges(batch, 30°)` returns the batch's open
  boundary and the edges where its faces turn by more than the angle (either winding), matched by exact position
  (−0 as +0), degenerate triangles skipped, sorted. `set_look(scene, look)` sets the look and, on an enhanced 3D
  scene, replaces one depth-tested `LineBatch "feature edges"` (1.7 px, ink 0.08/0.09/0.11 at 0.85) built from
  every lit batch but arrows, isosurfaces and the outline shell. It is built with the scene, so a camera move
  redraws without rebuilding.
- **Background (KD4, KQ5):** a vertical gradient (0.86/0.89/0.93 to 0.99/0.99/1.0) over the 3D view rectangle,
  drawn before the scene (`background_ps`). The title band and colorbar panel stay white.
- **App and CLI (KD5, KD6):** the inspector's **Enhanced 3D look** check box, on 3D device views only, sets
  `ViewSettings::enhanced` (default on). The choice is the default of new views, saved as `enhanced_look = 0|1`
  (on when absent). `build_scene` calls `set_look` after every overlay. `nitcad plot --look classic|enhanced`
  defaults to enhanced (film frames and adaptive-pass tiles too), and `plot_arguments` names `--look classic` only
  when the box is off. A 3D `nitcad plot` run without `--look` draws the enhanced look: the user-visible change.
- Gates: KG1–KG8 met (85 render cases with 2 new WARP references, `mosfet3d_solid_enhanced` and
  `mosfet3d_surface_potential_enhanced`; app, window and self-test cases; 10 hand mutants killed). KG6: edges
  built in 1.75–1.91 ms on `examples/mosfet_3d.deck` (bound 50 ms). The redraw, measured on the hardware adapter by the owner's ruling, is 0.85–1.07× classic on the
  RTX 5060 Ti (the test skips without a GPU); on WARP, the test window's adapter, it is 1.22–1.29×, kept for the
  record only (DECISIONS.md Unit 26f). Full Release ctest stopped by the owner at 229 of 235 passed.

**As built (Unit 26h, scale and orientation; DECISIONS.md JD1–JD5, JQ1–JQ6, JG1–JG9; on `app/scale-orientation`):**
- **Axis box (JD1, JQ1–JQ3):** `render/axes3d.hpp`'s `axis_box(scene, w, h)` is pure. It returns the edges of the
  three faces of the bounds turned away from the camera, and one outline edge per axis with 1-2-5 ticks in µm. x and
  z take the nearer edge, y the leftmost on the screen, and an edge-on face counts as away on its lo side. An axis is
  skipped at zero extent or under 24 px. Labels are de-overlapped across all three axes. The renderer draws the edges
  depth-tested (grey, 1 px) and the ticks, labels and titles over the image, in enhanced 3D only (classic is
  unchanged). `FieldScene::show_axis_box` defaults to on. It is set by the inspector's **Axis box** check box (saved
  as `axis_box = 0|1`) and by `nitcad plot --axes on|off` (default on); `plot_arguments` names `--axes off`.
- **View cube (JD2, JD3, JQ4):** `view_cube` and `view_cube_hit` are pure. In enhanced 3D, the cube replaces the
  triad: 72 px across its diagonal, 88 px in from the lower-left corner, orthographic, key-lit faces named where they
  fit, and x/y/z arrows reaching past it. It is drawn in `nitcad plot` images too, so the app and the command still
  draw the same image. A click within 7 px of a corner snaps to that corner's isometric view, and a click on a face
  to the face's named view. Cube clicks come before Probe, Measure and Cut line; a drag still orbits. The cursor is
  a hand over the cube.
- **Named views (JD4, JQ6):** `render::named_views()`: Front 0°/0°, Back 180°, Left 270°, Right 90°, Top and Bottom
  ±90°, Isometric 35°/25°. They are in **View ▸ Look from** (a submenu, which keeps WG5's unique mnemonics; a
  `CommandInfo::submenu` field) and on the numpad in the view (1, 3, 7 and Ctrl for the opposite side, 0), in both
  looks. Each resets zoom and pan.
- **Smooth moves (JD5, JQ5):** `app::camera_between(from, to, t)` eases with smoothstep. The azimuth takes the
  shorter way round; elevation, zoom and pan move linearly in the same ease; t ≤ 0 and t ≥ 1 give the endpoints
  exactly. Fit, the named views and cube snaps move over 250 ms on a 16 ms `WM_TIMER`. `app::smooth_moves(app,
  windows, forced)` decides whether a move is smooth: only when `WindowOptions::animate` is on (the application only,
  so tests and the self-test are instant) and Windows' "Show animations" is on. A drag, a wheel step or a key ends a
  move at its frame.
- Gates: JG1–JG7 met (the 26g enhanced references rebuilt with the box and cube, and `mosfet3d_solid_right_enhanced`
  new, after the owner saw the images). JG8: the box and cube +0.13 ms, the slowest move frame 5.07 ms on the RTX
  5060 Ti (bounds 1 and 16 ms). JG9: 10 hand mutants killed. The full suites wait for the owner (DECISIONS.md Unit 26h).

**As built, Unit 26i (fast camera redraw; DECISIONS.md ND1–ND6, NG1–NG7):**
- **Kept geometry (ND1, ND2):** a `WindowTarget` keeps the vertex and line buffers of its last FieldScene present,
  with the draw ranges, the scene's address and its batch sizes. `Renderer::present_camera` draws them again when
  they were made from this scene object with these sizes, and rebuilds only the per-frame constants (camera,
  lights, shadow plane) and the axis box, whose edges follow the camera and have a small upload-heap buffer of their
  own. Otherwise it is `present`. A plot present drops the kept buffers. `Renderer::draw` (images, references) builds
  its own each time, as before.
- **The caller's promise (NQ1):** only the camera changed since the last full present. In the app the scene
  changes only through `Viewport::show`, which presents in full; camera moves, `WM_PAINT` and `WM_SIZE` take the
  camera path. Debug builds hash the geometry and abort on a mismatch (ND3). The design's scene revision counter
  was not needed: `show` is the one place a scene changes.
- **Coalesced input (ND4, NQ4):** `Viewport::present_camera` marks the view and invalidates it; the frame is drawn
  on `WM_PAINT`, which comes when the queue is empty, so a burst of moves gives one frame at the last camera.
  A hidden window gets no `WM_PAINT` and draws at once. `Viewport::flush` draws a pending frame now (tests, the
  benchmark).
- **Metrics (ND5):** the strip's device size and counts and the quality figures are computed once per workspace,
  and the field's maximum once per field, against generation counters bumped where `workspace_` and `values_`
  change.
- `nitcad-app --self-test <deck> --orbit-benchmark <frames>` times the camera-only and the full present of the view
  as the deck opens, turned 1° a frame.

**As built, Unit 26l (3D solid modeller; DECISIONS.md SD1–SD7, SQ1–SQ6, SE1–SE10; on `app/solid-modeller`):**
- **The deck is the source of truth (SQ1):** the modeller edits a layered `generate3d` deck (6.11): solids, not the
  computed complex. `app::solid` (`include/NiTCAD/app/solid.hpp`, no Win32) reads the deck into the domain, regions
  with their solids (box, or prism: axis, extent, polygon) and contacts (patch boxes), and writes it back by minimal
  edits: only the `[mesh]` geometry keys and the regions' `box`/`prism` lines change (SE3: byte-identical round
  trip). Each edit (add, delete, move, resize a face, set/insert/remove a prism vertex, rename, material, reorder,
  duplicate, mirror, contacts) is one deck write and one step of the deck editor's undo (SE4). Coordinates on 26k's
  0.1 nm quantum; snapping to vertices, midpoints, edges, faces and the work-plane grid.
- **`extrude3d` converted (SQ5):** such a deck reads as one prism per cell and section run, exactly; Convert writes
  it as a layered deck. Convert notes each contact whose box cuts across a cell's end: a layered deck names the part
  of a face inside the box, the extrusion only whole cells.
- **The page (SD4):** the Geometry tab shows the modeller for 3D decks (the 2D editor for 2D); on a deck with no mesh,
  a drag on the empty canvas draws the device with its size shown live: a drag makes it 2D, Ctrl+drag 3D (release,
  move up for the height, click). The drawn box is the domain, silicon the background, a 3D one a body contact on its
  bottom; no button. A D3D12 view through
  the render layer (`solid_view`, no Win32): solids shaded by material in layer order, edges outlined, selection,
  translucency and a section plane; a work plane (XY, YZ, ZX or a picked face) with its grid; orbit, pan, zoom, the
  triad and presets (26h). Picking by exact ray tests in model coordinates (SE6: 3 dpi × 4 zooms × 8 views). Tools:
  Select (gizmo arrows and plane squares, face handles, prism vertex handles), Box, Prism (clicks as given; Shift
  keeps the edge along u or v), Contact, Pan, Measure; numeric fields in the inspector. SE5: 100 solids orbit and
  drag in 10–15 ms per frame median on WARP; the deck write per edit within 2 ms.
- **Live validation and the mesh preview (SD5):** the layout is checked as it changes with the build's own checks
  (the partition, `check_complex`, the generator's interface and patch rules); the deck's generator errors carry the
  facet's point " near (x, y, z)", and `solid::locate_problem` places each problem on a solid, contact or point,
  drawn as red markers, listed in the console, and Run is disabled with the reason (SE7). A Mesh button overlays the
  generated surface (boundary and interface faces). SE8: a 3D MOSFET drawn on the page runs (3930 nodes, 5.8 s).
- **Slanted faces (SD6):** prisms may slant along the one axis every slanted prism shares (6.11). A slanted side is
  moved by its vertices, not dragged as a face; snapping onto it is not added. A sidewall that another layer's plane
  crosses is refused by the generator (6.11).

**As built, Unit 26o (band surface; DECISIONS.md BSD1–BSD10, BSQ1–BSQ5, BSC1–BSC12; on `app/band-surface`):**
- **The scene (BSD1):** `render::band_surface_view(device, geometry, bands, BandSurfaceOptions)`
  (`include/NiTCAD/render/band_surface.hpp`) draws Ec, Ev, EFn and EFp as height surfaces: over a 2D device's
  elements, or over the polygons of `Geometry::slice(plane)` for a 3D device (one axis-aligned plane in the app,
  BSQ2; a plane that misses the device or crosses no semiconductor is refused with the reason). The base plane's axes
  are scene x and z; energy is scene y, at height k_v · E. The renderer computes no band physics: the levels come
  from the results' `BandDiagram`, and `band_energy_at` gives the drawn value in double for the probe and the tests
  (BSC2: within 1e-9 eV of the 26b cut-line band plot).
- **Steps kept (BSD2):** an element whose nodes are not all of one material is split by `Geometry::owner_pieces`,
  the control-volume pieces every view draws regions with; each piece takes its own material's interpolated value,
  and a darker vertical wall joins the two sides, so a heterojunction's ΔEc is a cliff at the region boundary.
  Insulators are left as a gap, as in the 1D band plot. Material identity is equality of the semiconductor
  parameters, the solver's own test (BSC4); `render_layering` keeps physics headers out of render.
- **Axes, colour, range (BSD3, BSD4):** the scene carries value-mapped axes (`SceneAxis`, `FieldScene::axes`): the
  vertical axis in eV, the two length axes named for the plane's axes. The default height makes the energy span
  0.6 × the base's larger extent, times an exaggeration of 0.1–10. A set range clips pieces rather than dropping
  them. Colour by energy on one shared scale (viridis, the app's default) or by level (the 1D band plot's colours);
  opacity 0.2–1.
- **In the app and `nitcad plot` (BSD5–BSD7):** `ViewKind::band_surface`, `nitcad plot --view band-surface`
  (`--band-levels`, `--exaggeration`, `--opacity`, `--by-level`, `--plane x|y|z=<um>`, `--fit-point`, `--cut`); the
  app's images equal the CLI's byte for byte. On a 3D device a corner inset shows the device's box with the plane,
  and the Solid, Field and Slice views outline the plane; a Slice plane carries over. Hovering a surface reads the
  level, E, the position and the region through `app::band_pick` (a ray pick on the drawn surfaces; the nearest
  answers).
- **Bias points and cut lines (BSD8, BSD9):** the energy range defaults to one over every point of the run
  (`band_energy_range`), so stepping points does not rescale; Fit this point (`--fit-point`) uses the shown point's.
  A set range wins, then Fit this point, then the run's. A 26b cut line lying in the plane is drawn on each surface
  at its band heights, on top.
- **Playback (BSD11):** the band surface plays any run with two or more points with 26c's controls (slider,
  Play/Pause, step keys, `playback_fps`), labelled by `app::playback_label` (the point's biases, or a transient's
  time, and "(k of n)"); `app::takes_band_playback` beside `takes_film`. Frames keep the run's energy range.
- **Measured (BSC9, Release):** build median 7.3 ms for the 2D MOSFET, 9.6 ms for a 3D plane (limits 150 / 400 ms);
  the FinFET (45,375 nodes) 36.7 ms on z = 7 nm and 9.2 ms on x = 42.5 nm.
- **FinFET check (BSC14, BSC15; hidden test `[.finfet]`, `NITCAD_FINFET_DECK`):** on `decks/finfet_3d.deck` solved
  on this code (PARDISO, 6 threads, 510 s) the surface agrees with the cut-line band plot within 1e-9 eV on both
  planes. Against the top-of-the-barrier relation dE_b/dV_G = −kT ln 10 / S (Lundstrom and Guo; Taur and Ning), the
  barrier read from the bands falls at 0.976–0.982 of the rate the run's own swing (65.0–65.7 mV/dec) implies, on
  every subthreshold step (bound 10%). The gate coupling α ≈ 0.90 (Sellier et al., APL 90, 073502, measured 0.68 on
  a 1.4 nm-oxide, 1e18 cm⁻³ tri-gate). Across the fin at V_G = 0.1 V, Ec is lowest at the fin centre and 20.7 meV
  higher at the top corner: no corner effect in this lightly doped (1e16) fin.
- **Hidden regions (YD4):** a hidden region's pieces are left out, a gap as an insulator's, with no wall to it; the
  run's energy range (`band_energy_range`'s `hidden_regions`) and a cut line skip them too.
- **Outline:** the band surface's batches set `TriangleBatch::feature_edges = false`, so the enhanced look's
  30-degree creases (which marked every mesh step on a steep junction slope) are not drawn on them; every other
  view's batches keep the default and draw as before. Instead the view draws "band outline" in the feature edges'
  ink, in both looks: per material, the parts of the pieces' edges covered once, found by sweeping collinear edges
  along each base line so a split element's half-edges cancel its neighbour's whole edge. That is the device's
  edge, the insulator and hidden-region gaps, and both sides of each step.

**As built, Unit 26p (MOSFET guide; DECISIONS.md GU1–GU6, GUC1–GUC6, GUQ1–GUQ3; on `app/mosfet-guide`):**
- **Biases as parameters (GU1):** `deck::substituted` takes `$name` in `[sweep]` as in `[mesh]`, `[region]`,
  `[contact]` and `[doping]`; a deck without `$` there is untouched.
- **Lessons (GU2):** `app/lesson.hpp`. A lesson is an example deck whose leading comment block carries `# lesson:`,
  `# track:`, `# order:` and steps (`# step:`, prose, at most one `# do: set | sweep | run | edit [s] k = v`, `# show:`,
  `# report:`); `parse_lesson` (errors on their line), `list_lessons`, `set_entry` (one deck line). No Win32.
- **Reports (GU5):** `sweep_report` (one line per figure, the sweep's values in order, "—" for a run without it) and
  `run_report` (before → after), from Unit 24's figures; the guide extracts nothing itself.
- **The pane (GU3, GU4):** `src/app/guide_pane.*`, View > Guide (F1, "Guide (&J)"), at the window's right edge
  (`Panes::guide`, at most a third of the width, saved as `guide_shown`/`guide_width`). `MainWindow` is its host:
  a lesson opens as a copy (`copy_example`); set and edit go through `GeometryPage::edit_text` (one undo);
  sweep and run through `start_deck_run`; the report and the step's tab follow the run's end. System colours.
- **Content (GU6):** thirteen decks in `examples/lessons/` (basics 4, intermediate 4, advanced 5), one planar MOSFET
  body with `Vd`, `Vg`, `Vmax`, `phi` and `nx` parameters. Each lesson's stated trend is checked in its own results
  by `[.lessons]` (Release ctest `app_lessons`, 1184 s); the guide's real sweep by `app_window_guide_run` (33 s).

## 7. Language placement (D6: C and Fortran deferred)

| Component | Language | Reason |
|---|---|---|
| base, linalg, mesh, physics, device, results, assemble, solve, io, analysis, deck, render, app | C++23 | primary language |
| Any later low-level kernel | C or Fortran | deferred; only for a measured, justified component named by the owner |

C and Fortran integration is deferred. If introduced later, it is used only for a measured and justified
component, behind a stable boundary (a C ABI), and the primary architecture stays C++23. Such a component must
be toolchain-compatible with D1 (MSVC); no Fortran compiler is chosen now. The legacy has no Fortran or C
source [verified: no `.f90/.c/.h` files in the legacy tree listing].

## 8. Repository layout

```text
ARCHITECTURE.md
DECISIONS.md
CMakeLists.txt              build; toolchain gate; vcpkg pin check           (Unit 1, exists)
CMakePresets.json           debug and release presets (Q3)                   (Unit 1, exists)
vcpkg.json                  manifest: baseline and version overrides (D8)    (Unit 1, exists)
.gitignore                  ignores build/                                   (Unit 1, exists)
tests/scaffold_test.cpp     Unit 1 scaffold test                             (Unit 1, exists)
include/NiTCAD/base/        constants.hpp, error.hpp, contract.hpp           (Unit 2, exists)
src/base/contract.cpp       NITCAD_EXPECTS failure path                      (Unit 2, exists)
tests/base/                 constants, error, contract tests and probe       (Unit 2, exists)
include/NiTCAD/linalg/      sparse_matrix.hpp, linear_solver.hpp (Unit 3); mkl_runtime.hpp (Unit 18)
src/linalg/                 sparse matrix, solver, private Eigen backend (Unit 3); backend interface, MKL loader
                            and entry points, PARDISO backend (private, Unit 18)
tests/linalg/               matrix, solver and header-boundary tests (Unit 3); shared fixtures, PARDISO tests, MKL
                            test runtime (Unit 18)
include/NiTCAD/mesh/        mesh.hpp, tensor_grid.hpp (Unit 4); tensor_cells.hpp (Unit 20)
src/mesh/                   graph validation, tensor-grid producer (Unit 4); tensor cells (Unit 20)
tests/mesh/                 graph validation and geometry gates (Unit 4); tensor cells (Unit 20)
include/NiTCAD/physics/     semiconductor, mobility, recombination, statistics (Unit 5); bandgap_narrowing (Unit 11);
                            electron affinity (Unit 12); field_mobility (Unit 13); fermi_dirac, Fermi-Dirac
                            statistics (Unit 14); material sets, thermionic_emission, ionization (Unit 15);
                            band_to_band (Unit 20); thermal (Unit 23)
src/physics/                parameter validation, band quantities, models; increasing_root (private) (Units 5, 11,
                            13, 14, 15, 23)
tests/physics/              published values, limits, FD derivative gates; heavy doping; Canali; Fermi integral and
                            Fermi-Dirac statistics; materials and emission velocity (Units 5, 11, 13, 14, 15);
                            F_0, F_1 and the temperature derivatives (Unit 23)
include/NiTCAD/device/      device.hpp, contact.hpp (Unit 6); gate contacts (Unit 12); thermal contacts (Unit 23)
src/device/                 description validation, topology check           (Unit 6, exists)
tests/device/               construction, validation, floating regions       (Unit 6, exists)
include/NiTCAD/assemble/    scaling, bernoulli, sg_flux, ohmic, equilibrium_poisson (Unit 7); drift_diffusion (Unit 9);
                            models (Unit 11); gate, contact_bias (Unit 12); thermionic_flux, band_edges (Unit 15);
                            tunnel_paths (Unit 20)
src/assemble/               scaling, scaled device (private), equilibrium Poisson, drift-diffusion, gate, contact bias
                            (Units 7, 9, 12); electrothermal rows (Unit 23)
tests/assemble/             Bernoulli/SG references, FD-Jacobian gate, reduction (Unit 7); gate terms (Unit 12);
                            heterojunctions (Unit 15); electrothermal gates (Unit 23)
include/NiTCAD/solve/       newton.hpp, equilibrium.hpp (Unit 8); bias.hpp (Unit 9, sweeps Unit 10); control.hpp (Unit 10)
src/solve/                  equilibrium and bias solves, sweeps, run record (Units 8-10); fields helper (private,
                            Unit 12); relocation (private, Unit 20); thermal input checks (private, Unit 23)
tests/solve/                Newton contract, equilibrium and bias diode gates, legacy graded_mesh port, sweeps,
                            cancellation and progress (Units 8-10); MOS-C (legacy moscap port) and MOSFET (Unit 12);
                            field mobility (Unit 13); Fermi-Dirac (Unit 14); heterojunctions (Unit 15);
                            band-to-band tunnelling (Unit 20); extraction from solved devices (Unit 24); PARDISO
                            device gates and solver timing (Unit 18); electrothermal (Unit 23)
include/NiTCAD/results/     convergence.hpp, solution.hpp, run.hpp (header-only plain data) (Unit 10, exists)
include/NiTCAD/io/          files.hpp: container, meshes, sweeps, checkpoints (Unit 29); device_file.hpp (Unit 31)
include/NiTCAD/deck/        syntax.hpp, build.hpp, run.hpp: the input deck and the batch runner      (Unit 31)
src/io/                     record encoding (private), files (Unit 29); container (private), device files (Unit 31)
src/deck/                   syntax, values (private), build, run                     (Unit 31)
src/cli/                    main.cpp: the nitcad batch runner (DK10, open to review)  (Unit 31)
tests/io/                   record and file round trips, damage, atomic writes (Unit 29); device files (Unit 31)
tests/deck/                 syntax, decks against hand-built devices, runs, restarts, the executable (Unit 31)
tests/validation/           the benchmark decks against their cited published values (Unit 33)
benchmarks/resistivity/     resistor decks, phosphorus and boron, for NBS SP 400-64 (Unit 33)
include/NiTCAD/analysis/    curve.hpp, dc.hpp, cv.hpp, two_port.hpp                     (Unit 24)
src/analysis/               extractors; common.hpp helpers (private)                    (Unit 24)
tests/analysis/             synthetic curves and networks with exact figures            (Unit 24)
.github/workflows/ci.yml    CI: build and test Debug and Release per branch (CI unit); pinned MKL runtime (Unit 18)
include/NiTCAD/<layer>/...  public headers per layer                         (created per unit)
src/<layer>/...             implementations                                  (created per unit)
tests/<layer>/...           Catch2 tests mirroring src/                      (created per unit)
include/NiTCAD/app/         document, run_controller, workspace, view_settings, deck_sections, commands, layout,
                            probe, examples, run_monitor, app_state                     (Unit 26)
                            live_check, deck_vocabulary, compare                        (Unit 26b)
src/app/                    the app logic and the window (main_window, viewport, deck_pane, pages, self_test) (Unit 26)
tests/app/                  the app logic, the window (hidden, WARP), the self-test, layering   (Unit 26)
app/                        main.cpp: the nitcad-app entry point                        (Unit 26)
examples/                   the start page's four example decks                         (Unit 26)
```

The layer names are decided (D5) and the namespace and include root are decided (Q1). Not part of the structure until
the owner approves them in a unit request: `cmake/` (toolchain modules). `benchmarks/` was approved on 2026-10-15
(Unit 33) for validation decks against published data. A unit adds its headers, sources and tests together.
`tests/scaffold_test.cpp` sits outside `tests/<layer>/` because Unit 1 has no layer.

## 9. Build, test and warnings

- **Build system:** CMake. The C++23 requirement is enforced by the build, not trusted to defaults. The language
  mode flag is passed explicitly (see Toolchain below), and configuration fails if a probe using the C++23 features
  the code actually uses (for example `<expected>`) does not compile in that mode.
- **Toolchain (D1, Q6, Q9: decided):** MSVC. The language mode is **`/std:c++23preview`, set explicitly**.
  `/std:c++latest` is not used, and `CMAKE_CXX_STANDARD 23` is not relied on, because CMake 4.3.1 maps it to
  `-std:c++latest` (rolling, `_MSVC_LANG` 202400). The build must:
  1. pass `/std:c++23preview` explicitly;
  2. fail configuration unless `_MSVC_LANG == 202302L` and the feature macros the code needs are defined
     (`__cpp_lib_expected`, `__cpp_lib_jthread`, and others as units adopt them). Verified in a scratch
     CMake project (V4);
  3. fail configuration if the compiler silently ignores or rejects the C++23 flag. **Verified here:** an
     unknown `/std:` value produces only warning D9002 and the build continues; `/WX` and `/we9002` do **not**
     turn it into an error. `/options:strict` does (error D8043). So the requirement is met by `/options:strict` plus
     the `_MSVC_LANG` check, not by `/WX` alone.
- **Toolset pin (Q9, decided):** the verified reference toolset is **MSVC 14.51** (toolset directory
  `14.51.36231`, compiler 19.51.36260), with Windows SDK `10.0.26100.0`, CMake `4.3.1-msvc1` and Ninja `1.13.2`
  as found on this machine. CI pins exact MSVC toolset, Windows SDK, CMake and Ninja versions, uses Visual Studio
  **Build Tools** rather than the full IDE, and must reproduce these versions (not yet verified, Q10). Local
  Visual Studio Community may be used for individual development subject to Microsoft's licence terms.
  The owner's earlier Q9 target of **14.50 LTS** was **not adopted**: 14.50 is not installed here and was not
  tested, so it is not recorded as supported. 14.51 is a regular release with a shorter support window (section 12), so
  moving to an LTS toolset is a planned later step (Q11).
- **Dependencies (D8, Q7, Q8: decided):** CMake with vcpkg in manifest mode, a pinned baseline, explicit version
  constraints and overrides where required.
  - Baseline: the full commit `fbb0f7bb200b07a9eb9081c7a3cf51d1aa1c51a1`, the one tested in V2. vcpkg HEAD is not
    tracked. The baseline changes only through an explicit dependency-update change followed by full validation.
  - Eigen **5.0.1** and Catch2 **3.16.0** come from that baseline. Both built and passed a probe test with
    `/std:c++23preview` (V4).
  - Triplet: **`x64-windows-static-md`** for development, CI and release, unless a concrete requirement justifies
    another.
  - Verified locally (V2): a manifest with `builtin-baseline`, `version>=` and `overrides` resolved with the Visual
    Studio-bundled vcpkg. The CI cache strategy is not specified (Q10).
- **Flags in effect (Unit 1, `CMakeLists.txt`):** `/std:c++23preview /options:strict /EHsc /utf-8 /permissive-
  /fp:precise /W4 /WX /external:W0`, definitions `UNICODE _UNICODE NOMINMAX WIN32_LEAN_AND_MEAN`, and the dynamic
  CRT (`MultiThreaded` or `MultiThreadedDebug` + `DLL`). CMake's default `/W3` is removed so it does not conflict. No
  `/arch:` flag, so no AVX2 assumption. N1–N4 (14.2) are provisional defaults.
- **Warning policy:** first-party code is compiled at `/W4` with warnings treated as errors (`/WX`); imported
  headers are system headers whose warnings are silenced (`/external:W0`). `/options:strict` is part of the policy.
- **Vcpkg tool pin (Q3):** `CMakeLists.txt` requires `VCPKG_ROOT` to be a git checkout whose `HEAD` equals the
  manifest's `builtin-baseline`, so the tool and the port versions cannot drift apart. Eigen 5.0.1 and Catch2 3.16.0 are
  pinned by `overrides` in `vcpkg.json`.
- **CI (Q10, `.github/workflows/ci.yml`):** runs on every branch push, every pull request and on demand; one
  job per preset (Debug and Release) on `windows-2025`. It checks out the vcpkg tool at the manifest baseline,
  installs CMake 4.3.1 and Ninja 1.13.2 from downloads checked against pinned SHA-256 values, selects the toolset with
  `vcvarsall.bat x64 -vcvars_ver=14.51`, and **fails** unless `cl` is 19.51.36260, the Windows SDK is 10.0.26100.0,
  CMake is 4.3.1 and Ninja is 1.13.2. Actions are pinned by commit (`actions/checkout` v5.1.0, `actions/cache` v5.1.0).
  vcpkg binaries use the `files` source in a directory saved with `actions/cache`, keyed on triplet, toolset and
  `vcpkg.json`. The CMake checksum is the one Kitware publishes (verified); Ninja publishes none, so its value was
  computed locally from the v1.13.2 asset. **First run (windows-2025, Visual Studio 2026 Enterprise 18.10.2) verified:** `-vcvars_ver=14.51` selects
  compiler 19.51.36260, the SDK is 10.0.26100.0, CMake is 4.3.1 and Ninja is 1.13.2. It also showed that the Visual Studio
  developer environment overwrites `VCPKG_ROOT` with its bundled vcpkg; the workflow now restores the pinned checkout after
  `vcvarsall.bat`, and so must anyone building from a Visual Studio developer prompt. **Cache verified on a re-run of the same
  workflow:** the first run missed and saved; the second restored all 4 packages in 850 ms (vcpkg install step 228 ms). Whole-job time
  barely changed (about 2m20s to 2m35s, Debug and Release), so the cache is not the dominant cost.
  **Amended 2026-11-19 (DECISIONS.md Q10):** image 20261116 (Visual Studio 18.12) no longer has 14.51 by default, so
  a step adds the side-by-side `Microsoft.VisualStudio.Component.VC.14.51.x86.x64` with the Visual Studio installer
  when it is missing, and the assertion is now `cl` 19.51.36263, the build that component installs, or 19.51.36260 on
  a runner still on 18.11 while GitHub rolls the image out (14.51 serviced in
  place; the local toolset directory `14.51.36231` holds the same build).
  **Unit 18:** CI also installs the Intel MKL runtime for the PARDISO tests: Intel's NuGet redistributables
  `intelmkl.redist.win-x64` 2026.2.1.12 (178 MB) and `intelopenmp.redist.win` 2026.2.0.864 (since 2026-11-15; Unit 18
  pinned 2026.1.0.226 and 2026.1.0.239; MKL 2026.2.1 requires OpenMP 2026.2 or later), each checked against a
  pinned SHA-256 (computed locally from the downloads, which were checked against the SHA-512 `packageHash` of
  NuGet's catalog) and cached by those hashes, their DLLs
  copied into one directory. The configuration gets `NITCAD_MKL_RUNTIME` and `NITCAD_REQUIRE_MKL=ON`, so a missing
  runtime fails it instead of the PARDISO tests skipping. Locally the variable is optional and the tests skip without
  it.
- **Test levels** per component, from the legacy practice: analytic and limiting cases → published-value
  regression → Jacobian vs finite differences → dimensional-reduction identity → convergence and mesh
  independence → benchmark. A compile-only check is never the sole gate for a numerical unit.
- **Release versions (Unit 60, PD5; DECISIONS.md RV1–RV6, VQ1–VQ5):**
  - Semantic versioning, `MAJOR.MINOR.PATCH`. The only source is `project(NiTCAD VERSION …)`, which every run's
    provenance and `nitcad --version` carry with the git revision and the `dirty` flag. Before 1.0, MAJOR stays 0
    and MINOR takes its role. 1.0 is the owner's decision.
  - **MINOR (before 1.0):** a new capability; a changed default that moves a default result beyond
    `nitcad compare`'s default tolerances (any regenerated cross-machine reference, 6.8, counts); a deck key
    removed or renamed, or a meaning changed; a file format version change. **PATCH:** everything else (fixes that
    leave every reference matching, docs, build, CI). After 1.0, anything that breaks an old deck, file or public
    header is MAJOR. A file that loaded before must still load (IO2).
  - **A release** is the owner's decision. A release PR bumps the version and adds a row below. After it merges,
    the owner pushes an annotated tag `vX.Y.Z` on the merge commit, its annotation the release notes (from
    DECISIONS.md's unit summaries; no changelog file). Between releases `main` carries the last released version,
    and builds are told apart by revision.
  - **CI** also runs on `v*` tags. Before anything is written into the workspace, `cmake/check_release_tag.cmake`
    fails the build unless the tag is `v` + the project version and the checkout is clean (ctests `release_tag.*`).

  | Version | Date | Contents |
  |---|---|---|
  | 0.1.0 | not yet tagged | the first version under the policy (Unit 60): everything on `main` when Unit 60 merges |

## 10. Validation criteria pinned from the legacy

These are the acceptance criteria the new units should meet. Source and verification status are stated for each.

| Criterion | Value | Source / status |
|---|---|---|
| Constants | Values as in `pytcad/constants.py`: q = 1.602176634e-19 C, k = 1.380649e-23 J/K, ε₀ = 8.8541878128e-14 F/cm, ħ = 1.054571817e-34 J·s, m₀ = 9.1093837015e-31 kg | [verified] file contents. The file does not name the edition; the numbers are the CODATA 2018 values [verified against NIST, V7]. Unit 2 pins CODATA 2018 in `constants.hpp`. |
| Thermal voltage | V_T(300 K) = 0.025852 V | [derived] 0.0258519998 V from the legacy k and q |
| n_i(300 K), Si | ≈ 1.0674e10 cm⁻³ | [derived] hand-computed from legacy `materials.py` (Eg0 = 1.17 eV, α = 4.73e-4 eV/K, β = 636 K, Nc300 = 2.86e19, Nv300 = 3.10e19, k = 8.617333262e-5 eV/K): Eg(300) = 1.12452 eV, n_i = 1.06738e10. **Not a legacy test assertion.** The legacy test only requires 9e9 < n_i < 1.6e10 (`tests/test_model_benchmarks.py`, `test_ni_300k_within_accepted_band` [verified]). Proposed new gate: 1.0674e10 with relative tolerance 1e-4, which holds if the same parameters are used. |
| Built-in potential | within 2e-3 V of V_T ln(Nd·Na/n_i²) | [verified] `tests/test_device1d_native_gates.py` (1e17/1e17 fixture). It measures ψ(last) − ψ(first), two Dirichlet contact values, so it does not test the solve; Unit 8 adds the peak-field gate (6.2, "As built"). The expected V_bi is computed with this code's `effective_intrinsic_density`, so an n_ie error cancels (DECISIONS.md Unit 55 §10, C-1). |
| Diode J(0.5 V) | 1.280e-2 A/cm² within 1% | [verified] `tests/test_device1d_native_gates.py::test_g2_forward_current_matches_documented_value`, fixture `_diode()` in that file. The same test records the short-base analytic value 1.321e-2. **A legacy cross-version regression pin, not theory verification** (DECISIONS.md Unit 55 §10, C-7). Fixture parameters are to be extracted when that unit is requested. |
| Diode law | J/J_ideal in (0.85, 1.15) at 0.5 V; ideality within ±0.02 of 1 for V ≥ 0.3 V | [verified] `tests/test_validation.py::test_ideal_diode_law`. That test uses Caughey–Thomas mobility and has SRH on by default (`Models` dataclass, `device.py`: `doping_mobility=True`, `srh=True` [verified]); this is why both come before the bias solve. |
| Jacobian vs finite differences | worst per-column-normalized error ≤ 5e-5 over ≥ 80 columns | [verified] `tests/test_m13_solver.py` ("house FD-Jacobian gate (<= 5e-5, >= 80 columns)"). Normalization [verified at Unit 7, `_jacobian_probe`]: at a state perturbed from the solution (ψ by 0.02 normal noise, n and p by 1%), central differences with step 1e-7·max(\|u\|, 1) for randomly chosen columns; per column, max over rows of \|FD − J\| divided by the column's largest \|J\| + 1e-30. |
| Dimensional reduction | a transversely uniform 2D solution is y-independent to atol 1e-9 | [verified] `tests/test_validation_2d.py`. Legacy also reports 1.11e-16 V for 3D → 2D (`examples/05_3d_reduces_to_2d.py`, quoted in legacy `ARCHITECTURE.md` [unverified: not re-run]). New tolerances are set per unit. |
| Mesh geometry | total volume/length matches the domain to 1e-14 (2D) / 1e-10 (3D) | [verified] `tests/test_validation_2d.py`, `tests/test_validation_3d.py` |

### 10.1 Validation against published data (Unit 33; owner rulings 2026-10-15; DECISIONS.md V1–V6)

Benchmarks are decks in `benchmarks/`, checked by the Release-only ctest `validation`
(`tests/validation/published_test.cpp`) against values read from their cited sources. Disagreements are findings:
each gap is pinned at its measured value (within 0.2 percentage points), and no model parameter was changed.

| Benchmark | Reference | Result (simulated against reference) |
|---|---|---|
| Resistivity of phosphorus-doped Si, 1e14–1e19 cm⁻³, 300 K and 23 °C (6 decks) | Thurber et al., NBS SP 400-64 (1981), eq (1), table 9 (the basis of ASTM F723) | −8.8% to +3.9% at 300 K; the 23 °C gaps within 1 point of those |
| Resistivity of boron-doped Si, 1e15–1e19 cm⁻³, 300 K and 23 °C (5 decks) | the same report, eq (4), table 12 | −4.4% and +3.4% at 1e15 and 1e16; **+30%, +48%, +23%** at 1e17, 1e18, 1e19 (the legacy Caughey–Thomas hole mobility, which the report finds a poor fit) |
| The same with incomplete ionization (Unit 15) | the same | heavily doped bars far off: +31% and +138% (phosphorus 1e18, 1e19), +121% and +302% (boron 1e18, 1e19): the fixed 45 meV level does not lower with density |
| Boron resistivity with the Masetti hole mobility (Unit 34, opt-in) | the same, eq (4), table 12 | 300 K: −1.1%, −1.1%, −5.3%, **−11.0%**, −3.9% (1e15 to 1e19); 23 °C: −1.1%, −1.1%, −5.8%, **−12.4%**, −4.9%; the largest gap 48.0% → 11.0%; the predefined ≤ 10% (300 K) and ≤ 12% (23 °C) are not met at 1e18 (DECISIONS.md, Unit 34) |
| Intrinsic density n_i(300 K), from √(np) of the solved 1e14 bar | Misiakos and Tsamakis, J. Appl. Phys. 74, 3293 (1993): (9.7 ± 0.1)e9 cm⁻³ | 1.0674e10, +10.0% (9.7 times the stated uncertainty): the legacy silicon set; **the default since Unit 35** (Couderc et al.'s band set): 9.673e9, within the uncertainty |
| The defaults (Unit 35: Couderc et al.'s silicon band set, Masetti holes on silicon) | the same sources | boron: the Masetti gaps above (−11.0% at 1e18 the largest); phosphorus: unchanged; incomplete ionization: boron +40% and +241% at 1e18, 1e19 (Nv's change moves the acceptor occupancy), phosphorus as before (DECISIONS.md, Unit 35) |

Units 33 and 34's rows were measured on legacy silicon, and their pins still run on the legacy options
(`silicon_legacy`, `hole_mobility = caughey_thomas`); Unit 35 pins the defaults' gaps beside them.

The fits were transcribed from the report's OCR text. Reconstructed, not read: eq (1)'s + signs, its N₀ = 10¹⁶ cm⁻³,
and table 12's boron N_ref decades (4.09 × 10¹⁸ at 300 K, 3.88 × 10¹⁸ at 23 °C), each fixed by the report's stated
self-consistency between its two fits; the test checks every fit used against the report's other fit (V2; the
reconstruction table is in DECISIONS.md, Unit 33). Not included (V6): Sze–Gibbons breakdown voltages (no accessible
copy was read) and MOS C-V landmarks (analytic, not measured).

**Unit 33 is a validation baseline only: it changes no physics.** Unsupported regimes it establishes (DECISIONS.md,
Unit 33): boron mobility at 10¹⁷–10¹⁹ cm⁻³; incomplete ionization above about 10¹⁷ cm⁻³; absolute n_i-driven
currents (about 21% high); doping outside the benchmarked range, other temperatures, compensated material and other
dopants; and breakdown, MOS C-V, high-field, transient and small-signal behaviour, which no published benchmark yet
covers.

**Model-implementation provenance (Unit 55 TVR-3, `verify/model-implementation`; DECISIONS.md Unit 55 15.20).**
TVB-31 checks every model function against double-double references (M class), plus the shipped parameter sets
against a register typed from the sources (`verify/reference/model_parameters.hpp`).
- Grades are surfaced in `nitcad verify`'s report, per entry and per register row:
  - entries: PA 7, PB 9, PD 15;
  - register rows: PA 29, PB 41, PC 62, L 55 (no source read; a finding until one is), C 6 (pinned choices).
- TVB-31 reports no fail. Its findings are rounding floors in some partials, documented departures (F1, F6), and
  register mismatches, including the non-silicon sets against the Ioffe NSM archive.
- No physics was changed.

**Device-theory verification (Unit 55 TVR-4, `verify/device-theory`; DECISIONS.md Unit 55 16.4, 16.19, 16.50).**
Fourteen benchmarks compare the assembled solver with closed forms and quadrature-grade references on 1D and 2D
devices. Each reference is independent code under `verify/reference`, with its own L0 tests and a second method.
Criteria were frozen before code (16.8, 16.19); every departure from a frozen outcome is recorded with its ruling.

| Benchmark | Device and reference (provenance) | Outcome (tier) |
|---|---|---|
| TVB-05 | Coaxial capacitor, generated 2D mesh; closed form (PD) | accuracy 3.7e-5 printed; order and accuracy NOT EVALUATED (full; the factorial runs nightly) |
| TVB-06 | Dielectric stack, insulator-only device; closed form (PD) | 9 pass (full); 6 pass (fast) |
| TVB-10 | MOS capacitor, HF C-V and deep depletion; `mos_hf` (PD) | 13 pass, 1 NOT EVALUATED (full) |
| TVB-13 | Uniform resistor: Canali drift, homogeneous energy balance; `energy_layer` (PD) | 8 pass (full); 4 pass (fast) |
| TVB-15 | Neutral-region minority diffusion with SRH; `minority_diffusion` (PD) | 4 pass (full) |
| TVB-16 | Ideal diode, long and short base, SNS current; `diode` (PA) | 19 pass, 3 finding, 19 NOT EVALUATED (full) |
| TVB-17 | Depletion capacitance at reverse bias; `qe_junction` (PD) | 3 pass, 3 NOT EVALUATED (full) |
| TVB-18 | Diode small-signal admittance at forward bias; `admittance` (PA) | 52 pass, 11 NOT EVALUATED (full) |
| TVB-19 | Dielectric relaxation and the Haynes–Shockley pulse; `linear_transient` (PD) | 10 pass, 3 NOT EVALUATED, 3 fail (nightly) |
| TVB-20 | Long-channel MOSFET against Pao–Sah; `pao_sah` (PB) | 22 pass (nightly) |
| TVB-21 | Its subthreshold swing; `pao_sah` (PB) | 3 pass, 3 NOT APPLICABLE (nightly) |
| TVB-27 | Lattice heat: Kirchhoff slab, self-heated resistor; `thermal_slab` (PD) | 2 pass, 2 NOT EVALUATED (full) |
| TVB-28 | Seebeck, Peltier and the energy residual; `thermal_slab` (PD) | 6 pass, 1 NOT EVALUATED, 1 fail (full) |
| TVB-32 | The consistency checks C1–C12 on these devices | 501 entries: 285 pass, 194 not applicable, 20 NOT EVALUATED, 2 fail (full) |

- The four fails are not solver errors by the records' analysis:
  - TVB-19's three and TVB-28's one are orders in h of quantities that have no h error (16.41, 16.43);
  - TVB-32's two are C1 and C2 applied at a point with prescribed generation, which the checks cannot see (16.45).
    Its fix is deferred.
- TVB-16's three findings are finding (x): the long base with SRH at 0.5 and 0.6 V (16.33, 16.37).
- NOT EVALUATED means the frozen rule could not establish a discretization uncertainty or an order (mostly "not in
  the asymptotic range"); the printed differences are in DECISIONS.md.
- TVB-20's ladder is L = 10 to 80 µm; its Newton tolerance is 1e-6 because the inverted surface's holes sit at the
  solver's rounding (16.47). TVB-21 judges S at the longest L where S has no measurable dependence on L (16.49).
- Where they run: `nitcad verify` (fast) runs TVB-06 and TVB-13's drift; the Release-only ctest
  `verify_benchmark.tvr4_full` pins the full-tier outcomes; TVB-05's factorial, TVB-19 and TVB-20/21 run only with
  NITCAD_VERIFY_FULL_TIER (local, label `full`).
- No physics was changed. One device capability was added for these benchmarks: insulator-only devices
  (DT-Q2 A).

## 11. Build order and long-term capability roadmap

Each implemented unit is one branch, is independently tested, and is merged only on the owner's instruction. The table
below records the completed foundation and the **target capability order** for future units. Future ordering is a design
direction, not an automatic permission to implement every row.

Unit 1 was named by the owner on 2026-10-02 and has no open prerequisites (V1–V4 are done; V3 is consumed at Unit 7). The
order is by dependency, so each unit is
testable on arrival. Units 4–9 are dimension-generic from the start (D4) and use no tensor-grid assumptions (6.11).

| # | Unit | Layer | Legacy reference | Gate |
|---|---|---|---|---|
| 1 | Build scaffold: CMake, C++23 gate, vcpkg manifest with pinned baseline, Catch2 v3 harness (**done, on `main`**) | — | `core/CMakeLists.txt` (reference for options only) | configure fails on a toolset without the needed C++23 features; dependencies resolve from the pinned manifest; one trivial test runs |
| 2 | Constants, units, `Error` type, `NITCAD_EXPECTS` (**done, on `main`**) | base | `constants.py`, `core/include/tcad/base/errors.hpp` | CODATA 2018 values; V_T(300 K) = 0.025852 V |
| 3 | Sparse matrix, backend-neutral solver interface (6.10), Eigen SparseLU backend (**done, on `main`, with the hardening**) | linalg | `linsolve.py`, `core/src/solver/direct_lu.cpp` | known systems (e.g. analytic tridiagonal); accuracy check (backward error after hardening); singular system returns an error; symbolic-reuse path exercised; header-boundary check, no second backend (Q5) |
| 4 | Generic node/edge/control-volume mesh; tensor-grid constructors for D = 1, 2, 3 (**done, on `main`**) | mesh | `mesh.py`, `mesh2d.py`, `mesh3d.py`, `core/include/tcad/mesh/stencil.hpp` | total volume matches domain (section 10); positive dual volumes; consistent edge geometry across D = 1, 2, 3 on a uniform grid; public interface contains no (i, j, k) indexing |
| 5 | Si material parameters, Caughey–Thomas mobility, SRH recombination, Boltzmann statistics (value + partials) (**done, on `main`**) | physics | `materials.py`, `core/include/tcad/physics/` | n_i(300 K) ≈ 1.0674e10; published mobility values (legacy `test_caughey_thomas_matches_published_silicon_values`); derivatives vs finite differences; SRH vanishes at equilibrium |
| 6 | Device description and ohmic contact data (**done, on `main`**) | device | `core/include/tcad/device1d/inputs.hpp` (reference only) | construction and validation; invalid input returns an error |
| 7 | Scaling (V3), SG/Bernoulli flux, equilibrium Poisson residual + Jacobian, ohmic boundary (**done, on `main`**) | assemble | `core/src/device1d/device1d.cpp`, `core/src/device1d/inputs.cpp` | Bernoulli limits and symmetry; FD-Jacobian gate (section 10) |
| 8 | Newton solver (scaled variables) and equilibrium solve (**done, on `main`**) | solve | `device.py` options, `device1d.cpp` | built-in potential within 2e-3 V; bulk neutrality; convergence; non-convergence returns an error value |
| 9 | Electron/hole continuity assembly and bias solve; first end-to-end gate (**done, on `main`**) | assemble, solve | `device1d.cpp`, `tests/test_validation.py`, `tests/test_device1d_native_gates.py` | J(0.5 V) = 1.280e-2 A/cm² ± 1%; ideal-diode law; current continuity; mesh independence; uniform 2D/3D reproduces 1D to a tolerance set at this unit |
| 10 | Result representation, cancellation and progress (**done, on `main`**) | results, solve | — (new) | cancellation returns partial results; progress is monotonic |
| 11 | Slotboom band-gap narrowing and Auger recombination (**done, on `main`**) | physics, assemble | `materials.py` (`bandgap_narrowing_slotboom`, `nie_effective`, `recombination`), `device1d.cpp` (`delta`, `delta_p`) | legacy model benchmarks; Slotboom and n_ie against 40-digit values; Auger partials vs FD; zero equilibrium current with varying n_ie; diffusion current × exp(ΔEg/kT); FD-Jacobian gate on a 1e19/1e18 diode |
| 12 | Lumped-oxide MOS: gate contacts on a lumped oxide (no meshed oxide region), quasi-static (equilibrium) sweeps, the MOS capacitor and MOSFET (**done, on `main`**, `1de5967`) | physics, device, assemble, solve | `moscap.py` (`MOSCapacitor`, `flatband_voltage`), `device2d.py` (`GateBC`, `add_gate`), `mosfet.py` | legacy C-V physics checks P1–P9, temperature and fixed-charge checks; NiTCAD reproduces the ported legacy MOS-C solve; legacy MOSFET threshold, on/off, swing, monotonic and mesh-independence gates |

**Target capabilities (Units 13–27).** Design direction, not permission to build: each needs an owner-named
unit, and the order may change (11.1). Meshed oxide regions and a Si/SiO₂ interface, beyond Unit 12's lumped
oxide, belong to the heterojunction and interface track (15); the owner split them into a later unit (15b), now
built.

| # | Unit / capability | Layer(s) | Status / purpose |
|---|---|---|---|
| 13 | Field-dependent mobility / velocity saturation | physics, assemble | **done, on `main`** (`f8bda70`): Canali per edge with exact Jacobian (6.2, Unit 13) |
| 14 | Fermi–Dirac statistics and high-density carrier models | physics, assemble | **done, on `main`** (`8610d9a`): parabolic-band Fermi–Dirac statistics, the legacy ν-factor scheme with an exact Jacobian (5 and 6.2, Unit 14); incomplete ionization deferred (14.3) |
| 15 | Heterojunctions, band offsets and interface transport | device, assemble, physics | **done, on `main`** (`2a8718a`): band offsets through a per-node band shift, permittivity steps, thermionic emission, the legacy material sets (6.3 and 6.2, Unit 15); follow-up: interfaces as device data, incomplete ionization, radiative recombination, band diagram, current resolution; meshed insulators, interface charge and traps are 15b |
| 15b | Meshed insulators, semiconductor-insulator interfaces, interface charge, traps and recombination | physics, device, assemble, solve | **done, on `main`** (`4e23119`): insulator regions, electrodes on a meshed oxide, fixed charge, interface traps (levels and uniform bands, steady-state SRH occupancy), surface recombination, all at the interface potential (5, 6.2 and 6.4, Unit 15b) |
| 16 | Unstructured mesh | mesh, device, io | **done, on `main`** (`a09cf43`, PR #35): exact predicates and the simplex import with checked duals; the 2D generator (any polygons, straddled interfaces, structured boundary layers); the 3D generator (convex polyhedra, contact patches, planar interfaces); P4-certified devices, analytic doping profiles, generated meshes on disk; every 2D and 3D gate passed, the MOSFET acceptance included (6.11; DECISIONS.md Unit 16) |
| 17 | Adaptive mesh refinement and state transfer | mesh, solve, results, deck, io, app | **built** (`mesh/adaptive-refinement`): the adaptive loop on tensor, generated 2D and swept meshes with goal-adjoint weighting, Richardson verification and certificates, the `[adapt]` deck section, report and views, and the opt-in intelligent decision layer (6.12.4, Unit 17); AC14, AC15, AC16 in part and AC8's target unmet, recorded as limitations (11.3); cross-run learning is 17b |
| 17b | Cross-run learning for adaptive refinement | solve, results, io, deck, cli | **built** (`mesh/cross-run-learning`, stacked on 17): adaptation histories and manifests, deterministic boosted trees with a ridge baseline and device-held-out validation, versioned `.nitlearn`, the opt-in `[adapt] predictor` for the start mesh (6.12.4); AC12, AC21 and AC19's fast clauses met; AC19's DOF clause unmet on one of two held-out devices (11.3) |
| 17c | Adaptation for derived goals (V_T, g_m, swing) | solve, results, io, deck, app | **built** (`mesh/derived-goals`, stacked on 17b): `vt`, `gm` and `swing` goals estimated by their solved difference on M′, marked by signed adjoint weights (the swing by its difference), verified on two levels, with a moving-window rule and an absolute V_T allowance (6.12.4; DECISIONS.md DG1–DG12, DR1–DR8); DC3 and DC5 met for all three, DC4 met for V_T and unmet for the swing (11.3) |
| 18 | Scalable linear-solver backends: PARDISO and/or iterative/AMG paths | linalg | **done, on `main`** (`002cb53`, `c8fd145`): Intel MKL PARDISO behind the backend-neutral interface, opt-in (Eigen SparseLU stays the default), MKL loaded at run time from a given path and never linked; real and complex; one analysis per pattern, numeric refactorization per Jacobian, one solve per right-hand side; singularity from perturbed pivots (6.10, Unit 18). Iterative/AMG paths remain a target |
| 19 | Impact ionization and breakdown-oriented continuation | physics, assemble, solve | **done, on `main`** (`b665b9d`): van Overstraeten–de Man with the temperature factor, local generation along the reconstructed current with an exact Jacobian, off by default and bit-identical when off; pseudo-arclength `trace_bias` through folds; breakdown read from the ionization integral (6.2, Unit 19) |
| 20 | Band-to-band tunnelling and nonlocal path machinery | assemble, physics, solve | **done, on `main`** (`cf2f70a`): local Kane (the legacy silicon pair), nonlocal paths traced through tensor-grid cells as frozen geometry with live evaluation and relocation, the calibrated Kane rate at the path's mean field (silicon) and the direct-gap WKB rate (cited masses only), pure generation, off by default and bit-identical when off (6.2, Unit 20) |
| 21 | Transient simulation | solve, assemble, results | **done, on `main`** (`a601e7e`): backward Euler and variable-step BDF2 with error-controlled steps, waveforms, displacement current with exact conservation, interface trap dynamics eliminated in the interface solve (6.2, Unit 21) |
| 22 | AC small-signal analysis | linalg, assemble, solve, results | **done, on `main`** (`75cc2c0`): J + iωt₀C + T(iωt₀) at a DC or quasi-static operating point, complex linear solver, admittance matrix with displacement current and a resolution bound, interface traps in the frequency domain (6.2, Unit 22) |
| 23 | Thermal / electrothermal coupling | physics, assemble, solve | **done, on `main`** (`7300b67`, PR #30): the lattice temperature as a fourth Newton unknown (the rise τ) with an exact Jacobian; Wachutka's thermodynamic fluxes (Boltzmann and Fermi–Dirac), the heat as the energy flux's divergence with Peltier and Thomson heat, isothermal and R_th thermal contacts; T in every model the assembler has; steady sweeps, `trace_bias` (thermal-runaway folds), transients and AC; traps and BTBT refused; thermionic emission (deferred) and incomplete ionization refused (6.2, Unit 23; DECISIONS.md T1–T14, U1–U8) |
| 24 | Analysis and extraction engine | analysis | **done, on `main`** (`4183767`): curves read from sweeps and small-signal runs; transistor, diode and breakdown figures; C-V doping profile, flat band and the conductance method; two-port Y/Z/h/S, Mason's U, k, MAG/MSG, f_T and f_max; every extraction with the points it used and resolution and extrapolation flags (6.13, Unit 24) |
| 25 | Scientific visualization / rendering | render | **25a done** (`render/visualization`): CPU scenes, Direct3D 12 and Direct2D drawing to PNG, `nitcad plot` (6.14); **25b done** (`render/derived-fields`): \|E\|, \|J\|, isosurfaces, streamlines (6.14); **25c done** (`render/vectors-clip`): arrows, clipping box, exploded view, filmstrips (6.14) |
| 26 | Native Windows application and workflow | app | **done, on `main`** (`e9b1d71`, PR #59): `nitcad-app.exe`, Win32 with Direct3D 12 / Direct2D; deck editor, runs on a worker, run monitor, results, examples, `--self-test` (6.14, Unit 26); **26b done, on `main`** (`51face0`, PR #60): live checking and completion, structure preview, cut lines, run comparison, mesh quality (6.14, Unit 26b); **26c done** (`app/gui-catch-up`, PR #61): arrows, streamlines, exploded view, curve pickers, region visibility, transient playback, clip sliders (6.14, Unit 26c); **26d done** (`app/gui-quick-wins`): no Apply, colour range, point labels, units in the metrics, viridis default, drag and drop, taskbar progress, dark title bar (6.14, Unit 26d); **26e built** (`app/hover-readout`): hover readout of values on field and curve views, viridis the default colormap of `nitcad plot` too (6.14, Unit 26e); **26f built** (`app/visual-prototype`): the enhanced 3D look (three lights, feature edges, gradient), the app and `nitcad plot` default (6.14, Unit 26f) |
| 27 | Optimization / sensitivity / inverse-design workflows | analysis, solve | long-term target |
| 28 | Bias step cutting (commercial-readiness programme, 11.3) | solve, results | **done, on `main`** (`06b708d`, PR #31): off by default; halving and growth from the last converged state (11.3, Unit 28; DECISIONS.md S1–S7) |
| 29 | The io layer: files and checkpoint/restart (11.3) | io | **done, on `main`** (`f69a7a8`, PR #33): meshes, sweeps and checkpoints in a versioned, checksummed container with atomic writes; restart equals the uninterrupted sweep (6.6, Unit 29; DECISIONS.md IO1–IO7) |
| 30 | Newton line search (11.3) | solve, results | **done, on `main`** (`f3e2811`, PR #32): opt-in backtracking on the damped step, residual or natural test; benchmarked against step cutting (11.3, Unit 30; DECISIONS.md L1–L6) |
| 31 | Device files, the text input deck and the batch runner (11.3) | io, deck | **done, on `main`** (`6f67510`, PR #37): device descriptions on disk, the deck (meshes of every kind, materials, doping, contacts, interfaces, models, solver options, equilibrium and steady sweeps, restart, outputs), `nitcad check|run` (6.5, Unit 31; DECISIONS.md DK1–DK11) |
| 32 | Low-current accuracy: the weighted terminal current (11.3) | solve, assemble, results, io, analysis, deck | **done, on `main`** (`6e54c69`, PR #39): opt-in, the total current weighted by a conductance-weighted Laplace solution, so it is read where it is resolved; an adjoint error estimate; the MOSFET off state and sub-floor diode currents resolved (6.6, Unit 32; DECISIONS.md W1–W8) |
| 33 | Validation against published data (11.3) | benchmarks, tests | **done, on `main`** (`a14ac96`, PR #41): resistivity against dopant density (NBS SP 400-64) for phosphorus and boron at 300 K and 23 °C, and the measured n_i(300 K), as decks in `benchmarks/` with a Release-only ctest; gaps reported and pinned, not tuned (10.1, Unit 33; DECISIONS.md V1–V6) |
| 34 | Selectable Masetti hole mobility (11.3) | physics, assemble, solve, deck | **done, on `main`** (`e14a53f`, PR #42): Masetti's boron-doped silicon hole mobility as `PhysicsModels::hole_mobility = masetti`, off by default; on Unit 33's boron benchmarks the largest gap falls from 48% to 11%; the predefined criteria are met except AC3/AC5 at 1e18, which the owner accepted on 2026-10-15 as documented limitations, not as passed criteria (DECISIONS.md, Unit 34) |
| 35 | Published silicon defaults: band set and hole mobility (11.3) | physics, assemble, solve, io, deck | **done, on `main`** (`2d1fdc7`, PR #44, 2026-10-16; owner-authorized default change): silicon's band set becomes Couderc et al. (2014) (Pässler gap, temperature-dependent density-of-states masses; n_i(300 K) 9.673e9), the hole mobility `automatic` (Masetti on silicon); the legacy set and Caughey–Thomas stay selectable and reproduce old results byte for byte; legacy-port gates run on them (DECISIONS.md, Unit 35) |
| 36 | Trace robustness at the current-resolution floor (11.3) | linalg, solve | **done, on `main`** (`07cd53a`, PR #46): the arc row's products in compensated arithmetic (its current term cancels over 13 orders) and a corrector-distance test; the defaults' zener band-to-band trace and open-base snap-back complete (the snap-back in 59 points, was about 5000) (DECISIONS.md, Unit 36) |
| 37 | Density-dependent dopant ionization (11.3) | physics, assemble, solve, deck | **done, on `main`** (`16a77b5`, PR #47): Altermatt et al.'s levels (E_dop(N), bound fraction b(N); Schenk, Altermatt, Schmithüsen, SISPAD 2006, Table I) as `ionization_levels = altermatt`, opt-in; incomplete-ionization gaps at 1e19 from +138%/+241% to +3%/+4% (DECISIONS.md, Unit 37) |
| 38 | Masetti electron mobility (11.3) | physics, assemble, solve, deck | **done, on `main`** (`1b446d0`, PR #48): Masetti's phosphorus-doped silicon electrons as `electron_mobility = masetti`, opt-in; the largest phosphorus resistivity gap 8.8% → 6.2% (DECISIONS.md, Unit 38) |
| 39 | Breakdown validation against published data (11.3) | benchmarks, tests | **deferred** (owner, 2026-10-16): no accessible source; Sze and Gibbons, Appl. Phys. Lett. 8, 111 (1966) and the reviews reproducing it are paywalled or login-gated (DECISIONS.md, Unit 39) |

Units 1–9 are the smallest end-to-end vertical slice: a validated drift-diffusion diode. Everything past
Unit 10 is deferred until sequenced. Units 11–15, 15b, 21 and 22 were requested by the owner after Unit 10; nothing
else past them is started.

**Unit 70 — Cylindrical GAA Nanowire and 3D Electrostatic Validation** (IC3 open, 2027-01-01).
Both generators meet the 1% potential and capacitance targets for a 3D oxide annulus with insulated ends
(`solve.coaxial3d`). The same group tests manufactured radial silicon and MOS equilibria.
The [cylindrical example](examples/devices/gaa_nanowire_cylindrical_3d.deck) sweeps a certified
16-sided cross-section along x with a single wraparound gate. It uses classical transport without
quantum confinement. The [square example](examples/devices/gaa_nanowire_fet_3d.deck) retains its
tensor mesh. The Unit 64 comparison still misses IC3, so the cylindrical example remains experimental.
See [Unit 70 in DECISIONS.md](DECISIONS.md#unit-70--cylindrical-gaa-nanowire-and-3d-electrostatic-validation).

### 11.1 Capability tracks may interleave

The numerical architecture should not be forced into one linear feature list. A future unit may be pulled forward when
it unlocks a critical downstream capability, but it must preserve these priorities:

1. strengthen the generic equation/field/interface abstractions before multiplying device-specific special cases;
2. strengthen numerical robustness and performance before adding highly stiff physics;
3. keep mesh, physics, solver and application dependencies one-way;
4. require physics-specific verification rather than accepting convergence alone;
5. maintain dimensional generality and avoid a separate 1D/2D/3D implementation path.

### 11.2 North-star milestone

A mature NiTCAD simulation should look conceptually like:

```text
Device = regions + interfaces + contacts + materials + parameters
        ↓
Fields = unknown + fixed + derived quantities
        ↓
Equations = selected physics + boundary/interface laws
        ↓
Mesh = structured or unstructured, optionally adaptive
        ↓
Assembly = residual + exact/automatic Jacobian
        ↓
Solve = nonlinear strategy + linear backend + continuation
        ↓
Verification = numerical + conservation + physical checks
        ↓
Results = fields + terminals + sweeps + diagnostics + provenance
        ↓
Analysis / visualization / optimization
```

No device family should require a second numerical architecture to participate in this flow.

### 11.3 Commercial-readiness programme: status (owner request, 2026-10-09; DECISIONS.md)

Status words: **verified** (built, on a branch or `main`, Debug and Release suites pass), **in progress** (a branch
exists, not finished), **planned** (nothing built). Audit of 2026-10-09, against the code on `physics/electrothermal`, since merged to `main` (`7300b67`, PR #30).

| Area | What exists (audited) | Status | Next step |
|---|---|---|---|
| Robust nonlinear solving | Newton with componentwise clipping (6.2); the generation-free retry (Units 19, 20); arc-length `trace_bias` (Unit 19) | **Bias step cutting verified, on `main`** (Unit 28, below; `06b708d`, PR #31); **Newton line search verified, opt-in, on `main`** (Unit 30, below; `f3e2811`, PR #32); **natural-test norm for reverse bias verified, opt-in, on `main`** (Unit 59, below; `38163aa`, PR #101) | The natural test at −20 V and beyond; a Gummel or pseudo-transient fallback |
| Input/output, checkpoint/restart | The `io` layer (approved 2026-10-09): versioned, checksummed, atomic files for meshes, sweeps and checkpoints; device files and the text input deck (Unit 31) | **Verified, on `main`** (Unit 29, 6.6; `f69a7a8`, PR #33); **device files and the deck verified, on `main`** (Unit 31, 6.5; `6f67510`, PR #37); **transient and small-signal files verified** (Unit 42, 6.6; PR #52); **transient, small-signal and trace deck analyses verified** (Unit 43, 6.5; PR #53); **restart of transient, trace and small-signal runs, `initial`, time and frequency suffixes verified locally** (Unit 61, 6.5; on `io/restart-transient-trace`, not pushed) | Harmonic balance; periodic checkpoints during a run (RQ5) |
| Geometry and unstructured 3D meshing | `Mesh::from_parts` accepts any valid node/edge/volume graph; besides the tensor-grid producer, Unit 16 added the 2D and 3D Delaunay generators and the simplex import (checked duals P0–P5, P4-certified interfaces, contact patches, structured 2D boundary layers); nonlocal BTBT still needs tensor cells (6.11, M16) | **Verified, on `main`** (Unit 16, 6.11; `a09cf43`, PR #35); **non-convex 3D meshing built** (Unit 53, 6.11; on `mesh/finfet-geometry`): sectioned extrusions, junction lines, patches at traces; FC8 (flat gate) fails, accepted as a limitation; FC9 fails, accepted as a limitation; **3D structured layers built** (Unit 54, 6.11; on `mesh/structured-layers-3d`): swept meshes of extrusions with 2D layers; UC7 accepted as a limitation, UC8 fails at 5 of 17 I_D points, accepted as a limitation (owner, 2026-10-31); **layered 3D decks built** (Unit 26l, 6.11; on `app/solid-modeller`, PR #111): boxes and prisms resolved into a complex, slanted prisms along one axis; **holed and folded interface pieces built** (Unit 64, 6.11; on `mesh/interface-pieces`): gate-all-around wires and crossed slanted fins mesh and certify, IC3 missed twice, recorded | 3D layers on non-extruded geometry; slanted walls ending on a domain edge (U12's 60° rule); IC3's gap between the polyhedral and swept generators; the 2D generator's P2 refusals (Unit 54 slice 5); FC8's corner error; abrupt junctions off region boundaries; an unstructured locator for nonlocal BTBT (M16) |
| Low-current accuracy | `terminal_current_resolution` reports the floor (Unit 15); the weighted terminal current with an adjoint error estimate (Unit 32, 6.6) | **Verified, on `main`** (Unit 32; `6e54c69`, PR #39): the MOSFET off state resolved at every Vg, sub-floor diode currents on the ideal-diode law to 0.1% | Weighted transient and small-signal currents; a path term for nonlocal tunnelling |
| Generic fields/equations | Field descriptors and the unknowns' map; every row an equation term composed by equation set (Unit 40); model data and state split out, one `assemble::System` with topic headers, derived and edge fields, equilibrium from the same terms, an added field measured (Unit 57; 6.12.1–2) | **Verified, bit-identical, on `main`** (Unit 40; `629bed0`, PR #50; Unit 57; `2306228`, PR #87; below) | Face and cell fields; a public way to add fields and terms (GG8's extension is internal); dropping the insulator nodes' carrier unknowns (FD5) |
| Scalable linear solvers | Eigen SparseLU (default), PARDISO opt-in (Unit 18); GMRES with an ILUT preconditioner opt-in, real and complex, with a reported SparseLU fallback (Unit 44, 6.10) | **GMRES-ILUT verified, opt-in** (Unit 44, on `linalg/iterative`): 3D 9–72× faster and 8–26× less memory than SparseLU. **Unit 58:** deterministic thread pool, in-tree AMG (`preconditioner = amg`, scalable on Poisson systems) and CPR (`cpr`, accurate but no faster than ILUT on 3D drift-diffusion), deck keys; parallel assembly not justified (≤ 2% of an iteration) (6.10). **Unit 63:** `cpr_amg` (symmetrized AMG on the carrier blocks): 0.15–0.26× GMRES-ILUT on the 3D diode to 1.03M unknowns, the FinFET sweep 2.35× faster than PARDISO at 6 threads | Iterations still grow 3.8× over the 3D series; thread scaling (serial AMG build); a coupled electron–hole stage for strong recombination |
| Results and provenance | Plain-data results; run record with identity digest (6.6); sweeps persisted bit for bit (Unit 29); provenance (build, revision, platform, start, wall time) in every run record and file, transient and small-signal files, `nitcad --version` (Unit 42); release versions (9) and `nitcad compare`, with references CI checks on its own machine (Unit 60, 6.8) | **Verified** (Unit 42, 6.6; PR #52; DECISIONS.md PV1–PV7); **release policy and cross-machine comparison verified, on `main`** (Unit 60, 9 and 6.8; `9093cc8`, PR #96; CI on another vendor's CPU bit-identical) | Comparing transient and small-signal files; PARDISO references |
| Adaptive mesh refinement | `solve::adapt` over tensor, generated 2D and swept 3D meshes: feature indicators, goal-adjoint weighting and estimate, Richardson verification on M′, per-goal certificates, the `[adapt]` deck section and `.nitadapt` report; an opt-in decision layer (`policy = intelligent`: a priori sizes, benefit and cost estimates, allocation, fallback to the basic loop) (Unit 17, 6.12.4) | **Built** (Unit 17, on `mesh/adaptive-refinement`; slice 7 gates: AC5 met with the intelligent policy, 98 593 nodes against at least 890 k uniform; AC11, AC12, AC20 met). **Limitations (unmet as frozen, never loosened):** AC14 (the a priori prediction's recall 0.51 on the tensor MOSFET, DOFs 2.1× and 2.3× basic on the diode and MOS-C, no pass saved); AC15 (a hole-density order 1.64 from 2 samples; the cost model not better than node-only within timing noise); AC16 (the well MOSFET's tolerance mode 1.92× basic's DOFs; the tensor MOSFET's budget mode a tie, 0.6531% against 0.6507%); AC8's target (UC8's rule at 9 and 6 of 17 points within its budget; the swept adjoint estimate 9–84× the actual error); the basic loop does not reach 1% on the generated MOSFET in 12 passes; AD11's verified error underestimated one error 26× at p = 2.18. **Cross-run learning (Unit 17b, built on `mesh/cross-run-learning`; opt-in `predictor`):** AC12, AC21 and AC19's determinism, versioning, identity, fallback and bit-identity clauses met; held-out rank correlation 0.40 against ridge 0.16. **Limitation (unmet as frozen):** AC19's family clause on held-out m6 (4 passes against 5, but 12 000 DOFs against ID2's 10 476); met on m7 (4 against 5, 10 260 against 15 561). **Derived goals (Unit 17c, built on `mesh/derived-goals`; `goal = vt|gm|swing`):** DC3 and DC5 met for V_T, g_m and the swing on the tensor MOSFET. **Limitations:** DC4 for the swing (1.52× the DOFs of a tightened current goal, and about 0.65× of the uniform ladder against 1/3: accepted by the owner, 2026-11-15); two-level verification (DR6) still misses an error that appears only beyond M″ | the swept 3D adjoint estimate; general 3D meshes (AQ2); a shipped pre-trained predictor (LQ1 c) |
| Visualization, GUI, batch | The `nitcad check|run|plot` batch runner over the input deck (Unit 31); the `render` layer and `nitcad plot` (Unit 25a, 6.14); rates and the mesh digest in results (Unit 45, 6.6); \|E\|, \|J\|, isosurfaces and streamlines (Unit 25b, 6.14); arrows, clipping, exploded views and filmstrips (Unit 25c, 6.14); the Windows application `nitcad-app` (Unit 26, 6.14); its analysis workspace (Unit 26b, 6.14); the 25b/25c views, region visibility, playback and clip sliders in the window (Unit 26c, 6.14) | **Batch runner verified, on `main`** (Unit 31; `6f67510`, PR #37); **core visualization verified, on `main`** (Unit 25a; `6d2135b`, PR #55); **rates and digest verified, on `main`** (Unit 45; `81622ca`, PR #56); **derived fields verified, on `main`** (Unit 25b; `8256cf8`, PR #57); **arrows, clipping, exploded views and filmstrips verified** (Unit 25c); **the GUI verified, on `main`** (Unit 26; `e9b1d71`, PR #59); **the analysis workspace verified, on `main`** (Unit 26b; `51face0`, PR #60); **the GUI catch-up verified** (Unit 26c, PR #61; the WG1 spikes open); **the 3D solid modeller built** (Unit 26l, 6.14; on `app/solid-modeller`, PR #111): layered 3D decks drawn and edited on the Geometry tab, validated live, a drawn 3D MOSFET run; **the band surface built** (Unit 26o, 6.14; on `app/band-surface`): Ec, Ev, EFn, EFp as energy heights over a 2D device or a 3D plane, steps kept at heterojunctions | the WG1 spikes (cause unknown; the input cause fixed in Unit 26c); in the modeller, curved solids, oblique planes, snapping onto slanted faces |
| Materials library | One registry (`physics/materials.hpp`, Unit 68 slice 0) of the nine pre-Unit-68 names, their sources and composition arguments; user materials by `[material <name>]` (a registry base and member-path overrides) or a `.nitmat` include; `nitcad materials` lists the registry and prints a set with its sources; nearest-name suggestions for unknown names; a run records each region's user material (name, composition, parameter hash) | **slices 0, 5 and 1 merged** (registry, user materials, metal regions and presets, silicide barriers, dielectrics with band data, SiGe); **slice 2 built** (nitrides, polarization charge, `physics/materials-nitrides`); **slice 3 built** (III-V binaries, `gaas_2001`, `ingaas <x>`, `inalas <x>`, the saturation-velocity temperature law, "no lifetime" SRH refusal; `physics/materials-iii-v`; MAC11 deferred); slices 4, 6-8 **planned** (DECISIONS.md Unit 68) | Slices 4, 6-8 as their papers arrive; forward band-to-band tunnelling for MAC11 |
| Validation against published/measured data | Legacy, analytic and convergence gates throughout; resistivity against dopant density (NBS SP 400-64) and the measured n_i(300 K) as benchmark decks (Unit 33, 10.1) | **Verified, on `main`** (Unit 33; `a14ac96`, PR #41): gaps found and pinned (boron mobility up to +48%, incomplete ionization at heavy doping, n_i +10%); the opt-in Masetti hole mobility (Unit 34; `e14a53f`, PR #42) brings boron to within 11% (AC3/AC5 at 1e18 accepted as documented limitations); Unit 35 (`2d1fdc7`, PR #44) makes Masetti and a published band set (n_i within the measurement's uncertainty) the defaults | A density-dependent ionization level (owner decision); breakdown and device-level benchmarks from accessible sources |
| Nanoscale device physics | Classical drift-diffusion: carriers peak at the insulator interface (MLDA moves the peak inside, opt-in, Unit 47), mobility from doping (Masetti, or Klaassen opt-in with carrier–carrier scattering, Unit 66) and lateral field (Canali); Lombardi surface mobility opt-in (Unit 46); gate tunnelling through insulators opt-in (Unit 51, 6.4); Hurkx trap-assisted tunnelling opt-in (Unit 67, 6.2) | **Lombardi surface mobility verified, opt-in, on `main`** (Unit 46; `51c2da9`, PR #64); **MLDA quantum confinement verified, opt-in, on `main`** (Unit 47; `329f203`, PR #66); **gate tunnelling verified, opt-in** (Unit 51, on `physics/gate-tunnelling`); **energy balance verified, opt-in** (Unit 52, on `physics/energy-balance`; not run on the FinFET deck); **density-gradient confinement built, opt-in** (Unit 62, on `physics/density-gradient`; QV6 threshold shift a recorded fail); **Hurkx trap-assisted tunnelling built, opt-in** (Unit 67, on `physics/trap-assisted-tunnelling`; full suites pending); the rest **planned** (gap found by the FinFET deck, 2026-10-23; below) | Energy balance with the refused combinations (below); density gradient with adaptation and the refused models (Unit 62); no unit named |
| Radiation effects | Heavy-ion (single-event) charge deposition in transient runs: Gaussian tracks in 1D, 2D (per depth) and 3D, LET in pC/µm or MeV·cm²/mg, exact deposit per step, collected charge per contact, the `[heavy_ion]` deck section, the `Gion` field (Unit 65, 6.2); total-dose oxide charge: dose deck keys on gates and oxide interfaces giving trapped-hole sheet charge (Co-60 field yield) and interface trap bands (Unit 69, 6.2) | **Built, opt-in** (Unit 65, on `main`, PR #120; HC7 reversed-track tolerance missed, recorded); **total dose built, opt-in** (Unit 69, on `physics/total-dose`, not pushed; full suites pending, TDC6) | Published SEU data (HQ5); pair energy in electrothermal and energy-balance runs (HQ3); total dose: the yield paper confirmed and published shifts compared, oxide charge with a centroid in meshed insulators (TDQ1 b), annealing, dose rate and border traps (TDQ5) |

**As built (Unit 28, bias step cutting; `solve::StepControl` in `solve/bias.hpp`; DECISIONS.md S1–S7):**
- When a sweep point does not converge, the bias step to it is retried from the last converged state, halved until a
  sub-step converges, then grown ×`growth` (default 2) up to the rest of the step; the point fails only when a step
  below 2^-`max_cuts` of the full one fails, with that limit in the message. With the control on, every attempt (the
  full step included) is limited to `StepControl::max_iterations` Newton iterations (default 25), so a diverging
  attempt fails fast. Contact biases (and thermal-contact
  temperatures) move linearly. Retried: `non_convergence`, `singular_system`, `inaccurate_solve`; cancellation is
  checked before every sub-step. Both equation sets share the loop (`run_points` in `src/solve/bias.cpp`), as do the
  generation-free retry and tunnel-path relocation, which now run inside each attempt.
- Off by default (`max_cuts = 0`): every existing path, result and run identity is unchanged. The first point steps
  from zero bias when the sweep starts from equilibrium, or from `initial_bias_V` when given an initial state.
- Results: `BiasPoint::bias_substeps`; the point's convergence is its last Newton run; progress iterations count across
  a point's attempts so events stay strictly increasing. The settings and `initial_bias_V` enter the run record only
  when on.
- Gates (`tests/solve/step_control_test.cpp`, 7 cases; `[.mosfet]` case in `mosfet_test.cpp`):
  - the legacy diode's 0 → 0.8 V jump, which fails in 8 Newton iterations, is reached by cutting, and equals a fine
    16-step sweep's 0.8 V state to 1e-9 relative (potential, densities, current);
  - with the control on but never needed, every field, current and iteration count is identical to the control off;
  - a step failing at the smallest cut stops the sweep with the earlier points kept and the limit named;
  - progress strictly increasing across attempts; cancellation inside the cut attempts keeps the completed points;
  - a given initial state without `initial_bias_V` is not cut; invalid options are errors before solving.
  - MOSFET benchmark (`[.benchmark]` in `mosfet_test.cpp`, Release, not in ctest: 12 minutes): the field-mobility
    drain sweep at V_G = 1 V, which diverges at its first step under the default 5 V_T cap (6.2, Unit 13), completes
    with cutting; every point's drain current equals the 1 V_T sweep's to 3.0e-14 relative. Each 0.1 V point took 7
    sub-steps and 12–19 Newton iterations in its last run (the 1 V_T sweep: 10–16, no sub-steps).
- **Finding, cost:** most of that run is failed attempts (each up to `max_iterations`, default 25). Without the
  per-attempt limit every failure ran the full 100 Newton iterations and the run did not finish in 20 minutes; the
  limit was added for that. Cutting rescues a sweep whose failure is a step-size problem; this MOSFET's is a damping
  problem (6.2, Unit 13). Unit 30 measured a line search against it: the natural test finishes it in 47 s, but
  fails reverse-bias jumps that plain Newton solves, so cutting stays the general safety net (Unit 30, below).
- Not in Unit 28: a predictor (sub-steps start from the previous state), a Newton line search, an automatic
  `initial_bias_V` (a checkpoint format should carry the bias with the state).

**As built (Unit 30, Newton line search; `solve::LineSearch` in `solve/newton.hpp`; branch `solve/line-search`, on
top of Unit 28; DECISIONS.md L1–L6):**
- `NewtonOptions::line_search`: backtracking along the damped step, trials x + λ(x₁ − x) with x₁ the system's own
  damped update (clipping, density bounds), so every trial keeps the bounds x₁ keeps; λ halved at most
  `max_backtracks` (10) times; a non-finite trial fails; if none passes, the best is taken (never λ = 0). Convergence
  is still judged on the full correction; a converging iteration takes the full step without a search; an accepted
  λ = 1 is the update without a search, and its F and J are reused by the next iteration. Two tests: `residual`
  (Armijo on Σ F²) and `natural` (Deuflhard's natural monotonicity test, the default: the simplified correction
  J(x)⁻¹F(trial), one back-substitution with the existing factorization, must be ≤ (1 − λ/4) of the full
  correction, both in the convergence test's measure). Off by default; `IterationRecord::step` records λ; the
  settings enter the run record only when on.
- **Benchmarks** (Release, this machine; `[.benchmark]`, not in ctest):
  - MOSFET field-mobility drain sweep, V_G = 1 V, drain 0.1–1 V, default 5 V_T cap (Unit 28's case):

    | Strategy | Points | Newton iterations | Time | Worst vs 1 V_T sweep |
    |---|---|---|---|---|
    | 1 V_T damping (hand-tuned reference) | 10/10 | 128 | 20.7 s | — |
    | default damping | 0/10 | 100 | 17.0 s | — |
    | line search, residual test | 0/10 | 100 | 18.5 s | — |
    | line search, natural test | 10/10 | 227 | 46.8 s | 3.0e-14 |
    | natural line search + step cutting | 10/10 | 416 | 88.3 s | 4.3e-14 |
    | step cutting alone (Unit 28) | 10/10 | 3393 | 540 s | 3.0e-14 |

  - The legacy diode, one requested point from equilibrium to V, default options (`[.diode_jumps]`): plain Newton
    converges at 0.6, 0.8, 1.0 and −5 V and fails at 1.2 and −20 V; the natural line search converges at 0.6–1.0 V
    and **fails at −5 V, where plain Newton converges** (45 iterations), and at 1.2 and −20 V; step cutting converges
    at every V (79 iterations at 1.2 V, 128 at −5 V, 508 at −20 V); both together converge at every V but take 644 and
    2289 iterations at −5 and −20 V (0.3 and 1.0 s). Every converged state equals a 0.05 V-step sweep's to 1e-14.
- **Findings:**
  - The residual (Armijo) test does not help: the clipped step is not a descent direction for Σ F² on these badly
    scaled rows, and the steps collapse to 2⁻¹⁰ with Σ F² falling 0.1% per iteration.
  - The natural test rescues the MOSFET case 11.5 times faster than step cutting, but in reverse bias the
    convergence measure (relative updates of minority densities near 1e-14) jumps between 1e2 and 1e8 even along
    plain Newton's successful path, so a monotonicity test in it rejects good clipped steps and stagnates. Two
    variants were measured and discarded: scaling the test by the clipped fraction of the step (MOSFET 1/10, −5 V
    still failing) and measuring in the largest scaled component (1.0 V then failing too).
  - Only step cutting converges in every case measured. The line search is a targeted, opt-in tool (damping-limited
    sweeps such as the field-mobility MOSFET), not a default. With both on, Unit 28's per-attempt limit of 25 (S8)
    cuts points the line search would finish in 27–43 iterations (88 s against 47 s).
- Gates (non-hidden): 5 scalar cases in `newton_test.cpp` under both tests (arctan from x = 2 converges, plain
  Newton runs away; bit-identical to no search where every step is full; uphill Jacobian takes the smallest step,
  never zero, and reports non-convergence; a non-finite trial fails and the search recovers; invalid options); the
  diode 0–0.6 V sweep under both tests equals the plain sweep to 1e-9 with a different run identity.
- Not in Unit 30: a norm in which the natural test is monotone in reverse bias (a weighted or potential-only norm
  needs the system's unknown layout), Gummel or pseudo-transient fallbacks, a line search inside `trace_bias`'s
  corrector (it has its own loop).

**As built (Unit 50, Newton at the rounding floor; branch `solve/rounding-floors`; DECISIONS.md Unit 50, RD1–RD3,
RC1–RC9):**
- **Residual test (RD1, wherever `line_search = residual`):** each searched iteration takes the row scales
  s_i = Σ_j |J_ij x_j| (1 where zero or not finite). A trial passes when Σ F² **or** Σ (F_i / s_i)² falls by the
  Armijo factor, or when every |F_i| ≤ 64 ε s_i (the trial is at rounding in every row). Every trial the old test
  passed still passes; the best trial (none passing) is still ranked on Σ F². The natural test is unchanged.
- **Minority floor (RD2, opt-in):** `BiasOptions::minority_floor` / `[solver] minority_floor = on` /
  `DriftDiffusion::set_minority_floor`: `update_size` measures each density against at least ε of the larger
  density at its node. Off by default (owner ruling 2026-10-28): 4H-SiC's minorities (about 1e-35 cm⁻³) converge
  quadratically without it, and with it on the SiC diode stalled at 3 V. Recorded in the run settings only when on.
- **Measured (Release, this machine):** the 1e17 long channel with Lombardi solves 14/14 with the residual test
  (0/14 before), and with the floor on converges with at most 2 iterations in [1e-8, 1e-4) per point (up to 13
  before), currents within 1e-9 of the old run's; the FinFET deck (residual test, PARDISO, 6 threads, floor off)
  17/17 before and after, currents within 9.5e-12, 182 Newton iterations against 428, 10.6 min against 28 min.
  Unit 30's diode-jump and MOSFET benchmarks give the same outcomes and iteration counts as `main`.
- **Finding (not Unit 50's):** on `main` the Unit 30 MOSFET benchmark no longer matches its record: the natural
  test solves 2/10 (10/10 recorded) and natural search with step cutting 10/10 in 252 iterations (416 recorded);
  step cutting alone (its own 12-minute case) was not rerun. The defaults changed since Unit 30 (presumably Units
  35 and 38; not bisected), so the table above is Unit 30's historical record, not the current behaviour.
  (Unit 59 bisected it: the drop arrives with Unit 35's `2d1fdc7`, a change of the device's physics, not the solver.)

**As built (Unit 59, a natural-test norm for reverse bias; on `main` as `38163aa`, PR #101; DECISIONS.md Unit 59,
ND1–ND5, NG1–NG7):**
- **Option:** `LineSearch::norm` / `[solver] natural_norm = convergence | weighted`. `convergence` (the default) is
  Unit 30's natural test, code path included; the run record names the norm only when it is `weighted`.
- **The norm (`System::natural_size`, `NaturalNorm` in `solve/newton.hpp`):** with `weighted`, the full correction
  and each trial's simplified correction are both measured at the iterate x0 (the full one once per iteration).
  Per field the size is an RMS, then an RMS over fields. ψ's correction is divided by max(|ψ|, 1) and extension
  fields are measured like ψ. A density's correction Δn counts as asinh(Δn / max(|n|, τ n_max)), n_max its field's
  largest at the iterate and τ = 1e-8, so a correction many times the local density stays bounded. Held unknowns are skipped, as `stamp_contacts` holds them (ohmic contacts' ψ, n, p, a
  Schottky contact's ψ, electrodes, insulator densities, isothermal sinks, carrier temperatures on contacts and
  insulators); in equilibrium ψ alone.
- **Chosen by measurement (slice 0):** of RMS (τ 1e-4, 1e-8, 1e-12), ψ only and asinh (the same τ), only asinh at
  1e-8 passes both gates. Natural search from equilibrium: the diode converges at 0.6, 0.8, 1.0 and −5 V in 37,
  44, 50 and 61 iterations (Unit 30's norm fails at −5 V; 1.2 V reported, 53; −20 V still fails), each state within
  1.7e-15 of a 0.05 V sweep's; the MOSFET line-search benchmark 10/10 in 93 iterations (2/10 in 185 with Unit 30's
  norm), currents within 5.2e-14 of the 1 V_T sweep's.
- **Bit-identity:** 86 of 89 traced suite entries byte-identical to `main`'s, 3 differing only by the unit's added
  test cases; the 38 deck output files unchanged. 8 hand mutants caught. Suites: CI on `38163aa`, Release 248/248
  and Debug 227/227.
- Not in Unit 59: the natural test at −20 V; the norm as the default; Gummel or pseudo-transient fallbacks.

**As built (Unit 40, generic fields and equations; on `main` as `629bed0`, PR #50; DECISIONS.md FE1–FE7,
FG1–FG9):**
- **Commits.** Commit 0 added the measurement tools (an assembly trace and an assembly benchmark). Then came
  slice 1 (fields and the unknowns' map, 6.12.1), slices 2a and 2b (the isothermal and electrothermal rows as terms,
  6.12.2) and slice 3 (composition), then the review's fixes.
- **The bit-identity gate.** A test observer, null by default, receives every value `DriftDiffusion` and the
  public solves return during the suites. A test listener writes a 64-bit hash of each value's bit pattern. Every
  slice's traces equal the previous slice's on all nine traced suite entries. In the review, the output tables of
  six `nitcad run` decks (diode, oxide with traps, lumped gate, electrothermal, impact ionization, nonlocal
  tunnelling) were byte-identical to `main`'s.
- **Other gates.** Per-term FD-Jacobian checks; the terms writing only the fields they declare; Release and Debug
  suites; 31 mutants, all caught (one only by the trace, two only by a test added for them), except one equivalent
  mutant whose dead code was removed; no assembly slowdown on five devices.
- **Finding:** run to run, results on this machine depend in the last bits on the core type a process starts on
  (P or E core of a hybrid CPU). The traces were therefore recorded pinned to P cores. Not caused by this
  unit, and present on `main` before it. Fixed by Unit 41 (6.8; DECISIONS.md): the P-core results were kept.
- **The unknowns' layout** is unchanged, so checkpoints and run identities are too. The unit names the unknowns'
  layout that Unit 30's open norm needs (`DriftDiffusion::dofs()`).

**As built (Unit 57, generic fields and equations completed; on `main` as `2306228`, PR #87; DECISIONS.md Unit 57,
GE1–GE7, GG1–GG9; accepted by the owner 2026-11-18):**
- **Commits.** Slice 0 added the trace hooks and the deck comparison (GE1); slice 1 split the model data
  (`SystemData`) from the state (`SystemState`); slice 2 retired `DriftDiffusion` for `assemble::System` and the
  topic headers; slice 3 added derived and edge fields; slice 4 built equilibrium Poisson from the same terms; GG8
  added the χ extensibility test (6.12.1–2).
- **Gates.** At every slice: every traced suite value bit-identical to the previous slice's (81/81 at GG8), every
  deck output identical (38 files), finite-difference checks of every term, the FG4 assembly benchmark without
  slowdown, Release and Debug suites with `/W4 /WX` (233/233 Release at GG8), hand mutants caught (9/9 at GG8).
- **Findings.** GG8 found two layout assumptions, fixed: `electrothermal()` was read from the stride, and the Newton
  hooks moved only the built-in fields. MSVC 14.52.37025 drops an aggregate assignment at /O1 and /O2 (it fails
  `assemble.impact_ionization`); the build stays on 14.51 (Q11).
- Not in Unit 57: dropping the insulator nodes' carrier unknowns (FD5), parallel assembly (FD6), automatic
  differentiation (6.12.3), a public extension API, the natural-test norm (Unit 59).

**Missing nanoscale models (found 2026-10-23; planned, no unit named):**
- **How found.** `decks/finfet_3d.deck` simulates a tri-gate SOI FinFET: 10 nm fin, 25 nm gate, 0.77 nm EOT. Its
  linear Id–Vg (Vd = 50 mV; 45,375 nodes, PARDISO on 6 threads, 18 min) converges at all 17 points and conserves
  current. Swing (about 65 mV/dec) and V_th (about 0.23 V) are plausible. The on-current and the exact V_th are not
  predictive at this size: four models a commercial simulator applies to such a device are absent. Each would be
  opt-in and bit-identical when off, like Units 19, 20 and 34.
- **Quantum confinement** (physics, assemble). Candidates: density gradient, a quantum potential added to the
  quasi-Fermi levels with a second-order equation per carrier; or a modified local density approximation (MLDA), a
  local factor on the density near an interface with no new unknowns. Classically, inversion electrons peak at the
  interface. In a 10 nm fin the peak is about 1 nm inside. That raises V_th by tens of mV, lowers the gate
  capacitance and redistributes current toward the fin centre. Density gradient needs new unknowns (the generic
  equations of 6.12.2); MLDA does not. **MLDA built as Unit 47** (opt-in `[models] quantum_confinement = mlda`,
  masses `mlda_mass_n` 0.98 and `mlda_mass_p` 0.49 m0; DECISIONS.md QD1–QD10, QC1–QC13): each band's density of
  states times 1 − exp(−d²/λ²), d the distance to the nearest insulator interface (edge midpoints, lumped-gate
  nodes), applied through the scaled device's n_ie, band shift and densities of states, so it adds no unknowns and
  leaves the band edges and trap levels in place; both statistics (Hänsch's form under Fermi–Dirac); refused with
  electrothermal, thermionic interfaces and non-silicon regions. On a 5 nm-oxide MOS-C the inversion peak moves
  0.8 nm into the silicon and the threshold rises 26 mV. It needs a surface spacing well below λ (about 1.2 nm):
  the examples' first nodes, 5 nm from the oxide, see no change. On the FinFET deck (0.1 nm at the interfaces) it
  lowers the 0.8 V current by 2.6% and the 1 µA threshold rises 10 mV.
  **Resolved by Unit 50** (`main` 0c14841, PR #71): the residual line search used to reject needed steps once
  the residual was at rounding, which stopped the FinFET deck with MLDA at 0.35 V; it now takes the full step there,
  and the minority-density floor of uncontacted n+ under an oxide (1–4e-8 with Lombardi) has the opt-in
  `minority_floor` (DECISIONS.md Unit 47, limitations; Unit 50).
  **Density gradient built as Unit 62** (on `physics/density-gradient`; opt-in `[models] quantum_confinement =
  density_gradient`; DECISIONS.md QP0–QP15, QV1–QV15).
  - **Unknowns.** Λn and Λp (in kT) are Newton unknowns: drift-diffusion stride 5, equilibrium stride 3.
  - **Equations.**
    - Λ/kT = −β ∇²√c/√c, with β = γħ²/(6 m kT).
    - The row is Wettstein et al.'s ratio-form box row, with an exact Jacobian.
    - At insulator interfaces, analytic barrier penetration x_p = ħ/√(2 m_ox ΔE) from the Unit 51 band data
      (a Robin term). Ohmic contacts take Λ = 0.
    - A continuation ladder in γ is used where Newton from Λ = 0 fails (QP9).
  - **Defaults (QP0).** γ = 1 and m_n = 0.328, from the cited theory: Ancona–Iafrate 1989 eq. (3.12) and
    Ancona 2000 p. 1451, m*r ≈ 1. No fitted default.
  - **Scope.** Works for equilibrium, sweeps, transient, small signal and traces. Refused with electrothermal,
    energy balance, thermionic interfaces, Schottky contacts, gate tunnelling, nonlocal BTBT, non-silicon
    semiconductors and insulators without band data. Mesh adaptation is refused.
  - **Verified against an in-house 1D Schrödinger–Poisson reference** (`verify/reference/schrodinger_poisson`)
    on MOS-Cs with 1.5 and 5 nm oxide at 1e17 and 1e18.
    - Inversion charge within +1.2–4.8% and centroid within 0.2 nm: pass.
    - Threshold shift 78–82% of the reference's, missing by 10–22 mV against Ancona's published 10 mV:
      **recorded fail**. The theoretical γ is kept by ruling, and a deck may calibrate `dg_gamma_*`.
    - Mesh convergence: 7e-5. The γ → 0 and x_p → 0 limits hold (QV7, QV8).
  - **Examples (QV13, QV15).**
    - On the MOSFETs, DG costs 2.7× (2D) and 4.2× (3D) per Newton iteration.
    - On the refined 2D mesh it needs `max_cuts = 8`. There V_th is +8.3 mV and I_on −1.2% against
      classical.
    - The FinFET is not run (the owner, 2026-11-20). Its nitride spacer would need band data.
- **Surface-roughness mobility** (physics, assemble). A mobility reduction with the field normal to the
  interface: Lombardi's acoustic-phonon and surface-roughness terms, combined by Matthiessen's rule with the
  doping and lateral-field mobility. Without it, inversion-layer mobility is overestimated and the current above
  threshold is too high. **Built as Unit 46** (opt-in `[models] surface_mobility = lombardi`; DECISIONS.md LD1–LD8,
  LS1–LS12). E⊥ is the field normal to the current on each edge, from the least-squares nodal fields, and has no
  distance to an interface (no damping). The Jacobian is exact; the model works with electrothermal and is refused
  with impact ionization. In classical drift-diffusion it needs sub-nm surface spacing to resolve the inversion layer.
  On the FinFET deck the on-current falls by 12%.
- **Gate tunnelling** (physics, assemble, device). Direct and Fowler–Nordheim tunnelling through gate insulators,
  as a current between the semiconductor interface and the electrode. Below about 2 nm EOT the gate leakage is
  measurable. **Built as Unit 51** (opt-in, per contact `tunnelling = on` or a list of `ecb`, `hvb`, `evb`;
  DECISIONS.md GD1–GD10, GC1–GC17; 6.4): Tsu–Esaki with WKB through a lumped oxide or straight tensor-grid paths
  through meshed insulators, self-consistent with an exact Jacobian. On the FinFET deck (HfO₂ band data by owner
  ruling) the gate current is 2e-6 of the drain current near threshold and 1.2e-4 at 0.8 V.
- **Non-local transport** (equations, physics). Energy balance or hydrodynamic carrier temperatures (6.12.2's
  `Hydrodynamic` composition; excluded from Unit 23 by T14). Drift-diffusion has no velocity overshoot, so it
  underestimates the current of channels below about 50 nm. Ballistic and quasi-ballistic limits lie past this
  class of model. **Built as Unit 52** (opt-in `[models] energy_balance = on`; DECISIONS.md ED1–ED14, EC1–EC19;
  on `physics/energy-balance`): energy balance, not the full hydrodynamic model (no convective term). Both carrier
  temperatures are Newton unknowns (stride 5) with an exact Jacobian. Particle and energy fluxes are
  Scharfetter–Gummel fluxes in θn and θ²n (c = 5/2). The mobility reproduces Canali's v(E) in a uniform field.
  Relaxation times are constant per material (silicon 0.35/0.4 ps). Impact ionization is driven by the carrier
  temperature. Works with Boltzmann and Fermi–Dirac, SRH/Auger/radiative, Masetti and Lombardi, MLDA, transient
  and small signal. Each bias point starts in two stages (ψ, n, p at the held temperatures, then coupled).
  Measured: 1.93 v_s peak velocity in Aste and Vahldieck's 0.3 µm ballistic diode (their 1.87 with a
  T-dependent τ_w); second order under refinement with graded junctions, first order at abrupt ones (as
  drift-diffusion); per Newton iteration 3.8–5.8× drift-diffusion's cost in 2D and 3D, dominated by the
  factorization. Refused: electrothermal, thermionic and charged/trapped interfaces, surface recombination,
  gate tunnelling, BTBT, the weighted current, Schottky contacts, `field_mobility`. Not run: the FinFET deck
  (owner ruling). Follow-ups: those combinations, a T-dependent τ_w, the E_g sink of impact ionization.
- **Also open for this deck.** A mesh-convergence check: the same sweep on a finer mesh, with V_th, swing and
  on-current compared. Not a model, but needed before any of these models is gated on the FinFET.

**FinFET geometry and meshing (scope recorded 2026-10-29 at the owner's request; items 1–4 built as Unit 53, below):**
- **How found.** Compared against an annotated 3D FinFET: tapered fin, a high-k stack and metal gate wrapped on three
  sides, faceted sidewall spacers, raised source and drain, STI and buried oxide on a substrate. Today's deck takes
  boxes (tensor mesh) or one convex polyhedron (`generate3d`), so the existing FinFET deck is a staircase of boxes.
  The gaps are those Unit 16 deferred (6.11 "Not yet"; DECISIONS.md M6, U7, U9, U14), plus two not recorded there
  (items 1 and 7). The design and criteria go to DECISIONS.md for approval before code, as for every unit.
- **1. Geometry description** (device, deck). Non-convex regions: a piecewise linear complex (vertices, planar
  polygonal facets, each region a closed polyhedron), or builders over it (a 2D cross-section extruded along the fin,
  conformal shells around a body). Curved shapes (rounded spacers, fin corners) as facets.
- **2. Non-convex 3D meshing with boundary recovery** (mesh). Constrained boundary recovery with Steiner points (the
  TetGen-class problem M6 deferred), keeping every checked postcondition: P0–P3, P5, every boundary facet Gabriel
  (P2). Termination is proven only for input angles of at least arccos(1/3) ≈ 70.53°; a tapered fin and spacer
  corners lie below it, so those inputs are heuristic and capped (`max_nodes`), as M11 does for small 2D angles. The
  largest and riskiest item.
- **3. Interfaces with junction lines and bends** (mesh). Lines where three or more regions meet (fin, high-k,
  spacer, buried oxide) and interfaces wrapping the fin's corners: M7's straddled pair sets and M8's corner zones
  extended from 2D points to 3D lines and bends, with the P4 certificate `Device::create` requires.
- **4. Interfaces cutting contact faces** (mesh). Source and drain contacts on raised source/drain beside the
  spacers: patched faces cut by interfaces (deferred in U7).
- **5. 3D structured boundary layers** (mesh). The 2D MOSFET gate passed only with a structured layer under the gate
  (U14); a fin's channel lies along its sidewalls and top, so thin anisotropic layers on those faces and around the
  fin's corners. **Built as Unit 54** (swept meshes of extrusions with 2D layers in the cross-section; 6.11; on
  `mesh/structured-layers-3d`, 2026-10-31): FC9's comparison re-run as UC8 with 8,300 nodes (FC9's mesh had
  297,758) is about as accurate as the coarse tensor mesh (on-current +1.0% against its +1.2%) but not within the
  bound at 5 of 17 I_D points; accepted as a limitation (owner, 2026-10-31). UC9: met: the shaped deck converges at all 17 points with 71,188 nodes (sweep 892 s, against FC10's 288,729 and 3,099 s); its on-current is 15% above FC10's (no reference for this shape).
- **6. Abrupt doping junctions** (mesh; U9, smaller). Junctions not on a region boundary are resolved only to h;
  pair-straddled doping interfaces. Analytic profiles are already sampled (M15).
- **7. External mesh import** (not a shortcut). The simplex import refuses meshes that are not Delaunay with Gabriel
  boundary facets and a P4 certificate, which meshes from general-purpose tools usually are not. Accepting them
  needs a different control-volume construction and its own ruling.
- **Cost.** A meshed FinFET of this kind is about 1e5–1e6 nodes: PARDISO (Unit 18) is the practical solver. Slivers
  do not affect the solve but degrade rendering (M10).
- **Proposed order.** Items 1–3 first, enough for a straight fin with its gate stack wrapped on three sides, gated
  against the tensor FinFET deck where the shapes coincide; items 4 and 5 next. Not yet approved as a unit.
- **Built as Unit 53** (DECISIONS.md FD1–FD15, FC1–FC14; on `mesh/finfet-geometry`, 2026-10-31; 6.11): items 1–4.
  The deck's `extrude3d` (cells × stations); `decks/finfet_3d_reduced.deck` (the tensor deck's shape) and
  `decks/finfet_3d_shaped.deck` (tapered fin, wrapped stack, spacers, raised source and drain, STI/BOX) mesh at
  s = 0.08 nm to about 3e5 nodes, certified (P4, P6).
  - FC10 met: the shaped deck's 0–0.8 V sweep converges at all 17 points (288,729 nodes; mesh 454 s, sweep 3,099 s
    with PARDISO on 6 threads).
  - FC9 fails, as pre-stated (FQ2): every run converges, but against the 2× tensor reference the generated reduced
    deck is 13.9% low in on-current, 31 mV low in V_T and 28% low in max g_m (the swing within its bound), while a
    tensor mesh with 1/32 of its nodes is within 1.2%; and the node rule fails by 32×. Not diagnosed; candidates
    are item 5 (no structured layer under the gate, the stated risk) and FC8's corner error. Accepted as a
    limitation (owner, 2026-10-31).
  - FC8 fails for a flat gate (an error floor at the fin's top corners in the interfacial oxide, only with a
    permittivity contrast): accepted as a limitation (owner, 2026-10-31).
  - Cost (FC12): about 27 s per 1e5 nodes on a gated liner fin (FD15's budget 30 s), but 130–160 s per 1e5 on the
    FinFET decks, whose nodes are mostly in interface bands: the facet queue and the region-size scan, a later unit.
  - FC14's Debug budget (120 s) is exceeded: the unit's tests add about 146 s in Debug. Accepted (owner,
    2026-10-31).

## 12. Legacy facts: verified, derived and unverified

**Verified against the legacy files**
- Dimension-generic 2D/3D kernels exist: `ii_grid.py`, `dg_grid.py`, `thermal_grid.py`, `btbt_grid.py`,
  `hydro_grid.py`. Each states it is one kernel for Device2D and Device3D, and they are 2D/3D, not 1D.
  `dg_grid.py` states that only its Λ rows are shared; the classical Poisson row stays written per device.
  So the earlier wording "legacy 1D/2D/3D are three codebases" was too strong: the core Poisson/DD assembly
  is per-device while several optional physics kernels are generic. The unstructured DD modules also exist
  (`unstructured_dd.py`, `unstructured_dd3d.py`; file listing).
- "98% in sparse LU": origin is legacy `ARCHITECTURE.md` line 268 ("24^3 equilibrium solve spends 98% wall
  time in `_superlu.gssv`; assembly 0.011 s of 0.494 s"). That is SciPy SuperLU on a **3D equilibrium**
  solve of 0.494 s total. It is not Eigen and not drift-diffusion. It supports "the direct-solver
  algorithm dominated wall time there", not a claim about any new solver.
- PARDISO vs Eigen: `core/include/tcad/solver/pardiso_lu.hpp` lines 11–13: "Measured 2026-09-29 on B3's 2D
  MOSFET Jacobian (72,912 unknowns): refactor+solve 218 ms (1 thread) / 99 ms (10 threads) vs Eigen SparseLU
  1,456 ms." This is a recorded comment, not re-run here. `benchmarks/BASELINE.md` lists B3 at 11,640 DOF for
  its quick size, so the 72,912-unknown figure is a different size.
- Legacy C++ standard in its core CMake is C++20 (`core/CMakeLists.txt`, line 39). MKL is loaded at
  runtime from `mkl_rt` (`CLAUDE.md`).
- Defaults `doping_mobility=True`, `srh=True`; Newton defaults `tol_update=1e-8`, `tol_residual=1e-10`,
  `max_dpsi=5.0` (`pytcad/device.py`).
- `RecombinationResult{R, dRdn, dRdp}` in `core/include/tcad/physics/kernels.hpp` (value plus exact partials).
- Every test criterion in section 10 marked [verified].

- **V3 scaling:** the definitions and scaled-variable forms in 6.1 were read from `inputs.cpp` and `device1d.cpp`.
- **V1 (MSVC, run here 2026-10-02):** toolset and `/std` behaviour as in section 9; with `/std:c++23preview` and
  `/std:c++latest` the probe defines `__cpp_lib_expected` 202211, `__cpp_lib_mdspan` 202207, `__cpp_lib_print` 202406,
  `__cpp_lib_jthread` 201911, `__cpp_multidimensional_subscript` 202211, `__cpp_explicit_this_parameter` 202110,
  and compiles and runs a program using `std::expected`, `std::mdspan`, explicit object parameters, `std::println`
  and `m[i, j]`. With `/std:c++20` the same program fails (no `<expected>` contents, no explicit object parameters).
  `<stop_token>`/`std::jthread` is available in C++20 mode.
- **V2 (vcpkg, run here):** Visual Studio-bundled vcpkg (`2026-07-27-98d7cb0…`) with `VCPKG_ROOT` pointed at it;
  a manifest pinned to baseline `fbb0f7bb200b07a9eb9081c7a3cf51d1aa1c51a1` (the head of microsoft/vcpkg on
  2026-10-02, used for the test, not chosen) resolved `catch2` 3.16.0 and `eigen3` 5.0.1. An override to `eigen3`
  3.4.0 with a `version>=` constraint on Catch2 also resolved (Eigen 3.4.0, Catch2 3.16.0). Both builds passed the
  probe test under `-std:c++latest`. Catch2 was consumed as the `Catch2::Catch2WithMain` target.

- **V4 (run 2026-10-02):** a scratch CMake project with the explicit `/std:c++23preview` flag, a configure-time
  `try_compile` gate checking `_MSVC_LANG == 202302L`, `__cpp_lib_expected` and `__cpp_lib_jthread`, Eigen 5.0.1 and
  Catch2 3.16.0 from the pinned baseline: configured, built with `/W4`, and the Eigen SparseLU and Catch2 test passed.
  `/WX` and `/we9002` leave an ignored `/std:c++23` as a built executable; `/options:strict` yields error D8043.
- **MSVC support lifecycle** (Microsoft C++ blog, "New Release Cadence and Support Lifecycle for MSVC Build Tools",
  fetched 2026-10-02 [verified: the page's stated policy]): a new MSVC release every six months (May and
  November) with 9 months of support; each second November release is LTS with 3 years of support. 14.50
  (November 2025) is the LTS release; 14.51 (May 2026) is a regular release; 14.52 (November 2026) is the next LTS.
  The page gives no end dates. The end dates used in this document (about February 2027 for 14.51, about
  November 2028 for 14.50) are **[derived]** from those periods.

**Derived here, not a legacy assertion**
- V_T(300 K) = 0.0258519998 V; n_i(300 K) = 1.06738e10 cm⁻³ (inputs in section 10).

**Unverified: do not rely on these**
- The unit of `D0_REF`: unstated in the legacy; Unit 7 takes it as 1 cm²/s (6.1, "As built"). Read since: the 5e-5
  Jacobian gate's normalization (Unit 7, section 10) and where `tol_residual` is used (Unit 8, 6.2).
- clang-cl and MinGW claims about C++23 (not tested; only MSVC 14.51 was probed). **Anything about MSVC 14.50**
  (not installed here, not tested), including its C++23 feature support. A search result states that 14.52 will
  include a `/std:c++23` switch and be C++23 complete; this was not verified and 14.52 is not released.
  A CI runner's Visual Studio Build Tools version, and whether CI can reproduce the pinned toolset.
- Fortran toolchain claims: that MSVC has no Fortran compiler; which Fortran compilers (Intel ifx, LLVM Flang,
  gfortran) can interoperate with which C++ ABI on Windows; CMake generator support for each.
- The MKL licence terms. Whether a CI runner can reproduce the local vcpkg build (cache behaviour).
- Whether Direct3D 12 / Direct2D headers work under a MinGW toolchain.

## 13. Risks

1. **C++23 on Windows.** Verified: this toolset has no stable `/std:c++23`, and an unknown `/std` value silently
   falls back to C++14 with only a warning that `/WX` does not promote. Mitigation (decided, Q6): explicit
   `/std:c++23preview`, `/options:strict`, and a configure-time check of `_MSVC_LANG` and the feature macros.
   Residual risk: the preview mode may change between toolsets, and 14.51 has a short support window (Q11).
2. **Fortran coupling to the C++ toolchain.** If Fortran is ever used, its compiler and runtime must be
   ABI-compatible with the C++ compiler, which constrains D1. Mitigation: D6 defers Fortran, and any later
   Fortran sits behind a C ABI in a separate library.
3. **Linear solver choice.** The legacy measured a large PARDISO speedup over Eigen SparseLU at one size
   (section 12), but PARDISO is proprietary and depends on MKL. Mitigation: baseline Eigen behind a small
   `linalg` interface; revisit with a new-repo benchmark.
4. **Generic mesh design cost.** Larger initial design effort than a per-dimension port. The legacy has the
   reduction tests and generic kernels as evidence it is workable (section 12).
5. **Unvalidated legacy physics.** Hydrodynamic, MC implant, TED and self-heating are simplifications with
   gaps disclosed in the audit. They stay deferred.
6. **Direct3D 12 verbosity.** Large and low-level, but isolated at L7/L8 and built last.
7. **Working tree under OneDrive.** The repository is under `OneDrive\Desktop`, so build output in `build/` is inside a
   synced folder. Not measured; Unit 1's first configure (vcpkg install) took about two minutes. If sync causes locks
   or slowness, `binaryDir` in `CMakePresets.json` can move out of the repository.

## 14. Decisions

Recorded by the owner. D7 of an earlier draft (the branch name for this file) was not a decision and is
withdrawn; numbering is otherwise kept stable. This document is maintained against the current `main`
architecture; historical branch names remain only where they are useful to explain how a decision was reached.

### 14.1 Decided

| # | Decision |
|---|---|
| D2 | Catch2 v3 is the C++ test framework. Its availability through vcpkg is checked under V2; the decision stands. |
| D4 | Dimension-generic architecture for 1D, 2D and 3D. |
| D5 | Root namespace `NiTCAD`. Layers: `base`, `linalg`, `mesh`, `physics`, `device`, `assemble`, `solve`, `results`, `analysis`, `render`, `app`. **Amended 2026-10-09 (owner):** the `io` layer is approved (Unit 29). **Amended 2026-10-15:** the `deck` layer, added with the owner's Unit 31 scope ruling (input deck and batch runner; its name and `src/cli/` open to review, DECISIONS.md DK2, DK10). Nesting and include root: Q1. |
| R1 | `std::expected` for recoverable errors; exceptions only for exceptional or programmer-error cases; no exceptions in hot numerical kernels or Newton iterations (6.7). |
| Q1 | Layers are nested namespaces `NiTCAD::<layer>`; the include root is `include/NiTCAD/<layer>/`, spelled exactly like the namespace. Settle casing before any file exists, because Git `core.ignorecase` can hide case-only renames. |
| Q2 | `NITCAD_EXPECTS(cond)` fail-fast precondition macro (6.7). |
| Q3 | A standalone vcpkg tool checkout pinned to a recorded commit (not the Visual Studio-bundled copy); `CMakePresets.json` is part of Unit 1; the CI workflow is not part of Unit 1 and gets its own owner-named unit. |
| Q4 | `ErrorCode` enum (seven values) plus `Error` struct (6.7). |
| Q5 | No second backend in Unit 3; neutrality proved by a header-boundary build check and interface-only tests (6.10). |
| Q10 | CI design direction: a GitHub-hosted Windows runner, toolset selected with `vcvarsall.bat x64 -vcvars_ver=14.51`, exact versions asserted (compiler 19.51.36260, SDK 10.0.26100.0, CMake 4.3.1, Ninja 1.13.2), vcpkg `files` binary cache saved with `actions/cache` and keyed on baseline, triplet, toolset and manifest hash. **Design only, not verified:** runner contents, `vcvars_ver` selection on a runner and the cache behaviour were not run. Implemented in `.github/workflows/ci.yml` on branch `architecture/ci-workflow` (the CI unit, not Unit 1); **not yet run on a runner**, first run done, see section 9. |
| Q11 | Move to an LTS toolset when MSVC 14.52 LTS is released (expected November 2026), no later than 60 days after, and before 14.51 support ends (about February 2027, derived). Re-run V1 and V4, run the full suite, update the CI assertions and cache key, on one dedicated branch. |
| R4 | Boltzmann carrier statistics initially; Fermi–Dirac for parabolic bands added at Unit 14 on the owner's request (section 5, item 9); other statistics deferred until requested. |
| D1 | MSVC is the Windows C++23 toolchain (C++ compiler only; Fortran is D6). Toolset pin per Q9. |
| Q6 | `/std:c++23preview` set explicitly; `/std:c++latest` not used. The build verifies `_MSVC_LANG` and the C++23 feature macros and fails configuration if the C++23 flag is ignored or invalid (9). |
| Q7 | The exact full vcpkg baseline commit tested in V2 (`fbb0f7bb200b07a9eb9081c7a3cf51d1aa1c51a1`); vcpkg HEAD is not tracked. Eigen 5.0.1. The baseline changes only through an explicit dependency-update change followed by full validation. |
| Q8 | `x64-windows-static-md` is the initial and standard triplet for development, CI and release unless a concrete requirement justifies another. |
| Q9 | Verified reference toolset MSVC 14.51 (`14.51.36231`), with exact MSVC toolset, Windows SDK, CMake and Ninja versions pinned for CI, Visual Studio Build Tools on CI, and local Community use subject to Microsoft's licence terms. The 14.50 LTS target was not adopted (untested); an LTS move is Q11. |
| D8 | CMake + vcpkg manifest mode with a pinned baseline, explicit version constraints/overrides, and a reproducible CI dependency/cache strategy. Baseline, Eigen version and triplet are decided (Q7, Q8); the CI cache strategy is open (Q10). |
| A5 | **AC representation and index width** (decided 2026-10-02, owner: "Do A5 now"). AC small-signal solves the complex system (J + iωC) x = b, as the legacy code does (`ac.py:187`, `ac2d.py:317`, `ac3d.py:256`: `spsolve(J0 + 1j*omega*Cmat, b)`); the real 2N block form is not used (4× the nonzeros and a departure from legacy). `SparseMatrix` is therefore `BasicSparseMatrix<Scalar>` with `Scalar` ∈ {`double`, `std::complex<double>`}, done while only linalg and its tests depend on it; `SparseMatrix` stays the name of the real matrix, so no caller changes. Assembly (Unit 7) should build J and, later, C on one shared pattern so the AC matrix reuses it. Complex solving (a complex `LinearSolver`, its acceptance check and backends) is part of the AC unit. Index width stays `std::int32_t`: it is the index of Eigen SparseLU and LP64 PARDISO and allows 2³¹ − 1 nonzeros in A, beyond the reach of a direct factorization; the backend-internal factor limits are in 6.10 "Known limits". |
| D9 | **No Python in NiTCAD work** (owner, 2026-10-07): none in the runtime (section 1), and none in tooling, tests, mutation checks or reference generation either. Reference values are computed in C++ (`tests/physics/references.hpp`, double-double arithmetic) or are closed forms; legacy algorithms used as references are ported to C++ test helpers (`legacy_graded_mesh.hpp`, `legacy_moscap.hpp`, `legacy_turnoff.hpp`), never run in Python. Committed C++ edited with Python earlier is not rewritten for that reason alone. |

### 14.2 Provisionally decided (stand unless verification or Unit work disproves them)

| # | Decision | Provisional because |
|---|---|---|
| D3 | Eigen SparseLU is the initial sparse direct solver behind a backend-neutral interface that allows PARDISO and iterative backends later without redesign (6.10). | The interface shape was built in Unit 3 (6.10, "As built") and awaits the owner's review of that unit. Fit for an iterative backend is unproven until one is requested. |
| N1 | Dynamic CRT: `CMAKE_MSVC_RUNTIME_LIBRARY` = `MultiThreaded$<$<CONFIG:Debug>:Debug>DLL`, matching `x64-windows-static-md`. | Advisor suggestion; the owner has not ruled on N1–N4 explicitly. |
| N2 | `/fp:precise` and no `/arch:` flag (no AVX2 assumption). | A neutral default chosen by me for Unit 1; the advisor gave no recommendation. Affects tolerance-based reproducibility (6.8). |
| N3 | `/EHsc` (Eigen and the standard library can throw). | Advisor suggestion. |
| N4 | `UNICODE`, `_UNICODE`, `NOMINMAX`, `WIN32_LEAN_AND_MEAN` defined and `/utf-8` set. | Advisor suggestion. |
| N5 | CI builds and tests both Debug and Release on every branch push and every pull request. | My default for the CI unit; the owner asked for CI on every feature branch but has not ruled on the configurations. |

### 14.3 Deferred

| # | Item | Condition to revisit |
|---|---|---|
| D6 | C and Fortran integration | A measured, justified component is named by the owner. The primary architecture stays C++23. |
| R2 | External input/output file formats | **Partly met (Unit 29, 2026-10-09):** meshes, sweeps and checkpoints have a format (6.6). Still deferred: device descriptions and an input deck. Internal types stay independent of any format. |
| R3 | Unstructured-mesh implementation | The owner requests it. The mesh design must already allow it without a rewrite (6.11). |
| — | Statistics beyond parabolic-band Fermi–Dirac (Unit 14); incomplete ionization | Requested (R4). |
| — | PARDISO and iterative solver backends | Requested; the interface already accommodates them (6.10). |

### 14.4 Verification results (run 2026-10-02; probes were built outside the repository)

| # | Result | Status |
|---|---|---|
| V1 | Toolset: VS 18 Community, MSVC dir `14.51.36231`, compiler 19.51.36260. Required features are present (`std::expected`, `std::mdspan`, explicit object parameters, multidimensional subscript, `std::println`, `<stop_token>`/`jthread`) under `/std:c++23preview` and `/std:c++latest`. **No stable `/std:c++23`**; it is silently ignored (D9002, falls back to C++14). CMake 4.3.1 emits `-std:c++latest` for `CXX_STANDARD 23`. Details in section 12. | Verified. Q6 decided. |
| V2 | The Visual Studio-bundled vcpkg works in manifest mode with a pinned baseline, `version>=` constraints and overrides. Eigen (5.0.1 at the test baseline, 3.4.0 by override) and Catch2 3.16.0 built and passed a probe test under `-std:c++latest` (superseded by V4, which uses the decided `/std:c++23preview`). Not verified: CI reproduction and cache behaviour, a standalone vcpkg checkout, whether the redirect of vcpkg's build/download/package directories out of Program Files was necessary (done as a precaution). | Verified locally. Q7, Q8 decided. CI reproduction open (Q10). |
| V4 | Re-check under the decided mode: Eigen 5.0.1 and Catch2 3.16.0 from the pinned baseline build and pass under explicit `/std:c++23preview` with a configure-time `_MSVC_LANG` gate (passed). `/WX` and `/we9002` do not stop an ignored `/std:c++23`; `/options:strict` does (D8043). MSVC 14.50 was **not** tested (not installed). | Verified on 14.51 only. |
| V5 | Q3 prerequisite and Unit 1 run: a standalone vcpkg checkout at the baseline commit (partial clone, `--filter=blob:none`, in `C:\Users\disha\vcpkg`, bootstrapped; tool release 2026-09-26) resolved the manifest with the Eigen 5.0.1 and Catch2 3.16.0 overrides. The Unit 1 configure, build and test passed in Debug and Release. Negative checks: `/std:c++20` fails the gate (`#error`, C1189); an ignored `/std:c++23` fails it (D8043); a `VCPKG_ROOT` that is not a git checkout at the pinned commit fails configuration. **Not tested:** an unset `VCPKG_ROOT`, CI, any other machine. | Verified locally. |
| V6 | CI workflow: the YAML parses and defines the intended triggers, matrix and steps; the pinned CMake download matches Kitware's published SHA-256 and Ninja runs as 1.13.2 locally. First CI run (push and pull request, run 36939739285): all version assertions passed; the job failed on the `VCPKG_ROOT` override described in section 9 (fixed in `a2b4b6a`). After the fix both Debug and Release passed on push and pull request, and the vcpkg binary cache restored on a re-run. | Verified on the hosted runner. |
| V7 | Unit 2 (`core/base`): the legacy constants are the CODATA 2018 values: eps0 8.8541878128(13)e-12 F/m, m_e 9.1093837015(28)e-31 kg and the exact hbar, per NIST (`physics.nist.gov/cuu/pdf/wall_2018.pdf`; CODATA 2022 changed eps0 and m_e at about 1e-9, so pinning 2018 is what preserves legacy results). `FAST_FAIL_FATAL_APP_EXIT` = 7 in Windows SDK 10.0.26100.0 `winnt.h`. Debug and Release: 12 Catch2 test cases pass, no warnings. A wrong eps0 (CODATA 2022) fails the constants test. | Verified locally. |
| V8 | Unit 3 (`core/linalg`): Debug and Release build with no warnings and pass 23 Catch2 test cases in `nitcad_linalg_test`. Neutrality check bites: a public header including `<Eigen/Core>` (C1083), including `<eigen3/Eigen/Core>` (C1189 on `EIGEN_WORLD_VERSION`) and Eigen linked `PUBLIC` (C1189 on `__has_include`) each fail the build; checked by temporary edits, then reverted. Eigen 5.0.1 SparseLU does not set `info()` when it cannot allocate its working memory but always sets `lastErrorMessage()`; the backend tests the message first. **Not tested:** `std::bad_alloc` and Eigen's out-of-memory path (`resource_exhausted`), more than 2³¹ − 1 nonzeros. | Verified locally. |
| V9 | linalg hardening (`core/linalg-hardening`): Debug and Release build with no warnings; `nitcad_linalg_test` has 35 test cases, all pass (0.45 s in Release). Regression tests reproduce each review finding: the n = 600,000 Laplacian is accepted (backward error ≤ 1e-15, ‖r‖/‖b‖ > 1e-6); the badly scaled coupled system is rejected without equilibration (backward error > 1e-6) and accepted with it (forward error ≤ 1e-10); floating regions are `singular_system` (pivot ratio < 1e-13), and the column reported for one floating region among contacted ones lies in it; a moved-from solver is neither analyzed nor factorized. Found while building: the Arioli–Demmel–Duff fallback with plain ‖x‖∞ fired on every row of a column-scaled system and hid a bad solve; it now uses column-equilibrated units. Pivot-ratio calibration and the cost of the checks are in 6.10. **Not tested:** `std::bad_alloc`, Eigen's out-of-memory path, a COLAMD failure. | Verified locally. |
| V10 | Follow-up review of the hardening (same branch): the pivot ratio read from Eigen equals the hand value (2/3 for diag(1, 3)); the singular index lies in the offending 4-node block at columns 3, 417 and 995, for both exact and rounding-level singularity; weakly anchored valid regions overlap the singular range (recorded in 6.10, pinned by a test); Eigen's COLAMD workspace is sized in 32 bits and its failure path writes out of bounds (`Eigen_Colamd.h:267`, `Ordering.h:140`), now guarded before the call; NaN pivots were ignored by the ratio scan, now `inaccurate_solve` (tested with an overflowing 2×2); refinement keeps the better iterate. Debug and Release: 39 test cases pass (0.45 s Release), no warnings; includes two solvers on two threads matching a serial run bit for bit. | Verified locally. |
| V11 | Unit 4 (`core/mesh`): Debug and Release build with no warnings; `nitcad_mesh_test` has 16 test cases, all pass. Gates of section 11 on graded axes (1e3 spacing ratio): total volume equals the domain to 1e-14 relative in 1D and 2D and 1e-13 in 3D (legacy: 1e-14 2D, 1e-10 3D absolute); all volumes, lengths and areas positive; 2D and 3D grids reduce to the 1D one when grouped by x (node volumes and x-edge areas equal the 1D values times the transverse area, to 1e-14); the box method reproduces the discrete Gauss identity for linear fields in 1D, 2D and 3D to 1e-12, and that check detects a 1% error in a single coupling area; each boundary face's areas sum to the face's measure. The public interface has no grid indices: every test reads only the graph. | Verified locally. |
| V12 | Unit 5 (`physics/silicon-models`): Debug and Release build with no warnings; `nitcad_physics_test` has 33 test cases, all pass. Gates of section 11: n_i(300 K) = 1.06738e10 (1e-4 gate; 1e-13 against a 40-digit reference computed independently from the legacy formulas); Caughey–Thomas passes the legacy published-value test (mu_n(0) = 1360, mu_n(1e18) = 263 within 25% of 300) and matches 40-digit values at 1e15–1e20 cm⁻³ and at 400 K to 1e-13; SRH is zero at equilibrium (exactly for an exactly representable np = n_ie², else at the rounding level of np) and gives dp/tau_p and dn/tau_n in low injection; dR/dn and dR/dp agree with central differences to 6.4e-11 worst (gate 1e-8), including the chain through a carrier-dependent equilibrium product. After the PR #9 review: `check_temperature` accepts silicon at 1–850 K and rejects T ≤ 0 or non-finite, Eg(T) ≤ 0 (including exactly 0) and mu_max(T) below mu_min (holes at 860 K, electrons at 1000 K) or infinite; neutral equilibrium stays finite and exact at |C| = DBL_MAX, with n_ie = 1e-170 (p = 1e-300 where the legacy gives 0) and where C / 2n_ie overflows; successful validation makes no heap allocation (counted through a replaced global operator new). Mutation checks, each failing exactly one test case: dropping the dE/dn term; alpha_n 0.91 → 0.90 (the legacy 25% mobility gate alone would not catch it; the pinned values do); each of the three legacy neutral-equilibrium forms; the old kT spelling (tested at temperatures where it rounds differently, 22–95.5 K); building the message on the success path; removing the mobility rule; accepting Eg = 0. | Verified locally. |
| V13 | Unit 6 (`device/device-description`): Debug and Release build with no warnings; `nitcad_device_test` has 14 test cases, all pass. Valid 1D and 2D silicon diodes (contacts taken from the `x_min`/`x_max` patches), a compensated node and a two-region device are read back unchanged. Each validation rule rejects its case with `invalid_input` and the documented index. Topology: a device with no contact, either half of two interleaved disconnected chains, and an isolated node are rejected, with the lowest node of the floating part as the index; one contact per part, or one contact spanning both parts, is accepted. Mutation checks: removing the topology check, the boundary rule, the shared-node rule, the unused-region rule, or the temperature check each fails the suite. | Verified locally. |
| V14 | Unit 7 (`assemble/equilibrium-poisson`): Debug and Release build with no warnings; `nitcad_assemble_test` has 16 test cases, all pass. Scaling of a 1e17 silicon diode matches 50-digit values (L_D = 1.29288e-6 cm, J0 = 12392.28 A/cm², R0 = 5.98249e28 cm⁻³s⁻¹) to 1e-14. Bernoulli: within 4 ulp (B) and 1e-13 (B') of 50-digit references from −1000 to 709; B(−x) = B(x) + x and B'(x) + B'(−x) = −1 hold to rounding; continuous across the series switch; no clipping. SG fluxes vanish at equilibrium to 1e-13 of their one-sided terms, reduce to diffusion and to upwinded drift, change sign exactly under reversal, and their partials match finite differences to 1e-8. Equilibrium Poisson: section 10 FD-Jacobian gate on every column (91 in 1D, 364 in 2D, 348 in 3D) at a perturbed state, worst 2.7e-9 (gate 5e-5); the 1D residual equals the legacy row written out by hand to 1e-13; a y-uniform 2D residual equals the 1D one times the scaled transverse width to 1e-12; contact rows are exact Dirichlet rows; three Newton iterations reuse one analysis. Mutation checks: dropping the charge derivative, a coupling scale of L_D^(D−1), edge terms in contact rows, a flipped hole-flux sign, and no heterojunction check each fail the suite. | Verified locally. |
| V15 | Unit 8 (`solve/equilibrium-newton`): Debug and Release build with no warnings; `nitcad_solve_test` has 12 test cases, all pass. Newton on one-unknown systems: quadratic convergence, one analysis per run, clipping with the last iterate kept, the full-correction criterion, option validation, non-finite residual and singular Jacobian errors. Equilibrium of a silicon diode on the legacy fixture mesh (spacing 1e-8 cm at the junction growing by 1.2 to 1e-6 cm, 241 nodes): converged in 7 iterations, the last corrections shrinking quadratically, final max|F| ≤ 1e-10, one analysis; V_bi within 2e-3 V at 300 K and 400 K; |p − n + C| ≤ 1e-6 |C| more than 0.4 µm from the junction; total charge ≤ 1e-8 of the depleted charge; n p = n_i² to 1e-13; peak field of symmetric junctions within 0.5% of the corrected depletion approximation (measured 0.01–0.17%); a y-uniform 2D and 3D device reproduce 1D to 1.1e-16 V (legacy gate 1e-9); an undoped device gives zero potential in one iteration; too few iterations, a bad Ns and a bad linear configuration return errors. Mutation checks: the clipped-correction criterion, no clipping, no finite-residual check and unscaled output potential each fail the suite. | Verified locally. |
| V16 | Unit 9 (`solve/bias-continuity`): Debug and Release build with no warnings; `nitcad_assemble_test` has 22 test cases and `nitcad_solve_test` 23, all pass. Fixtures on the legacy meshes, from a test port of `graded_mesh` that matches the legacy output (250, 262 and 450 nodes; nodes to 1e-12). **J(0.5 V) = 1.28008e-2 A/cm²** (gate 1.280e-2 ± 1%; 0.006% off) in 10 iterations, without Auger; Kirchhoff to 8.8e-9 and the total current equal on every edge to 7.3e-8 (legacy spread 1e-6); ideal-diode law: J/J_ideal(0.5 V) = 0.969 (gate 0.85–1.15) and ideality within 0.02 of 1 for every step from 0.3 to 0.6 V; least-squares ideality over 0.3–0.7 V 1.004 (gate ±0.05); a 2× finer mesh moves J(0.5 V) by 0.005% (gate 3%); y-uniform 2D and 3D devices reproduce the 1D current to 1.3e-15; reverse bias: J < 0 at −0.5, −2, −8 V with exponent 0.85 (gate 0.5–1.5), smallest pivot ratio 2.1e-3 (not flagged); zero bias is the equilibrium solution in one iteration; one analysis per Newton run, quadratic finish. Coupled FD-Jacobian gate (legacy probe at +0.3 V, every column; 183 in 1D, plus 2D and 3D): worst 3.3e-9; recombination part on its own: 7.6e-7 (gate 1e-5); the 1D rows equal the legacy formulas written out on a 1e18/1e16 diode to 1e-12; a y-uniform 2D residual equals the 1D one times the scaled width to 1e-12. Auger measured with a temporary patch: 4.3e-7 of J(0.5 V). Mutation checks: dropping dR/dn from the Jacobian, flipping the recombination sign in the hole row, flipping the terminal-current sign, an arithmetic instead of harmonic mobility mean, and no density clamp each fail the suite (the first and fourth only after the two targeted tests were added). | Verified locally. |
| V17 | Unit 10 (`solve/results-control`): Debug and Release build with no warnings; `nitcad_solve_test` has 32 test cases, all pass (the existing Unit 8 and 9 tests moved to the `results` types unchanged in substance). A 0–0.5 V sweep equals the chain of one-point solves to 1e-9 (the chain passes states through physical units) and ends at J(0.5 V) within the 1% gate; the run record carries the settings. Progress: strictly increasing in (phase, point, iteration), iterations counting from 1 per point, the converged event closing each point, the bias events equal to the convergence records. Cancellation keeps partial results: a stop after point 1 returns points 0–1 bit-identical to the full run (context: point 2, no unfinished point); a stop at iteration 2 of point 3 returns points 0–2 and the unfinished 2-iteration history (context: iteration 3); a stop requested before the start solves nothing and emits no event, and `solve_equilibrium` and `solve_bias` return `cancelled`; a sweep on a `std::jthread` cancelled from the main thread stops at the next safe point, deterministically. A point that does not converge (0.8 V with 8 iterations) stops the sweep with the earlier point kept. Invalid points or initial state are errors before any event. The run identity is equal for equal inputs and changes with the doping, an option, a bias point or an initial state. Mutation checks: removing the between-points or the Newton stop check, a wrong point index in progress events, and leaving the donors out of the digest each fail the suite. | Verified locally. |
| V18 | Unit 11 (`physics/bgn-auger`): Debug and Release build with no warnings; `nitcad_physics_test` 38 test cases, `nitcad_assemble_test` 24, `nitcad_solve_test` 35, all pass. Slotboom ΔEg at 1e18/1e19/1e20 and the effective n_ie match 40-digit values to 1e-13 and 1e-12; zero at and below N0; the legacy benchmarks pass (BGN positive and monotonic; SRH + Auger more than doubles when the densities double). Auger: zero at equilibrium, exactly ×8 for doubled high-injection densities, partials vs FD to 1e-8 with and without a carrier-dependent equilibrium product; the Auger part of the assembled Jacobian on its own vs FD (gate 1e-5); the coupled FD-Jacobian gate on a 1e19/1e18 diode with all models. Device level: equilibrium edge currents of a 1e19/1e18 diode within 0.0095 of their rounding bound (without the ln n_ie term the junction edges would carry about 1e8 A/cm²), V_bi from the effective n_ie to 1e-12; the 1e19/1e19 diffusion current ratio 8.5908 against exp(ΔEg/kT) = 8.5932 (gate 0.5%); Auger on the legacy fixture +4.3e-7 with J(0.5 V) still within 1%. The legacy rows written out by hand now include BGN (Δln n_ie) and Auger, on a 1e18/1e16 diode, to 1e-12. Mutation checks: no Δln n_ie term, Auger dR/dn dropped from the Jacobian, and the BGN flag ignored each fail the suite. | Verified locally. |
| V19 | Unit 12 (`device/mos`): Debug and Release build with no warnings; `nitcad_physics_test` 38 test cases, `nitcad_device_test` 18, `nitcad_assemble_test` 30, `nitcad_solve_test` 52 (+2 `[.mosfet]` cases, Release only), all pass. Gate terms: the scaled coupling equals the legacy κ times the scaled face area in 1D/2D/3D to 1e-15; the 1D rows of both assemblers equal the legacy MOS-C rows written out by hand (with V_FB and Q_f) to 4.4e-16; only the gate node's Poisson row changes and no carrier flux crosses the gate (bitwise); FD-Jacobian gate with gates, worst 6.7e-10 (1D), 2.2e-8 (2D), 3.3e-8 (3D), 2.1e-9 (equilibrium Poisson). MOS-C on the legacy fixture (1e17, 5 nm, n+ poly, 1200 nodes, −2 to 2 V): the quasi-static sweep reproduces a C++ port of the legacy solve to 5.6e-16 V in φ_s, 6.1e-16 V in ψ at every node, and 7.2e-15 C_ox in C; the legacy checks P1 (residual 4.9e-12, gate 1e-6), P2 (Gauss to 1.4e-14 relative, legacy 2%), P3 (1.1e-3 and 1.2e-2, gate 5%), P4, P5, P6 (C_min +10.1%, W_max −10.5%, gate 15%), P7 (flatband crossing 1.0 mV and 2φ_F crossing 0.35 mV from the landmarks, gate 50 mV), P8, P9 (a tighter Newton tolerance moves φ_s by 0) pass; C_min within 15% at 275, 300, 350 K; Q_f and the electrode work function shift the curve rigidly to 1e-16 V; y-uniform 2D and 3D reproduce 1D to 1e-12. Drift-diffusion equals the quasi-static state in accumulation and depletion (ψ to 1e-15 V, p to 2e-14) and stalls once inversion starts (recorded). MOSFET (legacy fixture, 9490 nodes, drift-diffusion): V_th by max g_m 0.151 V against the landmark 0.093 V (gate 0.1 V), on/off 2e11 (gate 1e6; the off current is at the 2e-12 A/cm rounding floor), swing 68.9 mV/decade (legacy band 55–120; body-factor bracket 68.1–71.7), monotonic from 0.3 to 1.5 V, Kirchhoff to 5e-12 A/cm, Id(1 V) on a 2× finer mesh within 0.055% (gate 10%). Mutation checks, each caught: the gate Jacobian term dropped (either assembler), the fixed-charge sign, an L_D^(D−2) area scale, p+ poly without Eg, the midgap offset without Eg/2, gates anchoring the topology, ohmic bias accepted at equilibrium, the gate bias ignored at equilibrium, the gate-charge sign, the patch check. | Verified locally. |
| V19a | Unit 12 after the PR #16 review (all ten findings applied): `nitcad_assemble_test` 31 test cases, `nitcad_solve_test` 55 (+2 `[.mosfet]`), Debug and Release with no warnings, all pass. Φ is now referenced to the intrinsic level: the offset matches φ_m − χ − Eg/2 + (kT/2) ln(Nv/Nc) to 1e-15 at 300 and 400 K, with a shift of 1.0416 mV for silicon at 300 K. The legacy reproduction holds at V_G − 1.0416 mV: φ_s to 6.7e-16 V, ψ to 4.2e-16 V, C to 5.1e-15 C_ox. P1 gives 6.0e-12 at the shifted biases; the flatband and 2φ_F crossings move by +1.04 mV (measured 0.05 and 1.34 mV from the landmarks; gate 50 mV), C_min +10.2%; the MOSFET V_th is 0.152 V and the swing 68.8 mV/decade. The drift-diffusion gate diagonal is accumulated (`-=`). Both assemblers use `GateNodes` and `check_contact_bias`; the edges and the gate share `permittivity_ratio`; `solve_equilibrium` and the quasi-static sweep share one fields helper. New tests: the contact-bias rule; the sweep error names point, contact and bias; a quasi-static warm start from a potential alone (drift-diffusion still rejects it); the run identity ignores the transport switches and initial densities in the quasi-static sweep and a polysilicon gate's work-function field, but not BGN or a metal work function; `solve_equilibrium` reports the zero-bias gate charge, equal to a one-point quasi-static sweep to 1e-12. Mutation checks, each caught: the intrinsic-level term dropped, the gate diagonal dropped, ohmic bias accepted at equilibrium, densities required for a quasi-static start, the SRH switch digested in the quasi-static sweep, the poly work function digested, the equilibrium gate charge missing, the contact missing from the sweep error. | Verified locally. |
| V20 | Unit 13 (`physics/field-mobility`): Debug and Release build with no warnings; `nitcad_physics_test` 44 test cases, `nitcad_assemble_test` 34, `nitcad_solve_test` 61 (+3 `[.mosfet]`, Release only), all pass. Canali: the legacy formula for β = 1, 2 and 1.5 to 1e-15; μ(0) = μ0, μ falling and μE rising monotonically to v_sat (within 1e-3 at 1e9 V/cm); the low-field expansion; dμ/dE against fourth-order differences to 4.2e-12 of μ/E; the right-hand derivative at E = 0; v_sat and β validated. Assembly: FD-Jacobian gate with field mobility 2.7e-9 (1D), 2.3e-9 (2D), 6.0e-9 (3D) (gate 5e-5); the field-mobility part on its own (ψ columns) 2.5e-7 (gate 1e-5); every edge's current scaled by exactly its Canali factor (2.2e-16; factors down to 0.063 at the probe). Device level: a uniform n- and p-type resistor (100 nm, 1e16, 0.1 V steps to 1e6 V/cm) matches q(nμ_n(E) + pμ_p(E))E to 5.8e-15; electrons reach 0.99996 v_sat and holes 0.9798 v_sat (x/(1 + x) for β = 1); y-uniform 2D and 3D reproduce 1D to 1e-12; at most 5 (electrons) or 7 (holes) Newton iterations per point against 2 with constant mobility; quadratic finish (2.8e-2 then 1.2e-8). Legacy diode: J(0.5 V) −0.77% with the model on, total current the same on every edge to 7.5e-8. MOSFET at V_G = 1 V (max_update 1): I_D ratio 0.968 at 0.1 V falling monotonically to 0.735 at 1 V. Mutation checks, each caught: the field-derivative term dropped, a wrong field scale, the Canali derivative without x^(β−1), the switch ignored, β < 1 accepted, the switch missing from the run record, the hole parameters taken from the electrons. | Verified locally. |
| V21 | Unit 14 (`physics/fermi-dirac`): Debug and Release build with no warnings; `nitcad_physics_test` 56 test cases, `nitcad_assemble_test` 40, `nitcad_solve_test` 69 (+3 `[.mosfet]`, Release only), all pass. F₁/₂ within 1.5e-15 of 40-digit references from −700 to 1000; F₋₁/₂ within 1.3e-13 to η = 15 and 3e-12 to 40; the returned derivative matches central differences to 1e-8 across both joins; ln F₁/₂ increasing and concave to rounding on a 1e-3 grid over −50 to 100; the inverse to 1e-14; Boltzmann and Sommerfeld limits with their published correction terms. Statistics: densities, degeneracy factors and the equilibrium product against finite differences; generalized mass action to 1e-13; the neutral equilibrium against 40-digit roots to 1e-13 (η) and 1e-12 (n, p). Device gates and mutation checks in 6.2 "As built (Unit 14)". The Boltzmann path is bit-identical to `main` (probe hashes, 6.2). | Verified locally. |
| V22 | Unit 15 (`device/heterojunctions`): Debug and Release build with no warnings; `nitcad_physics_test` 60 test cases, `nitcad_assemble_test` 47, `nitcad_solve_test` 77 (+3 `[.mosfet]`, Release only), all pass. Material sets, depths and the emission velocity against 40-digit values; the abrupt-heterojunction first integral (V_bi to 1e-12, interface potential within 1.4e-5 V, D within 7.6e-4); legacy M33 G1, G2 and S2 gates, with G2 currents reproduced to 4 digits; FD-Jacobian gates with interfaces, thermionic emission and Fermi–Dirac in 1D/2D/3D; the gate flat band on a heterostructure; 2D = 1D. Details, the Newton floor and the ten mutation checks in 6.2 and 6.3 "As built (Unit 15)". | Verified locally. |
| V22a | Unit 15 follow-up (`device/heterojunctions`): Debug and Release build with no warnings, all suites pass (Release 9/9 with `solve_mosfet`, Debug 8/8). FD-Jacobian gates with incomplete ionization (Poisson 1.9e-9; drift-diffusion 1D/2D/3D at most 1e-8), the ionization part on its own 1.4e-7 and 2.1e-7 (gate 1e-5), the radiative part 4.8e-9, thermionic part 2.0e-9, a non-planar 2D interface. Ionized fractions against 40-digit roots to 1e-10; radiative long-base GaAs diode within 0.9% of the analytic current, short-base without recombination to 2.7e-4; emission resistance 6.2575e-7 vs 6.2654e-7 Ω cm²; J(TE)/J(DD) → 1 as A* grows; graded staircase 10/20/40 steps converging (8e-4); current resolution bounds the spread (factor 600); band diagram Fermi levels at the contacts' biases to 1e-9 eV. Fourteen mutation checks caught. | Verified locally. |
| V23 | Unit 15b (`device/insulators`): Debug and Release build with no warnings; `nitcad_physics_test` 72 test cases, `nitcad_device_test` 24, `nitcad_assemble_test` 57, `nitcad_solve_test` 96 (+4 `[.mosfet]`, Release only), all pass. Without insulators every output of seven probe runs hashes identically to `main`. Fermi occupancy, trap-band quadrature and Gauss–Legendre nodes against 40-digit values (4 ε; 7.1e-16; 25 digits); SRH occupancy equals the Fermi function at equilibrium within 1.9e-15; FD Jacobians 1D/2D/3D at most 7.0e-8, the interface part 2.4e-9; meshed MOS-C second order against the exact solution (7.6e-6 V at 2400 nodes); the Q_f shift equals its discrete value to 6e-14; the legacy D_it stretch-out within 0.28 mV; surface recombination against the analytic diode within 8.3e-4; meshed against lumped MOSFET thresholds 0.21 mV apart, currents within 0.58%. Seventeen mutation checks caught (the run-identity test first missed the electron thermal velocity and was extended). | Verified locally. |
| V23a | Unit 15b interface potential (`device/insulators`, on `daf4de7`): Debug and Release build with no warnings, all suites pass. Q_f, traps and surface recombination at ψ_I by a local solve per interface edge with the exact Jacobian: D_it MOS-C second order (2.94e-4 to 4.39e-6 V, ratio 4.04–4.08, was first order), Q_f flat-band shift = −q Q_f/C_ox to 6e-13, FD Jacobians at most 1.7e-7 (interface part 2.0e-8), surface recombination within 8.3e-4, unchanged devices bit-identical to `main` and `daf4de7`, solve time within 0–20% (noise 10–20%). Twenty-six mutation checks caught. | Verified locally. |
| V24 | Unit 21 (`solve/transient`): Debug and Release build with no warnings; `nitcad_physics_test` 72 test cases, `nitcad_device_test` 24, `nitcad_assemble_test` 63, `nitcad_solve_test` 112 (+5 `[.mosfet]` and 5 `[.transient]`, Release only), all pass (Release 10/10, Debug 8/8). Time-step FD Jacobians 1D/2D/3D, both statistics, incomplete ionization, at most 1.7e-7 (trap part 3.5e-7); a long step is the steady state; total currents sum to 3.1e-10 (2D MOS with traps and two ohmic contacts) and integrate to the contact charges; backward Euler first order (1.92–1.99 per halving) and BDF2 second (3.33 to 3.90); error control follows rtol across kinks and a jump; MOS-C RC response within 0.093% (meshed and lumped), dielectric relaxation within 0.34%, trap emission rate within 3.2e-4; the legacy diode turn-off (legacy core built from the reference checkout) within 3.7e-5 until the legacy run stalls (a legacy finding); 2D/3D extrusions to 2.3e-13; the meshed MOSFET gate step settles to the Id–Vg current within 1e-6. Steady paths bit-identical to `main` (plain, meshed-oxide and trap devices, run digests included). Twenty-seven mutation checks caught (four after a test was added or sharpened). | Verified locally. |
| V25 | No-Python cleanup (`test/no-python-refs`, owner request before Unit 22): every reference value that came from an outside tool is recomputed in C++. `tests/physics/reference_arithmetic.hpp` (double-double arithmetic: exp, log, sqrt, pow, ln 2 and π computed by series, Gauss–Legendre by Newton, ζ by Euler–Maclaurin) and `tests/physics/references.hpp` (Bernoulli function, F₁/₂ and F₋₁/₂ by polylogarithm series and quadrature, neutral roots by bisection with and without dopant levels, the legacy material formulas) replace the mpmath and 50-digit literals of `flux_test`, `poisson_test`, `fermi_dirac_test` (physics and solve), `heavy_doping_test`, `interface_traps_test`, `materials_test`, `mobility_test`, `semiconductor_test`, `statistics_test` and `heterojunction_test`; series and quadrature agree to 1e-26 and F₁/₂(0) matches (1 − 2^−½) ζ(3/2) to 1e-26; every existing tolerance holds unchanged. A new test checks the stored 6-point Gauss–Legendre constants against the Newton-computed rule to 4 ε. The graded-mesh check against values from a numpy run of the legacy `mesh.py` became a check against the legacy specification (cell count from the spacing integral in closed form, end points, gradient limit). The stored legacy turn-off table (generated by running the legacy Python) became a C++ port of the legacy 1D diode and transient loop; NiTCAD agrees with it to 3.7e-5, as with the table, and the port reproduces the legacy stall (from step 190; the legacy run's from 184). Source changed only in provenance comments (`bernoulli.hpp`, `fermi_dirac.hpp`, `fermi_dirac.cpp`). | Verified locally. |
| V26 | Unit 22 (`solve/ac-small-signal`): Debug and Release build with no warnings; `nitcad_linalg_test` 47 test cases, `nitcad_physics_test` 72, `nitcad_device_test` 24, `nitcad_assemble_test` 69, `nitcad_solve_test` 123 (+6 `[.mosfet]` and 6 `[.transient]`, Release only), all pass (Release 10/10, Debug 8/8). Complex solver against the real block form to 1e-12; the small-signal matrix equals the steady Jacobian at s = 0 (9.8e-16) and the backward-Euler step Jacobian at a real s (1.6e-15, trap part 2.1e-13); current rows against differences to 2.6e-8; conservation and equilibrium reciprocity within the reported resolution; MOS-C RC 6.7e-4, dielectric relaxation 1.3e-4, frozen-minority HF C-V 3.1e-9, gated-diode LF C-V below 1e-6, junction 0.88% (depletion approximation), long diode 3.2e-3, trap conductance peak 0.09%, transient sine runs converging to Y at second order; MOSFET g_m 6.9e-10, g_ds 1.0e-11, C_gg 8.7e-13. Steady and transient paths bit-identical to `main` (14 probe runs: diodes 1D/2D, field mobility with Fermi–Dirac, a heterojunction, lumped MOS-C quasi-static and drift-diffusion, a meshed MOS with traps quasi-static and drift-diffusion, transients under BDF2, backward Euler and fixed steps, 1D and 2D trap transients, run digests included). 31 of 33 mutations caught (one after a fixture was added; one undetectable, one equivalent). | Verified locally. |
| V27 | Unit 19 (`physics/impact-ionization`): Debug and Release build with no warnings; `nitcad_linalg_test` 47 test cases, `nitcad_physics_test` 79, `nitcad_device_test` 24, `nitcad_assemble_test` 77, `nitcad_solve_test` 126 (+6 `[.mosfet]`, 6 `[.transient]` and 6 `[.breakdown]`, Release only), all pass (Release 11/11, Debug 8/8). Coefficients and γ against the published silicon set; FD Jacobian with the generation 6.6e-7 (1D/2D/3D, 5% noise), the resolution's partials 4e-8; a uniform field ionizes alike at 0/30/45° (1e-9), the resolution term's value to 1e-9; a field across the current gives no generation (2.3e-10), nor does a vanishing current; contact rows unchanged. Breakdown at the ionization-integral condition: 55.34 V against the analytic 55.26 V (1e16) and 35.95 against 35.86 V (2e16); the legacy-lifetime fixture's integral 0.99965 at 1e-4 A/cm²; the current balance below 1e-6 at low multiplication; open-base snapback through its fold at 17.27 V (α_T·M = 1 to 1.6e-4); a curved 2D junction's current grows 5.7 times by −27 V against 2.2 planar; 2D/3D extrusions 0 and 2.2e-16; transient drift 6.1e-11; small-signal conductance against DC differences 4.7e-6. Model off: the 14 Unit 22 probe runs hash identically to `main`. 34 of 36 mutations caught (four after a test was added; two equivalent). | Verified locally; on `main` (`b665b9d`, PR #25, CI passed). |
| V28 | Unit 20 (`physics/band-to-band-tunnelling`): Debug and Release build with no warnings; all suites pass (Release 12/12 with the new Release-only ctest `solve_btbt`, Debug 8/8). Physics, cells, assembler and solve gates as listed in 6.2 (Unit 20): uniform-field closed forms to 2.1e-13, FD Jacobian 5.4e-8, pairs to rounding, 1D reduction 3.3e-16, Zener Kane slope 1.019 B, relocation settles in at most two re-tracings, AC 9.5e-5, 2D cost 1.14 times. Models off: the 14 Unit 22 probe runs hash identically to `main`. 44 of 46 mutations caught (two after a test was added; one practically equivalent, one in the unexercised retry path). | Verified locally; on `main` (`cf2f70a`, PR #26, CI passed). |
| V29 | Unit 24 (`analysis/extraction`): Debug and Release build with no warnings; all suites pass (Release 13/13 with the new `analysis` ctest, Debug 9/9; `nitcad_analysis_test` 22 test cases). Synthetic gates and the gates on solved devices as listed in 6.13: the Unit 9 diode ideality equals V16's fit to 1e-12 (1.004060); MOSFET V_th equals the legacy max-g_m extraction to 1e-12, swing 70.55 mV/decade, f_T 0.54% from the quasi-static value; MOS-C V_FB within 0.7 mV; the trap level's conductance peak 0.22%; a junction's doping profile within 1.9%; breakdown at 1e-4 A/cm² 0.11% from analytic; BV_CEO at the fold. Findings: the MOS-C 1/C² profile in weak depletion and the MOSFET's unresolved off state (6.13). No solver source changed, so steady, transient and AC results are those of `main`. 43 of 43 mutations caught (five after a rewrite that builds). | Verified locally; on `main` (`4183767`, PR #27). |
| V30 | Unit 18 (`linalg/pardiso`): Debug and Release build with no warnings; all suites pass with the MKL runtime configured (oneMKL 2026.1, Intel's NuGet redistributable; Release 14/14, Debug 10/10, the new ctest `linalg_mkl_absent` in both). PARDISO agrees with Eigen SparseLU on the shared systems (5.6e-16 to 5.5e-12), complex G + iωC (1.8e-13), the diode (J(0.5 V) to 11 digits), MOS-C (7.9e-17), transient (2.2e-14), admittances within max(1e-9 max |Y|, resolution), the MOSFET Id-Vg; reuse gate 1 analysis / one factorization per Jacobian / one solve per right-hand side; floating regions rejected through perturbed pivots. Refactorization 5x (2D MOSFET) and 17x (3D, 81k unknowns) faster than Eigen on one thread, 16x and 74x on eight. Default Eigen path: the 14 probe runs hash identically to `main`. 18 of 20 mutations caught (one equivalent, one unreachable). | Verified locally. |
| V31 | Unit 23 (`physics/electrothermal`): Debug and Release build with no warnings; all suites pass (Release 14/14, Debug 10/10); `nitcad_physics_test` 91 test cases, `nitcad_device_test` 25, `nitcad_assemble_test` 96, `nitcad_solve_test` 167 (+9 `[.mosfet]`, one of them the electrothermal MOSFET, Release only). The electrothermal gates, cost and the 34 + 5 mutation checks (all caught; the U1–U8 rulings re-verified 2026-10-09) in 6.2 "As built (Unit 23)". With the model off every path is unchanged (the full suites pass after the stride refactor). | Verified locally. |
| V32 | Unit 28 (`solve/bias-step-control`): Release 14/14 and Debug 10/10, both with no warnings (Debug `solve` 957 s against 596 s before: the step-control gates are slow in Debug); `nitcad_solve_test` 174 test cases (+9 `[.mosfet]`, +1 `[.benchmark]`, not in ctest); the other suites unchanged. Step-control gates, the MOSFET benchmark (3.0e-14 against the 1 V_T sweep, 12 minutes) and the cost finding in 11.3. With the control off every existing test passes unchanged. | Verified locally. |
| V33 | Unit 29 (`io/checkpoint`, rebuilt on `main` after PR #32 on 2026-10-14): Debug and Release build with no warnings; all suites pass (Release 15/15 and Debug 11/11, with the new ctest `io`); `nitcad_io_test` 10 test cases, `nitcad_solve_test` 182 (+2 restart cases). Round trips, damage, atomic writes, the pre-Unit-30 file, restart against the uninterrupted sweep (1e-9) and the 13 mutation checks in 6.6 "As built (Unit 29)". No solver source changed. | Verified locally. |
| V34 | Unit 30 (`solve/line-search`): Debug and Release build with no warnings; all suites pass (Release 14/14, Debug 10/10); `nitcad_solve_test` 180 test cases (+9 `[.mosfet]`, +4 `[.benchmark]`, not in ctest). Line-search gates, the MOSFET and diode-jump benchmarks against step cutting, and the findings in 11.3 "As built (Unit 30)". Off by default: every existing test passes unchanged. | Verified locally. |
| V35 | Unit 16 (`mesh/unstructured`, merged as `a09cf43`, PR #35): Debug and Release build with no warnings before every code commit; all suites pass (Release 16/16, Debug 10/10, `base` run alone). The 2D gates (linear field, diode convergence, abrupt diode, the MOSFET at k = 1.5) run in ctest `solve_unstructured` (Release). The 3D gates (linear field, Kuhn equivalence, z-uniform and sliver-stress convergence, io) run with `[.unstructured3d]` explicitly. Mutation results for each round are in DECISIONS.md Unit 16. Speed after U18: 2D 1.04e5 nodes in 1.15 s, 3D 1.29e5 nodes in 15.9 s. | Verified locally. |
| V3 | Scaling definitions, scaled variables and Newton tolerances read from `inputs.cpp` and `device1d.cpp` and recorded in 6.1. One open question remains for Unit 8 (convergence criterion on the clipped correction). | Verified |

Verifications due at their own unit: none left. The 5e-5 Jacobian gate's normalization was read at Unit 7 (section 10), and
the `_diode()` fixtures at Unit 9 (`graded_mesh` with h_min 1e-8, h_max 1e-6, ratio 1.15 or 1.12; 1e17/1e17; CT, SRH, and
Auger and BGN that do not matter, 6.2).

### 14.5 Remaining architectural questions

| # | Question | Needed by |
|---|---|---|
| N6 | Licence. NiTCAD stays MIT (`LICENSE`), as the owner stated with Unit 18 (2026-10-08). Eigen (MPL-2.0) is compiled into the binaries: a release must carry its notice and MPL source terms. Intel MKL (Unit 18) is an optional, separately licensed external dependency (Intel Simplified Software License): NiTCAD loads it at run time from a path the user gives and never links or ships it; bundling MKL with a release would need its licence and notices handled explicitly. | release notices before release |
| N7 | Whether clang-format, `/analyze` or clang-tidy are wanted at all (feature freeze) | owner |

Nothing in this table blocks Units 1–3.

### 14.6 North-star architectural rule

The following is now the governing long-term design principle, subject to unit-by-unit verification:

> **Build NiTCAD as one composable semiconductor multiphysics equation engine. Do not build a collection of
> device-specific numerical solvers. Regions, interfaces, contacts, fields, equations, constitutive models, mesh,
> nonlinear solving, linear solving, verification and results remain reusable across device families and dimensions.**

This principle does not override the existing feature-freeze rule. An implementation change still requires an
owner-named unit and must be validated against the gates in this document.

**Approval workflow:** the owner names each unit. Each unit is built on its own branch, tested, committed and reported, and is
not merged without the owner's instruction.
