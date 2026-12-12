# VTP simulator design document

Dec 10, 2026 · @Albert Lin

## Purpose, scope and accuracy targets

The simulator predicts the 3D path, radius, temperature and contacts of every millimeter of thread a viscous thread printing (VTP) print lays down, from G-code and a measured material card. Accuracy comes before speed: a single printed line may take hours to simulate and a 10 mm cube may take days.

**Goals**

- Predict how motion planning and extrusion shape thread formation: coil radius and frequency, coiling regime as V\* and H\* change, the laid-down pattern, and layer-height self-stabilization.
- Represent arches and under-passes. Deposited thread stays a deformable body that can sag, bridge, be pushed aside and be passed under, and no strand may ever pass through another.
- Measure tangling and arches directly (see Tangling and arch metrics).
- Use real process inputs: G-code run through a model of the printer's motion planner, plus extruder dynamics.

**Non-goals at this stage**

- Strength or stiffness of the finished foam. The exported geometry keeps that option open.
- Real-time or interactive speed.
- Materials beyond TPU, then PLA.

**Proposed accuracy targets** (to revise after the first validation round)

| Quantity | Target | Measured by |
| --- | --- | --- |
| Coil radius and frequency, stationary nozzle | within 10% | High-speed video |
| V\* at which the coiling regime changes, fixed H\* | within 10% | Single-line prints |
| Loop size and spacing distributions, single line | within 10% | Video and photos of traces |
| Thread temperature at landing | within 10 °C | IR camera |
| Arch sag over a span | within 20% | Coils laid over a printed comb |
| Steady-state layer height | within 10% | Layer measurements |
| Foam density for a given V\*, H\* | within 10% | Weighing printed blocks |
| Contacts and inverted crossings per volume | within 20% | Micro-CT |

## Physical regime

At FFF scale, the VTP thread is a slow, very viscous, viscoelastic, cooling jet only a few diameters long. Inertia is negligible, but elasticity, cooling and contact are not, and those three facts drive every model choice below.

The estimates assume thread diameter Dₜ ≈ 0.5 mm, nozzle height H ≈ 1.5–5 mm, exit speed C ≈ 10–80 mm/s, zero-shear viscosity μ ≈ 10²–10⁴ Pa·s, relaxation time λ ≈ 0.01–1 s, surface tension γ ≈ 0.03 N/m, heat transfer coefficient h ≈ 10–200 W/m²K, ρ ≈ 1200 kg/m³, cₚ ≈ 1800 J/kg·K and k ≈ 0.2 W/m·K. They are order-of-magnitude placeholders; measured values replace them in milestone M2.

| Group | Definition | Estimate | What it means for the model |
| --- | --- | --- | --- |
| Reynolds | ρCH/μ | 10⁻⁶ to 10⁻³ | Inertia negligible; kept anyway because it is cheap and stabilizes transients |
| Gravity | ρgH²/(μC) | 10⁻⁵ to 0.3 | Small in flight; matters for slow, tall prints and for arches sagging after landing |
| Weissenberg | λC/H | 0.02 to 50 | Elasticity matters (die swell is the visible sign); the rod must be viscoelastic |
| Capillary | μC/γ | 30 to 3×10⁴ | Surface tension barely shapes the thread; it drives neck growth at welds over seconds |
| Biot | hr/k | 0.01 to 0.25 | Uniform temperature across the thread in still air; a cooler skin under a strong fan |
| Flight time / cooling time | (L/C) / (ρcₚr/2h) | 10⁻³ to 1 | Cooling in flight ranges from negligible to dominant, so it must be modeled |
| Slenderness | H/Dₜ | 3 to 10 | Rod theory is at its limit near the nozzle; needs a separate nozzle-exit model |

The Lipton lab's layer-height tests used H\* of 3, 6 and 9 ([Lipton et al. 2024](https://arxiv.org/abs/2407.06051)), so the short-thread case is the normal operating point, not an edge case.

**Consequences for the design**

1. A temperature-dependent viscoelastic rod, not a Newtonian viscous thread.
2. Deposited thread stays dynamic until it solidifies. Arches sag and can be passed under because nothing is frozen on touchdown.
3. Full 3D contact between finite-thickness threads that never lets one pass through another.
4. A temperature field along every thread, with heat flowing through contacts.
5. A nozzle-exit model, calibrated from flow simulation and die-swell measurements, that sets where the rod begins.

## System architecture

The simulator has three layers. Process models turn measured inputs into nozzle motion, flow and exit conditions; one coupled implicit step advances all the physics; outputs feed the metrics and the validation harness.

&#91;embedded content: simulator architecture · inputs, process models, coupled time step, outputs\]

The highlighted contact module is what makes arches and tangles trustworthy: every Newton iterate stays free of intersections, so the over/under order of strands is never corrupted.

## Thread mechanics

The thread is a discrete Kirchhoff rod in the Discrete Elastic Rods family, extended to viscoelasticity with internal variables, and it keeps inertia, gravity, twist and a varying cross-section. The same rod model covers thread in flight and thread already deposited.

**Discretization**

- Centerline vertices xᵢ and edges eⱼ, each edge with a twist angle relative to a time-parallel reference frame, as in [Discrete Viscous Threads](https://www.cs.columbia.edu/cg/threads) and [Audoly et al. 2013](https://arxiv.org/abs/1202.4971).
- Each edge carries a fixed volume Vⱼ (the melt is incompressible), so its radius follows its length: rⱼ = √(Vⱼ / π|eⱼ|). Stretching thins the thread; compression thickens it.
- Strains per element: axial stretch, two material curvatures at each interior vertex, and twist.

**Viscoelastic law**

Each strain s (stretch, curvature or twist) has M Maxwell modes. Mode k stores a relaxed reference strain s̄ₖ that creeps toward the current strain:

```latex
\sigma = \sum_{k=1}^{M} G_k(T)\,(s - \bar{s}_k) + G_\infty(T,\chi)\,(s - s_0), \qquad \frac{d\bar{s}_k}{dt} = \frac{s - \bar{s}_k}{\lambda_k(T,\chi)}
```

- Rod stiffnesses come from the moduli and the current radius: stretching 3GA, bending 3GI, twisting GJ with J = 2I for a circular section.
- With one mode, λ → 0 and G·λ = μ, the law reduces to the Newtonian viscous thread of Discrete Viscous Threads (Trouton stretching 3μA, bending 3μI). That limit is the first verification target.
- G∞ is the solid modulus. It is zero in the melt and grows with solid fraction χ as the thread cools (see Material model).
- Internal variables are updated with the standard exponential (recursive-convolution) scheme, which keeps each time step a minimization problem.
- A nonlinear extensional option (Giesekus or PTT form on the axial mode) is planned for milestone M5 if validation near the nozzle demands it.

**Forces**

- Inertia: lumped mass per vertex. Rotational inertia is dropped (Kirchhoff assumption), as in Discrete Viscous Threads.
- Gravity, air drag on a cylinder (small, but cheap) and surface tension as an axial capillary force.
- Contact, friction, adhesion and welds (see Contact, landing, arches and welding).

**Material entering at the nozzle**

- The first edge is clamped at the swell plane, with position and tangent set by the nozzle. A new vertex is inserted whenever the clamped edge grows past its target length, the scheme Discrete Viscous Threads used to remove oscillations at the nozzle.
- The inserted vertex receives radius, temperature and initial internal stress from the nozzle-exit model (see Process inputs).

**Remeshing**

- Refine where curvature is high or contacts are near: edge length at most the thread radius near contacts and at most one tenth of the local radius of curvature.
- Coarsen only solid, unloaded regions.
- Transfer internal variables, temperature and solid fraction by volume weighting, so remeshing conserves mass and stored stress.

**Formulation**

Each implicit step minimizes one incremental potential: inertia + stored viscoelastic energy (with internal variables at the step) + gravity + contact barrier + friction and weld terms. Writing the step as a minimization is what lets the contact method below guarantee that no strand ever passes through another.

## Material model

The material card is a measured, temperature-dependent multi-mode Maxwell model with a solidification law, and every parameter in it traces to a named measurement. Nothing is tuned against VTP prints except the few parameters listed as calibrated in the validation plan.

**Melt viscoelasticity**

- Prony series {Gₖ, λₖ} fitted to a small-amplitude oscillatory shear master curve at a reference temperature.
- Temperature enters through time–temperature superposition: λₖ(T) = aₜ(T)·λₖ(T\_ref), with aₜ from a WLF or Arrhenius fit, and a small vertical shift on Gₖ.
- Shear thinning and extensional behavior are checked against steady-shear and, where possible, extensional rheometry. If the linear model misses them, the nonlinear axial option in Thread mechanics is switched on.

**Solidification**

- TPU: hard-segment ordering modeled as a solid fraction χ(t) with non-isothermal Nakamura (Avrami-type) kinetics fitted to DSC runs at several cooling rates. Latent heat is released into the thermal model.
- PLA: glass transition handled through the WLF shift, so relaxation times diverge as the thread approaches Tg.
- As χ rises, the solid modulus G∞ grows toward the room-temperature modulus and relaxation times are multiplied by a factor that grows with χ, so solid thread stops flowing.

**Die swell and stress at the nozzle exit**

- The thread's starting radius is r₀ = α·Dₙ/2. The Lipton lab measures α empirically ([Lipton et al. 2024](https://arxiv.org/abs/2407.06051)); here α comes from the nozzle-exit flow simulation and is checked against photographs.
- Internal variables at the exit are initialized from the stress the nozzle flow leaves in the melt, so later swell and recoil come out of the rod model instead of being imposed.

**Material card**

| Parameter | Symbol | Measurement |
| --- | --- | --- |
| Relaxation spectrum | Gₖ, λₖ | Oscillatory shear rheometry, 180–240 °C |
| Temperature shift | aₜ(T) | Same sweeps at several temperatures |
| Nonlinear behavior | Giesekus or PTT parameter | Steady shear; extensional rheometry if available |
| Solidification kinetics and latent heat | Nakamura parameters, ΔH | DSC at several cooling rates |
| Solid modulus | G∞(T) | DMA temperature sweep |
| Density | ρ(T) | PVT data or dilatometry |
| Heat capacity | cₚ(T) | DSC |
| Thermal conductivity | k(T) | Hot-disk or laser flash |
| Surface tension | γ(T) | Pendant drop at melt temperature |
| Emissivity | ε | IR camera against a thermocouple |
| Thread–thread friction | μ\_f(T) | Sliding test on printed strands at several temperatures |

The durability study used NinjaFlex 85A TPU, so that grade is the first material card if the work builds on the Lipton lab's data.

## Thermal model

Every vertex carries its own temperature, resolved in a few radial shells when the skin cools faster than the core. Heat leaves by convection and radiation and moves through contacts; it enters from the nozzle, the bed, hot neighbors and latent heat of solidification.

**Along and across the thread**

- Vertices move with the material, so heat carried by the flow needs no advection term. Axial conduction along the thread is small but included.
- Radial resolution: 1 shell when Biot < 0.1, 3–5 shells otherwise. The skin temperature drives welding and surface solidification; the core temperature drives bulk stiffness.
- Latent heat of solidification enters through an effective heat capacity tied to dχ/dt.

**Convection**

- Forced convection from a cylinder-in-crossflow correlation (Churchill–Bernstein), using the air velocity relative to the local thread.
- Natural convection from a horizontal-cylinder correlation (Churchill–Chu) when the fan is off, blended with forced convection in between.
- Local air velocity and temperature come from an air-field map: either a steady flow simulation of the fan duct, hot end and bed, or a measured grid (hot-wire anemometer plus thermocouples). Air near the heater block is well above room temperature, and the map must capture that.

**Radiation**

Grey-body exchange with the room, plus precomputed view factors to the heater block, nozzle and bed.

**Conduction through contacts**

- Thread–thread and thread–bed contacts exchange heat through a conductance h\_c times the contact area. The area comes from the weld neck radius once a weld forms.
- New hot thread reheats the strands it lands on. That matters for welding and for whether an arch below keeps sagging.
- The bed is a fixed-temperature boundary at first; a 2D plate model is an option if bed temperature varies under the part.

**Coupling to mechanics**

Thermal and mechanical updates run in the same time step and are iterated until both converge (staggered fixed-point iteration). A fully monolithic solve is kept as a fallback if the staggered iteration converges slowly.

**What fixes the unknowns:** IR imaging of the thread in flight and after landing, and the cooling curve of a thermocouple embedded in an extruded strand, set h and h\_c.

## Process inputs

The simulator is driven by the motion and flow the printer actually produces, not by the nominal values in the G-code. Wiggles, dips and speed changes are exactly where firmware smoothing and extruder lag distort the command, so this layer decides whether motion-planning studies mean anything.

**Nozzle motion**

- Run the G-code through a replica of the printer's motion planner (acceleration limits, junction or square-corner velocity, S-curves, input shaping, pressure advance) to get the nozzle position xₙ(t), sampled at 1 kHz or faster.
- On a Klipper printer, the host software can run in [batch mode](https://www.klipper3d.org/Debugging.html), converting a G-code file into the exact low-level step commands without a printer attached. Step times then give the commanded trajectory exactly.
- Other firmware: reimplement the planner from its source, then confirm it against measurements.
- Check against reality with an accelerometer on the toolhead and high-speed video of the nozzle. If the gantry visibly rings during wiggles, add a measured frame transfer function.

**Extruder dynamics**

Flow out of the nozzle lags the commanded feed, and soft TPU makes the lag large. The model chains four parts:

1. Drive gear: commanded filament feed, with a slip model.
2. Filament column: a spring, very soft for TPU and softer still with a Bowden tube.
3. Melt chamber: a compressible volume, with pressure P rising as (Kₘ/Vₘ)·(Q\_in − Q\_out).
4. Nozzle: flow Q\_out set by pressure through a calibrated nozzle flow relation, giving exit speed C(t).

Calibrate with step changes in commanded flow, measuring the extruded mass on a fast scale, the line width along a printed trace, or nozzle pressure if a sensor is fitted.

**Nozzle-exit model**

- Rod theory fails within a few diameters of the exit, so the rod starts at the swell plane.
- An axisymmetric viscoelastic flow simulation of the nozzle and the first \~3 diameters of free jet, run over a grid of flow rates and temperatures, produces a lookup table: swell ratio, exit velocity, temperature profile and the stress left in the melt.
- Each new vertex takes its radius, temperature and initial internal variables from that table, interpolated at the current flow rate.
- Photographs of the free extrudate at low height check the swell ratio.

**Nozzle as a solid body**

The nozzle tip (cone and flat face) is a moving rigid collider in the contact model. Z-dips that push warm strands aside, and strands that spring back over new thread, depend on it.

## Contact, landing, arches and welding

All thread, in flight or deposited, is one rod system with guaranteed intersection-free contact. Arches, under-passes and tangles therefore come out of the physics; no rule creates or forbids them.

**Decision 1: nothing freezes on touchdown**

Deposited thread stays a full dynamic rod. It can sag, bridge a gap, be pushed aside by the nozzle and spring back, until it is solid and cold. Only then may it be turned into a static collider, purely for speed (see Numerical methods). A height map of deposited material, or freezing on landing, would make an under-pass impossible by construction, so neither is used.

**Decision 2: barrier contact with continuous collision detection**

- Contact uses [Codimensional Incremental Potential Contact](https://ipc-sim.github.io/C-IPC) (C-IPC). Its barrier is guaranteed to keep rod centerlines farther apart than a set thickness, here r\_a + r\_b for the two threads involved.
- Continuous collision detection limits every Newton line-search step, so each iterate, not just each step, is free of intersections.
- Friction is smoothed Coulomb friction, lagged across Newton iterations as in IPC, with a temperature-dependent coefficient.
- The C-IPC authors demonstrated the method on 625 rods poured into a bowl, ending intertwined and intersection-free. That is close to the VTP problem in kind.
- Implementation: [IPC Toolkit](https://ipc-sim.github.io/ipc-toolkit/), an open-source library of barrier potentials, derivatives and collision detection for use inside an existing simulator.

Why this matters: a penalty contact method that lets one thread tunnel through another at a large time step silently creates or destroys tangles, and the tangle statistics become meaningless. Penalty methods such as the [Implicit Contact Model](https://par.nsf.gov/biblio/10292349) for elastic rods are faster and are kept as a comparison, not as the default.

**Bodies in contact:** every thread segment, the bed (a plane), the nozzle tip (a moving rigid mesh), and any printed supports.

**Landing and tack**

There is no special landing event. The thread approaches a surface and is stopped by the barrier like any other contact. While the skin is above a tack temperature, an adhesive potential holds the contact against sliding and peeling, the way hot melt sticks to the bed or to earlier strands.

**Welding**

- A weld forms when two segments touch and both skin temperatures exceed the welding temperature.
- Neck radius grows by viscous sintering using the local viscosity and surface tension: the [Pokluda/Bellehumeur](https://arxiv.org/pdf/2608.18431) extension of Frenkel's model, with its viscoelastic form available.
- The weld then acts as a bond whose stiffness follows the neck size and current modulus, and as the heat-conduction area between the two strands.
- Welds are permanent at this stage. Weld failure is only switched on for virtual peel tests (see Tangling and arch metrics).

**How arches and under-passes arise**

- Arch: a coil lands on two raised supports with a gap between. Its sag then follows from bending stiffness, gravity and cooling, all modeled.
- Under-pass: newer thread ends up beneath an older arch, either because the thread arrives at an angle (it lands offset from the nozzle) or because the nozzle pushed older strands aside and they sprang back. Continuous collision detection keeps the over/under order of every crossing physically consistent.

**Contact settings to verify:** barrier activation distance at 1–5% of the thread radius, checked by halving it and confirming the results do not change.

## Tangling and arch metrics

Contact never lets strands cross, so the over/under order of every crossing is a conserved, exact record, and tangling can be measured rather than inferred. Every deposited vertex keeps its deposition time, which the metrics below rely on.

**Why order of deposition is the key quantity:** if every newer strand lies above every older strand it crosses, everything deposited after any moment can be lifted straight off what came before, with no strand passing through a loop. Interlocking against vertical pulling requires at least one crossing where newer thread lies under older thread.

| Metric | Definition | What it tells you |
| --- | --- | --- |
| Inverted crossings | In the vertical projection, crossings where the later segment lies below the earlier one; reported per mm³ and per layer interface | Zero means the block peels apart layer by layer; this is the primary tangling number |
| Virtual peel test | Remove welds, split at a deposition time, pull the later material upward with contact on, record force and work to separate | Direct mechanical meaning of interlock, independent of weld strength |
| Gauss linking between groups | Open-curve linking integral between the threads of two layers or two tracks | How much one group wraps around another |
| Arch catalog | Every span over 1 thread diameter with no support beneath: length, height, sag over time, and whether later thread passed under it | Where under-passes come from and how often arches survive to be used |
| Contacts and welds | Count per unit thread length and per volume, split into within-track, across-track and across-layer | Bonding, separate from interlocking |
| Pattern descriptors | Coil radius, frequency, pitch, regime label, layer height, density, pore size distribution | Comparison with video, the Lipton lab's data and micro-CT |

**Outputs saved for every run**

- Time history of each vertex: position, radius, temperature, solid fraction, internal stresses, deposition time.
- Final structure as a graph: threads with radius per edge, welds with neck radius and formation time, in HDF5, plus VTK for ParaView.
- Optional tube mesh (STL) of the final structure for a later mechanical model.

## Numerical methods and performance

Each time step is one nonlinear minimization, solved by Newton's method with a collision-aware line search, at a step size chosen by error control. This is slow but robust, and convergence can be demonstrated.

**Time integration**

- Backward Euler first, because it is the most robust with barrier contact. Switch to BDF2 once verified, and keep a check that results do not change between the two at the chosen step size.
- Step size is the smallest of four limits: collision detection (time of impact), local error from step doubling, accuracy of the internal-variable update relative to the shortest active relaxation time, and at least two steps per vertex inserted at the nozzle (the practice Discrete Viscous Threads used).

**Nonlinear and linear solvers**

- Newton with the Hessian projected to positive semi-definite form per element, and a line search filtered by continuous collision detection.
- Sparse direct Cholesky (CHOLMOD). The rod Hessian is banded and contact adds scattered couplings.
- Tight convergence: relative residual below 10⁻⁸, checked against a looser setting during verification.
- Double precision, with lengths scaled by thread diameter and times by Dₜ/C.

**Active set**

- Dynamic: thread in flight, plus deposited thread that is warm enough to deform, within contact reach of moving material, or carrying changing load.
- Everything else is a static collider in a bounding-volume hierarchy and re-enters the dynamic set when touched or reheated.
- The cutoffs are conservative and checked: doubling the active region must not change any metric beyond its tolerance.

**Sensitivity to small changes**

Lay-down patterns are sensitive: in [Chaudhary et al. 2023](https://pubs.rsc.org/en/content/articlelanding/2023/sm/d3sm00177f/unauth), about 5% noise in the nozzle commands visibly changed the printed pattern. Every study therefore runs an ensemble (10–20 runs with inputs perturbed within measurement uncertainty) and compares distributions, not single traces.

**Cost (rough estimate, to be replaced by profiling)**

A 10 mm cube at 20% relative density holds about 1 m of 0.5 mm thread, roughly 20,000 vertices at 0.05 mm spacing; most are static at any moment. At 30 mm/s that is about 35 s of printing, or 10⁴–10⁵ time steps. Expect hours per single line and days per cube on one workstation, which fits the accuracy-first goal.

**Software**

- C++17 core: Eigen, CHOLMOD, IPC Toolkit for barriers and collision detection, and a rod implementation written for viscoelasticity (existing open-source rod codes such as [DisMech](https://arxiv.org/abs/2311.18126) are references, not dependencies).
- Python bindings (pybind11) for running studies, calibration and analysis.
- Every energy and its derivatives checked against finite differences in unit tests.
- Output in HDF5 and VTK; ParaView or Polyscope for viewing.

## Verification, calibration and validation

Trust is built in three layers: verify the code against exact or published reference results, calibrate parameters from independent material tests, then validate against VTP prints that played no part in fitting.

**Verification: is the code solving its equations correctly?**

| Test | Reference | Pass criterion |
| --- | --- | --- |
| Every energy, gradient and Hessian | Finite differences | Relative error below 10⁻⁶ |
| Elastic rod coiling onto a moving belt | [Jawed et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4205668), experiments matched by rod simulation | Same pattern sequence and coil sizes |
| Steady viscous coiling frequency vs. height | Ribe's continuation results, which Discrete Viscous Threads matched ([Brun et al. 2012](https://ar5iv.arxiv.org/html/1201.1378)) | Within 2% across regimes |
| Fluid-mechanical sewing machine pattern sequence | [Brun et al. 2012](https://ar5iv.arxiv.org/html/1201.1378) and [Brun et al. 2015](https://arxiv.org/abs/1410.5382) | Same patterns in the same order |
| Maxwell relaxation and uniaxial extension | Analytical solutions | Within 1% |
| Contact | Intersection check after every step; rod knot-tying benchmarks | Zero intersections, ever |
| Neck growth between two cylinders | Frenkel–Pokluda model | Within 5% |
| Cooling of a hot rod | Analytical lumped and radial solutions | Within 2% |
| Mesh and time-step convergence | Richardson extrapolation | Observed order matches the scheme |

**Calibration: independent measurements**

The material card (see Material model), plus: die swell against flow rate, extruder step response, the air-field map, h from an instrumented cooling strand, h\_c and the welding temperature from two-strand contact tests, and thread–thread friction.

**Validation: VTP prints the model was not fitted to**

1. Stationary nozzle coiling of TPU: coil radius and frequency against height, flow and temperature, from high-speed video (1000 fps or more, two views).
2. Single lines across V\*: pattern classes and the V\* where they change, compared with the Lipton lab's regimes (translating coiling, alternating coiling, accumulation).
3. Thread temperature in flight and after landing, from an IR camera.
4. Arches: coils laid over a printed comb with gaps of 1–5 mm; sag over time and how often later thread passes under.
5. Layer-height self-stabilization: printed layer height converging to the programmed step, as reported in [Lipton et al. 2024](https://arxiv.org/abs/2407.06051).
6. Multilayer blocks: density against V\* and H\*; micro-CT scans with centerlines extracted, comparing contacts, pore sizes and inverted crossings.
7. Blind predictions: wiggle, Z-dip and arch strategies simulated and recorded before printing.

**Uncertainty**

Global sensitivity analysis (Sobol indices) over the measured parameter uncertainties. Bayesian calibration for the few parameters no bench test fixes (contact conductance, tack and welding thresholds). Predictions are reported with intervals.

## Milestones, risks and open questions

Seven milestones add physics in order of risk, and each ends at a measurable gate. M5 delivers the arch and tangling capability this design targets.

&#91;embedded content: milestones M0–M6 · what each builds and the gate it must pass\]

No milestone starts until the one before it passes its gate, so a failure is traced to the newest physics rather than to the whole stack.

**Risks**

| Risk | Why it matters | Mitigation |
| --- | --- | --- |
| Rod theory breaks down at H\* ≈ 3 | Errors near the nozzle carry into every pattern | Nozzle-exit flow simulation; validate at the shortest heights first |
| TPU extensional data is hard to get | Thinning near the nozzle may be wrong | Start with the linear model; add the nonlinear option only if validation demands it |
| Contact cost with many simultaneous contacts | Steps shrink and runs stretch to weeks | Active set and faster collision detection; GPU contact libraries later |
| Patterns are sensitive to small changes | A single run can mislead | Ensembles and comparisons of distributions |
| Tack and welding are partly empirical | Loop pinning shapes the lay-down | Two-strand contact experiments; Bayesian calibration |
| Air field near the hot end is uncertain | Cooling rate may be off | Measure the air field; IR check of thread temperature |

**Open questions**

- Which printer and firmware? Klipper makes the motion-planner replay exact.
- Which TPU grade? NinjaFlex 85A would reuse the Lipton lab's published data.
- Is micro-CT available for validation?
- What compute is available: one workstation or a cluster?

## References

**VTP and the Lipton lab**

- Lipton & Lipson 2016, [3D printing variable stiffness foams using viscous thread instability](https://pmc.ncbi.nlm.nih.gov/articles/PMC4977543), Scientific Reports.
- Lipton lab 2024, [foams with 3D spatially programmed mechanics via self-driving lab](https://arxiv.org/abs/2407.06051) (V\*, H\* definitions; layer-height self-stabilization).
- Emery et al. 2023, [3D printed intelligently graded functional stiffness foam](https://utw10945.utweb.utexas.edu/sites/default/files/2023/132%203DPrintedIntelligentlyGradedFunctionalStiffnessFoamforSturdierMultiStiffnessMaterials.pdf), SFF Symposium (coiling regimes).
- Nakura et al., [An interpolative slicing algorithm for continuously graded stiffness in VTP foams](https://par.nsf.gov//servlets/purl/10629069).
- [Compression, shear and flexural durability of VTP foams](https://utw10945.utweb.utexas.edu/sites/default/files/2025/9%20Compression%2C%20Shear%2C%20and%20Flexural%20Durability%20of%20V.pdf), SFF Symposium 2025.

**Viscous and elastic thread physics**

- Bergou et al. 2010, [Discrete Viscous Threads](https://www.cs.columbia.edu/cg/threads), ACM Transactions on Graphics.
- Audoly et al. 2013, [A discrete geometric approach for simulating the dynamics of thin viscous threads](https://arxiv.org/abs/1202.4971), Journal of Computational Physics.
- Brun, Ribe & Audoly 2012, [A numerical investigation of the fluid mechanical sewing machine](https://ar5iv.arxiv.org/html/1201.1378).
- Brun et al. 2015, [Liquid ropes: a geometrical model for thin viscous jet instabilities](https://arxiv.org/abs/1410.5382), Physical Review Letters.
- Chaudhary et al. 2023, [Learning to write with the fluid rope trick](https://pubs.rsc.org/en/content/articlelanding/2023/sm/d3sm00177f/unauth), Soft Matter.
- Jawed et al. 2014, [Coiling of elastic rods on rigid substrates](https://pmc.ncbi.nlm.nih.gov/articles/PMC4205668), PNAS.

**Contact and rod simulation**

- Li et al. 2020, [Incremental Potential Contact](https://par.nsf.gov/servlets/purl/10190974), ACM Transactions on Graphics.
- Li, Kaufman & Jiang 2021, [Codimensional Incremental Potential Contact](https://ipc-sim.github.io/C-IPC), ACM Transactions on Graphics.
- [IPC Toolkit](https://ipc-sim.github.io/ipc-toolkit/) (open-source library).
- Choi et al. 2021, [Implicit Contact Model for Discrete Elastic Rods in Knot Tying](https://par.nsf.gov/biblio/10292349), Journal of Applied Mechanics.
- Choi et al., [DisMech: a discrete differential geometry-based simulator for soft robots and structures](https://arxiv.org/abs/2311.18126).

**Welding and process**

- Sun et al. 2008, [Effect of processing conditions on the bonding quality of FDM polymer filaments](https://www.doi.org/10.1108/13552540810862028), Rapid Prototyping Journal.
- [Sintering neck growth model between filaments](https://arxiv.org/pdf/2608.18431) (Frenkel, Pokluda and Bellehumeur models applied to FFF).
- Klipper documentation, [Debugging: batch mode](https://www.klipper3d.org/Debugging.html).
