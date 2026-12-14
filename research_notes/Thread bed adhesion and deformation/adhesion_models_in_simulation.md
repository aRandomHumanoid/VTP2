# Adhesion and sticky-contact models in physics simulators (for a rod-on-bed adhesion model in an IPC rod simulator)

Scope: models only. Measured material values for the polymer–bed interface are out of scope (another researcher covers them). The target system is a discrete rod (thread radius R = 0.25 mm) on a flat bed. It uses backward Euler and Newton with line search on a total potential. Contact uses an IPC log-barrier (dhat = 0.02 R = 5 µm) and lagged smoothed Coulomb friction. The simulator already has an optional concave "tack" well −k(d_adh − d)², with its Hessian projected to zero, and it has "ties": zero-rest-length springs that break when force exceeds a capacity.

Sources actually read in full or in large part during this session:
- the Fang et al. paper (PDF text extracted);
- the IPC Toolkit adhesion source code and tutorial;
- Sepasdar & Shakiba (arXiv 1911.12311);
- Grill, Meier & Wall (arXiv 1907.13021);
- the Abaqus cohesive-behaviour manual page (prose only; its equations are images);
- the Altair copy of the LS-DYNA spot-weld keyword page.

Other sources are cited from search-result abstracts or excerpts, and these are flagged.

---

## 1. Cohesive zone models (CZM): traction–separation laws, mixed mode, damage and irreversibility, parameter mapping, and convergence problems in implicit solvers

### Takeaway
Every standard CZM has the same two physical parameters: a peak traction sigma_max and a fracture energy G_c, which is the area under the traction–separation curve. Laws differ in shape, in how normal and shear modes couple, and in how unloading is handled.

All of them soften, meaning they have a negative tangent stiffness after the peak. That softening is the documented root cause of Newton failure ("snap-back", or a solution jump). The standard fixes are:
- viscous regularisation (Gao–Bower, or Abaqus's viscous damage);
- arc-length (Riks) control;
- full dynamics;
- a modified Newton starting point.

A history variable (maximum separation, or damage D that never decreases) gives irreversibility.

### Cited findings

**Common law shapes and the exponential law**
- The commonly used CZM shapes are exponential, bilinear, trapezoidal and parabolic. Their general behaviour is similar, but they converge differently depending on mesh, geometry and material — [Sepasdar & Shakiba 2019, arXiv:1911.12311](https://arxiv.org/abs/1911.12311)
- The exponential (Xu–Needleman type) law as written there is σ = σ_c (δ/δ_c) exp(1 − δ/δ_c), with σ_c the cohesive strength reached at the critical opening δ_c — [Sepasdar & Shakiba](https://arxiv.org/abs/1911.12311)
- One common mixed-mode coupling uses the Ortiz–Pandolfi effective opening δ = √(δ_n² + β δ_t²), where β ∈ [0,1] weights tangential against normal debonding. With β = 1, δ is the true distance between the node pair — [Sepasdar & Shakiba](https://arxiv.org/abs/1911.12311)

**PPR potential (Park–Paulino–Roesler, JMPS 2009)**
- PPR is a generalised potential-based mixed-mode cohesive model. It is parameterised by:
  - fracture energy per mode (φ_n, φ_t);
  - cohesive strengths (σ_max, τ_max);
  - shape parameters (α, β);
  - initial-slope indicators (λ_n, λ_t), which make the same potential usable as an intrinsic or an extrinsic CZM.
- It was proposed because "earlier potential-based models display limitations, especially for mixed-mode problems". Non-potential models "do not guarantee consistency of the constitutive relationship for arbitrary mixed-mode conditions" — [Park, Paulino & Roesler 2009, abstract](https://paulino.scholar.princeton.edu/publications/unified-potential-based-cohesive-model-mixed-mode-fracture). It has been implemented as an Abaqus UEL and extended to 3D — [Princeton collaborate record](https://collaborate.princeton.edu/en/publications/a-unified-potential-based-cohesive-model-of-mixed-mode-fracture/)
- **Caveat on the formula below:** the full text was not retrievable in this session (the host refused the connection), so it is transcribed from the standard published form and must be checked against the [original PDF](https://ceml.yonsei.ac.kr/pub/2009_JMPS_PPR.pdf) before implementing:
  Ψ(Δn,Δt) = min(φn,φt) + [Γn(1−Δn/δn)^α (m/α + Δn/δn)^m + ⟨φn−φt⟩] · [Γt(1−|Δt|/δt)^β (n/β + |Δt|/δt)^n + ⟨φt−φn⟩]
  - m = α(α−1)λn²/(1−αλn²) and n = β(β−1)λt²/(1−βλt²);
  - the final opening widths δn, δt follow from φ, σ_max, α, λ;
  - tractions are Tn = ∂Ψ/∂Δn and Tt = ∂Ψ/∂Δt, and they are zero beyond the final widths.

**Damage, irreversibility and penalty stiffness (Abaqus)**
- The Abaqus traction–separation model is "initially linear elastic behavior followed by the initiation and evolution of damage". Elastic stiffness can be uncoupled by setting the off-diagonal terms to zero — [Abaqus Analysis User's Guide 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)
- Damage initiates in one of two ways (formulas are images on that page, so here are the standard forms):
  - MAXS, when the maximum nominal stress ratio reaches 1: max{⟨t_n⟩/t_n⁰, t_s/t_s⁰, t_t/t_t⁰} = 1;
  - QUADS, when a quadratic interaction of nominal stress ratios reaches 1: (⟨t_n⟩/t_n⁰)² + (t_s/t_s⁰)² + (t_t/t_t⁰)² = 1.
  — [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)
- The damage variable D "monotonically evolves from 0 to 1" once damage evolution is defined. "The cohesive layer does not undergo damage under pure compression." Unloading after damage initiation "is always assumed to occur linearly toward the origin" (secant unloading), and reloading follows the same line back to the envelope. Linear damage evolution follows Camanho and Dávila (2002), using the maximum effective displacement reached in the loading history — [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)
- Abaqus offers two mixed-mode fracture-energy rules (formulas are images on the page; standard forms):
  - a power law, (G_I/G_Ic)^α + (G_II/G_IIc)^α + (G_III/G_IIIc)^α = 1;
  - Benzeggagh–Kenane (BK), G_c = G_Ic + (G_IIc − G_Ic)(G_shear/G_T)^η, recommended when the two shear-mode energies are equal.
  — [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)
- The initial cohesive stiffness "is often chosen as a penalty parameter". A very large penalty stiffness hurts the stable time increment in Abaqus/Explicit — [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)

**Convergence problems in implicit solvers and the standard fixes**
- Convergence difficulty appears "once failure initiates". It is attributed either to physical instability (no inertia in a static analysis) or to numerical instability (a solution jump, or non-unique solutions) — [Sepasdar & Shakiba](https://arxiv.org/abs/1911.12311)
- When the stiffness of the surrounding elastic material is lower than the local tangent stiffness of the cohesive law, failure is instantaneous. A solution jump or snap-back follows. Newton's starting point (the last converged state) is then far from the root, and the residual has a local maximum near the start, so Newton "may enter an infinite cycle of iterations" — [Sepasdar & Shakiba](https://arxiv.org/abs/1911.12311)
- The common remedies are:
  - **Arc-length (Riks):** costly and complex with many local instabilities, and decreasing applied displacement is argued to be inconsistent with displacement control.
  - **Viscous regularisation:** the most popular because it is easy and converges fast. It alters the constitutive law and needs a sensitivity study of the viscosity.
  - **Others:** mesh refinement, quasi-Newton methods, adding inertia to the cohesive law, and full (implicit or explicit) dynamics.
  — [Sepasdar & Shakiba](https://arxiv.org/abs/1911.12311)
- Abaqus implements viscous regularisation on the damage variable (standard form: Ḋ_v = (D − D_v)/μ, with D_v used in the stiffness). Small μ "usually helps improve the rate of convergence of the model in the softening regime, without compromising results". μ should be small compared with the characteristic time increment — [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)
- Gao & Bower (2004) add a small fictitious viscosity to the cohesive law to remove the snap-back instability that appears just after peak strength. A 2016 study found this effective under constant displacement provided the viscosity is small enough. One practice is to pick the smallest viscosity that prevents the analysis from aborting — summarised from search-result abstracts (Gao & Bower 2004; Sepasdar & Shakiba 2019); [Sepasdar & Shakiba](https://arxiv.org/abs/1911.12311)

### Inferences
- **Parameter mapping for a bilinear law** (exact by integration, standard):
  - initial stiffness K, so the onset opening is δ₀ = σ_max/K;
  - final opening δ_f = 2G_c/σ_max;
  - in damage form, t = (1 − D)Kδ with D = δ_f(κ − δ₀)/[κ(δ_f − δ₀)], where κ is the historical maximum effective separation;
  - so G_c = ½σ_max δ_f, independent of K.
- **For the exponential law above,** ∫₀^∞ σ dδ = e·σ_c·δ_c, so G_c = e σ_c δ_c and δ_c = G_c/(e σ_max).
- **The intrinsic length is l_coh = G_c/σ_max.** It sets the interaction range and has nothing to do with dhat. Any model that ties the adhesive range to the barrier range dhat implicitly fixes G_c/σ_max ≈ dhat.
- **The softening branch is concave in the energy,** which matches the projected-Hessian problem the existing tack well already has. Any softening term inside the Newton solve can produce jumps, and Newton then fails when the structure (here the rod bending/stretching stiffness acting on the interface) is softer than the cohesive softening slope.
- **Damage lagging is the robust option for this simulator.** That means freezing D during a time step and updating it from the converged state, which is a staggered or explicit-damage update. It removes the softening from the Newton system entirely. Each step's sub-problem is then convex in the tie terms, and the cost is an O(Δt) lag in damage. This is an inference: no source above benchmarks lagged damage against viscous regularisation for this setting.
- **The simulator already runs implicit dynamics** (backward Euler), and full dynamics is one of the documented remedies. Inertia plus backward-Euler numerical damping acts like viscous regularisation, so snap-back is less of a threat than in quasi-static FEM. It is still not zero when steps are large and contacts are stiff.

### Gaps
- The exact PPR equations and its critique of the Xu–Needleman potential (positive or negative work under mixed mode when φ_n ≠ φ_t) could not be confirmed from full text this session.
- The exact Gao–Bower formula (the form of the added viscous traction) was not retrieved.
- Turon-style guidance on choosing the penalty stiffness (K ≈ αE/t) was not retrieved.

---

## 2. Adhesion in IPC and barrier-based contact (Fang et al. "Augmented IPC for Sticky Interactions", and related work)

### Takeaway
Fang et al. (IEEE TVCG 30(8):5596–5608, 2024; online 2023) add adhesion to IPC in two parts:
- **Normal:** a C¹ piecewise-quadratic attractive potential on unsigned distance. Force rises from 0 to a peak at d̂_p and decays to 0 at d̂_a, which is effectively a bilinear traction law. The peak pressure is Y·ε_c.
- **Tangential:** an IPC-friction-like lagged term whose force rises and then drops to zero ("smoothly clamped").

Robustness comes from projecting every Hessian to positive semi-definite (PSD), plus IPC's filtered line search and continuous collision detection (CCD). There is no damage or history variable; the paper explicitly gave up on the RCC adhesion-intensity ODE because it caused artifacts at large time steps. The model is now in IPC Toolkit as `NormalAdhesionPotential` and `TangentialAdhesionPotential`.

### Cited findings

**What the paper does and why**
- The paper first augments IPC with the Raous–Cangemi–Cocou (RCC) adhesion model. It then introduces two things:
  - a "physically parametrized, easily controllable normal adhesion formulation based on the unsigned distance" that is compatible with IPC's barrier;
  - a "smoothly clamped" tangential adhesion model that captures debonding.
  It handles codimension-0, 1 and 2 geometry, rods included — [Fang et al. 2024, author PDF (via Minchen Li's page)](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview); [DOI 10.1109/TVCG.2023.3295656](https://doi.org/10.1109/TVCG.2023.3295656); [Minchen Li publications](https://www.cs.cmu.edu/~minchenl/)
- **RCC as used there:**
  - normal adhesion energy density P_N,k = (C_N/2) β_k² d_k²;
  - tangential adhesion energy density P_T,k = (C_T/2) β_k² ‖u_k‖²;
  - adhesion intensity β_k ∈ [0,1], updated each step by explicit Euler, β^{n+1} = min(1, max(0, β^n + h β̇^n));
  - debonding happens when the stored energy exceeds a maximum adhesion energy W, with a viscosity η;
  - bonding under compression happens at rate r up to a saturation pressure p₀.
  - RCC thus has six parameters (C_N, C_T, η, W, r, p₀) — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- RCC itself comes from Raous, Cangemi & Cocou. In it "the adhesion intensity is characterized by the bonding and debonding process … varies not only with displacement, but also with the time elapsed … and it is strongly coupled with the Coulomb friction force". The earlier graphics implementation (Gascón, Zurdo & Otaduy, SCA 2010) solved RCC as a mixed LCP with projected Gauss–Seidel — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)

**Normal adhesion (Fang et al. Eq. 10)**
- Thresholds are ordered 0 < d̂_b ≤ d̂_p < d̂_a, where d̂_b is the IPC barrier range. The adhesion energy density is
  a(d) = a₁d² + c₁ for 0 < d < d̂_p
  a(d) = a₂d² + b₂d + c₂ for d̂_p ≤ d < d̂_a
  a(d) = 0 for d ≥ d̂_a
  - a₁ = a₂(1 − d̂_a/d̂_p), c₁ = a₂(d̂_a − d̂_p)² − d̂_p² a₁, b₂ = −2a₂d̂_a, c₂ = a₂d̂_a²;
  - a₂ < 0 sets the peak slope 2a₂(d̂_p − d̂_a) at d = d̂_p;
  - a is at least C¹.
  - The total per-pair density is b(d) + a(d). It has a local minimum (the adhesive well) and goes to +∞ as d → 0.
  — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- **Parameterisation (Eqs. 11–12):** require −a′(d̂_p) = −Y ε_c, so the peak adhesive pressure is Y·ε_c. This gives a₂ = Yε_c / [2(d̂_p − d̂_a)].
  - Y is the Young's modulus of the softer body. ε_c is a "critical strain": detachment happens once uniform strain near the interface exceeds ε_c. The paper notes the detachment stress can be set independently of Y.
  - Recommended thresholds are d̂_p = d̂_b and d̂_a = 2d̂_b.
  — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- **The IPC Toolkit implementation works in squared distance,** s = d² − d_min², and rescales a₂ = Yε_c / [4(d̂_p + d_min)(s_p − s_a)]. With this scaling the peak force wrt true distance is still Yε_c, and `max_normal_adhesion_force_magnitude` = 2a₂(s_p − s_a) — [IPC Toolkit normal_adhesion_potential.cpp](https://github.com/ipc-sim/ipc-toolkit/blob/main/src/ipc/potentials/normal_adhesion_potential.cpp); [IPC Toolkit adhesion.hpp](https://github.com/ipc-sim/ipc-toolkit/blob/main/src/ipc/adhesion/adhesion.hpp). Fang et al. likewise "directly use squared distances … to avoid possible numerical instabilities introduced by taking the square root" — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- **The second derivative is piecewise constant:**
  - 2a₂(1 − d̂_a/d̂_p) > 0 on (0, d̂_p), which is convex;
  - 2a₂ < 0 on (d̂_p, d̂_a), which is the concave, softening branch;
  - 0 beyond d̂_a.
  — [IPC Toolkit adhesion.hpp](https://github.com/ipc-sim/ipc-toolkit/blob/main/src/ipc/adhesion/adhesion.hpp). The tutorial page has typos in the first branch (undefined "d_p" and "a₁"); the source code is authoritative — [IPC Toolkit adhesion tutorial](https://ipctk.xyz/tutorials/adhesion.html)

**Tangential adhesion (Fang et al. Eqs. 13–14)**
- The force is t_a,k = −μ_a λ_a,k f_t(‖u_k‖) u_k/‖u_k‖, where:
  - μ_a is a ratio like a friction coefficient;
  - λ_a,k is the maximum possible normal adhesion force of the pair, a constant;
  - f_t(y) = −y²/(ε_a h)² + 2y/(ε_a h) for 0 < y < 2ε_a h, and 0 beyond.
- The force peaks (value 1) at y = ε_a h and drops to 0 at 2ε_a h. Normal adhesion force and tangent bases are lagged, as in IPC friction, so the term is integrable to a potential within a step. Fixed-point iteration on the tangent operator gives the fully implicit solution.
- The paper says the model "damps sliding while still permitting [it]". IPC friction plus this term reproduces the RCC tangential force–displacement curve.
  — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- In IPC Toolkit:
  - the mollifier is f₀ᵃ(y) = −y³/(3ε_a²) + y²/ε_a on (0, 2ε_a), constant 4ε_a/3 beyond;
  - ε_a is documented as a "velocity threshold below which static adhesion force is applied";
  - static and kinetic coefficients μ_s and μ_k are supported;
  - the tangential potential uses lagged collisions, lagged normal adhesion magnitudes and lagged tangent bases.
  — [IPC Toolkit adhesion tutorial](https://ipctk.xyz/tutorials/adhesion.html); [adhesion.hpp](https://github.com/ipc-sim/ipc-toolkit/blob/main/src/ipc/adhesion/adhesion.hpp)

**Solver: how Newton is kept robust**
- They use projected Newton with a filter line search. In each iteration, "Hessian matrices of the barrier, friction, adhesion, and elasticity potentials are first computed and projected to a close-by symmetric positive-definite (SPD) form per local stencil by clamping its negative eigenvalues to 0". Additive CCD supplies a feasible initial step size for the backtracking line search — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)

**Measured effects of adhesion strength, thresholds and time step**
- Stronger adhesion makes the incremental potential "less convex and smooth", so the number of projected-Newton iterations per step rises with ε_c (cleaning-gel example, Fig. 19). Newton iteration counts also depend on the choice of d̂_p and d̂_a (Fig. 18) — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- On the RCC intensity ODE, the authors report:
  - finding stable RCC parameters "has been a laborious process", with "nonphysical behaviors" when the six parameters were not all set properly;
  - large steps (h = 0.01 s) make "the time-split adhesion intensity evolution prone to temporal discretization errors";
  - heuristic clamping of β can conceal "exploded numerical solutions to the ODE".
  Their distance-only model needs two parameters (ε_c, μ_a) and is stable at large steps "even with careless parameter selections", at the cost of being "less physically precise and expressive" than RCC — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- As with IPC friction, the outer fixed-point iteration for the tangential terms "can only converge when the initial point is sufficiently close to the fully-implicit solution" — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)

**Related barrier and adhesion work in graphics**
- Kaldor, James & Marschner (2008) modelled thread–thread interaction with a barrier for yarn-level cloth. Fei et al. (2017) model liquid–hair interaction, including wet-hair cohesion. Leach & Maddock (2018) applied Gascón's RCC/LCP approach to sticky lips — references as cited in [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- Minchen Li's page also lists Codimensional IPC (rods and shells; [C-IPC](https://ipc-sim.github.io/C-IPC/)) and a 2026 adhesive-tape simulation, TapeSim (arXiv 2609.28766). TapeSim's model was not examined — [Minchen Li publications](https://www.cs.cmu.edu/~minchenl/)

### Inferences
- **Fang's normal law is a bilinear traction–separation law written as a potential.** Its parameters map to CZM ones as follows:
  - σ_max = Yε_c;
  - the softening runs over (d̂_p, d̂_a);
  - the work of separation from the well bottom (distance form) is W = |a(d̂_p)| = |a₂|(d̂_a − d̂_p)² = ½ Yε_c (d̂_a − d̂_p).
- **With the recommended d̂_a − d̂_p = d̂_b,** G_c = ½σ_max·d̂_b. For this simulator d̂_b = 5 µm, so the model forces G_c/σ_max = 2.5 µm. To match an independent (G_c, σ_max) one must set d̂_a − d̂_p = 2G_c/σ_max. The adhesive range is then set by the material, not by dhat. A longer range also attracts geometry that has not yet touched down, which is unphysical for a bond that needs wetting.
- **The model is history-free.** The energy depends only on current distance, so bonds re-form on re-approach: there is no damage or irreversibility and no time or temperature dependence. It cannot distinguish "hot thread that wetted the bed" from "cold thread lying on the bed" unless ε_c is made a lagged per-contact variable, which re-introduces RCC-like state.
- **The tangential adhesion acts on per-step slip, so it does not give persistent no-slip.** u_k is a lagged per-step tangential displacement (thresholds scale with h; ε_a is a velocity threshold). It resists sliding within a step up to μ_a·λ_a and then lets go, so sustained shear (thermal contraction, nozzle drag over many steps) can creep. This follows from the quoted "damps sliding while still permitting [it]" and the velocity-threshold definition. The existing ties are better suited to no-slip.
- **The existing tack well has the same robustness profile as Fang's softening branch.** The tack −k(d_adh − d)² is concave on its whole support, so projecting its Hessian to zero is the same strategy as Fang's per-stencil eigenvalue clamping. Robustness comes from the line search (energy descent), not from convexity. Fang's measured iteration growth with adhesion strength is what to expect if the tack is turned on strongly.
- **For a vertex on a flat plane, the IPC barrier alone is convex in x.** The distance d = n·(x − p) is linear in x and the log-barrier is convex in d, so b(d(x)) is convex. A zero-rest-length tie is also convex. Barrier + ties is therefore a convex sub-problem that needs no projection, and only attractive wells or softening break convexity. This argues for carrying the softening in lagged state rather than in the potential.

### Gaps
- No paper was found that implements adhesion inside a Discrete Elastic Rods (DER) solver with a barrier. Searches for Jawed-group work found substrate contact ([elastic coiling on rigid substrates, PNAS 2014](https://www.cs.columbia.edu/cg/elastic_coiling)) and the DER-based DisMech simulator (github.com/StructuresComp/dismech-rods, per a search summary), but no adhesion or peeling model.
- The hair and yarn cohesion papers (Fei et al. 2017, Kaldor et al. 2008) were not read; only their citations in Fang et al. were seen.
- TapeSim (2026) may hold a more recent adhesive-IPC variant with debonding for thin structures; it was not examined.

---

## 3. Adhesive contact of elastic rods and beams on a substrate: elastica peeling, Kendall's law, adhesion-induced contact length, and rod-simulation implementations

### Takeaway
Two results bracket rod-on-bed debonding:
- **Steady peeling** is governed by the Kendall energy balance F(1 − cos θ) + F²/(2EA) = G_c·b, where b is the contact width and EA the axial stiffness. Bending stiffness does not enter the steady peel force.
- **The local detachment condition for an adhered elastica** is a curvature jump at the contact edge: B κ²/2 = G_c·b, so κ = √(2G_c b/B). The matching length is the elastocapillary length L_ec = √(B/(G_c b)).

Beam and rod simulations of adhesive fibres report that snap-off and snap-into-contact equilibria are unstable. Newton fails there, and authors switch to dynamics with damping.

### Cited findings

**Kendall's peeling law**
- Kendall's equation for peeling an elastic film is T(1 − cos θ) + T²/(2Ewb) = wG: peel force T, peel angle θ, modulus E, width w, thickness b, adhesion energy G. It comes from adding the tape's elastic stretching to the inextensible energy balance — [A numerical model for the peeling of elastic membranes, arXiv:1905.04687](https://arxiv.org/abs/1905.04687) (secondary source)
- Kendall's original abstract states that the elastic term reduces the peel force. It is significant mainly for materials that carry stresses near their elastic modulus, and at very small peel angles — [Kendall 1975, J. Phys. D 8:1449, record](https://scilit.com/publications/6c2adf511d885c7f1e1391393804ea83)
- The closed form assumes the stress is concentrated at the peel line, with no elastic energy stored in the attached part. This assumption breaks down when regions far from the peel line can slip — per a search excerpt of arXiv peeling papers (e.g., [arXiv:1905.04687](https://arxiv.org/abs/1905.04687)); not verified in full text

**Detachment condition and characteristic length**
- For an adhered growing elastic beam, the condition at the detachment point is −k[θ′(S̄)]² + 2λ̄w = 0. It ties the beam's curvature at detachment to the adhesion energy and stretch. With no stretch (λ̄ = 1) it reduces to kκ²/2 = w — [The delamination of a growing elastic sheet with adhesion, arXiv:1607.01524](https://arxiv.org/abs/1607.01524)
- The elastocapillary length √(bending stiffness / adhesion energy density) is the length that relates bending and adhesion terms in variational adhesion problems — per search excerpt of [Bevilacqua et al. 2024](https://re.public.polimi.it/retrieve/8472bad8-7982-4fcd-aae0-0fd397cd4df6/bevilacqua-et-al-2024-growth-induced-delamination-of-an-elastic-film-adhered-to-a-cylinder.pdf) (not read in full)

**Rod and beam simulations of adhesive fibres**
- Grill, Meier & Wall simulate peeling and pull-off of adhesive elastic fibres with geometrically exact beams. Adhesion uses a section-to-section interaction potential (SSIP) for van der Waals or electrostatic attraction, contact uses a "quadratically regularized linear penalty law", and the Lennard-Jones singularity is regularised. Peeling shows three phases: initiation, a plateau of near-constant peel force, and pull-off — [Grill et al., arXiv:1907.13021](https://arxiv.org/abs/1907.13021)
- They also note that the constant peel-force plateau is "well-known from thin film peeling in the limit of zero bending stiffness" — [Grill et al.](https://arxiv.org/abs/1907.13021)
- Near snap-free, "Newton's method fails to converge … because the nearest solution … looks similar to [the snapped state] whereas the last converged configuration … is [the pre-snap state]". In the snap-into-contact range "no static equilibrium could be found with Newton's method … Instead, we conducted dynamic simulations with artificial viscous damping forces" — [Grill et al.](https://arxiv.org/abs/1907.13021)
- Following Sauer, they find that the decisive parameter is the ratio of Young's modulus to adhesive strength. Their unregularised van der Waals model needed "an average of 46.2 required Newton iterations" per step; regularising the force law near the singularity "considerably improves the performance of the nonlinear solver" — [Grill et al.](https://arxiv.org/abs/1907.13021)

**DER and Cosserat solvers**
- DER-based work by the Jawed group covers deposition and coiling of rods on rigid substrates, with contact but not adhesion — [Columbia elastic coiling page](https://www.cs.columbia.edu/cg/elastic_coiling)

### Inferences
- **Kendall for a thread.** For a printed thread on a bed, replace the width w with the flattened contact width b_c and Ewb with the thread's axial stiffness EA (A ≈ πR² for a round thread, or the measured bead area). Steady peel force at 90° is then ≈ G_c b_c, and at small angles the F²/(2EA) term matters. If the discrete ties dissipate exactly G_c·b_c·ℓ_i each as the front passes, the simulator reproduces this macroscopically, which is a good verification test.
- **Detachment under a moment.** The jump condition gives a critical peel moment at the front, M_c = Bκ_c = √(2B G_c b_c), with B = EI = Eπ R⁴/4 for a round thread. This is the relevant criterion for warping (thermal-contraction curling of thread ends), which is moment-driven rather than force-driven.
- **Resolution requirement.** The detachment front carries a curvature κ_c and a cohesive process zone. Vertex spacing ℓ must be well below L_ec = √(B/(G_c b_c)) and below the process-zone length to get mesh-independent peel forces. For a beam on a cohesive "foundation" of stiffness k_f = K·b_c per unit length, a Winkler-type estimate of the process-zone scale is (4B/k_f)^{1/4} (standard beam-on-elastic-foundation result; not from the sources above). If ℓ exceeds these lengths, debonding becomes tie-by-tie strength-governed and the macroscopic peel force becomes mesh dependent.
- **Snap events are physical.** Snap-free and snap-into-contact are real instabilities of adhesive slender structures under load control. Backward-Euler dynamics, which the simulator already uses, is the remedy Grill et al. resorted to. Lagged breaking (between steps) keeps each Newton solve smooth.

### Gaps
- No primary source was found for a DER or Cosserat-rod implementation of rod-on-substrate adhesion: no "gecko-rod" or "adhesive DER" paper turned up in this session's searches.
- Johnson's *Contact Mechanics* (JKR line contact for a cylinder on a flat, adhesion-induced contact width) was not retrieved. The adhesion-induced flattening width of a cylinder should be taken from the companion deformation research.

---

## 4. No-slip vs friction: bonded contact as a constraint or stiff spring vs friction with an adhesive normal force; mixed-mode breaking and force–energy consistency

### Takeaway
Engineering codes model bonded joints in three ways:
- as tie constraints (Abaqus AM ties the part to the baseplate);
- as breakable connectors with a force-interaction criterion (LS-DYNA spot welds);
- as cohesive elements, where tractions soften to zero with a history variable and an energy-based mixed-mode rule.

Friction with an adhesive normal force (RCC, Fang) suits "tacky" contact that re-forms. It is a poor fit for permanent no-slip, because the smoothed and lagged friction and adhesion terms permit slow sliding.

A tie that breaks on force alone is not energy-consistent: it dissipates F_cap²/(2k), which depends on stiffness. Energy consistency needs either a stiffness chosen from G_c, or a softening (damage) branch with area under the curve equal to G_c·A.

### Cited findings
- **Spot welds (LS-DYNA).** *CONSTRAINED_SPOTWELD fails when (|f_n|/S_N)^N + (|f_s|/S_S)^M ≥ 1. S_N is the "normal tensile force at failure", S_S the shear force at failure, and N, M are exponents; S = 0 disables failure. The Altair page's equation is an image, so this reading is approximate — [Altair Radioss reader of LS-DYNA *CONSTRAINED_SPOTWELD](https://help.altair.com/hwsolvers/rad/topics/solvers/rad/constrained_spotweld_lsdyna_r.htm). A Honda technical review uses a similar force criterion that triggers once the combined ratio of f_n/S_n and f_s/S_s exceeds 1 — [Honda R&D Technical Review 21-1](https://global.honda/en/technical-review/PDF/021-1/21-1_158e.pdf) (equation garbled in the extracted text)
- **Cohesive elements (Abaqus).** These combine a stress-based initiation (MAXS, QUADS), damage evolution with secant unloading, and an energy-based mixed-mode G_c (power law or BK). There is no damage in compression — [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)
- **AM part-scale codes** commonly tie the part to the baseplate. A Dassault Systèmes example ties the part to the baseplate in both the heat-transfer and structural steps, and the Abaqus LPBF example fixes the bottom of the build plate — search excerpts of [3DS 2018 SIMULIA paper](https://www.3ds.com/fileadmin/PRODUCTS-SERVICES/SIMULIA/Resources-center/PDF/2018-SaoE-Additive_Manufacturing_Part_Level_Distortion_Sensitivity_Analysis_within_Abaqus_on_a_Thin-walled__Tubular_Structure.pdf) and [Abaqus LPBF example](https://docs.software.vt.edu/abaqusv2024/English/SIMACAEEXARefMap/simaexa-c-amlaserpowderbedfusion.htm)
- **RCC couples adhesion with Coulomb friction.** As intensity β drops, the contact moves from adhesive to frictional. In Fang's IPC version, tangential adhesion is a per-step term that "damps sliding while still permitting [it]" — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)
- **Linear unloading.** "Unloading subsequent to damage initiation is always assumed to occur linearly toward the origin." This secant unloading keeps the dissipated energy equal to the area under the envelope when the element finally fails — [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)

### Inferences

**Force–energy consistency of a breaking tie (derivation, standard mechanics)**
- A linear tie of stiffness k that breaks at force F_cap releases E_rel = F_cap²/(2k) when it breaks. With a per-vertex area A_i = b_c·ℓ_i, matching G_c·A_i requires k = F_cap²/(2G_c A_i) = σ_max² A_i/(2G_c). That is a compliant tie: its break opening is δ_f = 2G_c/σ_max, identical to the bilinear δ_f.
- A stiff no-slip tie with brittle breaking therefore under-dissipates by the ratio δ₀/δ_f. The released energy becomes kinetic, and backward Euler damps it.
- To keep a stiff (no-slip) tie and still dissipate G_c·A_i, add a softening branch. It must be lagged (between steps) to stay out of Newton.

**Mixed-mode capacity for ties (peel vs shear)**
- Decompose the tie vector Δ = x_i − a_i along the plate normal n: δ_n = n·Δ and δ_t = ‖(I − nnᵀ)Δ‖.
- Compression must not count toward failure: use Macaulay brackets ⟨δ_n⟩₊, consistent with Abaqus's no-damage-in-compression rule. This differs from the absolute value in the LS-DYNA spot-weld form, and it matters because the barrier carries compression.
- **Initiation (strength):** (⟨F_n⟩/(σ_max A_i))² + (F_t/(τ_max A_i))² ≥ 1, a QUADS-type rule.
- **Propagation (energy):** G_I/G_Ic + G_II/G_IIc = 1 (power law with α = 1), or BK, G_c(φ) = G_Ic + (G_IIc − G_Ic)φ^η with φ = G_II/(G_I + G_II).

**When to use which approach**
- Use ties or constraints when the joint must hold permanently under sustained load (first-layer attachment, thermal-contraction shear).
- Use friction plus an adhesive normal force when contact is transient and re-formable (tack on touch-down, threads sticking briefly to the nozzle).
- Combining both is consistent with RCC: an intact tie carries the adhesive load, and the IPC friction still acts at the same contact under compression. To avoid double-counting static resistance, base the tie's breaking criterion on the tie force only, and accept that friction adds real extra shear resistance under compressive contact.

### Gaps
- No source was found that analyses energy consistency of breakable spring ties in rod or graphics simulators specifically. The derivation above is standard mechanics, not a cited result.
- The exact default exponents (N, M) in LS-DYNA spot-weld failure were not confirmed.

---

## 5. Temperature- and time-dependent adhesion (tack, wetting and healing; AM part-scale bed contact)

### Takeaway
The established time–temperature bonding model for thermoplastics has two stages:
- **Intimate contact (wetting):** degree of intimate contact D_ic, growing with pressure, time and a temperature-dependent viscosity (Lee–Springer / Dara–Loos).
- **Healing (autohesion) by reptation:** D_h = σ/σ_∞ ∝ (t/t_r)^{1/4}, with non-isothermal versions based on the interface temperature history.

Commercial AM part-scale tools mostly tie the part to the plate. Explicit modelling of detachment is described as rare. No source was found for a temperature-dependent cohesive bed-contact model in Netfabb, Simufact or ORNL tools.

### Cited findings

**Two-stage bonding model**
- Thermoplastic bonding is modelled as intimate contact followed by interdiffusion (healing or autohesion). Intimate contact is usually modelled with the Lee–Springer approach (Dara & Loos 1985), and depends on surface roughness, applied pressure and temperature-dependent viscosity. Healing starts only after contact; full healing needs times beyond the reptation time; the degree of healing is D_h = σ/σ_∞. — search-result summaries of [PMC7570169 (overmolding, non-isothermal healing)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7570169), [ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409), and [Akkerman et al., Frontiers in Materials 2020](https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2020.00027/pdf) (not read in full)
- **Healing kinetics:**
  - healing scales as about (t/t_w)^{1/4}, with t_w the welding time for full recovery of strength;
  - non-isothermal reptation models compute the reptation time from the interface temperature history;
  - one overmolding study matched measured bond strength when the reptation time was computed within the first 0.09 s of interface-temperature evolution.
  — search-result summaries of [PMC7570169](https://pmc.ncbi.nlm.nih.gov/articles/PMC7570169) and [Frontiers 2020](https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2020.00027/pdf)
- **Caveats:** autohesion theory is well established for amorphous polymers but less conclusive for semicrystalline ones, and the classic models were mostly validated for long contact times — same sources (search summaries)

**Bed adhesion and detachment in AM**
- For extrusion AM of polypropylene, measured adhesion forces rose with higher platform and extrusion temperatures, higher flow rate and thinner first layer. Poor adhesion causes early first-layer delamination. This is a qualitative trend; values are out of scope — [Spoerk et al., PMC6415401](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6415401/) (search summary)
- Residual thermal stresses distort parts and can detach them from the print bed — [Wax FFF warpage study, PMC10819220](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10819220/) (search summary)
- A 2025 thermo-mechanical FFF study says explicit modelling of the detachment stage remains rare. It simulates printing, cooling and detachment in sequence, a transient thermal model feeding a mechanical warpage model — [Farh & Gribniak 2025, Materials 18:4537](https://mdpi.com/1996-1944/18/19/4537) (abstract only; the bed-interface model was not retrieved because PMC served a CAPTCHA)
- Simcenter 3D (metal AM) models build-plate flexibility, with plate thickness and material, plus an optional bolt-removal step. It does not model adhesive detachment — [Siemens Simcenter blog](https://blogs.sw.siemens.com/simcenter/prevent-excessive-build-plate-distortion-in-additive-manufacturing/)
- In RCC, bonding under compression is a rate process: rate r, saturation pressure p₀, and intensity β evolving in time. Fang et al. found its explicit time-split integration prone to artifacts at large h — [Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)

### Inferences
- **Wetting, not healing, governs the polymer–bed interface.** Reptation healing (D_h) applies to polymer–polymer interfaces such as thread-to-thread welds. A polymer–dissimilar-substrate interface (glass, PEI, steel sheet) is governed by wetting, i.e. intimate contact. A practical bed-adhesion state is therefore a per-tie wetting degree w ∈ [0,1] that grows while the interface is hot and under contact pressure, and freezes once the interface cools below a threshold such as T_g.
  - An unconditionally stable lagged update is w_{n+1} = 1 − (1 − w_n)·exp(−h/τ_w(T_int)), applied only while T_int > T_freeze and the contact is compressive.
  - τ_w(T) can follow the viscosity's temperature dependence (WLF or Arrhenius); its values come from the companion material research.
  - Capacity and energy then scale as σ_max,i = w_i σ_max,∞(T) and G_c,i = w_i G_c,∞(T).
  This is structurally RCC's bonding ODE with a temperature-dependent rate. Updating it between steps, with exponential integration, sidesteps the explicit-Euler artifacts Fang et al. reported.
- **This matches the codebase's weld rule.** The recent commit "welds judged at the interface temperature" suggests welds already set their capacity from interface temperature at creation. The wetting state extends this to time accumulated while hot.

### Gaps
- No documentation was found for Autodesk Netfabb, Simufact Additive or ORNL tools on bed-adhesion or warping-detachment models. Searches returned only build-plate flexibility and tie approaches. This is a real gap, not a negative finding.
- No FFF paper using a temperature-dependent cohesive zone for first-layer adhesion was found in this session's searches.

---

## 6. Recommendation: which model fits best, with parameters, breaking rule and pitfalls

### Takeaway
Recommended model, called here "cohesive bed ties": keep the existing no-slip ties as the bed-adhesion carrier and give them a mixed-mode bilinear cohesive law.

Within each Newton solve each tie is a fixed convex spring, (1 − D) times a stiffness, using a damage value D frozen for the time step (lagged damage). After the step converges, D and a wetting state w are updated from the converged separation and the interface temperature, with irreversibility. Capacity and energy are area-weighted: A_i = b_c·ℓ_i.

Keep the IPC barrier for compression. Leave the concave tack well off, or use it only as a short-range touch-down aid with projected Hessian; Fang's distance well is the fully variational alternative. This keeps Newton's sub-problems convex in all adhesion terms, decouples G_c and σ_max from dhat, gives irreversibility and temperature dependence, and is energy-consistent by construction.

### Cited findings (basis for the choice)
- **Softening inside Newton is the known failure mode.** Softening causes solution jumps and Newton cycling ([Sepasdar & Shakiba](https://arxiv.org/abs/1911.12311)). Adhesive fibre peeling has unstable equilibria that Newton cannot reach, which needed dynamics with damping ([Grill et al.](https://arxiv.org/abs/1907.13021)).
- **The graphics state of the art avoids history ODEs for robustness.** It also needs PSD projection, and its iteration counts rise with adhesion strength ([Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview)).
- **Engineering cohesive practice supplies the pieces:** damage that never decreases, linear unloading to the origin, no damage in compression, an energy-based mixed-mode G_c, and viscous regularisation of D ([Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)).
- **Fang's tangential adhesion is per-step and permits sliding,** so it is not a no-slip mechanism ([Fang et al.](https://drive.google.com/file/d/1NK4VR4AMvbVnPVC8pIZ4Lei7X7Yv5lX6/preview); [IPC Toolkit tutorial](https://ipctk.xyz/tutorials/adhesion.html)).

### Inferences: the proposed model (equations)

All items below are this researcher's synthesis from the cited models, not a published recipe.

**1. Tie creation.**
- When vertex i first enters bed contact (d_i < dhat, compressive barrier force), create an anchor a_i at the vertex's current projection onto the plate, so there is no initial preload.
- Per-tie area: A_i = b_c ℓ_i, with ℓ_i the Voronoi length and b_c the contact width from the deformation model.
- State: w_i (wetting, starting at 0 or at w₀(T_int)), D_i = 0, κ_i = 0.

**2. Per-step energy (D_i and w_i frozen during the Newton solve).**

E_i = (1 − D_i)·[½ K_n A_i ⟨δ_n⟩₊² + ½ K_t A_i δ_t²], with δ_n = n·(x_i − a_i) and δ_t = ‖(I − nnᵀ)(x_i − a_i)‖.

- The normal part is one-sided (tension only), because the barrier carries compression. It is convex and C¹. Alternatively keep the current isotropic zero-rest-length tie and accept a little extra compressive stiffness.
- The tangential part is convex. Since ‖(I − nnᵀ)Δ‖² is quadratic, there is no ‖·‖ singularity.
- Hessians are constant per step: no projection needed, and Newton sees a convex quadratic per tie.

**3. Parameters (per unit area, scaled by A_i and w_i).**
- Strengths: σ_max(T) for peel (normal) and τ_max(T) for shear.
- Energies: G_Ic(T) and G_IIc(T).
- Onset openings: δ_n⁰ = σ_max/K_n and δ_t⁰ = τ_max/K_t.
- Final openings: δ_n^f = 2G_Ic/σ_max and δ_t^f = 2G_IIc/τ_max.
- Stiffness: choose K so that δ⁰ ≪ δ_f (e.g. δ⁰ ≈ 0.01–0.1 δ_f) and so that K·A_i is not wildly stiffer than the rod's own stretching stiffness EA/ℓ_i. Over-stiff ties hurt conditioning; this is the "penalty stiffness" trade-off noted in [Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html).
- Scaling with wetting: σ_max,i = w_i σ_max, G_c,i = w_i G_c. With w_i = 0 the tie is inert; optionally delete it and let friction act.

**4. Post-step update (lagged, irreversible).**
- Effective opening: δ_m = √(⟨δ_n⟩₊² + δ_t²).
- History: κ_i ← max(κ_i, δ_m).
- Mode mix: β = δ_t/⟨δ_n⟩₊.
- Mixed-mode onset δ_m⁰ from the QUADS envelope, and final opening δ_m^f from the power-law or BK G_c(β) (standard Camanho–Dávila construction, as referenced in Abaqus).
- Damage: D_i ← max(D_i, clamp(δ_m^f(κ_i − δ_m⁰)/[κ_i(δ_m^f − δ_m⁰)], 0, 1)). Delete the tie when D_i ≥ 1 − ε.
- Simplest variant: pure brittle force-ellipse breaking, (⟨F_n⟩/(σ_max A_i))² + (F_t/(τ_max A_i))² ≥ 1. If used, pick K = σ_max² A_i/(2G_c) for energy consistency (see section 4); that gives up stiff no-slip.

**5. Lag control.**
- If a step's damage increment ΔD_i exceeds a cap (e.g. 0.1–0.2), or the converged tie force exceeds the softening envelope by more than a tolerance, reject and retry the step with smaller h, or substep the damage. This bounds the O(h) overshoot of explicit damage.
- Optionally apply Abaqus-style viscous regularisation of D, Ḋ_v = (D − D_v)/μ with μ ≪ h, for smoother release.

**6. Temperature and time.**
- Update w_i between steps with the exponential-integrated wetting law of section 5.
- Freeze w_i when T_int < T_freeze. Optionally let σ_max and G_c also depend on the current T_int (cold bed adhesion differs from hot), but only between steps, never inside Newton.

**7. Friction coexistence.**
- Keep IPC lagged friction active at tied contacts; it adds compressive-contact shear resistance, as in RCC.
- The breaking criterion uses the tie force only.
- After a tie breaks, the vertex is in plain frictional contact. It may re-tie only if T_int is still above the wetting threshold, which gives re-bonding of hot material but not cold.

**8. Verification tests.**
- 90° and small-angle peel of a straight thread compared against Kendall: F(1 − cos θ) + F²/(2EA) = G_c b_c.
- Moment-driven end lift-off compared against M_c = √(2B G_c b_c).
- Lap-shear (pure mode II) failure at τ_max·A_total for short bonded lengths.
- Mesh-refinement study of the peel force: it should converge once ℓ ≪ L_ec = √(B/(G_c b_c)) and ℓ ≪ (4B/(K b_c))^{1/4}.

### Inferences: why not the alternatives as the primary model
- **Fang-style distance well** (normal a(d) plus tangential adhesion):
  - fully variational and codimension-agnostic, and IPC Toolkit has a reference implementation;
  - but it is reversible and history-free, with no wetting or temperature memory unless made stateful;
  - G_c/σ_max is tied to (d̂_a − d̂_p), about dhat by default, which means about 2.5 µm here;
  - the softening branch is concave, so it needs PSD projection and more Newton iterations;
  - the tangential part permits creep under sustained shear.
  It is best kept as the optional "tack" mechanism for touch-down. The existing tack well is essentially Fang's middle branch without the inner convex branch.
- **RCC with an adhesion-intensity ODE:** physically closest to "bonding while hot under pressure". Fang et al. found explicit time-split integration fragile at large h and its six parameters hard to tune. The wetting state proposed above keeps RCC's useful idea (rate-dependent bonding under compression) but evolves it between steps, exponentially integrated, with a temperature-dependent rate.
- **CZM softening inside the Newton potential** (PPR, exponential, or bilinear unlagged): the most "correct" quasi-statically, but it is exactly the snap-back and solution-jump setting that breaks Newton. It needs viscous regularisation or arc-length control, and the latter does not fit a time-stepping IPC solver.

### Pitfalls (summary)
- **Coupling the adhesive range to dhat** silently fixes G_c ≈ σ_max·dhat/2.
- **Force-only breaking of stiff ties** under-dissipates by δ₀/δ_f and makes the peel force mesh-dependent when ℓ is larger than the process zone.
- **Ties acting in compression** fight the barrier; use ⟨δ_n⟩₊.
- **Lagged damage overshoots** at large h; cap ΔD per step or reject the step.
- **Unstable snap-off is physical.** Expect sudden energy release; backward Euler damps it, so don't treat it as a solver bug (Grill et al. needed dynamics plus damping).
- **Re-bonding of cold material:** without a temperature gate, ties re-form on any touch-down. Gate creation on T_int and pressure.
- **Double-counting shear capacity:** decide whether τ_max is measured with or without friction, and calibrate accordingly. Material values come from the separate data research.
- **Strong concave tack:** if enabled strongly, expect Newton iteration growth, as with Fang's ε_c, and possible convergence to a different local minimum.

### Gaps
- No published benchmark compares lagged-damage ties against variational adhesion (Fang) or regularised CZM in an IPC rod solver. The recommendation is a reasoned synthesis.
- Parameter values (σ_max, τ_max, G_Ic, G_IIc, wetting time constants and their temperature dependence, contact width b_c) must come from the companion material and deformation research.
- The mixed-mode exponents (power-law α, BK η) for polymer–bed interfaces are unknown here.
