# How a landed viscous or viscoelastic TPU thread deforms on a flat bed without nozzle squash

Inputs used in every derived number below: thread radius R = 0.25 mm, surface tension Γ = 0.03 N/m, density ρ = 1190 kg/m³, η = 10³ or 10⁴ Pa·s, arrival speed v = 30 mm/s, rubbery modulus G ≈ 4 MPa, nozzle stand-off H = 1.5 mm. τ = Γt/(ηR) is the dimensionless capillary time, with R the initial thread radius. "Derived" means my own calculation. The Hopper numbers came from integrating Hopper's exact solution numerically; the scripts were run in the session scratchpad and were not kept.

## 1. Capillary spreading of a viscous cylinder on a plane: contact-width growth laws, the time Γt/(ηR), and the equilibrium shape

### Takeaway
A landed thread wets the bed the way two viscous cylinders coalesce. Hopper's exact 2-D solution gives the contact half-width a(τ). Early on it grows almost linearly in time: a/R ≈ (τ/π)·ln(8R/a). Drop-spreading experiments show this early regime does not depend on the contact angle, and no contact-line law (Tanner or Cox–Voinov) applies yet. For R = 0.25 mm the capillary time ηR/Γ is 8.3 s (η = 10³) or 83 s (η = 10⁴). The thread therefore reaches only τ ≈ 10⁻⁴ to 0.1 before cooling stops it, so it stays nearly round. Typical half-widths are a ≈ 0.1 to 45 µm, against equilibrium values of 1 to 4 R that depend on the contact angle.

### Cited Findings
- **Hopper's exact solution for two equal coalescing viscous cylinders** (2-D Stokes flow, inviscid surroundings). At every instant the free surface is an "inverse ellipse": r(θ) = √2·A·(1−m²)(1+m)·cosθ / [√(1+m²)·(1+2m·cos2θ+m²)] and z(θ) = √2·A·(1−m²)(1−m)·sinθ / [same denominator]. The neck half-width is r_min = √2·A·(1−m)/√(1+m²); m = 1 is two touching circles and m = 0 a single circle. Time comes from γτ/(μA) = (π√2/4)·∫ from m² to 1 of ds/[s(1+s)^½·K(s)], with K the complete elliptic integral of the first kind. The small-neck limit is γτ/(μA) = π(r_min/A)·[ln(r_min/8A)]⁻¹, sign such that τ > 0. Hopper's original papers are J. Am. Ceram. Soc. 67, C262 (1984); J. Fluid Mech. 213, 349 (1990); J. Am. Ceram. Soc. 76, 2947 and 2953 (1993). — [Paulsen, "Approach and coalescence of liquid drops in air", arXiv:1308.5720](https://arxiv.org/abs/1308.5720), Eqs. 2–6
- **3-D early-time form** (Eggers, Lister & Stone 1999): r_min = −(γτ/(πμ))·ln(γτ/(μA)), "a reasonable approximation for r_min ≲ 0.03A". At small necks the Stokes solution can be preceded by an "inertially limited viscous" regime. The Stokes regime is entered at a neck size that falls as the Ohnesorge number rises (Paulsen et al.). — [Paulsen, arXiv:1308.5720](https://arxiv.org/abs/1308.5720); original [Eggers, Lister & Stone, arXiv:physics/9903017](https://arxiv.org/abs/physics/9903017)
- **Early viscous drop spreading on a solid follows coalescence dynamics.** The spreading speed falls off logarithmically in time, "with a dynamics identical to that of coalescing viscous drops". "Contact line dissipation and wetting effects turn out to be unimportant during the initial stages," and the initial contact singularity "completely dominates over the contact line singularity". Early dynamics were the same, within error, on substrates with θ_eq ≈ 0°, 30°, 85° and 105°. — [Eddi, Winkels & Snoeijer, Phys. Fluids 25, 013102 (2013), arXiv:1209.6150](https://ar5iv.arxiv.org/html/1209.6150)
- **Eddi et al.: law, constants and range.**
  - Neck speed u = dr/dt ≃ −(1/2π)(γ/η)·ln(ζ/r), "essentially the Stokeslet solution in a two-dimensional flow".
  - Spreading law r/R = −a·(t/τ_E)·ln(r/R) with τ_E = 4πηR/γ. The theory gives a = 4 for a negligible outer viscosity, i.e. r/R ≈ −(γt/(πηR))·ln(r/R).
  - Fitted a rose with η "stronger than expected from theory", and the velocity formula underestimated measured speeds by about 30% at finite r/R.
  - Liquids were water–glycerine at η = 11.5 to 1120 mPa·s, with R ≈ 0.5 mm.
  - A sharp transition to Tanner spreading occurred at r_c/R ≈ 0.8.
  - The authors conjecture that "slip is enhanced due to the singular geometry of the initial contact". They leave open why a no-slip wall behaves like a mirror plane.
  - — [Eddi et al. 2013](https://ar5iv.arxiv.org/html/1209.6150)
- **Late-time spreading** of a 3-D drop follows Tanner's law, r/R ∼ (γt/(ηR))^{1/10}. Tanner's law does not apply at short times. — [Eddi et al. 2013](https://ar5iv.arxiv.org/html/1209.6150)
- Tanner's law combines the spherical-cap geometry with the Cox–Voinov contact-line law θ_d³ ∼ Ca. A viscoelastic version of Cox–Voinov with normal-stress effects exists (not read in detail). — [arXiv:2310.11114](https://arxiv.org/pdf/2310.11114) (search summary)

### Inferences
- **Mirror mapping (derived).** By symmetry, two coalescing cylinders are one cylinder on a free-slip plane with a 90° contact angle. The interface meets the symmetry plane at right angles and the plane carries no shear stress. Hopper's r_min(τ) is therefore exactly a(τ) for a cylinder on a perfectly slipping bed with θ_e = 90°. Its end state is a half-cylinder of radius √2·R: a_eq = 1.414R, height 1.414R. For a real no-slip bed, Eddi et al.'s data support using this as the early-time law at any θ_e. At later times it is an upper bound.
- **Elliptic-integral convention (derived check).** Read with K(s) = ∫₀^{π/2} dφ/√(1 − s·sin²φ) (s is the parameter m = k², as in Mathematica's EllipticK), Paulsen's Eq. 5 reproduces his small-neck Eq. 6 at leading order. Read with s as the modulus k, the asymptote would be ln(4/r) rather than ln(8/r). The two readings differ by 4–8% in τ. The numbers below use the parameter convention.
- **Exact Hopper numbers (derived).** Integrated numerically, area conserved to <10⁻⁴. z_c is the height of the cross-section centroid above the bed, i.e. the rod centreline; h_top is the crown height.

  | a/R | τ = Γt/(ηR) | z_c/R | h_top/R |
  |---|---|---|---|
  | 0.010 | 0.0041 | 1.000 | 2.000 |
  | 0.030 | 0.0146 | 1.000 | 2.000 |
  | 0.051 | 0.0272 | 0.9993 | 1.9993 |
  | 0.105 | 0.0638 | 0.9972 | 1.9972 |
  | 0.221 | 0.158 | 0.9879 | 1.9878 |
  | 0.348 | 0.282 | 0.9702 | 1.9696 |
  | 0.485 | 0.443 | 0.9427 | 1.9403 |
  | 0.632 | 0.650 | 0.9043 | 1.8974 |
  | 0.788 | 0.922 | 0.8549 | 1.8383 |
  | 0.948 | 1.294 | 0.7960 | 1.7609 |
  | 1.109 | 1.842 | 0.7307 | 1.6641 |
  | 1.266 | 2.807 | 0.6637 | 1.5479 |
  | 1.342 | 3.783 | 0.6312 | 1.4831 |
  | 1.400 | 6.058 | 0.6063 | 1.4283 |
  | √2 | ∞ (exponential approach) | 0.600 | 1.414 |

  The integral diverges as m → 0, so full coalescence takes infinite time. Shape deviations decay roughly as m ∝ exp(−τ/√2).
- **Growth rate (derived from the exact solution).**
  - For a/R ≲ 0.01: da/dτ ≈ (1/π)·ln(7.1R/a).
  - A single fit that holds over the whole range: **da/dτ ≈ (1/π)·ln(7.1R/a)·(1 − a²/(2R²))**. It is within ±3% of the exact rate for 0.05 ≤ a/R ≤ 1.0, and within about 10–20% only in the last few percent of the approach to √2·R.
  - In dimensional form da/dt ≈ (Γ/(πη))·ln(7.1R/a). The early neck speed is the capillary velocity Γ/η times a log factor of about 1–2.5, and is almost independent of R. Γ/η is 30 µm/s at η = 10³ and 3 µm/s at η = 10⁴.
- **Isothermal worked numbers for R = 0.25 mm (derived, exact Hopper).**

  | η (Pa·s) | t | τ | a/R | a (µm) | contact width 2a (µm) |
  |---|---|---|---|---|---|
  | 10³ | 10 ms | 1.2×10⁻³ | 3.3×10⁻³ | 0.83 | 1.7 |
  | 10³ | 0.1 s | 1.2×10⁻² | 0.025 | 6.3 | 12.7 |
  | 10³ | 1 s | 0.12 | 0.177 | 44 | 88 |
  | 10⁴ | 10 ms | 1.2×10⁻⁴ | 4.1×10⁻⁴ | 0.10 | 0.21 |
  | 10⁴ | 0.1 s | 1.2×10⁻³ | 3.3×10⁻³ | 0.83 | 1.7 |
  | 10⁴ | 1 s | 1.2×10⁻² | 0.025 | 6.3 | 12.7 |

  Time to reach a/R = 0.01, 0.1, 0.3, 0.5, 1.0 and 1.3: τ = 0.0041, 0.060, 0.233, 0.462, 1.445 and 3.16. At η = 10³ that is 0.035 s, 0.50 s, 1.9 s, 3.9 s, 12 s and 26 s; ×10 at η = 10⁴.
- **Frenkel-type square-root laws overpredict early contact (derived).** Applied to this case, x/R = √(1.5τ) gives 0.042, 0.134 and 0.42 at τ = 1.2×10⁻³, 1.2×10⁻² and 0.12. That is 13×, 5× and 2.4× the exact Hopper values. A Frenkel-style uniform-strain energy balance on a flat-cut cylinder gives a/R ∝ τ^{1/3}, which is also inconsistent with the exact t·ln t behaviour. Frenkel's uniform-strain-rate assumption fails here because the flow is concentrated at the neck. For a cylinder on a bed, use Hopper, not Frenkel or Pokluda-type laws.
- **Equilibrium shape: a cylindrical cap of conserved area πR² (derived).** Cap radius ρ = R·√[π/(θ_e − sinθ_e·cosθ_e)], a_eq = ρ·sinθ_e, crown height h = ρ(1 − cosθ_e).

  | θ_e | a_eq/R | h/R | z_c/R | 2a_eq (mm) | h (mm) |
  |---|---|---|---|---|---|
  | 20° | 3.64 | 0.64 | 0.26 | 1.82 | 0.16 |
  | 30° | 2.95 | 0.79 | 0.32 | 1.47 | 0.20 |
  | 45° | 2.35 | 0.97 | 0.39 | 1.17 | 0.24 |
  | 60° | 1.96 | 1.13 | 0.46 | 0.98 | 0.28 |
  | 90° | 1.41 | 1.41 | 0.60 | 0.71 | 0.35 |
  | 120° | 0.97 | 1.67 | 0.75 | 0.48 | 0.42 |

  Gravity barely changes these: R is 0.16 of the capillary length (section 2).
- **Late stage on a no-slip bed (derived scale).**
  - Small-angle Cox–Voinov gives a contact-line speed U ≈ Γ(θ³ − θ_e³)/(9ηℓ), with ℓ = ln(L/l_s) ≈ 15 assumed. Γ/(9ηℓ) is about 0.22 µm/s per rad³ at η = 10³.
  - Going from 90° toward 45° that is about 0.75 µm/s. Hopper's free-slip rate at a ≈ R is about 0.3–0.5·Γ/η ≈ 9–15 µm/s.
  - Past roughly a ≈ 0.8R (Eddi's crossover), spreading on a real bed is contact-line limited and roughly 10× slower than Hopper. In 2-D a complete-wetting ridge follows a ∝ t^{1/7} (derived: θ ∝ S/a² at fixed area S, put into θ³ ∝ da/dt). The printed thread never gets this far in the melt (section 4).

### Gaps
- I found no exact solution or experiment for a viscous cylinder spreading on a no-slip, partially wetting plane, nor for any polymer melt at η ≥ 10² Pa·s. Eddi et al. reach only 1.1 Pa·s with 3-D drops.
- I found no measured contact angle of a TPU melt on PEI, glass or other bed materials. Melt wetting data for PP and PVDF on glass exist (TU Delft), but the page could not be fetched. Room-temperature surface energy is a poor guide: at 260 °C it fell to 57% of its room-temperature value for the polymers studied there. — [TU Delft, "Predicting the adhesion strength of thermoplastic/glass interfaces"](https://research.tudelft.nl/en/publications/predicting-the-adhesion-strength-of-thermoplasticglass-interfaces) (search summary)
- Hopper's original papers were not opened. The K(s) convention was inferred from internal consistency with the published asymptote, as described above.

## 2. Gravity-driven flattening: Bond number and the viscous slumping time

### Takeaway
Gravity does not shape the thread. The Bond number ρgR²/Γ = 0.024, the capillary length (1.6 mm) is 6.4× R, and the viscous slumping time η/(ρgR) is 343 s at η = 10³ (3430 s at 10⁴), about 40× the capillary time. One caveat: the weight rests on a contact strip only microns wide. Treated as a line load on a Newtonian half-space, it flattens the contact as a ∝ √t, which beats capillarity for the first ~0.05 s (η = 10³) or ~0.5 s (η = 10⁴). Even so, a/R stays ≪ 0.1.

### Cited Findings
- Thermal and density data used for TPU (ρ·c_p ≈ 2.0×10⁶ J/m³K, α ≈ 1.0×10⁻⁷ m²/s) are from the companion note, which cites [Covestro, "Thermal properties of TPU"](https://solutions.covestro.com/en/highlights/articles/theme/product-technology/thermal-properties-tpu); see `research_notes/Strand weld strength vs temperature/interface_temperature.md`.
- Lee and Radok showed that the viscoelastic counterpart of the Hertz contact problem can be deduced from the elastic solution, provided the contact area grows monotonically and there is no adhesion. — [Lee & Radok, J. Appl. Mech. 27, 438 (1960)](https://cir.nii.ac.jp/crid/1362262944536588672) (abstract and secondary descriptions)
- 2-D Hertz contact of a cylinder on a flat under line load F per unit length: F₀ = πE*a²/(4R), i.e. a² = 4FR/(πE*). — [Chaudhury et al., J. Appl. Phys. 80, 30 (1996)](https://www.lehigh.edu/~mkc4/our%20papers/Chaudhury_cylinder_JAP.pdf), Eqs. 2–3 (π lost in text extraction; restored, see section 4)

### Inferences
- **Groups (derived).**
  - Bo = ρgR²/Γ = 0.024.
  - Capillary length ℓ_c = √(Γ/(ρg)) = 1.60 mm.
  - Weight per unit length ρgπR² = 2.3×10⁻³ N/m, which is 0.076·Γ.
  - Slumping time t_g = η/(ρgR): 343 s (η = 10³), 3430 s (10⁴).
  - Capillary time t_cap = ηR/Γ: 8.3 s and 83 s, so t_g/t_cap = 1/Bo = 41.
- **Viscous Hertz under constant line load (derived via Lee–Radok).** Use the creep compliance of an incompressible Newtonian liquid, 1/E* → t/(4η). Then a² = fRt/(πη), or a/R = √(t/t_g) when f is the thread's own weight. This needs a ≪ R and a growing contact, and ignores adhesion. Weight alone gives a = 1.35, 4.3 and 13.5 µm at 10 ms, 0.1 s and 1 s for η = 10³. Divide by √10 for η = 10⁴.
- **Weight vs capillarity crossover (derived).** Capillarity grows as t·ln and weight as t^½. Weight dominates for t < t* ≈ π²·Bo·t_cap/ln²(7R/a), about 0.22·Bo·t_cap: t* ≈ 0.045 s at η = 10³ and 0.45 s at η = 10⁴. The low Bond number means gravity does not set the equilibrium or late shape, not that it never matters at early times on a line contact. Adding the two rates (section 6) gives a(0.1 s) = 8.6 µm with weight against 6.2 µm without (η = 10³).
- **Gravity-current spreading** (thin-film slumping) would need a ≫ ℓ_c = 1.6 mm, which is not reachable here.

### Gaps
- Superposing the Hopper capillary rate and the Lee–Radok load rate is my heuristic. The two flows act on different neck shapes (cusped Hopper neck vs Hertzian flat), and I found no solution or experiment that tests the combination.

## 3. Impact on landing, and the compressive load from a coiling thread

### Takeaway
Landing has no inertial effect. The Weber number is 0.009, the Reynolds number 10⁻⁵ to 10⁻⁶, the Ohnesorge number 10⁴ to 10⁵, and the momentum flux is about 2×10⁻⁷ N. The thread is laid down like a rope rather than striking the bed. What matters is the quasi-static normal line load the thread transmits: its weight (0.076·Γ) plus the compressive or bending force of the coil. A viscous-coiling estimate puts that at f ~ 0.02–0.06 N/m (~Γ) at η = 10³. Such a load roughly triples the early contact width compared with capillarity alone.

### Cited Findings
- In the coalescence analysis, the purely viscous Stokes solution holds once the Ohnesorge number is large relative to a function that grows as the neck shrinks (Paulsen et al.'s criterion). If viscosity is extremely large, the inertial range "may be below atomic scales, and so coalescence will start in the Stokes … regime". — [Paulsen, arXiv:1308.5720](https://arxiv.org/abs/1308.5720)
- In CFD of strand deposition, the force exerted on the substrate (the "printing force") falls linearly with the substrate-to-extrusion velocity ratio at fixed gap. That result is for gaps where the nozzle still confines the strand. — [Serdeczny et al., euspen 2018](https://www.euspen.eu/knowledge-base/ICE18344.pdf); [Comminal et al., Addit. Manuf. 20, 68 (2018)](https://orbit.dtu.dk/en/publications/numerical-modeling-of-the-strand-deposition-flow-in-extrusion-bas/) (abstract via search summary)

### Inferences
- **Groups at v = 30 mm/s (derived).**
  - We = ρv²R/Γ = 0.0089.
  - Re = ρvR/η = 8.9×10⁻⁶ (η = 10³) and 8.9×10⁻⁷ (10⁴).
  - Oh = η/√(ρΓR) = 1.06×10⁴ and 1.06×10⁵. With Oh this large, Paulsen's criterion puts the Stokes regime down to necks of order 10⁻⁸·R; the log factor is uncertain.
  - Momentum flux ρπR²v² = 2.1×10⁻⁷ N. Over a ~1 mm laying length that is about 2×10⁻⁴ N/m, ≈ 0.007·Γ.
  - Conclusion: impact flattening is negligible.
- **Why "Ca = ηv/Γ = 1000" does not mean impact flattening (derived).** If the thread were driven normally into the bed at 30 mm/s, the viscous stress ηv/R (1.2×10⁵ Pa) would dwarf the Laplace pressure Γ/R (120 Pa). But a coiling or laid rope meets the bed tangentially, and the contact point is stationary in the bed frame (no-slip). So there is essentially no normal approach velocity at contact. This is an inference from rope-laying kinematics; I did not find a source on the cross-section at the touchdown point.
- **Coil compressive load (derived scale).** A viscous rod resists bending with moment M ≈ 3ηI·κ̇, where I = πR⁴/4 = 3.07×10⁻¹⁵ m⁴. In viscous coiling with coil radius ~H and rate ~U/H, the force is F ~ 3ηIU/H³ ≈ 8×10⁻⁵ N at η = 10³, U = 30 mm/s, H = 1.5 mm. Spread over a contact length of ~H, that is f ~ 0.05 N/m (≈ 2Γ), or ~0.5 N/m at η = 10⁴. The free thread's weight (ρgπR²H ≈ 3×10⁻⁹ N) is negligible by comparison. These are order-of-magnitude estimates; the rod simulator's own per-vertex normal contact force is the better input.
- **Load-driven flattening is nearly independent of viscosity when f ∝ η (derived).** The Lee–Radok term da/dt = fR/(2πηa) depends on f/η. A stiffer (more viscous) thread pushes harder but flows more slowly, and the two cancel to first order.
- **Effect of load on contact width (derived, reduced model of section 6, isothermal, η = 10³).** a at 10 ms / 0.1 s / 1 s:
  - f = 0: 0.82 / 6.2 / 43 µm.
  - f = weight: 1.9 / 8.6 / 48 µm.
  - f = Γ = 0.03 N/m: 5.3 / 18.8 / 74 µm.
  - f = 0.1 N/m: 9.3 / 31 / 109 µm.

### Gaps
- I found no study of liquid-rope coiling that reports the normal force, or the cross-section deformation, at the thread–plate contact. Ribe-type coiling models were not retrieved.

## 4. Elastic and viscoelastic effects: JKR adhesive contact of the rubbery thread, recovery, die swell, and freezing of the contact width

### Takeaway
Once rubbery (G ≈ 4 MPa), a TPU cylinder sticking to a rigid bed has a zero-load JKR half-width a₀ = (32WR²/(πE*))^{1/3} ≈ 12–15 µm (a₀/R ≈ 0.05) for W = 0.04–0.08 J/m². The melt-stage contact is frozen by the Arrhenius rise in viscosity (E_a ≈ 144 kJ/mol) within an effective "hot time" of about 0.09·t_cool. That frozen half-width is 0.3–45 µm, depending on η₀ and the cooling time, and up to ~70 µm under a load of coil scale (f ≈ Γ). Both mechanisms land in the same range, so a practical final value is a_final ≈ max(a_frozen, a_JKR) ≈ 5–50 µm. The contact width 2a is then ≈ 2–20% of the thread diameter.

### Cited Findings
- **Cylinder-on-flat JKR** (Barquins 1988; Chaudhury, Weaver, Hui & Kramer 1996).
  - Normal stress in the contact strip: σ(x) = (1/π)(a² − x²)^{−½}·[F − F₀(1 − 2x²/a²)]·…, with F₀ = πE*a²/(4R), 1/E* = (1−ν₁²)/E₁ + (1−ν₂²)/E₂, F = P/(2l) the load per unit length.
  - Stress-intensity factor K_I = (F₀ − F)/(πa)^{½}, energy release rate 𝒢 = K_I²/(2E*).
  - Setting 𝒢 = W gives F = πE*a²/(4R) − (2πE*aW)^{½} (Eq. 7).
  - Pull-off force P_min = 3.16·(KW²R)^{1/3}·l with K = 4E*/3 (Eq. 10). The pull-off force scales as the 1/3 power of the modulus.
  - The contact width at separation (fixed load) is 0.39·a₀, against 0.63·a₀ for a sphere.
  - Measured on PDMS cylinders: W ≈ 40 (loading) and 50 (unloading) mJ/m²; contact width 0.04 cm in a typical test.
  - The π factors were lost in text extraction. I restored them; the restored form reproduces the paper's 3.16 coefficient exactly (derived check).
  - — [Chaudhury et al., J. Appl. Phys. 80, 30 (1996)](https://www.lehigh.edu/~mkc4/our%20papers/Chaudhury_cylinder_JAP.pdf)
- **Liu, Jagota and Hui (2015)** extended the rigid-cylinder/incompressible-half-space adhesive contact to include surface tension. It reduces to JKR when the elastocapillary parameter is small. — [RSC Soft Matter author version](https://pubs.rsc.org/en/content/getauthorversionpdf/C5SM00008D) (search summary)
- **Viscoelastic polymer sintering starts as adhesive contact.** In "The role of viscoelastic adhesive contact in the sintering of polymeric particles" (J. Colloid Interface Sci. 237, 267–282, 2001; usually attributed to Lin, Hui & Jagota, though the listing did not show authors), contact growth between viscoelastic spheres driven by adhesion dominates early sintering. Viscous sintering driven by surface tension follows. In their deformation map for a Maxwell material, coalescence is driven by adhesive intersurface forces only when R ≤ 20·δ_c, with δ_c the Dugdale–Barenblatt characteristic separation. — [NCKU research output record](https://researchoutput.ncku.edu.tw/en/publications/the-role-of-viscoelastic-adhesive-contact-in-the-sintering-of-pol/) (search summary)
- **Melt elasticity slowed the sintering** of polypropylene-copolymer particle pairs below Newtonian predictions; a convected-Maxwell model reproduced the slowdown. A later study (Scribben et al.) reported that a longer relaxation time can instead accelerate sintering under fully transient conditions. These conflict, and the sign of the elastic effect is unsettled. — [Bellehumeur, Kontopoulou & Vlachopoulos, Rheol. Acta 37, 270 (1998)](https://www.doi.org/10.1007/S003970050114) (search summary)
- **TPU flow activation energy**: about 144 kJ/mol "true", 186 kJ/mol in a batch mixer, 328 kJ/mol apparent (with degradation). Hard-segment re-formation on cooling adds a much steeper rise. — [Lu, Hernández-Hernández & Macosko, Polymer 44, 3309 (2003)](https://doi.org/10.1016/s0032-3861(03)00223-4), as summarised in `research_notes/Strand weld strength vs temperature/tpu_bonding.md`
- **Lumped convective cooling time** of a 0.25 mm-radius TPU strand: 12.8 s at h = 20 W/m²K and 2.6 s at 100 W/m²K. Contact conduction shortens it. — `research_notes/Strand weld strength vs temperature/interface_temperature.md` (derived there from [Covestro data](https://solutions.covestro.com/en/highlights/articles/theme/product-technology/thermal-properties-tpu))

### Inferences
- **JKR numbers for the rubbery thread (derived).** E* = 4G for an incompressible thread on a rigid bed. Zero-load a₀ = (32WR²/(πE*))^{1/3}; pull-off width a_po = (2WR²/(πE*))^{1/3} = 0.397·a₀; pull-off line load |F_min| = 1.743·(E*W²R)^{1/3}.

  | G | W (J/m²) | a₀ (µm) | a₀/R | a_po (µm) | pull-off line load (N/m) |
  |---|---|---|---|---|---|
  | 4 MPa (rubber) | 0.04 / 0.06 / 0.08 | 11.7 / 13.4 / 14.7 | 0.047–0.059 | 4.6–5.8 | 3.2 / 4.2 / 5.1 |
  | 1 MPa (hypothetical melt plateau) | 0.04–0.08 | 18.5–23.4 | 0.07–0.09 | 7.4–9.3 | 2.0–3.2 |
  | 0.1 MPa | 0.04–0.08 | 40–50 | 0.16–0.20 | 16–20 | 0.9–1.5 |

  The weight (2.3×10⁻³ N/m) changes a₀ by less than 0.1%, and pull-off is about 1500–2000× the weight per length. W for TPU on a bed was assumed as Γ(1 + cosθ_e) ≈ 0.04–0.08 J/m²; it was not measured.
- **The elastic–viscous correspondence fails for the adhesive neck (derived).** Plugging E* → 4η/t into JKR with W = 2Γ gives a ≈ 98 µm at t = 0.1 s, η = 10³. That is 15× the exact Hopper value (6.3 µm). Lee–Radok excludes adhesion, and the flow at an adhesive neck is singular, so do not model melt spreading as "JKR with a time-dependent modulus". Use Hopper for the capillary part and Lee–Radok only for the external-load part.
- **Freeze-in of the contact width (derived).** Take η(T) = η₀·exp[(E_a/R_g)(1/T − 1/T₀)] with E_a = 144 kJ/mol and T₀ = 210 °C, and a thread cooling as T = T∞ + (T₀ − T∞)·e^{−t/t_c}. For small t the viscosity rises as exp(t/t_eff), with t_eff = t_c·T₀²·R_g/(E_a(T₀ − T∞)) ≈ 0.09·t_c for T∞ = 60 °C. On this Arrhenius law the spreading rate is 10× slower by 181 °C and 100× slower by 155 °C. Integrating the reduced model of section 6 to completion gives the frozen half-width a_frozen in µm (columns are f = 0 / f = weight / f = Γ):

  | η₀ at 210 °C | T∞ | t_c = 0.3 s | t_c = 1 s | t_c = 3 s | t_c = 10 s |
  |---|---|---|---|---|---|
  | 10³ | 60 °C | 2.1 / 3.7 / 9.6 | 6.1 / 8.4 / 18.5 | 15.4 / 18.6 / 34.8 | 41.5 / 45.9 / 71.8 |
  | 10⁴ | 60 °C | 0.27 / 0.90 / 2.8 | 0.79 / 1.8 / 5.2 | 2.1 / 3.7 / 9.4 | 6.0 / 8.3 / 18.3 |
  | 10³ | 140 °C (warm pile) | — | — | 35 / 39 / 63 | — |
  | 10⁴ | 140 °C (warm pile) | — | — | 5.0 / 7.2 / 16.2 | — |

  Hard-segment ordering would make η rise faster than Arrhenius, so these are upper bounds for a given t_c.
- **Final state (derived).** If the melt has flattened a strip and then solidified, the rubber's stress-free shape already contains that flat, so it does not peel back to a₀. If a_frozen < a₀, adhesion pulls the rubber into a JKR contact of about a₀. A practical rule: a_final ≈ max(a_frozen, a₀_JKR(G_rubber, W)). Under thermal-contraction stress or applied pull, peeling starts once the energy release rate exceeds W.
- **Early elastic adhesive stage (derived, uncertain).** With R = 250 µm ≫ 20·δ_c (δ_c of order nm), Lin et al.'s map puts the landed thread in the regime where adhesive contact is only a short initial transient and surface-tension viscous flow then dominates. If the melt had a plateau modulus G_N ~ 1 MPa and a terminal time λ ≈ η₀/G_N ~ 1–10 ms, an elastic adhesive contact of up to ~20 µm would be an upper bound for the first λ. How much of it forms depends on crack-healing kinetics I could not quantify.
- **Elastic recovery.** After the coil load is removed, the Lee–Radok component of the contact is not recovered once the melt has relaxed (t > λ), because it was viscous flow. Only the elastic part, Hertzian under f with E* = 4G_N, a few µm at most, would spring back.
- **Die swell (derived).** Die swell does not change the analysis except through the landed radius. A swell ratio B rescales R → BR, so t_cap ∝ BR and a₀ ∝ (BR)^{2/3}.

### Gaps
- I found no measured W, contact angle, plateau modulus, relaxation spectrum or die-swell ratio for NinjaFlex or any 85A TPU melt. The rheology gap is also recorded in `tpu_bonding.md`.
- I did not find the full Lin–Hui–Jagota deformation map, so the length of the elastic adhesive transient for a melt with η₀ ~ 10³–10⁴ Pa·s is unquantified.
- No experiment measured contact width against time during cooling for any polymer thread on a bed.

## 5. Bead-shape modelling in FFF and free-form extrusion: CFD of strand deposition, and large stand-off or low speed ratio

### Takeaway
FFF deposition CFD treats the nozzle-confined regime: gap g ≤ nozzle diameter D, with isothermal creeping Newtonian or power-law flow. It finds the cross-section goes from "nearly cylindrical" at large gap and fast printing to a rounded cuboid at small gap and slow printing. At g/D = 3 the nozzle never touches the thread, so these models do not apply. Their trend supports landing with a round cross-section, with any flattening coming from slow capillary, adhesive and load-driven flow afterwards. I found no experiment of contact width against stand-off.

### Cited Findings
- **Comminal, Serdeczny, Pedersen & Spangenberg (2018).** Isothermal, creeping, Newtonian deposition flow. The gap and the substrate-to-nozzle velocity ratio are the two controlling parameters, quantified "for the first time". The strand cross-section ranges from nearly cylindrical (fast printing, large gap) to a flat cuboid with rounded edges (slow printing, small gap). Printing force falls linearly with velocity ratio at constant gap. — [Comminal et al., Addit. Manuf. 20, 68–76 (2018), DTU Orbit record](https://orbit.dtu.dk/en/publications/numerical-modeling-of-the-strand-deposition-flow-in-extrusion-bas/) (abstract via search summary; page returned 403)
- **Serdeczny, Comminal, Pedersen & Spangenberg (euspen 2018).**
  - Method: ANSYS Fluent, coupled VOF/level-set; isothermal, incompressible, no-slip on nozzle and substrate; steady state after 2.5 s simulated. Surface tension is not mentioned among the model inputs.
  - Inputs: D = 1 mm; g ∈ {0.4, 0.6, 0.8, 1.0} mm (g/D ≤ 1); U = 20 mm/s; V ∈ {10, 15, 20} mm/s; power-law K = 200–3000 Pa·sⁿ, n = 0.2–1.0; ρ = 800 kg/m³.
  - Shear thinning had a "negligible impact on the shape of the strand cross-section"; it changed only the magnitude of the printing force.
  - Their figure shows g/D = 1, V/U = 1 and 0.5 cases.
  - — [Serdeczny et al., euspen ICE18344](https://www.euspen.eu/knowledge-base/ICE18344.pdf)
- A 2026 review notes such CFD-type models are usually limited to basic bead parameters (height and width) rather than full shape. — [Progress in Additive Manufacturing (2026)](https://link.springer.com/article/10.1007/s40964-026-01670-3) (search summary)

### Inferences
- The CFD neglects both surface tension and cooling (isothermal), and runs for only seconds of simulated time. So it cannot capture the slow post-deposition capillary or adhesive spreading in sections 1 and 4, which runs on the 8–80 s capillary time and is cut off by cooling within ~0.1–1 s.
- With g/D = 3 and the nozzle out of contact, the shape is set entirely by these reduced mechanisms. A round rod with a small contact strip (a/R ≲ 0.2) is consistent with the CFD's large-gap limit.

### Gaps
- I did not retrieve Xia et al.'s front-tracking FFF simulations with cooling, nor any free-form-extrusion study of contact width against stand-off. No experiment measuring contact width against stand-off or speed ratio was found.

## 6. A reduced per-vertex model for a rod simulator, with worked numbers

### Takeaway
Keep the round, fixed-radius rod. Give each bed-contacting vertex a contact half-width a(t) that obeys

**da/dt = (Γ/(π·η(T)))·ln(7.1R/a)·[1 − a²/a_eq(θ_e)²] + f_n·R/(2π·η(T)·a)**

The first term is Hopper's capillary rate (exact to ±3% for θ_e = 90° when a_eq = √2·R). The second is the Lee–Radok viscous-Hertz rate under the vertex's normal line load f_n. Lower the centreline by Δz = 0.25·a²/R, which is sub-micron to a few µm here. Use 2a·ℓ_seg as the contact area for adhesion, and freeze a when η(T) has risen ~100×. Then floor it at the JKR rubber width.

### Cited Findings
- The early-time spreading law is independent of wettability, and contact-line dissipation is unimportant early. This is the basis for using Hopper's rate at any θ_e. — [Eddi et al. 2013](https://ar5iv.arxiv.org/html/1209.6150)
- Hopper's exact relations used to calibrate the capillary term: [Paulsen, arXiv:1308.5720](https://arxiv.org/abs/1308.5720)
- Lee–Radok's correspondence holds only for monotonically growing, non-adhesive contact. — [Lee & Radok 1960](https://cir.nii.ac.jp/crid/1362262944536588672)
- JKR cylinder relations: [Chaudhury et al. 1996](https://www.lehigh.edu/~mkc4/our%20papers/Chaudhury_cylinder_JAP.pdf)

### Inferences
- **Model specification (derived; my synthesis).**
  1. **State per vertex.** Contact half-width a_i, a frozen flag, and a running cooling or viscosity history from the existing thermal model.
  2. **Initialisation.** On first contact set a = a_init ≈ 0.1–1 µm. The solution is insensitive to a_init because the log term is integrable. An optional upper bound for a hot elastic melt is a_JKR(G_N, W).
  3. **Growth law.** As above, with η(T) = η₀·exp[(E_a/R_g)(1/T − 1/T₀)] and E_a ≈ 144 kJ/mol until NinjaFlex data exist.
     - a_eq(θ_e) = R·sinθ_e·√[π/(θ_e − sinθ_e·cosθ_e)].
     - f_n = normal contact force at the vertex divided by its Voronoi length (N/m). Use f_n ≥ 0; set f_n = 0 under tension.
     - For a/a_eq ≳ 0.8 on a no-slip bed, the capillary term overestimates. Multiply it by a contact-line factor, or cap it with Cox–Voinov U ≈ Γ(θ³ − θ_e³)/(9ηℓ). In practice the thread never gets there in the melt.
  4. **Monotonic contact.** Make da/dt ≥ 0. Do not let a fall while hot (Lee–Radok validity, and a wetted strip does not dewet on these time scales).
  5. **Freeze.** Stop growth when η/η₀ > ~10²–10³ (T ≲ 150–155 °C on the Arrhenius law), or when the hard-segment set point of the thermal model is crossed. After freezing, set a = max(a, a₀_JKR(G_rubber ≈ 4 MPa, W)), about 12–15 µm.
  6. **Geometry.** Lower the centreline to z_c = R − c_z·a²/R, with c_z = 0.25 for a/R ≤ 0.5. The exact Hopper coefficient falls from 0.25 to 0.20 at full spreading (0.244 at a/R = 0.49, 0.227 at 0.95). A flat-cut circle (a truncated cylinder of conserved area) gives c_z ≈ 0.48 at small a, which overstates the drop by 2× because the real neck is cusp-shaped, not a flat cut. The crown height drops by the same amount: h_top = 2R − 0.25·a²/R. For a/R ≤ 0.2 the drop is ≤ 0.01R (≤ 2.5 µm), which is negligible for collision geometry. The rod can keep its circular collider.
  7. **Contact area.**
     - Adhesion and weld: area A_c = 2a·ℓ_seg. The pull-off line load in the rubbery state is ≈ 1.743·(E*W²R)^{1/3} ≈ 3–5 N/m when the contact is at a₀. For a frozen strip wider than a₀, scale with the strip width; I found no formula for a pre-flattened strip.
     - Heat transfer: the air wedge beside the strip (gap ≈ x²/2R) conducts comparably to or more than the strip itself. Integrating k_air/(δ + x²/2R) gives a conductance per unit length of ~πk_air·√(2R/δ) ≈ 2 W/mK for δ ~ 1 µm roughness. That exceeds the thread's internal conduction, ~πk_TPU/ln(4R/a) ≈ 0.1–0.2 W/mK, which therefore limits bed cooling. Thermal contact depends only logarithmically on a, so do not tie thermal conductance linearly to 2a. This is derived and order-of-magnitude.
- **Worked numbers for R = 0.25 mm (derived; isothermal; θ_e = 90°; a in µm).**

  | η (Pa·s) | load f_n | a at 10 ms | a at 0.1 s | a at 1 s | Δz_c at 1 s (µm) |
  |---|---|---|---|---|---|
  | 10³ | 0 (capillary only) | 0.82 | 6.2 | 43 | 1.9 |
  | 10³ | weight 2.3×10⁻³ N/m | 1.9 | 8.6 | 48 | 2.3 |
  | 10³ | 0.03 N/m (= Γ, coil scale) | 5.3 | 18.8 | 74 | 5.4 |
  | 10³ | 0.1 N/m | 9.3 | 31 | 109 | 12 |
  | 10⁴ | 0 | 0.10 | 0.82 | 6.2 | 0.04 |
  | 10⁴ | weight | 0.48 | 1.9 | 8.6 | 0.07 |
  | 10⁴ | 0.03 N/m | 1.6 | 5.3 | 18.8 | 0.35 |
  | 10⁴ | 0.1 N/m | 2.9 | 9.3 | 31 | 0.97 |

  The capillary-only rows match the exact Hopper integration (0.83 / 6.3 / 44 µm at η = 10³) to within 2%. The early asymptote a/R ≈ (τ/π)·ln(8R/a) gives 0.74 / 5.5 / 36 µm, i.e. 10–18% low.
- **Bottom line for the simulator (derived).** Over the 0.1–1 s it stays hot, the landed thread keeps a/R ≈ 0.003–0.3. The contact strip is 2a ≈ 1–100 µm wide, about 2–20% of the diameter once rubbery-state adhesion is included. The centreline drops by ≲ 2–12 µm, and the cross-section stays round apart from a small neck at the bed. A fixed-radius round rod plus a per-vertex a(t) scalar is adequate; a deformable cross-section is not needed.

### Gaps
- The θ_e-generalised factor [1 − a²/a_eq²] and the additive load term are heuristics calibrated only against Hopper (90°, free slip) and Lee–Radok (linear, non-adhesive). No polymer-melt validation was found.
- The cooling time constant t_c of a thread lying on a bed is not pinned down; the frozen width scales roughly linearly with it. The thermal model in the simulator should supply it.
- The contact angle of TPU melt on the actual bed surface, the TPU–bed work of adhesion, and NinjaFlex η₀(T) are all unmeasured. These three numbers control a_eq, a₀_JKR and the freeze time.
