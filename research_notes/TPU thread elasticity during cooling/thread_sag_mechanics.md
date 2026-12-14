# Gravity sag of soft viscoelastic 0.5 mm threads, and observations of sag in printed filaments (TPU focus)

Conventions used in all derived numbers below (labelled "derived"): thread diameter D = 0.5 mm, density rho = 1200 kg/m^3 (so rho*g = 11,772 N/m^3), weight per length w = rho*g*pi*D^2/4 = 2.31e-3 N/m, I = pi*D^4/64 = 3.07e-15 m^4, so w/I = 16*rho*g/D^2. Incompressible: E = 3G; Trouton (extensional) viscosity 3*eta. SS = simply supported span, CC = span clamped at both ends, CL = cantilever (overhang), deflection at the tip. Calculations were done with a short Python script (not part of the repo). "Assumed" marks an input I did not source.

## 1. Theory: when does a 0.5 mm thread sag over 1-10 mm spans or overhangs in 0.1-10 s (elastic, viscous, viscoelastic with a growing modulus)?

### Takeaway
Sag goes as rho*g*L^4/(G*D^2) for an elastic thread and as rho*g*L^4*t/(eta*D^2) for a viscous one, so it depends very steeply on span. To keep sag at or below 0.1 D, an elastic thread needs about 5 kPa for a 3 mm simply supported span and about 400 kPa for a 5 mm overhang. A viscous thread needs eta >= (that G) x (time in s). For a thread that stiffens after landing, the sag is set mainly by the integrated fluidity J = integral of dt/eta over the first few tenths of a second, and that sag stays locked in. For the simulated viscosity history (700 Pa s rising 100x per second), J = 3.1e-4 Pa^-1. That is equivalent to an elastic thread of only about 3 kPa, well below the 1e4-6e4 Pa used in the 4-6 mm elastogravity estimate.

### Cited Findings
- A spanning filament is modelled for small deflections as a simply supported beam with weight per length w = rho*A*g and bending stiffness EI. The maximum mid-span deflection is delta_max = 5wL^4/(384EI). Before yielding, the filament sags elastically, and this initial recoverable sag is governed by the storage modulus G'. If self-weight stresses exceed the yield stress, the material flows until the stresses fall to the yield stress. — [Sauret, Ray & Compton 2025, Annu. Rev. Fluid Mech. (DIW review)](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)
- The same review gives a yield-stress critical span by balancing gravity against yield resistance: "tau_Y ~ rho g A Lc^2/(8I) = 2 rho g Lc^2/d^2", so Lc ~ [tau_Y d^2/(2 rho g)]^(1/2). As printed this is dimensionally inconsistent (see Inferences). Stronger, thicker filaments support longer spans; heavy or weak filaments collapse at shorter spans. — [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)
- Kamrin & Mahadevan derived a slender-body theory for thin filaments of arbitrary rheology under large combined stretching and bending. They tested it on "soft catenaries" made of a Maxwell fluid and of an elastic yield-stress fluid. — [Kamrin & Mahadevan, J. Fluid Mech. 691:165-177 (online 2011)](https://doi.org/10.1017/jfm.2011.466). The DIW review summarises their result: a yield-stress filament sags over time and then stops once the stress falls to the yield stress, and the model does not include the initial elastic sag. — [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)
- Viscous catenary (Newtonian thread clamped at both ends): "At short times, the shape is dominated by bending deformations. At intermediate times, the effects of stretching become dominant everywhere except near the clamping boundaries where bending boundary layers persist. Finally, the filament breaks off in finite time via strain localization and pinch-off." — [Teichman & Mahadevan 2003, J. Fluid Mech. 478:71-80](https://doi.org/10.1017/s0022112002003038)
- A simplified treatment finds "a single characteristic time t_d". For t << t_d the distortion is weak; later "the stretching is strong, and the stretched length diverges at a time ~t_d". The formula for t_d was not visible in the accessible abstract. — [Brochard-Wyart & de Gennes 2007, EPL 80:36001](https://doi.org/10.1209/0295-5075/80/36001)
- Stroboscopic experiments on high-viscosity ropes hanging between two points show that, depending on initial thickness and profile, filaments evolve into a quasi-catenary or into more complex shapes. An energy-based theory describes the catenary-like regime "reasonably, except for a scaling in the time scale". — [Koulakis, Mitescu, Brochard-Wyart, de Gennes & Guyon 2008, J. Fluid Mech. 609:87-110](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/viscous-catenary-revisited-experiments-and-theory/62FA17409CBF370F99B7A08D605D81C2). A transition between the two types of evolution is controlled by a "catenary number" that depends on viscosity, filament radius and length. The experiments varied kinematic viscosity over two orders of magnitude, radius over one order and length by a factor of 3. — [Zylstra & Mitescu 2009, EPL 87:26003](https://doi.org/10.1209/0295-5075/87/26003)
- Aging (solidifying) materials: "aging may be modeled as a growth of the volume fraction of load-bearing solidified matter ... which itself is treated as nonaging". — [Bazant & Prasannan 1989, J. Eng. Mech. 115:1691](https://doi.org/10.1061/(asce)0733-9399(1989)115:8(1691)). The earlier formulation treats the material as "a variable composite in which the volume fraction of solid grows while the material creeps under load", with the properties of solidified matter time-invariant. — [Bazant 1977, J. Eng. Mech. Div.](https://doi.org/10.1061/jmcea3.0002297). Classical aging viscoelastic models are Volterra history integrals, which can be recast as aging Kelvin or Maxwell chains. — [Carol & Bazant 1993, J. Eng. Mech. 119:2252](https://doi.org/10.1061/(asce)0733-9399(1993)119:11(2252))

### Inferences
**General formulas (derived from standard beam theory with w/I = 16 rho g/D^2):**
- Elastic: delta = C * rho*g*L^4 / (G*D^2). Viscous (bending, Trouton 3*eta): d(delta)/dt = C * rho*g*L^4 / (eta*D^2). C = 5/72 = 0.069 (SS), 1/72 = 0.014 (CC), 2/3 = 0.667 (CL tip).
- Criterion delta <= eps*D: G >= (C/eps)*rho*g*L^4/D^3. For a viscous thread of constant eta over time t: eta >= (C/eps)*rho*g*L^4*t/D^3 = G_req * t. With eps = 0.05 and SS, C/eps = 1.389. This reproduces Smay's coefficient of 1.4 (Section 2).

**Required modulus (Pa) for D = 0.5 mm, rho = 1200 kg/m^3 (derived).** The viscous requirement at constant eta is the same number in Pa s per second of loading (for example x10 for 10 s, x0.1 for 0.1 s).

| L (mm) | SS, sag <= 0.1D | CC, sag <= 0.1D | CL, droop <= 0.1D | SS, sag = 1D (clearly visible) | CL, droop = 1D |
|---|---|---|---|---|---|
| 1 | 65 | 13 | 630 | 6.5 | 63 |
| 2 | 1.0e3 | 210 | 1.0e4 | 105 | 1.0e3 |
| 3 | 5.3e3 | 1.1e3 | 5.1e4 | 530 | 5.1e3 |
| 4 | 1.7e4 | 3.4e3 | 1.6e5 | 1.7e3 | 1.6e4 |
| 5 | 4.1e4 | 8.2e3 | 3.9e5 | 4.1e3 | 3.9e4 |
| 6 | 8.5e4 | 1.7e4 | 8.1e5 | 8.5e3 | 8.1e4 |
| 8 | 2.7e5 | 5.4e4 | 2.6e6 | 2.7e4 | 2.6e5 |
| 10 | 6.5e5 | 1.3e5 | 6.3e6 | 6.5e4 | 6.3e5 |

(The "1D" columns are beyond small-deflection theory for pinned spans; read them as order-of-magnitude values.)

**Elastogravity length, and what "holding up" it means (derived).** l_eg = (EI/w)^(1/3) = (3*G*D^2/(16*rho*g))^(1/3).
- l_eg values: 1.6 mm at G = 1 kPa, 2.3 mm at 3 kPa, 3.4 mm at 10 kPa, 4.9 mm at 30 kPa, 6.2 mm at 60 kPa, 7.4 mm at 100 kPa, 16 mm at 1 MPa.
- A cantilever of length l_eg droops by l_eg/8 at the tip, with a tip slope of 1/6 rad (about 9.5 degrees). For the simulated l_eg of 3.4-6.2 mm that is 0.43-0.78 mm (0.9-1.6 D), which is visibly floppy. So "can hold up 4-6 mm" holds only for spans supported at both ends.
- Longest spans that keep sag <= 0.1 D: SS 3.5 mm at 10 kPa and 5.5 mm at 60 kPa; cantilevers only 2.0 mm and 3.1 mm.

**Stresses are tiny (derived).** Peak bending stress is rho*g*L^2/D for SS: 24 Pa at 1 mm, 0.21 kPa at 3 mm, 0.59 kPa at 5 mm, 2.4 kPa at 10 mm. A cantilever sees 4x these values.
- So sag of a TPU melt is a linear-viscoelastic, zero-shear-viscosity problem; shear thinning is irrelevant.
- A dimensionally consistent version of the review's yield-stress span uses sigma_max = M(d/2)/I = rho*g*L^2/d (SS). That gives Lc ~ (tau_y*D/(rho*g))^(1/2): 0.65 mm at tau_y = 10 Pa, 2.1 mm at 100 Pa, 6.5 mm at 1 kPa (halve these for a cantilever).
- A molten TPU has no yield stress, so this criterion matters only if the cooling thread develops a gel-like network.

**Bending versus stretching (derived).** For a span whose ends are pinned (welded or stuck), membrane stretching adds to the bending resistance. The ratio of stretching to bending load is about 4.4*(delta/D)^2, so stretching takes over once delta exceeds about 0.5 D. This is consistent with the bending-then-stretching sequence of Teichman & Mahadevan.
- In the stretching regime (shallow catenary with Trouton viscosity, ignoring thinning): delta/L = (3*rho*g*L*J/128)^(1/3), where J = integral of dt/eta.
- At constant eta: delta/L = (t/tau_s)^(1/3), with tau_s = 128*eta/(3*rho*g*L), about 43*eta/(rho*g*L). This is independent of D.
- Example: eta = 1e4 Pa s, L = 5 mm gives delta of about 0.26 mm at 1 s and 0.55 mm at 10 s. The sag is slow but keeps growing, which is a natural "keeps sagging" signature.
- The published rigorous versions (Teichman & Mahadevan; Brochard-Wyart & de Gennes) were not accessible, so this prefactor is mine.

**Viscosity that changes with time (derived).** Replace t/eta by J(t) = integral of dt/eta.
- For eta = eta0*exp(t/tau), J(infinity) = tau/eta0.
- Simulated history (eta0 = 700 Pa s, x100 per second, tau = 0.217 s): J = 3.1e-4 Pa^-1. That is the same as 0.22 s at 700 Pa s, and the same sag as an elastic thread with G_eff = 1/J of about 3.2 kPa (l_eg of about 2.3 mm).
- Resulting locked-in sag for a segment unsupported from the moment it lands:
  - SS spans: 1 um at 1 mm, 16 um at 2 mm, 82 um at 3 mm, 260 um at 4 mm. At 5 mm it is 634 um from bending alone, or at most about 377 um if the ends are pinned and stretching limits it.
  - Cantilevers: 10 um at 1 mm, 156 um at 2 mm, about 0.8 mm at 3 mm (large deflection, so linear theory overestimates).
- If eta rises only 10x per second, J doubles to 6.2e-4 Pa^-1 and the bending sags double.
- Segments that only become unsupported later (for example when a later loop leans out) see a much smaller J.

**Locked-in sag and a check for the simulator (inference).** In solidification-type (rate-form) laws, load-bearing material is added while the thread is already deformed. Sag accumulated during the soft phase is therefore not recovered when the modulus later rises. In a Maxwell element with a growing spring (d(sigma)/dt = G(t)*d(eps_el)/dt), constant load gives no further elastic strain as G grows.
- A secant law sigma = G(t)*eps, measured from the as-laid rest shape, would make an already-sagged thread spring back as G rises from 1e4 to 6e4 Pa. That is unphysical.
- Worth checking in the simulator: does a sagged segment rise again between 1 s and 2 s?

**Curved loops (inference).** Out-of-plane load on a curved arc also twists it. GJ/EI = 1/(1+nu) = 2/3 for an incompressible material, so a loop arc is floppier than a straight beam of the same chord. Treat the straight-beam numbers above as lower bounds on sag.

### Gaps
- I could not access the full texts of Teichman & Mahadevan (2003), Brochard-Wyart & de Gennes (2007) or Koulakis et al. (2008), so no published formula or prefactor for t_d is given here. The stretching-regime formula above is my shallow-catenary estimate.
- I found no published analysis of gravity sag of a thread whose modulus and viscosity rise with time after deposition, other than the purely viscous temperature-dependent PLA bridge model in Section 3. The J-integral and "locked-in sag" treatment is my own derivation, supported only indirectly by aging-material theory.
- I found no closed-form treatment of out-of-plane sag of a loop resting on discrete contacts; that geometry is best checked numerically in the simulator itself.

## 2. Direct-ink writing: the Smay-Cesarano-Lewis sag criterion and later refinements

### Takeaway
The Smay et al. (2002) criterion is G' >= 1.4*rho_eff*g*(L/D)^4*D. It is a simply supported elastic beam with E = 3G' and sag limited to 5% of D, and my derivation reproduces the 1.4 exactly. For a 0.5 mm, 1200 kg/m^3 thread it requires about 0.13 kPa (1 mm span), 10.6 kPa (3 mm), 82 kPa (5 mm) and 1.3 MPa (10 mm). Later DIW work adds yield stress (no permanent flow), extensibility (no pinch-off) and time (yield-stress filaments sag and then stop). These assume a gel-like ink with an immediate modulus, which a freshly landed TPU melt does not have.

### Cited Findings
- Smay, Cesarano & Lewis assembled periodic structures from concentrated colloidal gels "with tailored viscoelastic properties ... designed to form self-supporting features", with spanning features of about 100 um to 1 mm. — [Smay, Cesarano & Lewis 2002, Langmuir (DOI 10.1021/la0257135)](https://doi.org/10.1021/la0257135)
- In Smay's thesis, the deflection of as-deposited spanning elements was measured by laser profilometry. The gels showed pH-dependent viscoelastic properties and Herschel-Bulkley flow. — [Smay 2002 PhD thesis, Univ. Illinois (IDEALS)](https://www.ideals.illinois.edu/items/83998). The Lewis group's summary says the deflection of spanning elements was used to probe the relation between gel strength, deposition speed and nozzle shear-rate profiles. — [Lewis group summary page](https://lewisgroup.seas.harvard.edu/resource/may-2002-colloidal-inks-directed-assembly-3-d-periodic-structures)
- The criterion as quoted by a later paper: "According to Smay et al. (2002), the ink elasticity required to resist deformation within 5% of filament diameter is given by G' >= 1.4 rho_eff g (L/d_filament)^4 d_filament". Here rho_eff = rho_ink (specific gravity 1.33 for their ink), L is the center-to-center span and d_filament the filament diameter. For d of about 1000 um they state that "Smay's criterion suggests a minimum G' of 1~1.5 MPa required to span across 2.8 mm", that their ink's G' was "under 0.001 MPa", and that it nevertheless spanned 2.8 mm without supports. — [Supplementary file, brushite-platelet ink paper, AccScience Publishing (2023)](https://api-journal.accscience.com/uploads/file/asp/20230418170958c654b4905.pdf)
- Gap-spanning DIW filaments "inevitably sag under gravitational forces, adopting catenary shapes that may contact underlying layers or rupture (Smay et al. 2002, Ribeiro et al. 2017)". Sag increases with span length and decreases with yield stress, while the elastic modulus "provides the initial resistance to sagging". — [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)
- According to the review, Therriault et al. (2007) introduced a filament collapse test that measures mid-span deflection. Inks with higher solid content, and so higher yield stress and G', gave much smaller sag angles, while low-viscosity formulations collapsed readily. Inks with too little yield stress either sag until they touch the substrate or break mid-span. Saengow et al. (2025) showed that good gap spanning needs both enough yield stress and high extensibility to tolerate stretching without pinch-off. — [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)
- Therriault et al. measured the shear storage and loss moduli and the complex viscosity of a two-phase fugitive organic ink versus temperature, frequency and stress amplitude, built master curves by time-temperature superposition, and report "an equilibrium shear elastic modulus" (the value was truncated in the accessible abstract). — [Therriault, White & Lewis 2007, Applied Rheology 17](https://doi.org/10.1515/arh-2007-0001)
- Ribeiro et al. list two deformations of deposited bioink filaments that compromise prints: "collapse of overhanging filaments" and fusion between adjacent filaments. They propose shape-fidelity tests for both. — [Ribeiro et al. 2017, Biofabrication 10:014102](https://doi.org/10.1088/1758-5090/aa90e2)
- Other refinements from the review:
  - High extensional viscosity helps prevent filament thinning and rupture under self-weight.
  - Surface tension "can partially counteract sagging but may simultaneously induce filament pinch-off".
  - For typical DIW filaments (0.1-1 mm) over a large enough gap, gravity generally dominates over capillarity.
  - A printability number Pi = tau_Y/(gamma/D + rho*g*L) > 1 favours self-support.

  — [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)

### Inferences
- Derivation check: an SS beam with E = 3G' and delta <= 0.05 D gives G' >= (5/72)/0.05 * rho*g*L^4/D^3 = 1.389*rho*g*L^4/D^3. So the 1.4 coefficient implies exactly these assumptions: simply supported, incompressible, elastic, 5% sag. "rho_eff" presumably means a buoyancy-corrected density (DIW is sometimes done into an oil bath). In air it is just the ink density.
- Smay criterion (5% of D) for D = 0.5 mm and rho = 1200 kg/m^3 (derived): 131 Pa at 1 mm, 2.1 kPa at 2 mm, 10.6 kPa at 3 mm, 33 kPa at 4 mm, 82 kPa at 5 mm, 170 kPa at 6 mm, 0.54 MPa at 8 mm, 1.3 MPa at 10 mm. Clamped ends need 1/5 of these values; overhangs need 9.6x more.
- The brushite example appears to contain a units slip. Their own inputs (rho_eff = 1330 kg/m^3, L = 2.8 mm, d = 1 mm) give G' of about 1.1 kPa, not 1-1.5 MPa. With G' measured below 1 kPa the ink sits close to the criterion, so their claim of "breaking" Smay's criterion should not be relied on.
- Applicability to TPU: DIW inks are yield-stress gels with an immediate G'. A landing TPU thread is a liquid on the 1 s scale (G near 0). The right analogue is the time-integrated compliance of Section 1 (J_eff), not G' at one instant. The DIW yield-stress span criteria do not apply to a melt with no yield stress.

### Gaps
- I could not read the original Smay et al. (2002) paper (paywalled) or Therriault et al. (2007) beyond the abstract. The 1.4 coefficient is confirmed by a secondary quotation plus my re-derivation. Therriault's measured sag angles and any time-resolved sag data were not obtained.
- Ribeiro et al. (2017) collapse-test numbers (deflection versus gap of 1-16 mm) were not retrieved.

## 3. Fused filament fabrication bridging and overhang data; flexible (TPU) filaments

### Takeaway
Quantitative bridge-sag data exist for PLA:
- 20 mm pellet-extruded PLA bridges sag 1.9-5.7 mm and reach 95% of their final sag within 0.32-3.55 s.
- Fan cooling is the dominant factor; higher nozzle temperature and higher flow rate increase sag, and faster printing reduces it.

For TPU I found only qualitative vendor and community statements: flexible filaments bridge poorly because they are soft, and bridging gets worse at higher nozzle temperature. I found no time-lapse or time-resolved measurement of TPU strands sagging after deposition.

### Cited Findings
- Pricci 2025 (Polytechnic University of Bari), pellet additive manufacturing, NatureWorks Ingeo 3251D PLA, 1.2 mm nozzle, single 20 mm gap. Full factorial over nozzle temperature 190/200 C, head speed 45/90 mm/s, screw speed 30/60 rpm and fan off/on. — [Pricci 2025, Polymers 17(21):2858](https://www.mdpi.com/2073-4360/17/21/2858)
  - Measured mean maximum deflection ranged from 1.93 mm (190 C, 90 mm/s, 30 rpm, fan on) to 5.69 mm (200 C, 45 mm/s, 60 rpm, fan off). Optimizing parameters reduced it by 64.91%.
  - Effects: the fan dominated. +10 C raised sag by about 0.4 mm in the worst case. Doubling head speed cut sag by about 2 mm with the fan off. A higher screw speed (more mass flow) raised sag.
  - Model: purely viscous, non-Newtonian (Cross-WLF), transient, with heat transfer. Predicted 2.04-6.27 mm, with errors of 0.5-23.7%.
  - Time to reach 95% of final deflection: 0.32-3.55 s.
  - Sagging stops once the filament cools below its "minimum flow temperature (approximately 150-160 C for PLA)".
  - Design rule: printing time should be shorter than the time to cool to the melting point.
  - The bridge itself takes 0.22-0.44 s to lay (20 mm at 90-45 mm/s, by arithmetic; the extracted text paired these numbers the other way round).
- He, Zhu, Zhang & Yang 2026 (TECOR PLA+, 0.2 mm layers, bridges 60-140 mm). — [He et al. 2026, Polymers 18(2):261](https://pmc.ncbi.nlm.nih.gov/articles/PMC12845589)
  - The single strand drooped immediately after extrusion, reached its maximum droop as the nozzle reached the far pier, then partly recovered after deposition finished. The authors attribute the recovery to tension-induced realignment while the material was still soft.
  - A strand that does not touch the plate cools quickly to ambient.
  - They fitted time-dependent cooling and modulus curves and used a fixed-fixed beam d^4y/dx^4 = w/(E(t) I).
  - They concluded that gravity's contribution is small compared with residual thermal stress for their buckling defects.
  - They cite an industry "practical limit of 10 mm for the span length" from Protolabs and Xometry design-rule posters, which the paper does not verify.
- Prusa (vendor knowledge base): "flexible filaments are not good at bridging and overhangs. A combination of thin layers and poor bridging can lead to ugly holes and protrusions." — [Prusa Knowledge Base, Flexible filaments](https://help.prusa3d.com/article/flexible-filaments_2057)
- Creality (vendor blog): "TPU / Flexible Filaments – Generally poor at bridging due to their softness." — [Creality bridging guide](https://www.creality.com/blog/3d-printing-bridging)
- Community TPU profile (MakerWorld, high-speed TPU). Unverified user testing:
  - Bridging performance is "significantly worse" at 240-250 C than at 220 C.
  - A 30 mm/s bridge speed works "slightly better" than 50 mm/s, and a 30 mm/s speed for steep overhangs works better than the 10 mm/s default.

  — [MakerWorld high-speed TPU profile](https://makerworld.com/models/476147-high-speed-tpu-printing-profile)
- A filament vendor white paper claims TPU allows bridging features to print cleanly "up to 1.5 inches unsupported". Conditions were not stated; this is a marketing claim, contradicted in spirit by the Prusa and Creality statements. — [Mantaro, Printing Techniques with Flexible TPU](https://www.mantaro.com/pdfs/Printing-Techniques-with-Flexible-TPU-.pdf)
- A vendor bridging guide (general rigid filaments) says a well-tuned printer bridges about 20 mm with no visible sag and 20-50 mm with slight sag. — [Qidi bridging guide](https://qidi3d.com/blogs/news/3d-printing-bridging-techniques-guide)

### Inferences
- Flow budget of the PLA bridges (derived; stretching-regime estimate with assumed melt density 1100 kg/m^3; ignores drawing tension). The measured 20 mm sags (delta/L = 0.097-0.28) correspond to J = integral of dt/eta of about 1.8e-4 to 4.6e-3 Pa^-1.
  - The simulated TPU history gives J of about 3.1e-4 Pa^-1, close to the best-cooled, fastest PLA case (fan on, 90 mm/s).
  - So the simulated TPU "freezes" about as fast as a fan-cooled PLA bridge, even though vendors describe TPU as worse at bridging than rigid filaments. This rough comparison favours a softer, longer-lived early phase for TPU.
- Times compared: PLA bridges finish sagging within about 0.3-3.6 s after a 0.2-0.4 s laying time. An observer who sees TPU threads "keep sagging" for several seconds is describing a material that stays above its no-flow condition longer than PLA does.
- Fully solid 85A TPU would not sag over these spans. With E of about 10 MPa (assumed, typical for 85A elastomers; not sourced here), l_eg is about 25 mm (derived). Persistent floppiness must therefore come from a long-lived melt or soft state, not from the low room-temperature modulus.
- Free spans cool more slowly than thread on the bed (derived, assumed inputs). A lumped estimate for a 0.5 mm thread in air is tau = rho*c_p*D/(4h). With c_p of about 1.9 kJ/(kg K) and h = 20-100 W/(m^2 K) (both assumed), tau is about 14-3 s.
  - Thread segments that span gaps or lean, with no conductive contact, may stay hot for seconds while bed-contact segments cool fast.
  - If the simulator cools all segments with a contact-type rate, spanning segments would stiffen too early. Cross-check with the bed-cooling notes.
- He et al.'s fitted cooling curve (T = 114.8*exp(-5.5 t) + 309.7 K) implies a time constant of about 0.18 s if t is in seconds. That is hard to reconcile with their own h = 10 W/(m^2 K), which gives about 20 s for a 0.4 mm PLA strand by the lumped formula. Treat that fit with caution.
- He et al.'s partial "recovery" of droop after deposition shows that drawing tension and orientation relaxation can lift spans. For an elastomer like TPU, elastic recoil and creep sag could compete. A real loop's sag history may be non-monotonic.

### Gaps
- No peer-reviewed measurement of TPU (or other flexible filament) bridge or overhang sag versus span, speed, fan or temperature was found. Nor were time-resolved or high-speed observations of any printed strand sagging over 0.1-10 s, other than Pricci's model-based 95%-time values and He et al.'s qualitative description.
- Two papers that may contain TPU strand-sag information were not accessible: Jones 2026 (4D Printing, "Investigating parameters to control 3D-printed extrusions at the micro-level using PLA and TPU", DOI 10.1108/4dp-06-2026-0006), on strings drawn below nozzle diameter; and Rogers et al. 2022 (ASME IAM, auxetic lattices with overhanging links, DOI 10.1115/iam2022-93965).
- Small-span (1-10 mm) bridge-sag data for PLA or ABS with 0.4 mm nozzles were not found; the PLA data above are for 20-140 mm spans.

## 4. Viscous-thread coiling and printing literature: do laid threads keep deforming or flattening after landing, and how fast?

### Takeaway
The liquid-rope-coiling and "sewing machine" literature is about pattern selection during deposition. I found no measurements of how laid threads keep deforming afterwards. Reviews state that deposited filaments spread transiently by capillarity, that Newtonian threads without a setting mechanism eventually break up, and that yield-stress inks stop spreading at a radius of order gamma/tau_Y.

For a 0.5 mm TPU thread the derived flattening timescales are:
- capillary, eta*R/gamma: about 6 s at 700 Pa s;
- gravity, eta/(rho*g*D): about 120 s at 700 Pa s.

With a viscosity rising 100x per second, a thread resting on support hardly flattens. An unsupported span is about (L/D)^4, roughly 10^4 times, more sensitive to gravity than a resting thread.

### Cited Findings
- Coiling regimes, from the DIW review:
  - Overextrusion (nozzle speed below extrusion speed, V* < 1) causes "classic viscous buckling, coiling instabilities, and material accumulation (Chiu-Webster & Lister 2006)". This parallels liquid rope coiling (Ribe et al. 2012).
  - On a moving substrate the thread forms meanders and loops (Morris et al. 2008) and "fluid-mechanical sewing machine" patterns that depend on V and H (Brun et al. 2015).
  - For a viscoelastic ink, the regime boundaries in the (H*, V*) phase diagram, and the detailed structure of the coiling instabilities, "depend on the ink's rheological properties" (Yuk & Zhao 2018).

  — [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)
- After deposition, from the same review:
  - "Even with yield stress, some transient spreading occurs right after deposition. The layer may flatten over time if the ink does not recover its structure quickly or if the yield stress is insufficient."
  - Spreading is driven by capillary pressure, which scales as gamma/h(t). Gravity dominates in large-scale DIW and surface tension at small scales.
  - "a Newtonian fluid filament without solidification mechanisms will break into droplets if the contact lines retract."
  - For yield-stress fluids, spreading stops at R_f ~ gamma/tau_Y (van der Kolk et al. 2023).
  - Thixotropic inks that rebuild stiffness slowly can show "a time-dependent slump, where layers slowly flatten as the underlying material yields".

  — [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)
- The original viscous-thread printing paper printed silicone, not TPU. — [Lipton & Lipson 2016, Sci. Rep. (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4977543)
  - Setup: Dow Corning 732, 22 gauge tip of 0.406 mm, strand diameter 0.35-0.40 mm, offset heights 3-5 mm, path speeds 10-20 mm/s.
  - It frames the patterns using Morris et al. (2008), Ribe et al. (2006) and Brun et al. (2015).
  - It reports no observations of the thread sagging, flattening or solidifying after landing.
- Elastic analogues: rods deployed onto rigid substrates form coiling patterns whose phase diagrams depend on the geometric and material properties of the rod. — [Jawed, Da, Joo, Grinspun & Reis 2014, PNAS 111:14663](https://doi.org/10.1073/pnas.1409118111). An elastic thread fed onto a moving belt shows meanders, figures of 8, "W" and double coiling below a critical belt speed (the "elastic sewing machine"). — [Habibi, Najafi & Ribe 2011, Phys. Rev. E 84:016219](https://doi.org/10.1103/physreve.84.016219)

### Inferences
- Flattening of a thread resting on a support (derived; surface tension of the TPU melt assumed about 30 mN/m):
  - Capillary time eta*R/gamma: 5.8 s at 700 Pa s, 58 s at 7e3 Pa s, 580 s at 7e4 Pa s.
  - Gravity-flattening time eta/(rho*g*D): 119 s at 700 Pa s.
  - With the simulated J = 3.1e-4 Pa^-1, the accumulated flattening strain is about gamma*J/R, roughly 0.04 (capillary), plus rho*g*D*J, roughly 0.002 (gravity).
  - A supported thread therefore keeps its round section, apart from local contact necks and welds. Visible "keeps deforming" behaviour is far more likely to be span sag than flattening.
- Ratio of sensitivities (derived): at equal viscosity, the bending sag rate of a span, rho*g*L^4/(eta*D^2), exceeds the gravity flattening rate of a resting thread, about rho*g*D/eta, by about (L/D)^4. That is 10^4 for L/D = 10.
- Coil geometry sets the spans (derived). Loops of radius 1-4 mm that partly rest on earlier loops leave unsupported chords of up to 2-8 mm and arcs of up to about 3-12 mm. That is exactly where the required stiffness in Section 1 runs from about 1 kPa to more than 1 MPa. So the simulated loop shapes are very sensitive to the early-time viscosity and modulus.
- In the elastic-coiling literature, coil shape depends on the rod's bending stiffness relative to its weight. If the simulated thread is too stiff at 1-2 s, it will lay loops that hold their shape better and lean less than real ones.

### Gaps
- I found no quantitative observation, for any viscous or viscoelastic coiling or printing experiment (silicone oil, syrup, TPU), of how long laid loops keep sagging or flattening after landing. The coiling papers were accessed only through the review or abstracts (Chiu-Webster & Lister 2006; Morris et al. 2008; Ribe et al. 2012; Brun et al. 2015; Yuk & Zhao 2018).
- The repository's "VTP experimental data" notes may hold TPU-specific VTP observations (Lipton group follow-ups such as Emery et al. 2023 and Emery & Lipton 2024); these were not re-checked here.

## 5. Synthesis: what effective modulus or viscosity, at what time after landing, fits "stays floppy and keeps sagging" for a 0.5 mm TPU thread, compared with the simulated 1e4-6e4 Pa at 1-2 s?

### Takeaway
For 2-5 mm unsupported loop segments, "keeps sagging" for several seconds needs the mean effective viscosity over about 1-5 s after landing to stay at or below about 1e4 Pa s (up to about 4e4 Pa s for a weaker criterion). "Floppy" at 1-2 s needs an effective modulus of about 1-5 kPa (l_eg of about 1.6-2.3 mm).
- That is roughly 10x softer than the simulated 1e4-6e4 Pa (l_eg 3.4-6.2 mm).
- It is 10-100x less viscous than a history that already reaches about 7e4 Pa s at 1 s and keeps rising.
- Equivalently, the integrated fluidity J must keep growing after 1 s by at least the 3.1e-4 Pa^-1 the simulated thread accumulates in its first second; otherwise sag visibly stops by about 1 s.

### Cited Findings
- Measured printed-filament sag (PLA, 20 mm bridges) finishes within 0.32-3.55 s. Fan cooling is the dominant factor, and sag stops below a no-flow temperature (about 150-160 C for PLA). — [Pricci 2025](https://www.mdpi.com/2073-4360/17/21/2858)
- Flexible filaments are reported to bridge poorly because of their softness. — [Prusa KB](https://help.prusa3d.com/article/flexible-filaments_2057); [Creality](https://www.creality.com/blog/3d-printing-bridging). TPU bridging gets worse at higher nozzle temperature (community test). — [MakerWorld](https://makerworld.com/models/476147-high-speed-tpu-printing-profile)
- Under gravity alone, viscous threads first sag by bending, then by stretching, until pinch-off. — [Teichman & Mahadevan 2003](https://doi.org/10.1017/s0022112002003038). Maxwell-fluid and yield-stress soft catenaries keep sagging over time; yield-stress ones stop when the stress falls to the yield stress. — [Kamrin & Mahadevan](https://doi.org/10.1017/jfm.2011.466); [Sauret et al. 2025](https://sauretlab.me.ucsb.edu/sites/default/files/2025_Sauret_Ray_Compton_ARFM_DIWPrinting.pdf)

### Inferences
**Criteria for "floppy" and "keeps sagging", against the simulated values (derived; D = 0.5 mm, rho = 1200 kg/m^3):**

| Quantity | 2 mm overhang (CL) | 3 mm overhang (CL) | 3 mm span (SS) | 5 mm span (SS) |
|---|---|---|---|---|
| G for droop <= 0.1 D ("stiff") | 10 kPa | 51 kPa | 5.3 kPa | 41 kPa |
| G at which droop = 1 D ("visibly floppy") | 1.0 kPa | 5.1 kPa | 0.53 kPa | 4.1 kPa |
| Elastic droop at simulated G = 1e4 Pa (1 s) | 50 um (0.1 D) | 254 um (0.5 D) | 26 um | 204 um (0.4 D) |
| Elastic droop at simulated G = 6e4 Pa (2 s) | 8 um | 42 um | 4 um | 34 um |
| Locked-in viscous sag, simulated eta(t), segment unsupported from landing | 156 um | ~0.8 mm (large deflection) | 82 um | <= 0.38 mm if ends pinned; 0.63 mm if ends can slide |
| eta that gives a continuing sag rate of 0.1 mm/s | <= 5.0e3 Pa s | <= 2.5e4 Pa s | <= 2.6e3 Pa s | <= 2.0e4 Pa s |
| eta that gives a continuing sag rate of 0.02 mm/s | <= 2.5e4 Pa s | <= 1.3e5 Pa s | <= 1.3e4 Pa s | <= 1.0e5 Pa s |

- Doubling the sag accumulated in the first second requires an added Delta J of about 3e-4 Pa^-1 over the next 1-5 s, which means a mean eta of 1.3e4 Pa s or less in that window. A 30% increase needs about 4e4 Pa s or less.
  - For pinned spans already in the stretching regime (delta proportional to J^(1/3)), doubling the sag needs 8x the J, so a mean eta of about 2e3 Pa s or less.
  - The simulated eta of about 7e4 Pa s at 1 s, still rising, gives sag rates of only 0.004-0.04 mm/s for these segments at 1 s, dropping quickly. The simulated thread is effectively frozen after about 1 s.
- For "floppy" in the elastic sense at 1-2 s, l_eg <= 2 mm needs G <= 2 kPa, compared with 1e4-6e4 Pa in the simulation.
  - Note: if the simulator applies viscous flow from the moment of landing, its own locked-in sag is already equivalent to G_eff of about 3 kPa.
  - In that case a visibly stiffer simulated thread would suggest one of two things: unsupported segments are not loaded until after the soft phase, or rising stiffness is allowed to undo sag (a secant-type law). Worth checking.
- Candidate physical reasons why real threads stay soft longer (inferences, for the coordinator to weigh against the melt-rheology and stiffening-kinetics notes):
  - (a) Spanning or leaning segments cool only by air, with tau of about 3-14 s, while bed-contact segments cool by conduction.
  - (b) TPU's no-flow condition may be reached later or at lower temperature than the simulated eta(T) implies (covered by the other researchers).
  - (c) Early sag is locked in and later creep adds to it.
  - (d) Curved arcs are floppier than straight beams because of torsion (GJ/EI = 2/3).
  - (e) Drawing tension or recoil can make sag non-monotonic (He et al. 2026), which an observer may read as "still moving".
- Suggested calibration targets (inference):
  - Reproduce two single-thread tests in the simulator and on the printer: a 2-6 mm gap between two supports, and a 1-4 mm overhang.
  - Measure delta(t) at 0.1, 0.3, 1, 3 and 10 s.
  - Compare with delta = C*rho*g*L^4*J_eff(t)/D^2 (bending regime) or delta/L = (3*rho*g*L*J_eff/128)^(1/3) (pinned, stretching regime).
  - The fitted J_eff(t) then gives the effective eta(t) directly. The observer's report is consistent with J_eff still growing at about 1e-4 Pa^-1 per second or more at 2-5 s.

### Gaps
- The "floppy, keeps sagging" observation is qualitative. No measured sag depths, spans or times are available for the real TPU prints, so the thresholds above are conditional on assumed definitions ("visible" = about 0.1-1 D; "keeps sagging" = 0.02-0.1 mm/s).
- No direct measurement of TPU strand sag versus time was found in the literature. The comparison relies on PLA data, vendor statements and beam and catenary mechanics.
- Thread temperatures in free spans and TPU's eta(T, t) and G(T, t) after cooling are outside this note's scope; they are needed to turn these mechanical thresholds into temperatures and times.
