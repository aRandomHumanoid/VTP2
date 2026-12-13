# Interface (contact) temperature between a newly deposited hot strand and an older, cooler strand, and how it evolves in time (FFF and viscous thread printing)

Scope note for the report writer: these notes cover (1) the instantaneous contact temperature, (2) analytic/semi-analytic decay models, (3) measured weld-zone temperature histories, (4) sensitivity to old-strand vs nozzle temperature, and (5) thermal properties and convection coefficients. Most measured data are for **ABS in squashed FFF roads** (nozzle presses the new road onto the old one); I found **no measured weld-zone temperature data for TPU** and none for lightly touching (gravity/tension-loaded) cylinders. Derivations that I did myself (standard heat-conduction mathematics, not taken from a source) are placed under "Inferences" and labelled as derived. Abbreviations: e = thermal effusivity, α = thermal diffusivity, Fo = αt/R², Bi = hR/k, TCR = thermal contact resistance, h_c = thermal contact conductance (= 1/TCR).

## Q1. What is the contact temperature when two bodies at T1 and T2 touch, and how far does the effusivity formula hold for finite strands, contact resistance and time?

### Takeaway
For two semi-infinite bodies in perfect contact the interface jumps instantly to T_c = (e1·T1 + e2·T2)/(e1 + e2) with e = sqrt(k·ρ·c_p), and stays constant. For identical materials this is exactly the arithmetic mean, and NIST's FFF weld-zone work uses exactly that mean as its "weld temperature". For identical, mirror-symmetric strands the mean stays exact at all times (derived below), whatever the strand radius. Finite size only enters through asymmetries such as convective loss, bed contact or unequal radii. For dissimilar contacts (a strand on a bed or belt), the semi-infinite formula holds only for milliseconds on 0.1–0.5 mm strands. Thermal contact resistance splits the interface into two surface temperatures. They converge on a time scale t_c = [e1·e2/(h_c·(e1+e2))]². That is about 4 ms for an injection-moulding-like h_c of 5000 W/m²K, but about 1.6 s for the 250 W/m²K reported for FFF.

### Cited Findings
**The effusivity formula**
- Thermal effusivity is e = sqrt(λ·ρ·c_p) = λ/sqrt(α) (λ = thermal conductivity), units W·s^0.5·m⁻²·K⁻¹. When two bodies touch, the contact-surface temperature is the effusivity-weighted mean T_m = (e1·T1 + e2·T2)/(e1 + e2). The page states this is "valid for all times for semi-infinite bodies in perfect thermal contact", assumes a smooth surface, and is "a good first guess for the initial contact temperature for finite bodies". It cites Carslaw & Jaeger (1959) *Conduction of Heat in Solids* and Baehr & Stephan (2004) *Wärme- und Stoffübertragung*, p. 172. — [Wikipedia: Thermal effusivity](https://en.wikipedia.org/wiki/Thermal_effusivity)
- Tabulated effusivities on the same page, in kJ·m⁻²·K⁻¹·s^-0.5: PVC 0.6 (the only polymer listed), fused silica 1.5, water 1.6, skin 1.0, stainless steel 316 7.23, aluminium 23.7, copper 36.9. — [Wikipedia: Thermal effusivity](https://en.wikipedia.org/wiki/Thermal_effusivity)

**FFF practice: the weld temperature is taken as the mean of the two layers (ABS, squashed roads)**
- Seppala & Migler (2016), NIST, ABS: "Direct measurement of the temperature at the interface between two layers is extremely difficult… Instead the weld temperature is estimated using the average temperature of the two adjacent layers" (IR thermography). Source: PubMed Central full text. — [Seppala & Migler 2016, Addit. Manuf. 12:71–76, DOI](https://doi.org/10.1016/j.addma.2016.06.007)
- Seppala et al. (2017), ABS: the weld-zone temperature is defined as W_i = (L_i+1 + L_i)/2, the average of the layer being printed and the first sublayer. Source: PubMed Central full text. — [Seppala et al. 2017, Soft Matter 13:6761, DOI](https://doi.org/10.1039/c7sm00950j)
- ORNL, 20% CF-ABS, big-area AM: for new material at 230 °C deposited on a substrate whose surface was 150 °C, "the interface temperature following deposition… was likely around an average value of 190 °C". — [Nycz, Kishore, Lindahl, Duty, Carnal, Kunc, ORNL manuscript (OSTI 1606965)](https://www.osti.gov/pages/servlets/purl/1606965)

**Contact resistance at polymer–polymer and polymer–mould contacts**
- Thézé et al. (2021), highly filled feedstock, semicrystalline binder, FFF; retrieved via Wiley Scholar Gateway. With perfect contact, "the interface temperature would be close to the average of the initial temperatures of the two respective media". Their 2D model with TCR shows "a large temperature discontinuity just after the contact". A 210 °C filament on a 100 °C substrate raises the substrate-side interface only to about 130 °C. The perfect-contact mean would be 155 °C, which is my arithmetic. On a 130 °C substrate it reaches about 153 °C. — [Thézé et al. 2021, Polym. Eng. Sci. 62:336–348, DOI](https://doi.org/10.1002/pen.25781)
- Thézé et al. report that Costa et al. measured a "low" contact conductance with thermography plus an analytical conduction solution. The values were about 250 W/m²K for an ABS melt filament deposited on a solidified filament and about 50 W/m²K between adjacent (side-by-side) filaments. This is a secondary citation; I could not open the Costa paper. Thézé et al. also report Costa's finding that the filament cross-section temperature is "relatively uniform except when the heat contact between the filament and the substrate is considered perfect". — [Thézé et al. 2021, DOI](https://doi.org/10.1002/pen.25781)
- Kapusuzoglu, Sato, Mahadevan & Witherell, ABS, Costa-type lumped model calibrated to IR data. Values used: filament–filament contact conductance 200 W/m²K and filament–build-plate conductance 86 W/m²K. — [arXiv 2608.18431](https://arxiv.org/abs/2608.18431)
- Injection-moulding meta-analysis (polymer melt on metal mould, 224 TCR values from 17 studies): "Typical values of TCR are on the order of 0.0002 m²K/W, corresponding to heat transfer coefficients of 5000 W/(m²K)". TCR falls with higher temperature and pressure and rises sharply once an air gap forms on cooling. Retrieved via Wiley Scholar Gateway. — [Masato, Kazmer & Gruber 2023, Polym. Eng. Sci., DOI](https://doi.org/10.1002/pen.26496)
- Gruber, Masato & Kazmer (2025), at 10–50 MPa contact pressure:
  - Raising polymer temperature cut TCR from about 2.2×10⁻³ to 0.3×10⁻³ m²K/W, i.e. h_c from about 450 to 3300 W/m²K. They explain this as lower viscosity giving more true contact.
  - TCR falls by about 5.35×10⁻⁵ m²K/W per MPa.
  - An earlier offline test of solid ABS on Al6061 at 0.5–2.8 MPa and 10–80 °C gave TCR of 0.0053–0.0071 m²K/W, i.e. h_c of about 140–190 W/m²K.
  - Retrieved via Wiley Scholar Gateway. — [Gruber, Masato & Kazmer 2025, Polym. Eng. Sci., DOI](https://doi.org/10.1002/pen.70028)

### Inferences
All of the following are derived from standard conduction theory unless marked otherwise.

**1. Derivation and penetration depth.**
- Each semi-infinite body j, initially at T_j, whose surface is held at T_c, gives up the flux q_j = e_j·(T_j − T_c)/sqrt(π·t). Equal and opposite fluxes give T_c = (e1·T1 + e2·T2)/(e1 + e2), independent of time.
- Inside body j, T = T_c + (T_j − T_c)·erf(|x|/(2·sqrt(α_j·t))). The heated or cooled layer is about 2·sqrt(α·t) thick. For TPU (α ≈ 1×10⁻⁷ m²/s) that is about 20 µm at 1 ms, 63 µm at 10 ms, 0.2 mm at 0.1 s and 0.63 mm at 1 s. Beyond about 0.1 s the disturbed layer is therefore as thick as the strand radius (0.1–0.5 mm).
- Identical materials give T_c = (T1 + T2)/2, independent of k, ρ and c_p. Example: TPU landing at 230 °C on a TPU strand at 25 °C gives 127.5 °C; on a strand at 60 °C, 145 °C.

**2. Symmetry result for identical strands (derived; exact under linear conduction).**
- Take two strands of the same material and radius, mirror-symmetric about the contact plane, with the same convection coefficient and ambient on their free surfaces. Split the temperature field into a symmetric part S and an antisymmetric part.
- The antisymmetric part is zero on the contact patch. S satisfies the heat equation with initial field ½·[T_new(x) + T_old(mirror of x)], an adiabatic contact patch (the two equal and opposite fluxes cancel) and the usual convection elsewhere. The interface temperature equals S on the patch at all times.
- Consequences:
  - (a) T_i(t) depends only on the mean of the two strands' (mirrored) temperature fields, never on their difference.
  - (b) The sensitivity to either strand is exactly symmetric.
  - (c) If the contact patch is a small fraction of the perimeter and Bi ≪ 1, the adiabatic patch hardly matters. Then T_i(t) ≈ ½·[T_skin,new,free(t) + T_skin,old,free(t)], where each "free" skin temperature is that strand cooling as if the other were absent.
  - (d) If each strand is modelled with its own 1D radial profile, any contact heat exchange applied with equal and opposite fluxes to two identical radial models leaves the sum of the two profiles unchanged. So ½·(T_skin,A + T_skin,B) is a robust interface estimate, however crudely the exchange is modelled.
- The result breaks when the materials or radii differ, when one strand also touches the bed or other strands, or when the convection coefficient differs locally.

**3. Which weighting applies when, for dissimilar bodies.**
- Effusivity weighting holds while the penetration depth is much smaller than both the contact half-width and the radius.
- For a narrow strip contact on large bodies, once sqrt(α·t) exceeds the contact half-width, heat spreads in 2D. Steady spreading resistance scales as 1/k, so the weighting should drift toward conductivity, (k1·T1 + k2·T2)/(k1 + k2). This is a heuristic from spreading-resistance reasoning, not from a source.
- For finite strands at long times (Fo ≳ 0.3) the two bodies tend toward their common lumped temperature, so the weighting goes to heat capacity per unit length, ρc_pA. For identical strands all three weightings are 50/50.

**4. Finite radius / Fourier-number limit (derived from the Laplace-domain small-time expansion for a solid cylinder).**
- After a surface temperature step ΔT, the cylinder's surface flux is q = k·ΔT·[1/sqrt(π·α·t) − 1/(2R) − sqrt(α·t/π)/(4R²) − …]. Its relative deviation from the semi-infinite (flat) value is about sqrt(π·Fo)/2: 5% at Fo ≈ 0.003, 10% at Fo ≈ 0.013 and 20% at Fo ≈ 0.05.
- For TPU (α ≈ 1×10⁻⁷ m²/s), 10% deviation is reached at about 1.3 ms (R = 0.1 mm), 8 ms (R = 0.25 mm) and 33 ms (R = 0.5 mm).
- The conduction time R²/α is 0.10 s, 0.64 s and 2.6 s for those radii.
- Practical consequence: for strand-on-bed or strand-on-belt (dissimilar) contacts, the effusivity formula gives only the first few milliseconds. For TPU-on-TPU contacts, the symmetry result (item 2) makes the mean valid much longer.

**5. Contact resistance (derived for two semi-infinite bodies with constant h_c, by Laplace transform).**
- Surface temperatures on either side of the interface:
  - T_s1(t) = T_c + [e2/(e1+e2)]·(T1 − T2)·φ(t)
  - T_s2(t) = T_c − [e1/(e1+e2)]·(T1 − T2)·φ(t)
  - φ(t) = exp(t/t_c)·erfc(sqrt(t/t_c)), with t_c = [e1·e2/(h_c·(e1 + e2))]². For identical materials t_c = e²/(4·h_c²).
- Exact identity: e1·T_s1 + e2·T_s2 = e1·T1 + e2·T2 at all times, so the effusivity-weighted mean of the two surfaces always equals the perfect-contact T_c.
- Asymptotes: φ ≈ 1 − 2·sqrt(t/(π·t_c)) at early times and φ ≈ sqrt(t_c/(π·t)) at late times (slow algebraic closure).
- TPU/TPU values (e ≈ 640 W·s^0.5·m⁻²·K⁻¹):

  | h_c (W/m²K) | t_c | φ(0.1 s) | φ(1 s) |
  |---|---|---|---|
  | 50 | 41 s | 0.95 | 0.85 |
  | 250 | 1.6 s | 0.77 | 0.50 |
  | 1000 | 0.10 s | 0.43 | 0.17 |
  | 5000 | 4 ms | 0.11 | 0.04 |

- With the FFF-calibrated conductances (50–250 W/m²K), the old strand's contact surface would rise only part-way toward the mean before the strands cool. With intimate, wetted, injection-moulding-like contact (about 5000 W/m²K) the mean is reached within milliseconds.
- Since t_c exceeds the Fo-limit times above, a lumped two-strand model (Costa-type, see Q2) is the right tool for low h_c. Exchange time between two identical lumped strands: τ_ex = ρ·c_p·R/(4·λ·h_c), with λ the contacting fraction of the perimeter. For TPU, R = 0.25 mm, λ = 0.1: about 5 s at h_c = 250 W/m²K and 0.26 s at 5000 W/m²K, against a convective cooling time of about 5 s (Q2).
- In FFF, h_c is probably mostly a partial-wetting and geometric effect. Inside the truly wetted neck, TCR should be close to zero. For welding physics, the mean temperature over the wetted area is what matters.

**6. First strand on the bed or belt (perfect contact, initial instant only; TPU e ≈ 640, bed e from the Wikipedia table).**

| Substrate (e, kJ·m⁻²·K⁻¹·s^-0.5) | Bed at 25 °C | Bed at 60 °C |
|---|---|---|
| Polymer film or belt (≈0.6) | ≈131 °C | ≈148 °C |
| Glass/fused silica (1.5) | ≈86 °C | ≈111 °C |
| Stainless steel (7.23) | ≈42 °C | ≈74 °C |
| Aluminium (23.7) | ≈30 °C | ≈64 °C |

  The strand is 230 °C in all cases. A thin polymer film on a metal backing moves from film-like to metal-like over t ≈ d²/α_film.

### Gaps
- I could not open Carslaw & Jaeger or Incropera directly. The formula was confirmed through Wikipedia, which cites Carslaw & Jaeger and Baehr & Stephan, plus my own derivation. The Fourier-number limits above are derived, not sourced.
- No measured polymer–polymer h_c exists for lightly touching molten strands under gravity or thread-tension loads. The FFF values (250 and 50 W/m²K) come from nozzle-pressed ABS deposition and reached me only through a secondary citation. The injection-moulding values are for melt on metal at MPa pressures. No TPU-specific values were found.
- No source gave the time evolution of a narrow strip contact (the 2D effusivity-to-conductivity transition); item 3 is a heuristic.

## Q2. How does the interface temperature then decay? Analytic and semi-analytic models and characteristic cooling times

### Takeaway
The validated FFF thermal models all treat each filament as nearly lumped (uniform over the cross-section, Bi ≪ 1). Each relaxes exponentially toward a weighted mix of ambient, bed and neighbour temperatures. These include Bellehumeur/Li et al. (2004), the Costa–Duarte–Covas model (2014–2017) and the Coogan–Kazmer interface model (2017). For a round strand the characteristic time is τ = ρ·c_p·A/(P·h_eff) = ρ·c_p·R/(2·h_eff). For TPU in still air (h ≈ 50 W/m²K) that is about 1–2 s at R = 0.1 mm, 5 s at 0.25 mm and 10 s at 0.5 mm. The interface between identical strands then follows T_i(t) ≈ T_amb + ½·[(T_new − T_amb) + (T_old − T_amb)]·e^(−t/τ). Measured ABS FFF welds (0.3 mm layers) cool at about 100 °C/s near the peak and stay above Tg for about 1–2 s.

### Cited Findings
**Bellehumeur et al. (2004) / Li et al. (lumped cross-section, axial conduction, moving source)**
- Model as reproduced in a secondary paper: T = T_E + (T_L − T_E)·e^(−m·x), with x = v·t and m = (sqrt(1 + 4αβ) − 1)/(2α). Here α = k/(ρ·C·v) and β = h·P/(ρ·C·A·v); T_L is extrusion temperature, T_E envelope temperature, A cross-section, P perimeter, v deposition velocity.
  - The secondary paper prints "sqrt(14 + αβ)", which is a typo. The dimensionally consistent root of α·m² + m − β = 0 is sqrt(1 + 4αβ).
  - The model considers only heat exchange with air and neglects the platform and neighbouring filaments.
  - [Hindawi 2017, "The Quantitative Research of Interaction between Key Parameters and the Effects on Mechanical Property in FDM", DOI](https://doi.org/10.1155/2017/9152954); original: [Bellehumeur et al. 2004, J. Manuf. Processes 6:170–178, DOI](https://doi.org/10.1016/s1526-6125(04)70071-7)
- Li et al.'s model is a 1D analytical transient model with lumped capacity (elliptical filaments, temperature uniform over the cross-section, varying along the length). — [Kapusuzoglu et al., arXiv 2608.18431](https://arxiv.org/abs/2608.18431)

**Sun et al. (2008), ABS, thermocouples**
- Sun et al. compared the Li et al. model and the Thomas & Rodríguez 2D model with thermocouple data from the bottom-most filament. The Li model underestimated conduction and the Thomas & Rodríguez model underestimated convection. Sintering (neck growth) mattered for bond strength "only for a short time since the temperature profile of the filaments remained below the critical sintering temperature after a very short time". — [Kapusuzoglu et al., arXiv 2608.18431](https://arxiv.org/abs/2608.18431) summarising [Sun et al. 2008, Rapid Prototyping J. 14:72–80, DOI](https://doi.org/10.1108/13552540810862028)
- Sun proposed that the interfacial temperature must stay above Tg for molecular interdiffusion. Turner, using a Newtonian sintering model, found that little neck formation occurs below a critical temperature "well above the Tg for ABS (200 °C vs 94 °C)". — [Nycz et al., OSTI 1606965](https://www.osti.gov/pages/servlets/purl/1606965) (secondary)

**Costa, Duarte & Covas (University of Minho), lumped filaments with contacts**
- Energy balance per filament element, with axial and radial conduction neglected "due to the low thermal conductivity of polymers and small filament radius":
  - ρC·∂T_m/∂t = −(P/A)·[h_conv·(1 − Σ_i r_mi·λ_i)·(T_m − T_E) + Σ_i h_i·r_mi·λ_i·(T_m − T_mi)]
  - λ_i is the fraction of the perimeter in contact i (a neighbour filament or the plate), r_mi = 1 if that contact exists, h_i is the contact conductance and T_mi the neighbour's temperature.
- Analytical solution between events:
  - T_m(t) = [T_m(t0) − b/a]·exp(−(P/(ρ·C·A))·a·(t − t0)) + b/a
  - a = h_conv·(1 − Σ r·λ) + Σ r·h_i·λ_i
  - b = h_conv·(1 − Σ r·λ)·T_E + Σ r·h_i·λ_i·T_mi
  - Boundary conditions are switched on and off as neighbours are deposited.
  - Calibrated values for ABS: h_conv = 86 W/m²K, h (filament–filament) = 200 W/m²K, h (filament–plate) = 86 W/m²K, total contact fraction λ = 0.15, k = 0.15 W/mK, ρC = 1.196×10⁶ J/m³K; nozzle 240 °C, plate 110 °C, speed 0.042 m/s, road 0.8 mm × 0.7 mm.
  - [Kapusuzoglu et al., arXiv 2608.18431](https://arxiv.org/abs/2608.18431) (eqs. 1–7, Table 1)
- Costa et al. found convection with the environment and conduction to adjacent filaments to be the dominant mechanisms. — [arXiv 2608.18431](https://arxiv.org/abs/2608.18431); [Costa 2012 thesis (UMinho)](https://repositorium.sdum.uminho.pt/bitstream/1822/24873/1/THESIS-Sidonie%20Costa-2012.pdf)
- In Costa's finite-element checks, the contact area between filaments and support was 5% of their surface area. Retrieved via Wiley Scholar Gateway. — [Macromol. Symp. 2022 review of residual-stress models, DOI](https://doi.org/10.1002/masy.202100465)
- Costa et al. (2017, J. Mater. Process. Technol.) couple an analytical transient conduction solution with a routine that activates or deactivates local boundary conditions by geometry, operating conditions and deposition strategy. This comes from the abstract via search; full text not accessible. — [Costa et al. 2017, UMinho repository](https://repositorium.sdum.uminho.pt/bitstream/1822/53016/1/2017-Estimation%20of%20filament%20temperature%20and%20adhesion%20development%20in%20fused%20deposition%20techniques.pdf); earlier: [Costa et al. 2014, Virtual Phys. Prototyping, DOI](https://doi.org/10.1080/17452759.2014.984042)

**Coogan & Kazmer**
- Their 2017 model predicts diffusion across layers "based on a one-dimensional transient heat analysis of the interlayer interface using a temperature-dependent diffusion model determined from rheological data". The diffusion coefficient is integrated over the temperature history and compared with the bond strength of hollow ABS parts (abstract). — [Coogan & Kazmer 2017, Rapid Prototyping J., DOI](https://doi.org/10.1108/rpj-03-2016-0051)
- The follow-up "Prediction of interlayer strength in material extrusion additive manufacturing" (Additive Manufacturing 35:101368, 2020) exists, but I could not access it. — [DOI](https://doi.org/10.1016/j.addma.2020.101368)
- Seppala et al. note that their tear energy "is rather sensitive to temperature, but less so to print speed, similar to the tensile results from Coogan and Kazmer". — [Seppala et al. 2017, DOI](https://doi.org/10.1039/c7sm00950j) (PubMed Central full text)

**Turning a temperature history into a weld metric (ABS)**
- Equivalent isothermal weld time: t_w = ∫₀^(t at T = Tg) dt / a_T(T(t)), with WLF log a_T = −C1·(T − T_r)/(C2 + T − T_r), C1 = 4.65, C2 = 200.9 °C, T_r = 230 °C (ABS). — [Seppala et al. 2017, DOI](https://doi.org/10.1039/c7sm00950j) (PubMed Central)
- Thézé et al. suggest a Yang–Pitchumani non-isothermal healing criterion updated at each time step for higher-molecular-weight polymers. — [Thézé et al. 2021, DOI](https://doi.org/10.1002/pen.25781)

**Other measured or modelled features**
- In a crystallising (semicrystalline binder) feedstock, cooling of the interface slows for "a few tens of seconds" because of crystallisation enthalpy. — [Thézé et al. 2021, DOI](https://doi.org/10.1002/pen.25781)
- IR measurements on ABS found filaments right after deposition "significantly lower (20 °C to 50 °C) than the specified printer nozzle temperature", and about 40–50 °C lower at the printer's upper temperature limit. — [Kapusuzoglu et al., arXiv 2608.18431](https://arxiv.org/abs/2608.18431)
- At typical FFF head speeds of 10–100 mm/s and diameters of 0.1–0.5 mm, "in most cases, the polymer interfaces cool within a fraction of a second to temperatures that inhibit polymer mobility". This is an introductory statement, not a measurement. — [Hart, Dunn & Wetzel 2019, Adv. Eng. Mater., DOI](https://doi.org/10.1002/adem.201901184)

### Inferences
**1. Lumped cooling time (derived).**
- For a round strand A/P = R/2, so τ = ρ·c_p·R/(2h). For TPU, ρ·c_p ≈ 1200 kg/m³ × 1700 J/kgK ≈ 2.0×10⁶ J/m³K (see Q5):

  | R | τ at h = 20 W/m²K | τ at h = 50 W/m²K | τ at h = 100 W/m²K | Bi range (h = 20–100) |
  |---|---|---|---|---|
  | 0.1 mm | 5.1 s | 2.0 s | 1.0 s | 0.01–0.05 |
  | 0.25 mm | 12.8 s | 5.1 s | 2.6 s | 0.025–0.125 |
  | 0.5 mm | 25.5 s | 10.2 s | 5.1 s | 0.05–0.25 |

- Bi < 0.1–0.25 justifies the lumped approximation. The skin–core difference in quasi-steady cooling is about (Bi/2)×(T − T_amb), only a few percent.
- With a fraction Σλ of the perimeter touching neighbours at a similar temperature, exposed area shrinks and τ_eff ≈ τ/(1 − Σλ). Contact with a colder bed shortens τ.

**2. Bellehumeur reduces to the lumped model (derived).**
- For αβ ≪ 1, m ≈ β, so T − T_E = (T_L − T_E)·exp(−h·P·t/(ρ·C·A)), the same τ as above.
- For a thread at v = 20 mm/s, R = 0.25 mm and h = 50 W/m²K: α ≈ 5×10⁻⁶ m, β ≈ 10 m⁻¹, αβ ≈ 5×10⁻⁵. Axial conduction is negligible.

**3. Interface history for identical TPU strands (combining Q1 item 2 with the lumped model).**
- The old strand, deposited Δt earlier and cooling freely, has T_old = T_amb + (T_N − T_amb)·e^(−Δt/τ). Here T_N is the landing temperature, the same for both strands in steady printing.
- Interface: T_i(t′) ≈ T_amb + ½·(T_N − T_amb)·(1 + e^(−Δt/τ))·e^(−t′/τ).
- Time above a threshold T*: t* = τ·ln{(T_N − T_amb)·(1 + e^(−Δt/τ))/[2·(T* − T_amb)]}.
- The interface starts between 50% (old strand fully cooled) and 100% (Δt → 0) of the new strand's excess temperature.
- Examples with T_N = 220 °C (10 K lost in flight), T_amb = 25 °C, τ = 5.1 s (R = 0.25 mm):

  | Δt | T_i(0) | Time above 150 °C | Time above 180 °C |
  |---|---|---|---|
  | 0.2 s | 216 °C | 2.2 s | 1.1 s |
  | 1 s | 203 °C | 1.8 s | 0.7 s |
  | 3 s | 177 °C | 1.0 s | 0 s |
  | 10 s | 136 °C | 0 s | 0 s |

  For R = 0.1 mm (τ ≈ 1 s, h = 100) the times shrink about 5-fold; for R = 0.5 mm they roughly double. 150 °C and 180 °C are illustrative thresholds only (see Q3 gaps on TPU thresholds).

**4. Early skin cooling of the falling thread (derived from the semi-infinite convective solution).**
- θ_s/θ_0 = exp(H²·α·t)·erfc(H·sqrt(α·t)) with H = h/k. At small t this is ≈ 1 − (2h/e)·sqrt(t/π).
- With h = 100 W/m²K and t = 0.1 s, the TPU skin drops about 5.6% of the excess (≈11 K) while the bulk drops about t/τ ≈ 4%. The skin is only a few K below the bulk at landing.
- The ABS measurement of 20–50 °C below the nozzle setpoint likely also includes nozzle-tip and contact losses specific to FFF.

**5. Consistency check against FFF data.**
- Seppala's weld peak of about 155 °C cooling at about 100 °C/s implies an instantaneous e-folding time of about (155 − 25)/100 ≈ 1.3 s. That is the same order as the lumped τ for a 0.3 mm-thick ABS road.
- Squashed FFF roads on a conductive stack therefore cool on a similar but somewhat shorter time scale than lightly touching 0.25–0.5 mm round TPU strands in still air.

### Gaps
- Full texts of Bellehumeur 2004, Sun 2008, the Costa 2014/2017 papers, Coogan & Kazmer 2017/2020 and Compton 2017 were not accessible (paywalled, or HTTP 403 from repositories). Their exact parameter values and measured curves are known only through the secondary sources cited.
- No validated thermal model exists for gravity-laid coils or loops, and no TPU-specific FFF thermal model was found.
- Temperature dependence of c_p (TPU hard-segment melting and crystallisation enthalpy) is ignored in the lumped estimates. Thézé et al. show crystallisation enthalpy can slow interface cooling for tens of seconds in semicrystalline systems; whether TPU hard segments do this on second time scales was not found.

## Q3. Measured interface or weld-zone temperature histories in FFF: how long is the interface above Tg or a welding threshold, and how does this depend on nozzle temperature, old-layer temperature and speed?

### Takeaway
IR thermography of ABS thin walls (NIST; squashed 0.4 mm × 0.3 mm roads, 110 °C bed) gives a consistent picture. The weld, taken as the mean of the two layers, peaks at about 155 °C with a 230 °C nozzle, cools at about 100 °C/s and stays above Tg (106 °C) for about 1–2 s. The next interface down barely reaches Tg. Nozzle temperature shifts the whole curve up, multiplying the equivalent isothermal weld time by about 100 between 210 and 270 °C. Print speed changes it little. Old-layer temperature matters strongly: in large-format CF-ABS, cutting the substrate temperature from 150 to 50 °C cut fracture energy about 8-fold, and IR preheating recovered much of the loss. No TPU weld-zone temperature data were found.

### Cited Findings
**NIST, ABS (Seppala & Migler 2016; PubMed Central full text)**
- Setup: MakerBot ABS, Tg = 106.4 °C (DSC). Nozzle 230 °C, 100 mm/s, 0.3 mm layers, one-road (0.4 mm) wide wall, build plate 110 °C. Midwave IR camera at 50 frames/s, 81.3 µm/pixel, calibrated against a hot stage, with reflections from the hot nozzle subtracted.
- The printing layer "reaches Tg in less than 2 s".
- The first sublayer peaks about 0.5 s after the printing layer, below 120 °C. The second sublayer peaks near 1.5 s and stays below 100 °C (never above Tg).
- The top weld "reaches approximately 155 °C and cools below Tg within 2 s". The abstract says the weld temperature "decreases at a rate of approximately 100 °C/s and remains above the glass transition temperature for approximately 1 s".
- The second weld "barely reaches Tg", so the weld is not re-annealed by later layers.
- Radiative heating of sublayers by the nozzle is less than 3 °C.
- At long times the heated bed makes the sublayers hotter than the top layer.
- [Seppala & Migler 2016, DOI](https://doi.org/10.1016/j.addma.2016.06.007)

**NIST, ABS (Seppala et al. 2017; PubMed Central full text)**
- Nozzle temperatures 210–270 °C; print speeds 3–100 mm/s; 16-layer single-road walls; bed 110 °C; 30 µm pixels at 60 Hz.
- At 210 °C (50–100 mm/s; text and figure caption differ), the printed polymer is above Tg for about 2 s and the first sublayer peaks about 0.2 s after contact. The first weld drops below Tg within about 2 s; the second weld barely reaches Tg.
- "Increasing T_ext shifts all of the profiles upward, extending the time above Tg." Varying speed "produces minor changes", mainly after the temperature is already below Tg.
- Cooling rates are "on the order of 100 °C/s"; no significant reheating of sublayers by subsequent layers was measured in this geometry.
- Weld time: at 230 °C and 100 mm/s the weld reaches Tg at t = 1.7 s, giving t_w = 0.115 ms at T_ref = 230 °C. Across all conditions t_w ranged from 0.1 to 100 ms, rising about two orders of magnitude over 210–270 °C and falling only modestly with speed.
- Tear energy followed the same trends but never exceeded 70% of bulk. ABS degradation limited the usable upper temperature.
- [Seppala et al. 2017, DOI](https://doi.org/10.1039/c7sm00950j)

**ORNL large-format (BAAM) 20% CF-ABS, IR preheating (Nycz et al., OSTI 1606965)**
- Material and conditions: Tg 105 °C, deposition 230 °C, 5 cm/s, base 93 °C. Substrate surface temperature was measured by pyrometers before (T_C) and after (T_H) an IR lamp; chillers simulated long layer times.
- Lowering T_C from 150 to 50 °C cut fracture energy from 5.41 to 0.63 kJ/m² (about 8×). Z-tensile strength rose 135% (5.1 to 12.0 MPa) as T_C went from 50 to 150 °C.
- Preheating to T_H = 150 °C raised results as follows:

  | T_C | Fracture energy (kJ/m²) | Tensile strength (MPa) |
  |---|---|---|
  | 50 °C | 0.63 → 4.23 (+571%) | 5.1 → 9.3 (+82%) |
  | 70 °C | 0.67 → 3.85 (+474%) | 7.7 → 9.4 (+23%) |
  | 100 °C | 1.56 → 3.42 (+119%) | 8.9 → 10.4 (+17%) |

- Preheating was "not as effective" when the substrate had not fallen well below Tg. With T_C = 150 °C, T_H = 200 °C gave +40% fracture energy (not statistically significant), and T_H = 220 °C lowered it by about 50%, attributed to overheating or degradation.
- A preheated cold bead at 150 °C surface temperature underperformed a bead that had naturally cooled only to 150 °C. Subsurface material was cooler, so "the cooler internal temperatures led to a cooler interface temperature".
- The authors' earlier study (Kishore et al. 2017) found preheating raised average fracture energy by 200%.
- [Nycz et al., OSTI 1606965](https://www.osti.gov/pages/servlets/purl/1606965); [Kishore et al. 2017, OSTI 1366365](https://www.osti.gov/pages/biblio/1366365-infrared-preheating-improve-interlayer-strength-big-area-additive-manufacturing-baam-components)

**Laser preheating**
- Ravi, Deshpande & Hsu (2016): a near-IR laser locally heats the existing layer just ahead of the nozzle. The ASU abstract reports a 50% increase in inter-layer bond strength; the ORNL paper cites it as a 50% increase in flexural strength; Ravi's thesis reports a 95% increase in interface flexural strength. These metrics differ. I did not find the interface temperatures reached. — [ASU research listing](https://asu.elsevierpure.com/en/publications/an-in-process-laser-localized-pre-deposition-heating-approach-to-); [DOI](https://doi.org/10.1016/j.jmapro.2016.08.007); [Ravi thesis](https://keep.lib.asu.edu/system/files/c7/159018/KurapattiRavi_asu_0010N_16262.pdf)
- Vanaei et al. (2025), PLA, 30 W diode laser: local preheating of the previous filament to 180 °C raised bonding strength by up to 35% without distortion. Their earlier work shortened the time between depositions (faster printing, small ΔT between filaments) and gained 23% in inter-filament bonding. Retrieved via Wiley Scholar Gateway. — [Vanaei et al. 2025, Polym. Eng. Sci. 65:4335, DOI](https://doi.org/10.1002/pen.70000)

**Substrate temperature vs interface temperature, with TCR (Thézé et al. 2021, filled semicrystalline feedstock)**
- Thermocouples were placed 0.45 and 0.75 mm below the substrate surface.
- With a 210 °C nozzle, the simulated substrate-side interface peaked at about 130 °C on a 100 °C substrate (adhesive failure) and about 153 °C on a 130 °C substrate (cohesive failure).
- "For a nozzle at 210 °C, the substrate should be heated to at least 120 °C." Interdiffusion time for that material was below 20 ms, so the interface temperature, not reptation time, controlled bonding.
- [Thézé et al. 2021, DOI](https://doi.org/10.1002/pen.25781)

**Other sources**
- Compton et al. (2017) is the ORNL thermal-analysis paper for large-scale composite printing (IR plus modelling). I could not access its full text. The "Compton et al. 2014" named in the brief may be a mis-citation of this 2017 paper; I did not verify any 2014 Compton thermal paper. — [Compton et al. 2017, Addit. Manuf., DOI](https://doi.org/10.1016/j.addma.2017.07.006)

### Inferences
- **What "time above threshold" means.** The ABS FFF numbers (about 1–2 s above Tg; weld cooling about 100 °C/s; peak about 75 K below the nozzle setpoint) apply to squashed 0.3 mm roads on a 110 °C bed with an open printer door. For lightly touching 0.25–0.5 mm TPU strands in still air, the lumped estimate (Q2) predicts longer cooling times (τ ≈ 5–10 s). But the interface starts lower whenever the old strand is "old" (Δt ≳ τ), because it then starts near the 50% point between T_new and T_amb.
- **Measured trends, mapped onto the interface-mean picture.**
  - Nozzle temperature has strong leverage, because it raises both the new strand and (in steady printing) the old strand.
  - Speed has weak leverage in FFF because layer time and nozzle proximity effects partly cancel.
  - Old-strand temperature has strong leverage when the old strand has cooled well below the welding threshold, consistent with ORNL.
- **TPU threshold.** NinjaFlex-type TPU has Tg ≈ −30 to −35 °C (Q5), so "time above Tg" is meaningless as a welding criterion at room temperature. A TPU criterion has to be rheological, e.g. a Seppala-type ∫dt/a_T integral using TPU shift factors, or tied to hard-segment softening or melting (DSC melting peak ≈ 216 °C per datasheet).

### Gaps
- No IR or thermocouple weld-zone histories were found for TPU (any hardness), or for coiling or looping deposition with light contact loads.
- Sun et al. (2008), Compton et al. (2017) and Ravi et al. (2016) full texts were inaccessible: no numeric interface histories, preheat temperatures or envelope-temperature effects were extracted from them.
- I did not access Davis et al. 2017 (NIST, weld strength vs IR temperature; [DOI](https://doi.org/10.1016/j.addma.2017.06.006)) or McIlroy & Olmsted's welding model.

## Q4. How much does raising the old strand's temperature raise the interface temperature and time above threshold, compared with raising the nozzle temperature? Is the sensitivity symmetric for equal materials?

### Takeaway
For identical materials the instantaneous interface temperature responds equally to either strand's skin temperature: ∂T_i/∂T_new = ∂T_i/∂T_old = ½. Under symmetric geometry this holds at all times (Q1 derivation). In a lumped model the time above a threshold also responds equally: ∂t*/∂T_new,only = ∂t*/∂T_old,only = τ/[2·(T_i0 − T_amb)]. In steady printing, a nozzle-temperature increase raises both strands and so has about twice the leverage of heating just one. A heated environment helps most when the old strand has had time to cool (Δt ≳ τ). Preheating only the old strand's surface does less than a uniformly hot old strand, as ORNL measured.

### Cited Findings
- **Equal weighting is the working assumption of the measurements.** NIST defines weld temperature as the arithmetic mean of the two layers, so a 1 K change in either layer changes the estimated weld temperature by 0.5 K. — [Seppala & Migler 2016](https://doi.org/10.1016/j.addma.2016.06.007); [Seppala et al. 2017](https://doi.org/10.1039/c7sm00950j) (PubMed Central)
- **Nozzle temperature dominates and speed is secondary in squashed ABS FFF.** Weld time rose about 100× over 210–270 °C and decreased only modestly with speed; tear energy is "rather sensitive to temperature, but less so to print speed". — [Seppala et al. 2017](https://doi.org/10.1039/c7sm00950j)
- **Old-layer temperature.** Lowering CF-ABS substrate temperature from 150 to 50 °C (simulated long layer times) cut fracture energy about 8× and tensile strength about 57% (12.0 to 5.1 MPa). Surface preheating back to 150 °C recovered most of it (0.63 to 4.23 kJ/m²; 5.1 to 9.3 MPa), but not all. Preheating gave little benefit when the substrate was already above Tg, and preheating to 220 °C (near the 230 °C deposition temperature) was harmful. — [Nycz et al., OSTI 1606965](https://www.osti.gov/pages/servlets/purl/1606965)
- **Surface-only heating is less effective than a hot interior.** The authors attribute the shortfall to "much less thermal energy stored in the bulk of the bead" after surface preheating, and conclude "it would be preferable to maintain the heat within the part if possible". — [Nycz et al., OSTI 1606965](https://www.osti.gov/pages/servlets/purl/1606965)
- **Substrate temperature in the 80–140 °C range** shifts the interface peak and the failure mode (adhesive vs cohesive) at a fixed 210 °C nozzle. With TCR, the substrate side of the interface rises less than the perfect-contact mean (130 °C vs 155 °C). — [Thézé et al. 2021](https://doi.org/10.1002/pen.25781)
- **PLA results.** Shortening the time between depositions (smaller ΔT between old and new filaments) gave +23% bonding; laser preheating of the old filament to 180 °C gave up to +35%. — [Vanaei et al. 2025](https://doi.org/10.1002/pen.70000)
- **Higher polymer temperature improves contact.** In injection moulding, TCR fell from 2.2×10⁻³ to 0.3×10⁻³ m²K/W as polymer temperature rose, attributed to lower viscosity and better surface replication. This hints that the new strand's temperature also controls how quickly intimate contact forms. — [Gruber et al. 2025](https://doi.org/10.1002/pen.70028)
- **Trade-off.** Higher print temperatures improve z-strength but cost geometric fidelity (slumping, smearing, stringing). — [Hart et al. 2019](https://doi.org/10.1002/adem.201901184)

### Inferences
**1. Exact symmetry (derived, Q1 item 2).**
- For identical materials and mirror-symmetric strands, T_i(t) depends only on the mean of the two strands' temperature fields. Raising either strand uniformly by δ raises T_i(t) by δ/2 at all times. The sensitivity is exactly symmetric.
- Asymmetry comes only from geometry and boundary conditions:
  - The old strand touches the bed, belt or other strands; the new one has a free top.
  - Radii differ.
  - The hot melt wets better (higher h_c, faster neck growth).
  - Raising the nozzle temperature is limited by degradation; raising the old strand is limited by slumping.

**2. Lumped-model sensitivities (derived; T_N landing temperature, Δt age of the old strand, τ = ρ·c_p·R/(2h)).**
- T_i0 = ½·[T_new + T_amb + (T_old,0 − T_amb)·e^(−Δt/τ)]
- New strand only: ∂t*/∂T_new = τ/[2·(T_i0 − T_amb)]. Old strand only: ∂t*/∂T_old = τ/[2·(T_i0 − T_amb)]. These are identical.
- Nozzle in steady printing (both strands): ∂t*/∂T_N = τ/(T_N − T_amb), about twice either single-strand value when Δt ≪ τ.
- Worked example (TPU, R = 0.25 mm, h = 50 W/m²K, τ = 5.1 s, T_N = 220 °C, T_amb = 25 °C, Δt = 1 s, threshold 150 °C). Base time above threshold is 1.79 s.

  | Change | Time above 150 °C |
  |---|---|
  | Old strand +10 K only | 1.93 s |
  | New strand +10 K only | 1.93 s |
  | Nozzle +10 K (both strands) | 2.05 s |
  | Environment 25 → 60 °C (heated chamber) | 2.46 s |

  For a 180 °C threshold the base is 0.70 s, and the same changes give 0.84, 0.84, 0.95 and 0.99 s.
- With an old strand aged Δt = 10 s and R = 0.5 mm (τ = 10.2 s), the base time above 150 °C is 0.72 s. Old or new +10 K gives 1.09 s; nozzle +10 K gives 1.23 s; a 60 °C environment gives 2.05 s.
- Shorter layer or loop times (smaller Δt) and heated surroundings therefore act on the old strand's term. Their value grows as Δt/τ grows, which matches ORNL's finding that preheating pays off only when the substrate has cooled well below the threshold.

**3. Surface-only preheating (derived).**
- An IR or laser preheat that warms only a skin of thickness d (about sqrt(α·t_heat)) helps the interface only until the thermal penetration from the contact, about 2·sqrt(α·t), exceeds d. With α ≈ 1×10⁻⁷ m²/s, a 50 µm heated skin is "used up" in about 6 ms. After that the interface relaxes toward the mean of the new strand and the old strand's interior.
- This is the mechanism behind ORNL's observation. For thin strands (R ≤ 0.5 mm) a skin-only preheat must be short-delay and deep relative to R to matter.
- For the simulator: weight the old strand by its whole radial profile through the per-strand profile, not just by its skin.

**4. Symmetry with contact resistance.** With finite h_c, the effusivity-weighted mean of the two contact surfaces still equals the perfect-contact mean at all times (Q1 item 5). The equal-weighting statement therefore holds for that mean. But the old strand's own contact surface rises only by [e_new/(e_new + e_old)]·(T_new − T_old)·(1 − φ(t)). If welding needs the old side to soften, low h_c makes the old strand's own temperature matter more than the mean suggests.

### Gaps
- No experiment varies old-strand temperature and nozzle temperature independently, at equal ΔT, with interface temperature measured. The symmetry statement rests on theory plus the averaging convention in the NIST measurements.
- No TPU-specific sensitivity data, and no data for coiling or looping with light contact loads.
- The worked numbers use illustrative thresholds (150/180 °C); TPU welding thresholds need a TPU rheology/healing source (outside this note's scope).

## Q5. Thermal properties of TPU (85A–95A), ABS and PLA, and convection coefficients for thin strands in still air

### Takeaway
TPU (85A–95A class) has k ≈ 0.17–0.25 W/mK, ρ ≈ 1.2 g/cm³ (NinjaFlex 1.2 g/cm³) and c_p ≈ 1.45–1.9 kJ/kgK, rising with temperature. That gives α ≈ 0.75–1.4×10⁻⁷ m²/s and e ≈ 590–715 W·s^0.5·m⁻²·K⁻¹ (20–80 °C). These overlap ABS and PLA closely enough that contacts between any two of these polymers are roughly 45/55 to 55/45 effusivity-weighted; metal beds dominate any strand they touch. For 0.2–1 mm strands in still air, natural convection gives h ≈ 30–100 W/m²K (thinner strands higher) plus about 8–14 W/m²K of radiation. A falling or moving thread at 0.02–0.5 m/s gives about 40–200 W/m²K. A calibrated FFF model used 86 W/m²K.

### Cited Findings
**TPU**
- Covestro Desmopan TPU: thermal conductivity 0.20–0.25 W/mK at 20 °C, dropping to 0.17–0.20 W/mK at 80 °C (DIN 52612). Specific heat 1.45–1.70 J/gK at 20 °C, rising to 1.70–1.90 J/gK at 80 °C (DIN 51005). These values were retrieved from a search-engine reading of the page; my direct fetch was blocked (HTTP 403). — [Covestro, "Thermal properties of TPU"](https://solutions.covestro.com/en/highlights/articles/theme/product-technology/thermal-properties-tpu)
- Simulation inputs for neat 3D-printed TPU in two composite papers: k = 0.24 W/mK, c_p = 1500 J/kgK, ρ = 1200 kg/m³ in one and 1250 kg/m³ in the other. These are assumed or literature inputs, not measurements. — [arXiv 2410.06470](https://arxiv.org/pdf/2410.06470); [arXiv 2410.22934](https://arxiv.org/pdf/2410.22934)
- NinjaFlex (aggregated datasheet; verify against NinjaTek): density 1.2 g/cm³ (ASTM D792), Shore 85A, Tg −30 °C (DSC), melting point 216 °C (DSC), nozzle 220–250 °C, bed 40–60 °C, tensile strength 26 MPa, elongation 660%. — [SpoolScout/plahunter NinjaFlex data sheet](https://plahunter.pages.dev/data-sheets/ninjatek/tpu-ninjaflex)
- Other NinjaFlex TDS copies found by search give Tg ≈ −35 °C and melting ≈ 216 °C. A 2020 TDS version gives ≈ −61 °C and ≈ 180 °C; it is unclear whether it is the same product. — [NinjaTek TDS links via MatterHackers](https://matterhackers.com/r/u8P0J6)

**ABS and PLA**
- Printed (100% infill) samples measured by guarded heat flow, ASTM E1530: PLA k = 0.182–0.202 W/mK (22–50 °C), ABS 0.171–0.184 W/mK (22–60 °C), PET-G 0.198–0.211 W/mK. Lower infill reduces k. The same paper cites Tg ≈ 105 °C (ABS), 80 °C (PET-G) and 65 °C (PLA). PubMed Central full text. — [Materials 2025, 18:3950, DOI](https://doi.org/10.3390/ma18173950)
- ABS calibrated values in a Costa-type model: k = 0.15 W/mK, ρC = 1.196×10⁶ J/m³K (fitted together). — [arXiv 2608.18431](https://arxiv.org/abs/2608.18431)
- ABS Tg = 106.4 °C (DSC, MakerBot ABS) — [Seppala & Migler 2016](https://doi.org/10.1016/j.addma.2016.06.007). CF-ABS Tg = 105 °C — [Nycz et al.](https://www.osti.gov/pages/servlets/purl/1606965)

**Effusivity reference values** (kJ·m⁻²·K⁻¹·s^-0.5): PVC 0.6, fused silica 1.5, stainless steel 316 7.23, aluminium 23.7, copper 36.9. — [Wikipedia: Thermal effusivity](https://en.wikipedia.org/wiki/Thermal_effusivity)

**Convection**
- Calibrated convective coefficient for ABS roads (0.8 mm × 0.7 mm) in a printer enclosure: 86 W/m²K. — [arXiv 2608.18431](https://arxiv.org/abs/2608.18431)
- Churchill–Chu correlation for natural convection from a horizontal cylinder: Nu_D = {0.60 + 0.387·Ra_D^(1/6)/[1 + (0.559/Pr)^(9/16)]^(8/27)}², stated valid for Ra_D from 10⁻⁵ to 10¹². Original: Churchill & Chu (1975), Int. J. Heat Mass Transfer 18:1049–1053. — [EngineersEdge](https://www.engineersedge.com/heat_transfer/horizontal_cylinder_natural_convection_13970.htm)
- At small Rayleigh numbers a thin horizontal cylinder behaves like a line heat source; early fine-wire data (about 0.08–0.16 mm) exist. This came from a search snippet of the chapter. — [Boetcher, Springer chapter](https://rd.springer.com/chapter/10.1007/978-3-319-08132-8_2)

### Inferences
**1. Derived TPU diffusivity and effusivity** (Covestro k and c_p, ρ = 1200 kg/m³):
- 20 °C (k 0.20–0.25, c_p 1450–1700): e ≈ 590–715 W·s^0.5·m⁻²·K⁻¹; α ≈ 1.0–1.4×10⁻⁷ m²/s.
- 80 °C: e ≈ 590–675; α ≈ 0.75–1.0×10⁻⁷ m²/s.
- Working values: e ≈ 640, α ≈ 1.0×10⁻⁷ m²/s, ρ·c_p ≈ 2.0×10⁶ J/m³K. Melt values at 225–235 °C are not sourced (see Gaps).

**2. Derived ABS and PLA effusivity.**
- With the measured k (0.17–0.20 W/mK) and assumed typical ρ·c_p of about 1.6–2.2×10⁶ J/m³K (not sourced this session), e ≈ 520–660.
- With the calibrated ABS values (k = 0.15, ρC = 1.196×10⁶), e ≈ 425.
- PVC's tabulated 600 is consistent. TPU (≈640) on ABS or PLA with typical values therefore weights the TPU side about 49–55%. Using the low calibrated ABS value (425) it would be about 60%.

**3. Natural convection for thin strands** (Churchill–Chu with air properties at film temperature, ambient 25 °C, strand surface 100–230 °C):

| D | h_conv (W/m²K) |
|---|---|
| 0.2 mm | 88–103 |
| 0.5 mm | 45–53 |
| 1.0 mm | 29–35 |

- Linearised radiation with emissivity 0.9 (assumed) adds 8–14 W/m²K.
- Totals: about 100–115 W/m²K at D = 0.2 mm, 55–65 at 0.5 mm and 40–50 at 1 mm. An independent low-Ra correlation would differ by about 10–20%; at D ≈ 0.2 mm, Ra ≈ 0.04 is in the line-source regime.
- Strands lying on a surface or inside a coil are partly shielded, so expect lower effective h on the shielded fraction (the Costa-type λ treatment).

**4. Forced convection for a falling or moving thread** (Churchill–Bernstein, own calculation):

| Air speed | D = 0.2 mm | D = 0.5 mm |
|---|---|---|
| 0.02 m/s | ≈ 80 W/m²K | ≈ 40 W/m²K |
| 0.1 m/s | ≈ 120 | ≈ 64 |
| 0.5 m/s | ≈ 205 | ≈ 120 |
| 2 m/s (fan-like) | ≈ 360 | ≈ 220 |

  The thread falls only a few mm (tens of ms), so in-flight cooling is small (Q2 item 4). The local h around the landing point is the more important quantity.

### Gaps
- No measured TPU k, c_p or density in the melt (200–235 °C) was found. Covestro data stop at 80 °C. The c_p rise through hard-segment melting (and its latent heat, relevant to T_i) is not quantified.
- No sourced density or c_p for ABS and PLA was retrieved this session (typical handbook values about 1.04–1.05 g/cm³ for ABS and about 1.24 g/cm³ for PLA, c_p about 1.3–2.1 kJ/kgK rising with temperature; unverified here).
- The infrared emissivity of TPU was not found (0.9 is assumed).
- No measured convection coefficients for strands lying on a bed or belt, or for coiled stacks, were found. FFF models use calibrated values (e.g. 86 W/m²K) that include enclosure airflow.
