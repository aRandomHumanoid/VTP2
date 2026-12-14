# Thread bed cooling on PEI steel: conduction from a round TPU thread into the bed through a narrow contact strip, and measured cooling of strands and beads on heated beds

Labels used throughout:
- **[MEASURED]** comes from an experiment.
- **[FITTED/TUNED]** is a model parameter chosen to match data.
- **[ASSUMED]** is a model input taken without validation.
- **[DERIVED]** is computed in this note, either analytically or with the 2-D finite-volume model described under question 1.
- **[VENDOR]** is a manufacturer or seller statement.
- **[SNIPPET]** comes from a search-result summary only; the full text was not read.

Baseline case for every derived number unless stated otherwise:
- Thread: R = 0.25 mm, k_T = 0.2 W/m·K, ρc_p = 1200 × 1800 J/m³K, so α_T = 9.3e-8 m²/s and R²/α_T = 0.68 s.
- Lands at T0 = 220 °C on a bed of T_b = 60 °C; room 25 °C.
- PEI film: k_P = 0.22 W/m·K, ρ = 1270 kg/m³, c_p = 1300 J/kg·K **[ASSUMED, sources disagree on 1050–2000]**, thickness d = 0.15 mm, on steel held at T_b.
- Air in the gap: k_g = 0.032 W/m·K at a gap film temperature of about 100–140 °C, conduction only.
- Heat capacity per unit length of thread: ρc_p·πR² = 0.424 J/m·K.

---

## 1. Steady conduction from a round polymer cylinder to a flat plate through a contact strip of half-width a: constriction resistances, shape factors, and how strongly G' depends on a

### Takeaway
**Strip-only conduction (wetted strip, nothing through the air).** Three resistances per unit length add in series:

G' = 1/[1/(2a·h_c) + ln(2.2R/a)/(πk_T) + ln(1 + 2.6d/a)/(πk_P)]

- The middle term is the constriction inside the thread. The last term is spreading into a PEI film of thickness d on metal.
- G' depends on a only logarithmically, unless the interface term dominates.
- For a = 25 µm on 0.15 mm PEI, G' = 0.05–0.10 W/m·K over h_c = 2000–20,000 W/m²K **[DERIVED]**.

**In air the strip is not the main path.** For a = 12–35 µm, the thin air wedge on either side of the contact line carries about 70–99 % of the bed heat, typically about 90 %.
- This raises G' to about **0.28 W/m·K on 0.15 mm PEI over steel**, and about 0.39 W/m·K on bare metal.
- The result is almost independent of a (12–70 µm) and of h_c (1000 W/m²K to infinite) **[DERIVED]**.
- It is captured by the same series formula, with a replaced by an effective half-width a_e ≈ 1.1·R·√(k_g/k_T) ≈ 0.44R ≈ 110 µm.

### Cited Findings
- **Gas gap in cylinder-flat contacts.** The classic cylinder-on-flat "line-contact" thermal resistance model (Nuclear Engineering and Design, June 1985) explicitly includes the resistance of the gas-filled gap on either side of the contact as a function of gas pressure. This means gap conduction beside the line contact is a recognized part of cylinder-flat contact conductance. The listing did not show authors; the McGee/Schankula/Yovanovich attribution comes from the Waterloo lab's contributor page and is unconfirmed. — [SciSpace/typeset listing](https://typeset.io/papers/thermal-resistance-of-cylinder-flat-contacts-theoretical-268jnttllp); [Waterloo MHTL, G.R. McGee contributions](https://uwaterloo.ca/microelectronics-heat-transfer-laboratory/publications/contributors/grmcgee)
- **Conduction to the base dominates for an FDM road.** For ABS roads deposited in FDM, a 2-D conduction model found that "the conduction heat transfer with the foundation is dominant over the convection heat transfer with the environment". Here the foundation was a foam base plate in a 70 °C envelope. — [Sun, Rizvi, Bellehumeur & Gu 2003, SFF Symposium](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- **Smooth PEI build-sheet film thickness [VENDOR, as collected in the sibling note].**
  - 0.15 mm PEI on 0.4 mm spring steel (3DEA).
  - 0.17 mm on 0.5 mm spring steel (Fabreeko).
  - Industrial PEI film is 0.175 mm ± 20 % (Goodfellow).
  - No thickness for textured powder-coated PEI was found.
  - — [3DEA](https://www.3dea.co.nz/shop/product/double-sided-pei-powder-coated-spring-steel-magnet-build-surface/); [Fabreeko](https://fabreeko.com/collections/pei/products/fabreeko-cr-6-se-254-245-sized-dual-pei-bed); [Goodfellow](https://www.goodfellow.com/usa/pei-coil-1000039272), all via `research_notes/Thread bed adhesion and deformation/adhesion_mechanisms_and_temperature.md`
- **PEI conductivity.** 0.21–0.22 W/m·K (Ultem datasheets, via the sibling note). — [Plastics International Ultem datasheet](https://www.plasticsintl.com/media/d0wpdl3m/ultem-data-sheet.pdf)
- **Polymer-melt/metal contact resistance (meta-analysis of 224 values, injection moulding under pressure).** "Typical values of TCR are on the order of 0.0002 m²K/W, corresponding to heat transfer coefficients of 5000 W/(m²K)". The resistance rises sharply once an air gap opens on cooling (via the sibling note). — [Masato, Kazmer & Gruber 2023, Polym. Eng. Sci.](https://doi.org/10.1002/pen.26496)
- **Free strand is thermally thin.** For a free extruded filament, the radial Biot number was estimated at about 0.02, which justified a lumped cross-section. This holds for air cooling only, not for a localized bed contact. — [Prajapati, Ravoori & Jain 2018, Additive Manufacturing 24:224](https://mtl.uta.edu/files/2020/04/Prajapati-AddManu2018b.pdf)

### Inferences
**Method [DERIVED].** I wrote a 2-D finite-volume conduction model of the thread cross-section.
- **Domain.** Half-domain with symmetry at x = 0, x out to 1–1.5 mm, non-uniform Cartesian grid.
- **Grid.** Cells are 0.25 µm vertically and 0.5 µm laterally at the contact, growing to 4–20 µm away from it.
- **Thread geometry.** A disc of radius R truncated so that its bottom chord has half-width a.
- **Contact strip.** Interface conductance h_c (TPU to PEI).
- **Beneath.** A PEI layer of thickness d, with its bottom at T_b (steel treated as isothermal). For "bare metal", d = 0.
- **Air.** Optional air with conduction only in the region between the thread's lower half and the bed, up to the thread's centre height. A gas temperature-jump allowance M = 0.4 µm was included; the result changed by only 1 %.
- **Steady G'.** Defined as Q'/(T̄ − T_b) with uniform volumetric heat loss in the thread and the upper surface adiabatic. This is the "mean-temperature" conductance a lumped model needs.
- **Grid convergence.** G' = 0.2000, 0.2015 and 0.2021 W/m·K on three successively halved grids.
- **Script location.** `thread_bed_fv.py (in a temporary scratch folder of the research session)`. This folder is temporary; copy it if it is to be kept.

**Half-plane building block [DERIVED, standard conformal mapping].**
- An isothermal strip of half-width a on an otherwise insulated half-plane has T − T_s = (Q'/πk)·Re[arccosh(z/a)].
- The far field is T − T_s ≈ (Q'/πk)·ln(2r/a). The strip acts like a line source with an equivalent radius of a/2.
- Cutting this off at r ~ R inside the cylinder gives the form G' = πk/ln(C·R/a).

**Internal constriction of the cylinder [DERIVED, numerical fit]:** R'_T = ln(C_T·R/a)/(πk_T).
- C_T values: 2.39 at a/R = 0.025, 2.36 at 0.05, 2.24 at 0.1, 2.17 at 0.2, 2.04 at 0.4.
- C_T ≈ 2.2 is good to about ±5 % in G'.
- G' on an isothermal plate with perfect contact (k_T = 0.2) is 0.138, 0.163, 0.201, 0.264 and 0.386 W/m·K for a = 6.25, 12.5, 25, 50 and 100 µm.
- Doubling a raises G' by only about 20–30 %.
- At a = 25 µm, R'_T ≈ 5.0 m·K/W.

**Spreading into a PEI film on metal [DERIVED].**
- For d ≫ a: R'_P = ln(C_P·d/a)/(πk_P), with C_P = 2.57–2.69 numerically. The image-method value is 8/π = 2.55.
- Example: d = 150 µm, a = 25 µm gives R'_P = 3.96 m·K/W, comparable to the thread's own 4.96.
- ln(1 + 2.6d/a) covers small d as well, within about 11 %.

**Interface term.** R'_i = 1/(2a·h_c).
- The current simulator setting (h_c = 2000 W/m²K, 2a = 50 µm) gives R'_i = 10 m·K/W.
- The simulator's G' = h_c·w = 0.1 W/m·K ignores R'_T (and R'_P). Adding R'_T on bare steel gives 0.066 W/m·K (numerical).
- The series formula matches the full numerical model within about 2 %. For example, at a = 25 µm, h_c = 5000 W/m²K, d = 150 µm: formula 0.077, numerical 0.076 W/m·K.

**Strip-only G' (W/m·K, no air conduction) [DERIVED].**

| a (µm) | bare steel h_c=1000 | 2000 | 5000 | 20 000 | ∞ | 0.15 mm PEI h_c=1000 | 2000 | 5000 | 20 000 | ∞ |
|---|---|---|---|---|---|---|---|---|---|---|
| 12.5 | 0.022 | 0.038 | 0.070 | 0.121 | 0.163 | 0.019 | 0.032 | 0.052 | 0.075 | 0.090 |
| 25 | 0.040 | 0.066 | 0.110 | 0.165 | 0.201 | 0.034 | 0.052 | 0.076 | 0.099 | 0.112 |
| 35 | 0.053 | 0.086 | 0.136 | 0.193 | 0.227 | 0.045 | 0.065 | 0.091 | 0.115 | 0.127 |
| 70 | 0.096 | 0.145 | 0.212 | 0.276 | 0.311 | 0.076 | 0.105 | 0.137 | 0.162 | 0.174 |

**With air conduction in the wedge under the thread, G' (W/m·K) and the share carried by the wetted strip [DERIVED].**
- **Bare metal:** 0.38–0.46.
  - a = 25 µm: 0.390 at h_c = 1000 W/m²K and 0.407 at infinite h_c.
  - The strip carries only 2–23 % of the heat.
- **0.15 mm PEI on steel:** 0.273–0.304.
  - a = 25 µm, h_c = 5000 W/m²K: 0.276.
  - The strip share is 1–39 %. It exceeds about 22 % only at a = 70 µm.
- **Why the wedge carries so much.** The wedge is thin: the gap is (x² − a²)/2R ≈ 3.8 µm at x = 2a and 19 µm at x = 4a. Its local conductance k_g/δ is therefore 1,600–8,000 W/m²K, comparable with or larger than any plausible h_c. The limiting resistance becomes the polymer's own spreading resistance on both sides.
- **The wedge's effective width scales as a_e ≈ 1.1·R·√(k_g/k_T).** On bare metal (a = 25 µm), G'/k_T = 2.57, 2.02 and 1.63 for k_g/k_T = 0.32, 0.16 and 0.08. The closed form πk_T/ln(2.1R/a_e) reproduces these within 1–5 %. This is the same √(k_fluid/k_solid) scaling known from gas-filled packed beds; that analogy is not sourced here.
- **Robustness checks [DERIVED].**
  - **Gas rarefaction.** M = 0.4–1 µm changes G' by −1 to −2 %.
  - **Extra effective gap standing in for textured-PEI roughness (2/5/10/20 µm):** G' = 0.27/0.26/0.25/0.23 W/m·K.
  - **Air conduction limited to within 25/62/125/250 µm of the bed:** G' = 0.18/0.21/0.24/0.28 W/m·K. Even the first 25 µm of wedge doubles the strip-only value.
  - **Thread radius 0.15/0.25/0.40 mm (a = 0.1R, h_c = 5000 W/m²K):**
    - With air: 0.38/0.39/0.39 W/m·K on bare metal; 0.24/0.28/0.31 W/m·K on PEI.
    - Strip-only: 0.085/0.110/0.132 W/m·K on bare metal; 0.060/0.076/0.091 W/m·K on PEI.
- **Effect of PEI thickness with the wedge [DERIVED].**

  | d (µm) | 0 | 25 | 50 | 100 | 150 | 250 | 400 |
  |---|---|---|---|---|---|---|---|
  | G' with wedge (W/m·K) | 0.390 | 0.357 | 0.334 | 0.300 | 0.276 | 0.246 | 0.218 |
  | G' strip-only (W/m·K) | 0.110 | 0.093 | 0.086 | 0.079 | 0.076 | 0.072 | 0.069 |

  The fit R'_P,wedge = ln(1 + d/(1.3·a_e))/(πk_P), with 1.3·a_e ≈ 140 µm, reproduces the wedge row within 3 %.
- **Radiation and convection in the wedge are negligible [DERIVED].** Radiation across the wedge is about 10 W/m²K, against k_g/δ ≥ 300 W/m²K for δ ≤ 100 µm. Buoyant convection cannot develop in sub-100 µm gaps, so pure conduction is the right model there.
- **Hovering threads.** Because the wedge dominates, a thread hovering a few tens of µm above the bed should still lose most of the bed heat. The 20 µm extra-gap run still gave about 80–85 % of the touching value. This is a tentative inference; such runs kept a small wetted strip.

### Gaps
- I could not retrieve Yovanovich's (or Muzychka & Yovanovich's) closed-form cylinder-flat constriction and gap-conductance expressions; the book chapter returned 403. The formulas above are derived and checked numerically, not quoted.
- No measurement of bed conductance per unit length for a round polymer thread on a flat plate was found.
- The interface conductance of a wetted, gravity-loaded molten TPU contact on PEI is unmeasured. The 5000 W/m²K melt-mould figure is for pressurised injection moulding. With the air wedge, h_c hardly matters for a ≤ 35 µm.
- Textured powder-coat PEI thickness and roughness are unknown and were only bracketed (d = 0–0.4 mm; extra gap up to 20 µm).
- Temperature dependence of k_TPU in the melt was not included (sibling notes give 0.17–0.20 W/m·K at 80 °C).

---

## 2. Transient behaviour over 0–5 s for a 0.5 mm TPU thread at 220 °C placed on a 60 °C bed; when a lumped model is adequate and how to choose its bed conductance

### Takeaway
There is a short spike at contact, due to the 1-D contact across the strip and the near-contact air.
- The effective G'(t) = Q'/(T̄ − T_b) then settles to its steady value within about 0.1–0.3 s (0.15–0.45·R²/α).
- After that, the mean temperature decays almost exponentially with τ = ρc_pπR²/(G'_bed + G'_air).
- A one-temperature model therefore follows the full 2-D mean temperature to within about 0.06 s in the times to 150 °C and 100 °C, **provided G'_bed includes the thread's internal constriction resistance**, i.e. the steady or slowest-mode value from question 1.
- **Physical (air-wedge) case on 0.15 mm PEI at T_b = 60 °C:** T̄ reaches 150 °C at about 0.7 s and 100 °C at about 1.7 s.
- **Strip-only physics:** 1.4 s and 3.2 s.
- **Current simulator (lumped, G' = 0.1 plus h = 50 on the full perimeter):** 1.2 s and 2.7 s.
- **Free strand in air:** 2.4–4 s and 5–9 s.

### Cited Findings
- **Measured free-strand air cooling [MEASURED by IR, then FITTED].** Prajapati et al. measured ABS strands in the nozzle-to-bed gap (0.4 and 0.6 mm nozzles, 215 °C, no active cooling). The fitted heat transfer coefficients were "in the 20–40 W/m²K range". The authors attribute values above free convection to air motion from the strand's descent and to radiation. Example in the paper: h_eff = 31 W/m²K. — [Prajapati, Ravoori & Jain 2018](https://mtl.uta.edu/files/2020/04/Prajapati-AddManu2018b.pdf)
- **Air near a heated bed is close to bed temperature [FITTED].** Ramos et al. matched IR data on PLA specimens printed on a 60 °C bed with natural-convection h = 25 W/m²K. Their best fit used an air temperature equal to the bed surface temperature (56 °C) at the specimen sides and 27 °C at the top. h = 30 W/m²K with 60 °C sides also fitted. — [Ramos, Mittermeier & Kiendl 2023, arXiv 2305.04307](https://arxiv.org/pdf/2305.04307)
- **Bed surface runs below the setpoint [MEASURED].** "Even though the temperature of the printing bed was set to 60 °C, the temperature which was measured on the surface of the bed with the thermal camera was equal to 56 °C" (room 25 °C). — [Ramos et al. 2023](https://arxiv.org/pdf/2305.04307)
- **Lumped vs 2-D models against a thermocouple [MEASURED].** For a single ABS filament on an FDM foam base, the measured cooling "exhibits more similarity to the lumped capacity model predictions" at high temperatures. At lower temperatures it follows the 2-D model. Both models used h = 75 W/m²K. — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- **1-D interface temperature on a PEI film (sibling note) [DERIVED there].** A 0.10–0.20 mm PEI film on spring steel holds the effusivity-weighted interface temperature (about 142 °C for a 210 °C melt) only until heat crosses the film. With d = 0.15 mm the interface reads about 141 °C at 30 ms, 135 °C at 0.1 s, 117 °C at 0.3 s and 95 °C at 1 s. This is a 1-D (flat) contact; a narrow strip relaxes faster because of lateral spreading. — `research_notes/Thread bed adhesion and deformation/adhesion_mechanisms_and_temperature.md`

### Inferences
**Time scales [DERIVED].**
- a²/α_T is 1.7, 6.7 and 13 ms for a = 12.5, 25 and 35 µm. This is the 1-D contact phase.
- d²/α_P = 0.17 s for a 0.15 mm PEI film. Heat reaches the steel after this.
- R²/α_T = 0.68 s. The constriction field fills the thread on this scale.
- **Before ~a²/α:** the strip behaves as a 1-D contact, with Q'(0+) = 2a·h_c·(T0 − T_b), about 40 W/m for h_c = 5000 W/m²K.
- **Between a²/α and ~R²/α:** the 2-D quasi-steady constriction grows logarithmically. For an isothermal strip on a half-plane, G'(t) ≈ πk/ln(2.25·√(αt)/a). This comes from the classical long-time result for a constant-temperature cylinder, with the strip's equivalent radius a/2; I recalled it rather than re-verified it. It agrees with the numerical model within about 15 % at 0.1 s.

**Full 2-D transient, T0 = 220 °C, T_b = 60 °C, room 25 °C [DERIVED].**
- **Air-wedge case:** 0.15 mm PEI, h_c = 5000 W/m²K, h = 50 W/m²K on the upper half to 25 °C, wedge air initially at T_b.
- **Strip-only case:** the rest of the perimeter has h = 50 W/m²K to 25 °C.

| Case | Q' at 1 ms / 10 ms / 0.1 s / 0.3 s / 1 s / 2 s (W/m) | G'(t) = Q'/(T̄−T_b) at 1 ms / 10 ms / 0.1 s / 0.3 s / 1 s (W/m·K) | T̄ at 0.5 / 1 / 2 / 5 s (°C) | t to 150 °C / 100 °C (s) |
|---|---|---|---|---|
| Air wedge (recommended physics) | 145 / 83 / 45 / 34 / 19 / 8.6 | 0.91 / 0.53 / 0.31 / 0.28 / 0.27 | 165 / 131 / 91 / 59 | 0.69 / 1.71 |
| Same, lumped with G'_bed = 0.276 + G'_air = 50·πR = 0.039 | – | – | – / 134 / 93 / – | 0.75 / 1.76 |
| Strip only, 0.15 mm PEI, h_c = 5000 | 26 / 18 / 12.5 / 10.8 / 8.0 / 5.2 | 0.163 / 0.111 / 0.081 / 0.077 / 0.075 | 190 / 166 / 130 / 73 | 1.41 / 3.18 |
| Same, lumped (G' = 0.076 + 50·perimeter) | – | – | – / 167 / 129 / – | 1.40 / 3.14 |
| Strip only, bare steel, h_c = 2000 (the simulator's h·w with internal conduction) | 14.6 / 12.8 / 10.8 / 9.6 / 7.2 / 4.8 | 0.091 / 0.081 / 0.070 / 0.067 / 0.066 | 192 / 169 / 133 / 76 | 1.49 / 3.36 |
| Simulator now (lumped, G'_bed = 0.1, h = 50 on the full perimeter to 25 °C) | – | – | τ = 2.38 s, T_∞ = 45 °C | 1.21 / 2.74 |
| Free strand, lumped h = 50 W/m²K | – | – | τ = 5.4 s | 2.40 / 5.16 |
| Free strand, lumped h = 30 W/m²K (Prajapati range) | – | – | τ = 9.0 s | 4.00 / 8.60 |

**When a lumped model is adequate [DERIVED].**
- For air cooling, Bi = hR/k ≈ 0.06, so lumped is fine.
- For the bed contact, the local Biot number is large. A large share of the thread-to-steel temperature drop lies inside the thread, concentrated within about a_e of the contact:
  - about 70 % with the wedge on 0.15 mm PEI;
  - all of it on bare metal;
  - about 40 % in the strip-only picture with h_c = 5000 W/m²K, where the interface and PEI take the rest.
- The bulk of the cross-section stays nearly uniform.
- So a lumped T̄ is adequate for bulk stiffness and floppiness, but **only** if G'_bed is the constriction-inclusive conductance.
- Using h_c·w alone overstates G' by about 1.5× in the strip-only picture (0.1 against 0.066 W/m·K). It also misses the 3× larger wedge path.
- The early spike above the steady G' removes only about 1–3 % of the thread's heat content (0.424 J/m·K × 160 K ≈ 68 J/m), so no early-time correction is needed for T̄.

**Choosing the lumped G' [DERIVED].**
- Use the uniform-loss steady value (question 1) or the slowest-mode value. The slowest mode was 4 % lower in the wedge case: 0.265 against 0.276 W/m·K, τ_bed-only = 1.60 s.
- Either reproduces t150 and t100 within about 0.06 s.
- The lumped equation is ρc_pπR²·dT̄/dt = −G'_bed(T̄ − T_bs) − h_up·πR·(T̄ − T_air), where T_bs is the bed surface temperature.

**Bed temperature [DERIVED].**
- G' itself does not depend on T_b (the problem is linear apart from k(T)).
- Times in the air-wedge model:

  | T_b (°C) | 40 | 60 | 80 | 110 |
  |---|---|---|---|---|
  | t to 150 °C (s) | 0.60 | 0.69 | 0.82 | 1.11 |
  | t to 100 °C (s) | 1.40 | 1.71 | 2.22 | 5.92 |

- At T_b = 110 °C the thread's asymptote is about 99 °C, so it barely reaches 100 °C.

**Implication for the "stays floppy longer" observation [inference].**
- For a thread actually lying on PEI/steel, the physics gives faster bulk cooling than the simulator: G'_total ≈ 0.31 against 0.18 W/m·K.
- So the slow stiffening seen in real prints is probably not caused by too strong bed cooling in the simulator. Likelier causes:
  - Thread portions not in bed contact (spans, loops) cool at the free-strand rate, τ ≈ 5–9 s.
  - Threads resting on earlier, still-warm threads: see question 6.
  - TPU's stiffening lags temperature. This is to be checked against the sibling TPU relaxation notes; it is not established here.
- The simulator also double-counts air loss from the lower half to 25 °C. In reality that surface exchanges with the 56–60 °C bed region through the wedge.

### Gaps
- No measured cooling curve exists for a round, free-fallen thread lying on a heated bed, TPU or otherwise.
- The long-time constant-temperature cylinder formula (Carslaw & Jaeger) was recalled, not re-verified from the text.
- The PEI specific heat is uncertain (1050–2000 J/kg·K). It affects only the first ~0.3 s.

---

## 3. How FFF thermal models represent bead-to-bed heat transfer: contact coefficients and contact widths used, and whether they are measured or tuned

### Takeaway
- Published FFF models span almost two orders of magnitude for "bed contact":
  - 10–30 W/m²K, either calibrated or taken from literature.
  - 1500 W/m²K as a high case.
  - Perfect contact (a Dirichlet boundary at bed temperature).
  - A plain convection coefficient.
- Values are mostly assumed or tuned, almost never measured directly.
- They apply over the flat bottom of a squashed bead, which is several hundred µm wide, so they do not transfer to a round thread with a 25–70 µm strip.
- None of the retrieved models includes the air-wedge path.

### Cited Findings
- **Costa, Duarte & Covas 2015.** They studied convection and radiation with the environment, conduction with the support and between adjacent filaments, radiation between filaments, and convection with entrapped air. — [Costa, Duarte & Covas 2015, Virtual Phys. Prototyp. 10:35 (record)](https://oasisbr.ibict.br/vufind/Record/RCAP_70026d0adbbae90671bfc71e88cf7800)
- **Costa's coefficients as reported by others.**
  - A later model cites Costa et al. 2015 for a print-bed contact conductance h_contact = 30 W/m²K **[ASSUMED from literature]**. — [Huseynov, Al-Shaikh Ali & Fidan 2023, SFF Symposium](https://utw10945.utweb.utexas.edu/sites/default/files/2023/071%20ThermalSimulationoftheMaterialExtrusionProcesswithDifferentPrintBedBoundaryConditions.pdf)
  - Costa's natural-convection coefficients "varied between a fairly large range (5–60 W/m²·K)", which "was not experimentally validated". — [Ramos et al. 2023](https://arxiv.org/pdf/2305.04307)
- **Huseynov et al. 2023 bed boundary-condition comparison.**
  - Cases compared: bed contact h = 30 W/m²K, h = 1500 W/m²K, perfect contact (first-layer nodes at bed temperature), and explicitly modelled beds of several sizes.
  - Holding a constant bed temperature led to first-layer errors "of up to 7 °C".
  - With 30 W/m²K the elements cooled slowly and did not reach the bed temperature.
  - All values **[ASSUMED]**. — [Huseynov et al. 2023](https://utw10945.utweb.utexas.edu/sites/default/files/2023/071%20ThermalSimulationoftheMaterialExtrusionProcesswithDifferentPrintBedBoundaryConditions.pdf)
- **Large-format calibration [FITTED to thermocouples].** For a large-format PETG/CF wall, conductances of 1–100 W/m²K were tested. "A conductance (C) value of 10 W/m2K produces thermal histories with minimal error" against wall/bed interface thermocouples over 4000 s. — [Robles Poblete et al. 2023, Materials 16:6486](https://www.mdpi.com/1996-1944/16/19/6486/html)
- **Perfect bed contact.** Ramos et al. applied the heated bed as a Dirichlet boundary (perfect contact) and calibrated only the convection: h = 25 W/m²K, air at bed temperature near the bed. — [Ramos et al. 2023](https://arxiv.org/pdf/2305.04307)
- **Early lumped models.** Sun et al. 2003 / Bellehumeur group used lumped-capacity and 2-D models with h = 75 W/m²K for a road on the foam base. In the 2-D model, conduction to the foundation dominated convection. — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- **How other studies treated the bed (Ravoori et al.'s review).**
  - One analytical model "accounts for filament-to-bed heat transfer only through a convective heat transfer coefficient".
  - Another analysed heat transfer between filaments, and between filament and bed, "based on areas of contact".
  - Their own IR measurements (PLA on a 60 °C base, nozzle at 205 °C) showed that both the deposited filament's heat and conduction from the hot nozzle tip set the substrate temperature.
  - — [Ravoori, Lowery, Prajapati & Jain 2019, Polymer Testing 73:439](https://mtl.uta.edu/files/2020/04/Ravoori-PolyTest2019.pdf)
- **Lepoivre/Sobotka group [SNIPPET].** Thermocouples sat under the substrate, and a 2-D finite-difference model "highlight[s] the key role of thermal contact resistance in the evolution of the interface temperature". A related paper used 0.25 mm thermocouples 0.45 mm below the substrate surface and modelled a surface temperature rise of 3.5–5 °C. — [HAL hal-03708235](https://hal.archives-ouvertes.fr/hal-03708235v1); [Int. J. Mater. Form. 2021](https://link.springer.com/article/10.1007/s12289-021-01645-5)
- **Melt-on-metal contact resistance reference.** About 2×10⁻⁴ m²K/W (h ≈ 5000 W/m²K), for pressurised moulding. — [Masato et al. 2023](https://doi.org/10.1002/pen.26496)

### Inferences
- **FFF "bed h" values do not transfer to a round thread [DERIVED].** FFF values were tuned for flattened beads with a large flat contact, so they cannot be reused.
  - Applying 30 W/m²K over a 0.4 mm-wide bead bottom gives only 0.012 W/m·K, an order of magnitude below even the strip-only estimate for a round thread.
  - Applying 1500 W/m²K over 0.4 mm gives 0.6 W/m·K for the interface alone. That is the same order as the flat-bead totals in question 5 (0.37–0.52 W/m·K).
  - The calibrated 10–30 W/m²K values probably absorb other effects: bed surface below setpoint, partial detachment and warping, and long-time scales in large-format work.
- **The simulator's h_c = 2000 W/m²K** sits inside the melt-mould range (10³–10⁴ W/m²K). For a round thread it hardly matters once the wedge path is present: G' changes by less than 3 % over h_c = 1000–∞ for a ≤ 35 µm.

### Gaps
- Not retrieved, so I cannot report their bed-contact values or what they were based on:
  - Costa et al. 2017 (J. Mater. Process. Technol.; the repository link redirected to a dead host). It may hold the contact-fraction λ values.
  - Zhang et al. 2017, Cattenone et al. 2019, D'Amico & Peterson 2018, Brenken et al. 2019, Compton et al. 2017 (BAAM; "Compton 2014" is probably this paper).
  - Zhou et al. 2016/2017, Xia et al. 2018, and the Turner/Gold 2014 review.
- No source reported a directly measured bead-to-bed contact conductance for a desktop printer bed.

---

## 4. Measured cooling curves of single strands or first-layer beads on heated beds (any thermoplastic, ideally TPU)

### Takeaway
- Published single-strand cooling curves are scarce. None was found for TPU, or for a round thread on a PEI/steel bed at 40–110 °C.
- **Usable anchors:**
  - An ABS filament on an FDM foam base (70 °C envelope, 270 °C extrusion) reached Tg in about 3 s.
  - ABS weld zones stay above Tg for about 1 s.
  - Free ABS strands lose heat at h_eff = 20–40 W/m²K.
  - Bed surfaces read about 4 °C below setpoint, and the air near the bed is close to bed temperature.
- These anchors are consistent with model times of 0.7–1.4 s to 150 °C and 1.7–3.2 s to 100 °C for a 0.5 mm TPU thread on PEI/steel at 60 °C.
- That is a 1.6–5× faster approach to 100 °C than for a free strand. With the air-wedge physics against h = 50 W/m²K it is about 3×.

### Cited Findings
- **Single ABS filament on an FDM foam base [MEASURED].**
  - Setup: Stratasys FDM 2000, ABS P400 at 270 °C, envelope 70 °C, no support layers.
  - Measurement: 0.003" (76 µm) K-type thermocouples embedded in the foam base, sampled at 1000 Hz.
  - Result: "The filament reached Tg in about three seconds". The data fell between lumped and 2-D model predictions with h = 75 W/m²K.
  - — [Sun, Rizvi, Bellehumeur & Gu 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- **Same group, 2008 paper.** Sintering mattered only for the very short time the filament was above the critical sintering temperature (abstract-level). — [Sun et al. 2008, Rapid Prototyping J. 14:72](https://www.doi.org/10.1108/13552540810862028)
- **ABS weld zones, IR thermography [MEASURED].** Under typical conditions the weld temperature "decreases at a rate of approximately 100 °C" (the abstract omits the time unit) and "remains above the glass transition temperature for approximately 1 s". These were road-on-road welds, not first layers. — [Seppala & Migler 2016, Additive Manufacturing 12A (NIST record)](https://www.nist.gov/node/1089136)
- **Free strand in the nozzle-to-bed gap [MEASURED by IR].** h_eff = 20–40 W/m²K for ABS, 215 °C nozzle, no fan. — [Prajapati et al. 2018](https://mtl.uta.edu/files/2020/04/Prajapati-AddManu2018b.pdf)
- **Bed surface and near-bed air.** Bed surface 56 °C at a 60 °C setpoint [MEASURED by IR]. Air at the specimen sides fitted best at bed temperature [FITTED]. — [Ramos et al. 2023](https://arxiv.org/pdf/2305.04307)
- **PLA "bed" under deposition.** IR on a PLA base at 60 °C with a 205 °C nozzle showed a substrate temperature rise that depended on raster speed. Heat from the nozzle tip also contributed. — [Ravoori et al. 2019](https://mtl.uta.edu/files/2020/04/Ravoori-PolyTest2019.pdf)
- **Vanaei et al. [SNIPPET].** They measured single PLA filament and wall temperatures with IR and K-type thermocouples. Full texts were inaccessible (403), so no numbers are taken from them. — [Vanaei et al. 2021, J. Appl. Polym. Sci. e49747 (record)](https://typeset.io/pdf/experimental-study-of-pla-thermal-behavior-during-fused-4dnce2rxnm.pdf)
- **Bed setpoint accuracy [VENDOR, SNIPPET].** A filament vendor notes that printer bed sensors can misread by 5–10 °C. — [Polymaker wiki](https://wiki.polymaker.com/the-basics/3d-slicers/build-plate-temperature)

### Inferences
- **Consistency check [DERIVED].** For comparison, the 0.5 mm TPU thread on a 60 °C PEI bed takes 1.7 s (air-wedge model) to 3.2 s (strip only) to reach 100 °C from 220 °C. Two points make this consistent with the measurements:
  - ABS needs about 3 s from 270 °C to Tg (~100 °C) on a poorly conducting foam base in a 70 °C envelope.
  - Thin FFF welds stay above Tg for about 1 s.
- The data cannot discriminate between the strip-only and wedge pictures, because the substrates (foam, earlier roads) and geometries (flattened roads) differ.
- **Bed vs free strand [DERIVED].** On the bed, the thread reaches 100 °C 1.6–5× sooner than a free strand.
  - Free strand: 5.2 s at h = 50 W/m²K, 8.6 s at h = 30 W/m²K.
  - On the bed: 1.7 s with the wedge, 3.2 s strip-only.
- **Implication for the simulator.** A sagging span or loop that does not touch the bed behaves like the free strand, and that matches the reported floppiness.
- **Lower bed-surface temperature.** A bed surface 4–10 °C below setpoint shortens these times slightly.

### Gaps
- No TPU strand or bead cooling curves were found.
- No single-strand curves on metal or PEI beds at controlled bed temperatures of 40–110 °C were retrieved.
- Not retrieved: Kousiatza & Karalekas 2016 (FBG and thermocouples), Ferraris et al. 2019 (CIRP thermography), Compton et al. 2017, Costa et al. 2017, and the Vanaei papers' numbers.

---

## 5. How bed heat flow scales with contact width, and a squashed (flattened) bead compared with a round thread

### Takeaway
- **Strip-only physics.** G' grows almost linearly with a when the interface limits (h_c ≤ 2000 W/m²K). It grows only logarithmically when conduction limits (high h_c): +20–30 % per doubling of a.
- **With the air wedge.** A round thread's G' is insensitive to a until a exceeds a_e ≈ 0.44R (≈ 110 µm). Sagging or flattening adds little bed conductance unless the thread really squashes.
- **Flattened FFF bead (0.5 × 0.2 mm).** G' is 0.37–0.52 W/m·K with the wedge, and its cross-section is half that of the round thread. Its bed time constant is therefore about 0.4–0.6 s against 1.3–1.6 s, roughly 3× faster. FFF first-layer data thus overstate how fast a free-fallen round thread cools.

### Cited Findings
- **Known contact width.** Frozen capillary/Hopper spreading gives a 25–70 µm contact for this thread (task context; earlier research). — sibling notes in `research_notes/Thread bed adhesion and deformation/`
- **FFF beads are flat.** FFF beads are flattened roads deposited at zero air gap, e.g. "all parts were built using tip 12 with zero air gap". FFF bed data therefore refer to a wide flat contact. — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)

### Inferences
**Round thread, a = 12.5 → 70 µm on 0.15 mm PEI [DERIVED].**

| | h_c = 1000 | h_c = 5000 | h_c = ∞ |
|---|---|---|---|
| Strip only, G' (W/m·K) | 0.019 → 0.076 (≈ proportional to a) | 0.052 → 0.137 | 0.090 → 0.174 |
| With wedge, G' (W/m·K) | 0.276 → 0.273 | 0.277 → 0.291 | 0.278 → 0.304 |

**Flattened bead [DERIVED].** Stadium shape 0.5 mm wide × 0.2 mm high (flat contact half-width ≈ 0.15 mm), area 0.0915 mm², on 0.15 mm PEI.

| h_c (W/m²K) | 1000 | 5000 | 20 000 | ∞ |
|---|---|---|---|---|
| Strip only, G' (W/m·K) | 0.171 | 0.310 | 0.370 | 0.399 |
| With wedge, G' (W/m·K) | 0.371 | 0.466 | 0.506 | 0.523 |
| Bed-only slowest-mode τ, strip only (s) | 1.17 | 0.67 | 0.57 | 0.53 |
| Bed-only slowest-mode τ, with wedge (s) | 0.56 | 0.46 | 0.43 | 0.42 |

- For the flat bead the wetted contact carries 38–65 % of the heat, so h_c matters again. For the round thread it carries about 10 %.
- **Round thread for comparison:** bed-only slowest-mode τ = 1.60 s with the wedge, 5.6 s strip-only at h_c = 5000 W/m²K.
- **Scaling summary.**
  - Strip-limited contacts: G' ∝ a·h_c.
  - Conduction-limited contacts: G' ∝ 1/ln(R/a).
  - Wedge-dominated contacts: G' ∝ k_T/ln(2/√(k_g/k_T)), roughly independent of a and only weakly dependent on R through the PEI term.

### Gaps
- No experiments compare bed cooling of round vs flattened strands of the same material.
- The stadium cross-section is an idealisation of real first-layer bead shapes.

---

## 6. Recommended G' for a one-temperature-per-vertex rod model (and a radial-shell variant), with required inputs

### Takeaway
**Recommended bed conductance per unit length of thread in contact [DERIVED; fits the 2-D model within about 5 %]:**

G'_bed = 1 / [ ln(2.1·R/a_e)/(π·k_T) + ln(1 + d/(1.3·a_e))/(π·k_P) + R'_i ]

- a_e = max(a, 1.1·R·√(k_g/k_T)).
- R'_i = 1/(2a·h_c) only when a ≥ a_e (a really squashed thread). Otherwise R'_i ≈ 0, because the air wedge bypasses the interface.

For a squashed contact (a ≳ a_e), also evaluate the strip-only form and take the larger value:

G'_strip = 1/[1/(2a·h_c) + ln(2.2R/a)/(πk_T) + ln(1 + 2.6d/a)/(πk_P)]

**Numbers for the NinjaFlex case:** R = 0.25 mm, k_T = 0.2 W/m·K, k_g = 0.032 W/m·K, so a_e = 110 µm.
- 0.15 mm PEI on steel: G'_bed ≈ 0.28 W/m·K.
- Bare metal: G'_bed ≈ 0.40 W/m·K.
- Range over d = 0.05–0.4 mm and roughness: 0.22–0.34 W/m·K.

This is about 2.8× the current 0.1 W/m·K. Combined with air loss applied to the upper half only (≈ πR·h, h ≈ 25–50 W/m²K), the bed time constant is about 1.3–1.4 s instead of about 2.4 s.

### Cited Findings
- **Upper-surface air loss.** Use h ≈ 20–40 W/m²K, including radiation (free strand, measured). — [Prajapati et al. 2018](https://mtl.uta.edu/files/2020/04/Prajapati-AddManu2018b.pdf)
- **Bed-region air.** Use h ≈ 25 W/m²K with near-bed air at about bed temperature (fitted). — [Ramos et al. 2023](https://arxiv.org/pdf/2305.04307)
- **Bed surface temperature.** It may be about 4 °C below setpoint (measured on one printer). — [Ramos et al. 2023](https://arxiv.org/pdf/2305.04307)
- **PEI film thickness.** Typically 0.15–0.175 mm on smooth sheets [VENDOR, via sibling note]. — [3DEA](https://www.3dea.co.nz/shop/product/double-sided-pei-powder-coated-spring-steel-magnet-build-surface/); [Fabreeko](https://fabreeko.com/collections/pei/products/fabreeko-cr-6-se-254-245-sized-dual-pei-bed)

### Inferences
**Inputs required.**

| Input | What it is | Value or source |
|---|---|---|
| R | Thread radius | Simulator input |
| a | Wetted contact half-width from the adhesion/spreading model | 12–35 µm; enters only when a ≥ a_e |
| k_T(T̄) | Thread conductivity | About 0.17–0.2 W/m·K |
| k_g | Air conductivity at the film temperature (T̄ + T_b)/2 | About 0.030–0.034 W/m·K |
| k_P, d | Bed polymer coating conductivity and thickness | d = 0 for bare metal; for glass beds a time-dependent term would be needed instead of this one, not covered here |
| h_c | Interface conductance | Matters only for squashed contacts |
| T_bs | Bed surface temperature | About the setpoint minus a few K |
| h_up, T_air | Upper-half air coefficient and air temperature | Between room and bed temperature |

**Lumped vertex equation [DERIVED].**

ρc_p·πR²·dT̄/dt = −G'_bed·(T̄ − T_bs) − h_up·πR·(T̄ − T_air)

- Apply this to the in-contact length only.
- Vertices not touching anything use h·2πR to room air.
- If the simulator wants to keep its current split (h = 50 W/m²K on the whole non-contact perimeter to 25 °C), the strip-only G'_strip is the consistent partner. That variant gave t100 = 3.2 s, against 1.7 s for the wedge physics, so it understates cooling on the bed.

**No early-time correction is needed for T̄ [DERIVED].** After about 0.1–0.3 s the lumped model with this G' tracks the 2-D mean temperature: t150 0.75 against 0.69 s, t100 1.76 against 1.71 s.

**Thread on a previously laid thread [DERIVED estimate, not run in the 2-D model].**
- Two TPU cylinders in line contact have two TPU constriction terms in series and no PEI term: G'_TT ≈ πk_T/[2·ln(2.1R/a_e)] ≈ 0.2 W/m·K.
- The pair equalises in about (ρc_pπR²/2)/G'_TT ≈ 1 s.
- After that, the pair cools through the lower thread's bed contact with doubled heat capacity, τ ≈ 2.7 s.
- Piles three or more threads high approach air cooling, τ ≈ 5–9 s.
- This is a plausible source of the "stays floppy longer" observation.

**Radial-shell variant [DERIVED].**
- With N concentric shells, connect G'_bed between the outermost shell and the bed.
- Reduce the constriction term only by the bulk radial resistance the shells already represent. Under uniform cooling, T̄ − T_surface,mean = Q'/(8πk_T): 1/(8πk_T) ≈ 0.2 m·K/W, under 10 % of the about 2.5–5 m·K/W constriction term.
- So R'_T,shell ≈ ln(2.1R/a_e)/(πk_T) − 1/(8πk_T).
- Axisymmetric shells cannot represent the contact constriction, which is an angular, local effect. They add little for bed cooling; their only real gain is the small radial lag for air cooling (Bi ≈ 0.06).
- If the contact-skin temperature is needed for adhesion or weld laws, add a separate low-capacity contact node rather than shells. A quasi-steady estimate of the bed-side interface temperature is T_int ≈ T_bs + G'_bed·(T̄ − T_bs)·R'_P, where R'_P is the PEI term. This is about 100 °C when T̄ = 200 °C on 0.15 mm PEI. Early-time values approach the effusivity-weighted 140–150 °C from the sibling note.

**Optional time-dependent form [DERIVED, approximate].**

G'(t) = 1/[R'_i + ln(1 + min(2.25·√(α_T·t), 2.2R)/a)/(πk_T) + ln(1 + min(2.25·√(α_P·t), 2.6d)/a)/(πk_P)]

- This is for the strip-only picture.
- Valid for t ≳ a²/α, a few ms. Within about ±15 % of the 2-D model at 0.1 s.
- The PEI term vanishes for d = 0.
- With the wedge, the numerical G'(t)/G'_ss is 3.3 at 1 ms, 1.9 at 10 ms, 1.13 at 0.1 s and 1.02 at 0.3 s.

### Gaps
- The closed form is calibrated only against my own 2-D conduction model (k_g/k_T = 0.08–0.32, R = 0.15–0.4 mm, d = 0–0.4 mm). It has not been validated against a measured round-thread cooling curve.
- A direct experiment would settle the strip-versus-wedge question: IR thermography of a single free-fallen TPU thread on PEI/steel at 40–110 °C, compared with the same thread suspended.
- Thread-on-thread conductance and glass beds were estimated, not computed.
