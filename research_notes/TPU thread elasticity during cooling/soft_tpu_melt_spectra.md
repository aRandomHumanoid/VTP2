# Linear viscoelastic spectra of soft TPU melts (Shore 80A-95A) and NinjaFlex 85A at 150-240 C, compared with the simulator's placeholder Prony card

Scope: measured melt rheology of soft TPUs, and of NinjaFlex and other NinjaTek or 85A printing filaments in particular. That means G'(omega), G''(omega), complex and zero-shear viscosity, crossover, plateau, and discrete spectra or Prony fits. The aim is a replacement Prony card at 210 C, with its uncertainty, compared against the placeholder: G = 2e5, 5e4, 1e4, 2e3 Pa at tau = 1e-3, 1e-2, 0.1, 1 s, eta_0 = 3.7e3 Pa s, Arrhenius Ea = 137 kJ/mol. Out of scope here: the fast-cooled state and hard-segment ordering kinetics, and gravity sag (other researchers cover these). Also not re-researched: activation energy, the Estane 58206 spectrum, and TTS failure near ordering.

How to read the source tags:
- "[measured, text]" means the number is stated in the source text.
- "[measured, digitized]" means I read it off a published figure that I viewed myself. Reading accuracy is about ±0.03 decades for Harris et al. Fig. 3 and ±0.05 decades for Ritzen et al. Fig. 6a.
- "[vendor]" is manufacturer data.
- "[search summary]" means the value came from a search-engine summary of a page I did not open.
- "[companion note]" means the fact comes from `research_notes/TPU melt relaxation and green strength/tpu_melt_rheology.md` or `research_notes/VTP experimental data/vtp_papers_data.md` and was not re-opened in this session.
- "[DERIVED]" and "[FITTED]" mark my own calculations: NNLS Maxwell fits and Arrhenius shifts, done with numpy/scipy on the digitized data. They appear only under Inferences.

Headline:
1. **NinjaFlex itself has been measured once, in steady shear.** Ritzen, Montano & García (2021) measured shear viscosity versus shear rate at 205-235 C. The low-rate plateau is about 700 Pa s at 205 C, **about 390 Pa s at 210 C**, about 270 Pa s at 215 C and about 80-105 Pa s at 230 C. It is Newtonian up to 10-100 1/s.
2. **A sibling NinjaTek filament has a full oscillatory sweep.** Cheetah 95A was measured at its 218 C print temperature (Harris et al. 2019, 0.06-63 rad/s). Its crossover is at about 50 rad/s and only about 2e3 Pa. Complex viscosity is about 150 Pa s at 6 rad/s, and the low-frequency tan delta is about 2.4 and nearly constant.
3. **Both datasets put the real printing melt about 9x less viscous than the placeholder at 210 C, and about 5-10x less elastic on the 0.1-10 s scale.** The placeholder's eta_0 and moduli match a dried pellet extrusion grade (Estane 58206), so they are an upper bound, not a central value for NinjaFlex.
4. **Recommended central card at 210 C:** G = 3.5e3, 5.5e3, 1.7e3, 1.9e2 Pa at tau = 1e-3, 1e-2, 0.1, 1 s. That gives eta_0 ≈ 420 Pa s and a crossover near 24 rad/s at 2e3 Pa. Uncertainty: all tau ×0.5 to ×3 (eta_0 ≈ 210-1250 Pa s), the 1 s mode 60-400 Pa, and an optional 30 Pa / 10 s tail. With Ea = 137 kJ/mol, G(1 s) at 172 C is about 1.2e3 Pa (band 0.7-2.5e3), against 7.9e3 Pa for the placeholder.

## 1. Has NinjaFlex 85A (or another NinjaTek or 85A printing TPU) been characterised by oscillatory or capillary rheometry?

### Takeaway
I found no oscillatory or capillary data for NinjaFlex 85A. The one NinjaFlex measurement is rotational steady shear at 205-235 C (Ritzen et al. 2021), shown only in a figure, with no drying or atmosphere stated. Its low-rate viscosity plateau is about 390 Pa s at 210 C. The only oscillatory spectrum of a NinjaTek filament is Cheetah 95A at 218 C (Harris et al. 2019), also shown only in a figure, also with no drying, atmosphere or time sweep reported. For Filaflex 82A, SainSmart TPU or "generic TPU 85A", I found no rheometry at all, only vendor melt-flow numbers for some 85A filaments.

### Cited Findings
**NinjaFlex 85A: steady-shear viscosity, 205-235 C (Ritzen, Montano & García, Polymers 13:305, 2021)**
- Material and instrument: "A commercial thermoplastic PU (semi-transparent Ninjaflex (Ninjatek, Manheim, PA, USA)) filament with a diameter of 1.75 mm" served as the reference TPU. The rheometer was a Haake Mars III "with flat plates with a diameter of 8 mm". [measured, text] — [Ritzen et al. 2021, Polymers 13:305](https://www.mdpi.com/2073-4360/13/2/305/htm)
- Protocol: shear rate was swept "from 1 × 10−3 1/s to 1 × 103 1/s logarithmically". "The shear rate analysis was repeated for Ninjaflex, with the temperature ranging from 205 °C to 235 °C in 5 °C increments." Not stated: gap, a fresh sample per temperature, atmosphere, drying, equilibration time. No oscillatory sweep, temperature sweep or crossover was reported for NinjaFlex. [measured, text] — [Ritzen et al. 2021](https://www.mdpi.com/2073-4360/13/2/305/htm)
- Result in the text: "For all the temperatures used, the viscosity of Ninjaflex polymer remained constant with the shear rate until a shear rate between 10 and 100 s−1, depending on the temperature, was reached. At this point, the viscosity suddenly dropped and became highly temperature independent." [measured, text] — [Ritzen et al. 2021](https://www.mdpi.com/2073-4360/13/2/305/htm)
- Low-rate plateau viscosities read from Fig. 6a [measured, digitized] — [Ritzen et al. 2021, Fig. 6 image](https://www.mdpi.com/polymers/polymers-13-00305/article_deploy/html/images/polymers-13-00305-g006.png):

  | T (C) | eta at 0.1-10 1/s (Pa s) | remark |
  |---|---|---|
  | 205 | ≈ 700 at 0.1 1/s, falling to ≈ 600 at 5 1/s | mild thinning; drop above ≈ 10-20 1/s |
  | 210 | ≈ 390, flat | drop above ≈ 15-20 1/s |
  | 215 | ≈ 270, flat | |
  | 220 | ≈ 150, flat (data start at ≈ 1 1/s) | |
  | 225 | ≈ 160 at 0.1 1/s, ≈ 135 at 1-30 1/s | |
  | 230 | ≈ 105 at 0.1 1/s, ≈ 80 at 2-30 1/s | |
  | 235 | ≈ 55 at 0.1 1/s, falling to ≈ 22-25 at 3-50 1/s | |

  Above about 20-100 1/s every curve collapses to about 0.3-2 Pa s.
- Printability: "Ninjaflex could be printed already at temperatures above 205 °C", but part quality "was acceptable when the temperature was above 225 °C and dropped when the temperature was above 235 °C". NinjaFlex parts were printed at 225 and 235 C. [measured, text] — [Ritzen et al. 2021](https://www.mdpi.com/2073-4360/13/2/305/htm)

**NinjaTek Cheetah 95A: oscillatory frequency sweep at 218 C (Harris, Jursik, Rochefort & Walker, Front. Mech. Eng. 5:37, 2019)**
- Material: "TPU, NinjaTek Cheetah™ (Manheim, Pennsylvania, USA), is semi-crystalline with a shore hardness of 95A." Filament diameter 2.85 mm. [measured, text] — [Harris et al. 2019, "Additive Manufacturing With Soft TPU – Adhesion Strength in Multimaterial Flexible Joints"](https://www.frontiersin.org/articles/10.3389/fmech.2019.00037/full)
- Protocol: disks 3D-printed to 25 mm diameter and 1.5 mm thickness, tested on an AR2000ex with an environmental test chamber and disposable 25 mm aluminium plates. The ETC was set to the nozzle temperature, 218 C for TPU. Strain was γ0 = 0.01 and f = 0.01-10 Hz. Not reported: drying, atmosphere, gap, sweep direction, time sweep or thermal-stability check. [measured, text] — [Harris et al. 2019](https://www.frontiersin.org/articles/10.3389/fmech.2019.00037/full)
- Values read from Fig. 3 [measured, digitized]. My readings agree within 0.01 decade with |eta*| = |G*|/omega recomputed from my G' and G''. — [Harris et al. 2019, Fig. 3 image](https://www.frontiersin.org/files/Articles/436683/xml-images/fmech-05-00037-g0003.webp)

  | f (Hz) | omega (rad/s) | G' (Pa) | G'' (Pa) | tan delta | abs(eta*) (Pa s) |
  |---|---|---|---|---|---|
  | 0.01 | 0.063 | 11 | 28 | 2.5 | 490 |
  | 0.1 | 0.63 | 66 | 155 | 2.3 | 270 |
  | 1 | 6.3 | 480 | 790 | 1.7 | 150 |
  | 6.3 | 40 | 1.9e3 | 1.95e3 | 1.02 | 70 |
  | 10 | 63 | 2.45e3 | 2.4e3 | 0.98 | 54 |

  The local slopes d log G'/d log omega and d log G''/d log omega are both about 0.7-0.85 between 0.06 and 1 rad/s. There is no terminal zone, which would need slopes of 2 and 1. tan delta stays at 2.3-2.5 from 0.06 to 0.6 rad/s. |eta*| is still rising at the lowest frequency, so there is no Newtonian plateau in the window. The text says only that TPU's moduli and viscosity at print temperature are "significantly lower" than those of ABS and ASA at 240 C. — [Harris et al. 2019](https://www.frontiersin.org/articles/10.3389/fmech.2019.00037/full)

**Other printing filaments and pellet grades (single-point flow data only)**
- Filaflex 82A Original (Recreus) is "a Thermoplastic Polyether-Polyurethane elastomer". Its TDS lists density 1.12 g/cm3 and 82 Shore A but gives no MFI/MVR or melt data. [vendor] — [Filaflex 82A TDS 2020](https://cdn.shopify.com/s/files/1/0413/1065/0535/files/FILAFLEX_82A_ORIGINAL___TECHNICAL_DATA_SHEET___TDS___2020.pdf). The recommended nozzle temperature is 240-248 C [search summary]. — [SimplyPrint Filaflex 82A](https://simplyprint.io/filaments/recreus/tpu-filaflex-82a)
- Melt-flow data for other 85A filaments [companion note]:
  - Bambu Lab TPU 85A: MFI 8.76 ± 2.6 g/10 min at 210 C/2.16 kg, DSC Tm 177 C.
  - Bedrock 3D TPU 85A: MVR 10.7 cm3/10 min at 190 C/2.16 kg.
  - The companion note converted these into apparent viscosities of about 1.3e3 Pa s at about 15 1/s (Bambu, 210 C) and about 1.0e3 Pa s at about 20 1/s (Bedrock, 190 C).
  - Sources: [Bambu TPU 85A TDS](https://store.bblcdn.eu/s8/default/7b6892a53de543c2a357415aff537f49/Bambu_TPU_85A_Technical_Data_Sheet_a7233668-497b-487f-af8a-3adb49fafaa1.pdf); [Bedrock 3D TPU 85A TDS](https://bedrock3d.com/wp-content/uploads/2026/08/TPU_85A_Filament_Technical_Data_Sheet_BEDROCK_3D.pdf)
- BASF Elastollan 1185A, a polyether 85A extrusion grade: MFI 10-20 g/10 min at 190 C/8.7 kg and 40-60 g/10 min at 190 C/21.6 kg [vendor; search summary]. — [Elastollan 1185A spec sheet](https://media.iewc.com/SpecificationSheets/1185A.pdf); [BASF Elastollan 1185A10 datasheet](https://download.basf.com/p1/8a8081ec96f843480197313c49910473/de/Elastollan%25C2%25AE_E_1185_A_10U000)
- NinjaFlex 85A vendor data: DSC melting point 216 C, Tg -35 C, nozzle 225-250 C. No MFI is listed. [companion note] — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)
- Indirect elasticity datum: the die swell of NinjaFlex 85A extruded at 235 C was measured as α = 1.18 [companion note]. — [Emery, Revier & Lipton 2021, SFF Symposium pp. 33-44](https://repositories.lib.utexas.edu/server/api/core/bitstreams/68ca81b3-d9cc-45a1-98be-9ecaf4b86819/content)

**Drying, nitrogen and molar-mass drift**
- Neither NinjaTek dataset reports drying, inert gas or time sweeps. (See [Ritzen et al. 2021](https://www.mdpi.com/2073-4360/13/2/305/htm) and [Harris et al. 2019](https://www.frontiersin.org/articles/10.3389/fmech.2019.00037/full).)
- Lubrizol warns that moisture must be removed before thermal processing to avoid molecular-weight loss and viscosity changes [search summary]. — [Lubrizol TPU Drying Guide](https://www.lubrizol.com/-/media/Lubrizol/Health/Literature/TPU-Drying-Guide.pdf)
- BASF recommends drying Elastollan granulate to < 0.02% moisture [search summary]. — [BASF Elastollan processing recommendations](https://download.basf.com/p1/8a8081c57fd4b609017fd648bf3150e4/en/Elastollan%3Csup%3E%C2%AE%3Csup%3E_-_Thermoplastic_Polyurethane_Elastomers_%28TPU%29_-_Processing_Recommendations_Brochure_English.pdf)
- Molar mass of an MDI/BDO TPU melt falls at 180-220 C over minutes toward an equilibrium (Hentschel & Münstedt 2001; already known, not re-researched). — [doi:10.1016/S0032-3861(00)00489-4](https://doi.org/10.1016/S0032-3861(00)00489-4)

### Inferences
- **[DERIVED] NinjaFlex eta_0(T) from the Ritzen plateaus.**
  - An Arrhenius fit to 205-225 C gives an apparent E = 166 kJ/mol and eta(210 C) = 415 Pa s.
  - Including 230-235 C gives E = 203 kJ/mol and eta(210 C) = 440 Pa s.
  - The 235 C curve falls with time or rate at low rates (55 to 22 Pa s), which looks like degradation during the run. So the 205-225 C fit is the better one.
  - Both apparent energies sit above the true 131-144 kJ/mol. That is consistent with some molar-mass change or residual structure across the series.
- **[DERIVED] The NinjaFlex melt is about 9x less viscous than the placeholder at 210 C:** about 390-415 against 3.7e3 Pa s. Extrapolating NinjaFlex to 190 C gives eta_0 ≈ 1.7e3 Pa s (Ea = 137) to 2.5e3 Pa s (E = 166). The pellet grades are higher at 190 C:
  - Estane 58206: 1.6e4 Pa s.
  - Elastollan 1185A: apparent 2.3-4.7e3 Pa s at 17-34 1/s from its 8.7 kg MFI (ISO 1133 die, no Bagley or Rabinowitsch corrections, melt density assumed 1.10 g/cm3).
- **[DERIVED] The two NinjaTek datasets agree near 1 1/s.**
  - Shifting the Cheetah sweep from 218 to 210 C (a_T = 1.743 at Ea = 137 kJ/mol) gives |eta*| ≈ 650, 360 and 170 Pa s at 0.1, 1 and 10 rad/s, against NinjaFlex's steady 390 Pa s at 210 C.
  - The shapes differ. Cheetah shear-thins over the whole window and keeps rising at low frequency. NinjaFlex is flat from 0.1 to 10 1/s.
  - So NinjaFlex 85A looks less elastic at long times than Cheetah 95A. That fits its lower hard-segment content, but the comparison is weak because the test modes differ.
- **The sudden drop to about 1 Pa s at 10-100 1/s is probably an artefact.** A real shear-thinning law does not lose two decades of viscosity within less than a decade of rate and then turn temperature-independent; 8 mm plates in steady shear are prone to edge fracture or sample loss. This is my reading; the authors take the drop at face value.
- **Die swell is consistent with weak elasticity.** α = 1.18 at 235 C is only a little above the creeping-flow Newtonian value of about 1.13. (That textbook value was not re-sourced in this session.) It points to a recoverable shear of order 1 at the nozzle wall. The placeholder, shifted to 235 C (tau_w ≈ 0.11 s), would give lambda·gamma_dot ≈ 17 at a 0.4 mm-nozzle wall rate of about 160 1/s, i.e. a much larger swell. This is only an order-of-magnitude check.
- **Why the filament data sit about 5-10x below the pellet grade.** Candidate causes are lower-molar-mass FFF grades, hydrolysis from undried filament, and minutes at temperature in the rheometer.
  - Rheometer runs last minutes, while the nozzle residence is seconds. If degradation is progressive, the rheometer values are lower bounds for the as-extruded thread.
  - An undried spool, however, also loses molar mass in the hot end.
  - Either way, a factor of about 2-3 in eta_0 around the measured value is a fair grade-and-history band.

### Gaps
- No G'/G'' data, relaxation spectrum, capillary curve, MFI, or time sweep for NinjaFlex 85A. Nothing at all for SainSmart TPU or a generic 85A filament beyond vendor MFI.
- In neither NinjaTek dataset could I establish drying state, atmosphere, sample loading history or sweep duration. That limits how far either can be trusted to a factor of 2.
- Cheetah's DSC melting point (to compare with the 218 C test temperature) was not checked.

## 2. Measured spectra of soft TPUs (80A-95A) at 170-240 C: crossover, terminal time, plateau modulus, and dependence on hard-segment content

### Takeaway
Only two quantitative spectral shapes exist for commercial 85A-95A TPUs, and they differ widely at the same temperature:
- Estane 58206, a dried 85A/87A polyester pellet grade: crossover about 600 rad/s at 1.7e5 Pa, after shifting to 210 C.
- Cheetah 95A filament: crossover about 28 rad/s at about 2e3 Pa, after shifting to 210 C.

Neither shows a rubbery plateau in its window, and I found no plateau modulus or entanglement molar mass for any soft TPU. The terminal relaxation time is ill-defined for the FFF filament because the low-frequency response is a power law (tan delta ≈ 2.4, slopes ≈ 0.75) rather than terminal. Deviations from terminal flow grow with hard-segment content.

### Cited Findings
- **Estane 58206 (King et al. 2025, already known).** Six Maxwell modes at 190 C from 5.35 s to 3.3 ms, eta_0 = 15990 Pa s, crossover "≈ 100 rad/s". The companion note recomputed the crossover from the modes as about 137 rad/s with G_c ≈ 1.7e5 Pa. — [King et al. 2025, arXiv 2510.09453](https://arxiv.org/html/2510.09453v1)
- **Cheetah 95A at 218 C.** No terminal zone down to 0.063 rad/s. tan delta 2.3-2.5 from 0.06 to 0.6 rad/s, falling to about 1 at 40-63 rad/s, with crossover between 6.3 and 10 Hz at about 2e3-2.4e3 Pa (table in section 1). [measured, digitized] — [Harris et al. 2019, Fig. 3](https://www.frontiersin.org/files/Articles/436683/xml-images/fmech-05-00037-g0003.webp)
- **Elastomeric Estane grades** (58271 85A, 58277 93A, X1175), measured at 175 C, do not have their crossover at low frequency and show no large rubbery plateau [companion note; passage]. — [Polym. Eng. Sci., doi:10.1002/pen.23673](https://doi.org/10.1002/pen.23673)
- **Hardness series (TPU A60, A80, A98)** in PLA/TPU blend work. "TPU (A60), a TPU grade with a Shore A hardness of 60", "TPU (A80) ... Shore A hardness of 80" and "TPU (A98) ... 98" were compared, and A80 was judged best for printing [abstract]. — [Yurtbasi et al. 2025, J. Appl. Polym. Sci. 142:e57406 (OpenAlex record with abstract)](https://openalex.org/W4410830682). The companion note's passage adds that none of these TPUs showed classical terminal behaviour, that the deviations grew with hard-segment content, and that A60 had a plateau-like low-frequency tan delta. — [doi:10.1002/app.57406](https://doi.org/10.1002/app.57406)
- **Model polyurethanes** (IPDI/BDO hard segments, PCL soft segments) followed Rouse-like master curves at high temperature even when microphase-separated. At lower temperatures the terminal slope was smaller, and terminal viscosity scaled as about (block length)^4.5 [companion note; full text]. — [Velankar & Cooper 2000, Macromolecules 33:395 (Pitt archive PDF)](https://www.engineering.pitt.edu/ArchivedDocuments/21439/026dc2b298e14651b1a290aebb1c0ef6)
- **Commercial ester and ether TPUs (Yoon & Han 2000).** The ester TPU is MDI-BDO/poly(tetramethylene adipate); the ether TPU is MDI-BDO/poly(oxytetramethylene). "Plots of log G′ versus log G″ varied with temperature over the entire range of temperatures (110−190 °C) investigated, suggesting that the morphological state of the TPU specimens varied with temperature" [abstract]. — [Yoon & Han 2000, Macromolecules 33:2171 (OpenAlex record)](https://openalex.org/W2051796108); [ADS abstract](https://ui.adsabs.harvard.edu/abs/2000MaMol..33.2171Y/abstract)

### Inferences
- **[FITTED] Cheetah 95A Prony fits.** NNLS on relative G' and G'' errors, half-decade grid at 218 C:
  - Fit (rms error 5%): 5.7e3 Pa @ 3.2 ms, 1.5e3 @ 10 ms, 1.2e3 @ 32 ms, 630 @ 0.1 s, 160 @ 0.32 s, 87 @ 1 s, 30 @ 10 s.
  - This gives eta_0 ≈ 570 Pa s, with a crossover at 48 rad/s and 2.1e3 Pa.
  - Extending the grid to 100 s lowers the error to 1.6% and raises eta_0 to about 920 Pa s, via modes of 4-12 Pa at 10-100 s. The long modes, and therefore eta_0 and the terminal time, are not constrained by data that stop at 0.063 rad/s.
- **[FITTED] Shifted to 210 C (all tau × 1.743):**
  - crossover ≈ 28 rad/s, G_c ≈ 2.1e3 Pa;
  - G'(1 rad/s) ≈ 155 Pa and G''(1 rad/s) ≈ 335 Pa;
  - G(t) ≈ 800 Pa at 0.1 s, 105 Pa at 1 s and 17 Pa at 10 s.
- **The low-frequency behaviour looks like a power law.** With slopes of about 0.75 and a constant tan delta ≈ 2.4 (tan(0.75·π/2) = 2.41), the response resembles a near-critical-gel or power-law spectrum, G(t) ∝ t^-0.75, at low modulus. Residual hard-segment structure, a broad molar-mass distribution, or drift during the sweep could each cause this. The data cannot tell them apart.
- **Spectral shape across the two materials.** At the same temperature, Cheetah's crossover modulus is about 80x below Estane 58206's, and its crossover frequency about 20x lower. The FFF filament therefore looks like a lightly entangled, low-modulus melt with a long, weak tail. The pellet grade looks like a strongly elastic melt with a well-defined terminal zone, tau_max = 5.35 s at 190 C.
- **Hardness trend (inference from the cited trends).** More hard segment means more non-terminal low-frequency elasticity (A60 → A98; Cheetah 95A versus NinjaFlex's flat steady viscosity) and higher ordering temperatures. Softer 85A grades should therefore sit closer to terminal behaviour at a given temperature.

### Gaps
- I found no plateau modulus, entanglement molar mass, or high-frequency (> 100 rad/s at 210 C) data for any soft TPU. Modes faster than about 5 ms at 210 C are unconstrained for FFF filaments.
- No numeric frequency sweeps for Elastollan, Desmopan, Pellethane or Texin soft grades turned up. The PES and Yurtbasi data are figures I could not open, and the Yoon & Han full text was not accessible.

## 3. How do measured melts compare with the placeholder (eta_0 = 3.7e3 Pa s and four modes at 210 C)? More or less viscous and elastic at 0.1-10 s and 150-210 C?

### Takeaway
The real printing melts are much less viscous and much less elastic than the placeholder:
- At 210 C, NinjaFlex's measured eta ≈ 390-415 Pa s, versus 3.7e3 Pa s.
- The placeholder's moduli in the 0.1-10 s window are 5-10x too high: G'(1 rad/s) 1.1e3 versus about 110-160 Pa, and G(1 s) 740 versus about 70-110 Pa.
- Its crossover is 184 rad/s at 5.7e4 Pa, versus about 25-30 rad/s at about 2e3 Pa.

The placeholder reproduces the Estane 58206 pellet grade (eta_0 = 3.67e3 Pa s shifted to 210 C), so it is a stiff upper bound for a filament melt. With the same Arrhenius shift, the gap stays at about 7-11x in G(1 s) down to 137 C. The main error is "too elastic and too viscous", not "too slow": the measured-shape card still has a roughly 1 s mode at 210 C, but about 10x weaker.

### Cited Findings
- Placeholder card: G = 2e5, 5e4, 1e4, 2e3 Pa at 1e-3, 1e-2, 0.1, 1 s at T_ref = 483.15 K, Arrhenius Ea = 137 kJ/mol. Source: the research brief and the local repository file `materials/ninjaflex85a_placeholder.yaml`, read in this session (no public URL). The simulated skin history (196 C at 0.5 s, 172 C at 1 s, 137 C at 2 s after landing) is also from the brief.
- NinjaFlex eta ≈ 390 Pa s at 210 C, flat to 10 1/s. [measured, digitized] — [Ritzen et al. 2021](https://www.mdpi.com/2073-4360/13/2/305/htm)
- Cheetah 95A at 218 C: |eta*| ≈ 150 Pa s at 6.3 rad/s, crossover ≈ 2e3 Pa near 40-63 rad/s. [measured, digitized] — [Harris et al. 2019](https://www.frontiersin.org/articles/10.3389/fmech.2019.00037/full)
- Estane 58206 at 190 C: eta_0 = 15990 Pa s. — [King et al. 2025](https://arxiv.org/html/2510.09453v1)

### Inferences
**[DERIVED] Side-by-side at 210 C.** Arrhenius Ea = 137 kJ/mol is used for every shift. Cheetah and Estane are shifted from 218 C and 190 C.

| quantity at 210 C | placeholder | Estane 58206 (shifted) | Cheetah 95A (shifted fit) | NinjaFlex (measured) | recommended central card (section 5) |
|---|---|---|---|---|---|
| eta_0 (Pa s) | 3700 | 3670 | ≈ 990 (incl. poorly constrained 17 s mode); ≥ 650 | ≈ 390-415 (steady shear) | 418 |
| abs(eta*) at 0.1 / 1 / 10 rad/s (Pa s) | 3690 / 2910 / 1430 | 3660 / 3240 / 1880 | 650 / 360 / 170 | ≈ 390 / 390 / ≈ 380 (steady, Cox-Merz assumed) | 417 / 341 / 181 |
| G' at 1 rad/s (Pa) | 1100 | 730 | ≈ 155 | — | 112 |
| G'' at 1 rad/s (Pa) | 2690 | 3160 | ≈ 330 | ≈ 390 (eta·omega) | 322 |
| crossover omega_c (rad/s), G_c (Pa) | 184, 5.7e4 | 600, 1.7e5 | ≈ 28, 2.1e3 | — | 24, 2.0e3 |
| G(t) at 0.1 / 1 / 10 s (Pa) | 5490 / 736 / 0.09 | 5850 / 407 / 0.15 | ≈ 800 / 105 / 17 | — | 798 / 70 / 0.01 |
| viscosity-weighted tau_w (s) | 0.57 | 0.34 | ≈ 9 (tail-dominated, unconstrained) | ≲ 0.05 (Newtonian to 10 1/s) | 0.50 |

**[DERIVED] At the simulated skin temperatures** (same Ea = 137 kJ/mol; a_T = 2.77, 18.4, 126 and 433 at 196, 172, 150 and 137 C):

| T (C), time after landing in the sim | G(1 s) placeholder (Pa) | G(1 s) central (Pa) | G(1 s) band, central tau ×0.5 … ×3 (Pa) | eta_0 placeholder / central (Pa s) |
|---|---|---|---|---|
| 210 | 736 | 70 | 26 … 197 | 3.7e3 / 420 |
| 196 (0.5 s) | 1.66e3 | 178 | 94 … 678 | 1.0e4 / 1.2e3 |
| 172 (1 s) | 7.9e3 | 1.19e3 | 743 … 2.5e3 | 6.8e4 / 7.7e3 |
| 150 | 3.4e4 | 4.3e3 | 2.8e3 … 6.3e3 | 4.7e5 / 5.3e4 |
| 137 (2 s) | 7.1e4 | 6.6e3 (2.6e4 if the 1 ms mode is 2e5 Pa) | 5.3e3 … 8.6e3 | 1.6e6 / 1.8e5 |

- **Size of the gap.** Shifted 1:1, the placeholder overstates the 1 s modulus about 9x at 196 C, 6.7x at 172 C and 11x at 137 C. Its eta_0 equals the central card's eta_0 at about 243 C, so it behaves as if the melt were about 33 C colder than it is.
- **Consequence for sag (pointer for the gravity-sag researcher).** An elastogravity length l = (3G·d²/(16·rho·g))^(1/3) for d = 0.5 mm and rho = 1100 kg/m3 gives:
  - about 3.3 mm at G = 7.9e3 Pa (placeholder, 1 s after landing);
  - about 1.7 mm at G = 1.2e3 Pa (central);
  - about 0.9 mm at G = 180 Pa (central, 0.5 s after landing).

  This is consistent with the report that real threads stay floppier for longer.
- **More or less elastic at 150-210 C.** Over the 0.1-10 s window the real melt is less elastic and less viscous at every temperature where the Arrhenius shift applies. Below about 165 C, hard-segment structure, if it forms, could add elasticity that is not in either card (sections 4 and 5).

### Gaps
- There is no direct NinjaFlex G'/G'' to compare with. The NinjaFlex column is steady-shear viscosity, and its use as |eta*| assumes Cox-Merz, which is unverified for TPU.
- All comparisons below 205 C rest on the Arrhenius shift. No measured soft-TPU spectrum at 150-190 C exists for a fast-cooled melt (see section 4).

## 4. Do soft TPU melts show a low-frequency elastic plateau or gel-like behaviour at 150-190 C, and how soon after cooling?

### Takeaway
In annealed or equilibrated samples, yes. Commercial TPUs change morphology continuously over 110-190 C: log G' versus log G'' is temperature-dependent, G' rises during annealing, and gel-like, nearly frequency-independent G' develops after minutes to hours. Even at 200-218 C, FFF and commercial TPUs show weak non-terminal tails: Cheetah's tan delta stays at about 2.4 down to 0.06 rad/s, at moduli of only 10-100 Pa. On the 0.5-2 s timescale of thread cooling, no ordering plateau should build up. Measured gel or crossover times are hundreds of seconds, and kinetics are covered by the other researcher. The relevant melt elasticity during landing is therefore the Arrhenius-shifted spectrum of section 5, plus at most a weak, low-modulus tail.

### Cited Findings
- Yoon & Han (2000), ester and ether commercial TPUs [abstract]. — [OpenAlex record](https://openalex.org/W2051796108)
  - Injection-molding temperature "had a profound influence on the variations of G′ and G″ with time observed during isothermal annealing".
  - N-H hydrogen-bonding changes during annealing at 170 C "resemble very much variations of G′ with time".
  - Temperature sweeps show heating/cooling hysteresis.
  - log G′ versus log G″ varied with temperature over 110-190 C.
- Cheetah 95A at 218 C: tan delta 2.5 at 0.063 rad/s and 2.3 at 0.63 rad/s, with G' of only 11-66 Pa there. [measured, digitized] — [Harris et al. 2019, Fig. 3](https://www.frontiersin.org/files/Articles/436683/xml-images/fmech-05-00037-g0003.webp)
- TPU A60 showed a plateau-like low-frequency tan delta in melt sweeps at 200 C. The deviations from terminal behaviour grew with hard-segment content [companion note; passage]. — [doi:10.1002/app.57406](https://doi.org/10.1002/app.57406)
- Times to gel-like behaviour [companion note]. — [Macromol. Mater. Eng., doi:10.1002/mame.201500450](https://doi.org/10.1002/mame.201500450); [Polym. Eng. Sci., doi:10.1002/pen.24101](https://doi.org/10.1002/pen.24101)
  - Model TPUs with 26-56 wt% hard segment reached G' = G'' after 708, 664 and 348 s at 120, 150 and 195 C.
  - Desmopan 3485A (85A) showed a sharp G' rise only after an induction time at 110-130 C, and only a "smooth increase" over 2 h at 160 C.
- Elastomeric Estane grades show G' hysteresis below 160-170 C and above about 200 C; 175 C was the temperature stable enough for frequency sweeps [companion note]. — [doi:10.1002/pen.23673](https://doi.org/10.1002/pen.23673)

### Inferences
- **What to model.** For the simulator, a low-frequency plateau is a minutes-scale, not a seconds-scale, phenomenon in the 150-190 C range. Threads that keep sagging for several seconds are consistent with this.
- **The Cheetah tail.** It may be residual hard-domain order: 218 C is close to NinjaFlex's 216 C DSC melting point, though Cheetah's own melting point was not checked. Its strength is small: G(10 s) ≈ 11-17 Pa at 210 C. If included, it is the "optional tail" mode in section 5. It adds about 300-500 Pa s to eta_0 but almost nothing to G(1 s) on cooling.

### Gaps
- I found no sweep of a fast-cooled (seconds) TPU at 150-190 C. Whether a supercooled 85A melt stays thermorheologically simple for its first few seconds below 190 C is unmeasured.
- Numerical values from Yoon & Han (G' growth rates, temperatures of the morphological change) were not accessible.

## 5. Recommended Prony series at 210 C for NinjaFlex-like TPU, its uncertainty, and the range where Arrhenius shifting can be trusted

### Takeaway
Replace the placeholder with a measured-shape card: G = 3.5e3, 5.5e3, 1.7e3, 190 Pa at tau = 1e-3, 1e-2, 0.1, 1 s at 210 C, which gives eta_0 ≈ 420 Pa s. Treat it as uncertain by these factors:
- all tau ×0.5 to ×3 (eta_0 ≈ 210-1250 Pa s; about ±10-15 C equivalent);
- the 1 s mode at 60-400 Pa;
- optionally, a 30 Pa / 10 s tail;
- the 1 ms mode anywhere from 3.5e3 to 2e5 Pa (this matters only below about 150 C).

Keep Arrhenius Ea = 137 kJ/mol (131-144), with 166 kJ/mol as a sensitivity case. It is trustworthy at about 195-235 C. At 165-195 C it is plausible for a melt cooled in seconds, though unverified. Below about 165 C, where hard segments vitrify or order, it is not trustworthy.

### Cited Findings
- Anchors for the level and shape: NinjaFlex eta ≈ 700, 390, 270, 150, 80-105 Pa s at 205, 210, 215, 220 and 230 C ([Ritzen et al. 2021](https://www.mdpi.com/2073-4360/13/2/305/htm)); Cheetah 95A G'/G'' at 218 C ([Harris et al. 2019](https://www.frontiersin.org/articles/10.3389/fmech.2019.00037/full)).
- Upper bound: Estane 58206 ([King et al. 2025](https://arxiv.org/html/2510.09453v1)).
- True flow activation energy of 131-144 kJ/mol (Hentschel & Münstedt 2001; Lu, Hernandez-Hernandez & Macosko 2003; already known, not re-researched). — [Hentschel & Münstedt, doi:10.1016/S0032-3861(00)00489-4](https://doi.org/10.1016/S0032-3861(00)00489-4)
- TTS holds at high temperature for model PUs and fails near the flow onset with smaller low-temperature terminal slopes ([Velankar & Cooper 2000](https://www.engineering.pitt.edu/ArchivedDocuments/21439/026dc2b298e14651b1a290aebb1c0ef6)). Commercial TPUs' log G' versus log G'' depends on temperature over 110-190 C ([Yoon & Han 2000](https://openalex.org/W2051796108)).

### Inferences
**[FITTED/DERIVED] Recommended central card at T_ref = 210 C (483.15 K):**

| mode | G_i (Pa) | tau_i (s) | G_i·tau_i (Pa s) | status |
|---|---|---|---|---|
| 1 | 3.5e3 | 1e-3 | 3.5 | weakly constrained (data reach 36 rad/s at 210 C-equivalent); plausible range 3.5e3-2e5 |
| 2 | 5.5e3 | 1e-2 | 55 | fitted to the Cheetah shape |
| 3 | 1.7e3 | 0.1 | 170 | fitted to the Cheetah shape |
| 4 | 1.9e2 | 1 | 190 | fitted to the Cheetah shape; NinjaFlex's flat steady viscosity favours 60-190 |
| (5, optional) | 30 | 10 | 300 | Cheetah low-frequency tail; omitted from central because NinjaFlex shows no low-rate upturn |

**How the card was built.**
- I fitted the digitized Cheetah G' and G'' to a decade grid after shifting from 218 to 210 C with Ea = 137 kJ/mol. NNLS on relative errors gave 3.56e3, 5.52e3, 1.67e3, 189 and 46.7 Pa at 1e-3 to 10 s (rms error 11%).
- I then dropped the 10 s mode. That makes eta_0 = 418 Pa s, which matches NinjaFlex's measured 390-415 Pa s at 210 C.
- The card keeps the placeholder's tau grid, so the change is a pure modulus change: ÷57, ÷9, ÷6 and ÷10.5 for modes 1-4.

**Check against NinjaFlex over temperature.** Shifted with Ea = 137, the central card gives eta_0 = 600, 295, 210, 108 and 78 Pa s at 205, 215, 220, 230 and 235 C. The measurements are 600-700, 270, 150, 80-105 and 22-55 Pa s. That is agreement within about ±40% from 205 to 230 C (the worst point is 220 C, +39%); at 235 C the measured value was probably lowered by degradation during the run.

**Uncertainty band.** Consequences at the thread temperatures are tabulated in section 3.

| variant | eta_0 at 210 C (Pa s) | G(1 s) at 196 / 172 / 137 C (Pa) | rationale |
|---|---|---|---|
| central | 418 | 178 / 1.19e3 / 6.6e3 | as above |
| all tau ×0.5 | 209 | 94 / 743 / 5.3e3 | wet filament, longer melt history, hotter-than-set melt (≈ +10 C) |
| all tau ×3 | 1260 | 678 / 2.5e3 / 8.6e3 | drier or higher-M lot, short nozzle residence; other 85A filaments' MFI suggests about 1e3 Pa s (≈ -15 C) |
| mode 4 = 60 Pa | 288 | 88 / 1.07e3 / 6.4e3 | fits NinjaFlex's Newtonian plateau to 10 1/s better |
| mode 4 = 400 Pa | 628 | 324 / 1.39e3 / 6.8e3 | stronger long-time elasticity |
| + 30 Pa @ 10 s tail | 718 | 207 / 1.22e3 / 6.6e3 | Cheetah's low-frequency power-law tail |
| mode 1 = 2e5 Pa | 615 | 178 / 1.19e3 / 2.6e4 | pellet-like high-frequency modulus; matters only below about 150 C |
| placeholder (for reference) | 3700 | 1.66e3 / 7.9e3 / 7.1e4 | ≈ Estane 58206 pellet grade, the stiff limit |

**Arrhenius trust range.**
- **About 195-235 C: trustworthy within about ×1.5 for a seconds-old melt.** The NinjaFlex series fits it at 205-225 C (E_app = 166 kJ/mol), and the central card with 137 kJ/mol reproduces it within ±40%. Above about 230 C, minutes-long rheometer runs show drift, which is irrelevant to a thread that spends seconds hot.
- **About 165-195 C: plausible but unverified.** Use Ea 131-166 kJ/mol as the band: a_T(172 C) = 16, 18, 21 and 34 for 131, 137, 144 and 166 kJ/mol. Change of G(1 s) at 172 C for the central card: 1.11e3 to 1.74e3 Pa. Equilibrium samples do not superpose here (Yoon & Han), but those need minutes to restructure.
- **Below about 165 C: not trustworthy.** Hard-segment vitrification, ordering and the flow onset (Velankar & Cooper; Desmopan and model-TPU kinetics) take over. The Arrhenius card then gives only the melt-friction part, a lower bound on stiffness if structure forms. Hand over to the solid-fraction or fast-cooled-state model.

**Practical reading for the simulator.** This uses the brief's skin history.
- At 0.5 s (196 C), G(1 s) is about 180 Pa with the central card, against about 1.7e3 Pa for the placeholder.
- At 1 s (172 C) it is about 1.2e3 Pa, against about 7.9e3 Pa.
- The card reaches about 1e3 Pa only about 1 s after landing; the placeholder passed that level before 0.5 s.
- Even at 2 s (137 C), the card's 6.6e3 Pa is still below the placeholder's 1 s value.
- The stiffening that remains below about 165 C depends mostly on the unconstrained high-frequency moduli and on the solid-fraction model, not on this card.

**The measurement that would close the gap** (same recommendation as the companion note). Frequency sweeps at 0.01-100 rad/s of dried NinjaFlex filament under nitrogen at 190, 210 and 230 C, after a 1-2 min hold. Add a 30 min time sweep at 210 C to quantify drift, and a 1 Hz cooling ramp from 230 to 130 C at the fastest rate the rheometer allows. One day of rheometer time would replace the Cheetah-shape assumption with NinjaFlex's own spectrum.

### Gaps
- The card's shape comes from a 95A sibling grade (Cheetah) and its level from a single NinjaFlex steady-shear dataset with unknown drying and atmosphere. Neither is a direct NinjaFlex oscillatory measurement.
- Modes faster than about 5 ms at 210 C (mode 1) are unconstrained by any FFF-TPU data. They dominate G(1 s) only below about 145-150 C.
- No data were found on how much moisture in a real NinjaFlex spool lowers melt viscosity in seconds-long nozzle residence, as opposed to minutes in a rheometer.
