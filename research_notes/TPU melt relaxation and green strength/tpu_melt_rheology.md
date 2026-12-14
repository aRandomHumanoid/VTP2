# Melt rheology and relaxation times of soft TPU (Shore 85A-95A; NinjaFlex 85A context)

Scope: linear viscoelasticity, viscosity and its temperature dependence, structure build-up on cooling, extensional rheology, and FFF-filament-specific rheology. The aim is to tell whether a freshly landed 0.5 mm TPU thread acts as a solid or a liquid when pulled at 1-100 1/s between 150 and 230 C. Bed adhesion and work of adhesion are out of scope.

Source-access notes:
- "[full text]" means I read the full text or the full HTML.
- "[passage]" means I read a full-text passage through Wiley Scholar Gateway, not the whole paper.
- "[abstract]" means I saw only the abstract or a bibliographic record.
- "[search summary]" means the number came from a search-engine summary of a page I did not open. Treat these as less certain.
- "[vendor]" marks manufacturer data.
- "[DERIVED]" marks my own calculations. They sit under Inferences and are not sourced facts.

Headline: no published linear-viscoelastic data for NinjaFlex 85A itself turned up. The best quantitative stand-in is a six-mode Maxwell spectrum at 190 C for Lubrizol Estane 58206, an 85A/87A aromatic polyester TPU. Shifted to 210 C with a "true" flow activation energy of 131-144 kJ/mol, it gives eta_0 of about 3.4-3.9e3 Pa s and a longest mode of about 1.1-1.3 s. That reproduces the simulator's placeholder card almost exactly (3.7e3 Pa s, 1 s, 137 kJ/mol).

## 1. Measured linear viscoelasticity of TPU melts: G', G'', crossover, terminal behaviour, relaxation spectra (150-240 C)

### Takeaway
The one fitted spectrum found for an 85A-class commercial TPU is Estane 58206 at 190 C. Its six Maxwell modes run from 3.3 ms to 5.35 s. Zero-shear viscosity is 1.6e4 Pa s, the viscosity-weighted mean relaxation time is 1.48 s, and the modulus-weighted mean is 0.032 s. The spectrum is very broad (ratio 46). G'' > G' at every frequency below about 100-140 rad/s, so 1/omega_c is only about 7-10 ms. That short crossover time badly underestimates the long-time elasticity. For Deborah-number purposes, use the longest mode or the viscosity-weighted time, not 1/omega_c. Other commercial elastomeric TPUs (Estane 58271 85A, 58277 93A, Desmopan 3485A 85A, Cheetah 95A) have been measured in frequency sweeps at 175-218 C. The text available to me gives no numbers for them, only that their crossover lies at relatively high frequency and that their low-frequency tan delta does not follow classical terminal behaviour.

### Cited Findings
**Estane 58206 (Lubrizol aromatic polyester TPU), 190 C: the key quantitative dataset**
- This TPU melt was measured at 190 C in SAOS and LAOS, with zero-shear viscosity eta_0 = 15990 Pa s (Table 1). The authors fit a six-mode generalized Maxwell model with IRIS. (King, Pashkovski, Patterson, Rockwell & McKinley, arXiv:2510.09453, 2025.) [full text, HTML] — [King et al. 2025, arXiv HTML](https://arxiv.org/html/2510.09453v1); [abstract page](https://arxiv.org/abs/2510.09453)

  | mode | G_i (Pa) | tau_i (s) |
  |---|---|---|
  | 1 | 528.7 | 5.350 |
  | 2 | 3002 | 1.529 |
  | 3 | 8804 | 0.3910 |
  | 4 | 24300 | 0.09287 |
  | 5 | 74300 | 0.02157 |
  | 6 | 382100 | 0.003335 |

- Reported mean relaxation times: modulus-weighted tau_G = 0.0324 s; viscosity-weighted tau_eta = 1.48 s. Their ratio is the spectral polydispersity D = 45.7. The paper states omega_c ≈ 100 rad/s for the crossover and uses 1/tau_eta = 0.676 rad/s as the frequency scale for its Deborah number, De = omega·tau_eta (e.g. omega = 4 rad/s gives De = 5.92). — [King et al. 2025](https://arxiv.org/html/2510.09453v1)
- Grade identity: Estane 58206 NAT 060 is listed as an 85A polyester grade in Lubrizol's North American film and sheet guide [vendor; search summary]. — [Lubrizol Film & Sheet NA guide](https://www.lubrizol.com/-/media/Lubrizol/Engineered-Polymers/Documents/EP-Literature/Lubrizol-Film-and-Sheet-NA-Product-Selection-Guide.pdf). Estane 58206 NAT 033 is listed as 87A polyester in the EMEAI guide [vendor; search summary]. — [Lubrizol TPU for Film & Sheet EMEAI guide](https://www.lubrizol.com/-/media/Lubrizol/Engineered-Polymers/Documents/EP-Literature/Lubrizol-TPU-for-Film-and-Sheet-EMEAI-Product-Selection-Guide.pdf). Prospector describes Estane 58206 as an 85A aromatic polyester TPU [search summary]. — [UL Prospector datasheet 87052](https://betaplastics.ulprospector.com/plastics/en/datasheet/87052/estane-58206-tpu)

**Other commercial elastomeric TPUs (shape of the curves, few numbers)**
- Lubrizol Estane 58271 (85A), Estane 58277 (93A) and X1175 (about 85A, different polyester polyol) are aromatic ester-based elastomeric TPUs, extruded into film at die temperatures of 199, 210 and 216 C respectively. Linear viscoelastic frequency sweeps were done at 175 C, chosen because "all the materials show a nearly constant behavior" there over the time a sweep takes. Unlike amorphous glassy TPUs (Isoplast), the elastomeric TPUs do not have their crossover at low frequency and show no large rubbery plateau. Loss-tangent slopes were similar across materials. The available passage gives no numerical moduli. [passage] — [Polym. Eng. Sci., doi:10.1002/pen.23673](https://doi.org/10.1002/pen.23673)
- Desmopan 3485A (Bayer, polyester (polytetramethylene adipate) soft segment, MDI/BDO hard segment, 69 mol% soft segment, density 1200 kg/m3) had melt frequency sweeps at 210 C from 0.07 to 1000 1/s, 25 mm plates, 1 mm gap. The numbers are not in the passage I could read. [passage] — [Polym. Eng. Sci., doi:10.1002/pen.24101](https://doi.org/10.1002/pen.24101)
- TPUs A60, A80 and A98 (in PLA/TPU blend work) did not show classical thermoplastic terminal behaviour, in which tan delta keeps rising as frequency falls. The deviations grew with hard-segment content. TPU A60 showed a plateau-like tan delta at low frequency. [passage] — [J. Appl. Polym. Sci., doi:10.1002/app.57406](https://doi.org/10.1002/app.57406)
- Model polyurethanes (Velankar & Cooper) showed a Rouse-like frequency response at high temperature, even when highly microphase-separated. This is "in stark contrast" to ordered block copolymers, which show non-liquid-like terminal behaviour. The authors attribute it to a lack of long-range order and call it "a crucial feature of most commercial multiblock copolymers". Their model materials had IPDI/BDO hard segments, PCL soft segments and cationomers, so they are not MDI/BDO commercial grades. [full text] — [Velankar & Cooper 2000, Macromolecules 33:395, doi:10.1021/ma9908189 (Pitt archive PDF)](https://www.engineering.pitt.edu/ArchivedDocuments/21439/026dc2b298e14651b1a290aebb1c0ef6)
- Lab-made polyester TPU elastomers in 1 Hz temperature sweeps had a G' = G'' crossing temperature T_cr of 55-124 C. At 100 C, G' was about 400-35000 Pa and G'' about 4000-119000 Pa, depending on composition. These are adhesive-type TPUs with low hard-segment order and are probably not representative of FFF grades. [passage] — [Polym. Int. 2000, 49:591, doi:10.1002/1097-0126(200006)49:6<591::AID-PI424>3.0.CO;2-V](https://doi.org/10.1002/1097-0126(200006)49:6<591::AID-PI424>3.0.CO;2-V)

### Inferences
**[DERIVED] What the Estane 58206 modes imply.** These are my calculations from the six modes in King et al.
- Sum of G_i·tau_i is 15995 Pa s, which checks against the reported eta_0 of 15990 Pa s.
- Sum of G_i·tau_i² divided by sum of G_i·tau_i is 1.485 s, matching the reported tau_eta.
- Steady-state compliance J_e0 = 9.3e-5 1/Pa.
- At 190 C the model G' and G'' cross at omega_c ≈ 137 rad/s, so 1/omega_c ≈ 7.3 ms, with G_c ≈ 1.7e5 Pa. The paper says "≈ 100 rad/s". The crossover may sit at the edge of, or beyond, the measured frequency window, so treat it as approximate.

  | omega (rad/s), 190 C | G' (Pa) | G'' (Pa) | tan delta | abs(eta*) (Pa s) |
  |---|---|---|---|---|
  | 0.1 | 2.0e2 | 1.5e3 | 7.6 | 1.54e4 |
  | 1 | 4.0e3 | 9.6e3 | 2.4 | 1.04e4 |
  | 10 | 2.7e4 | 4.2e4 | 1.6 | 5.0e3 |
  | 100 | 1.36e5 | 1.46e5 | 1.07 | 2.0e3 |

  The relaxation modulus G(t) at 190 C is 1.0e5 Pa at 0.01 s, 1.9e4 Pa at 0.1 s, 2.7e3 Pa at 1 s and 7.3e2 Pa at 3 s.

**[DERIVED] Arrhenius shift of the spectrum.** I used a_T = exp[(E/R)(1/T - 1/463.15 K)] with E = 137 kJ/mol (range 131-144 kJ/mol; see section 2). This assumes thermorheological simplicity, which is questionable below about 175 C (sections 2 and 3).

  | T (C) | a_T | eta_0 (Pa s) | tau_eta (s) | tau_max (s) | 1/omega_c (s) | De_max at 1 / 100 1/s | De_eta at 1 / 100 1/s |
  |---|---|---|---|---|---|---|---|
  | 150 | 29 (25-34) | 4.6e5 | 43 | 155 | 0.21 | 155 / 1.5e4 | 43 / 4.3e3 |
  | 170 | 5.0 (4.6-5.4) | 8.0e4 | 7.4 | 27 | 0.036 | 27 / 2.7e3 | 7.4 / 740 |
  | 190 | 1 | 1.6e4 | 1.48 | 5.35 | 0.0073 | 5.4 / 535 | 1.5 / 148 |
  | 210 | 0.229 (0.213-0.245) | 3.7e3 (3.4-3.9e3) | 0.34 | 1.23 (1.14-1.31) | 0.0017 | 1.2 / 123 | 0.34 / 34 |
  | 230 | 0.059 (0.051-0.067) | 950 (820-1070) | 0.088 | 0.32 | 0.00043 | 0.32 / 32 | 0.09 / 9 |

**Reading the table.**
- The placeholder card (eta_0 = 3.7e3 Pa s at 210 C, longest relaxation time 1 s, E = 137 kJ/mol) matches Estane 58206 shifted to 210 C with E = 137 kJ/mol, which is the mean of 131 and 144. The placeholder is therefore consistent with the best available 85A data. Whether it was originally built that way is not known to me.
- At 210 C the melt is liquid-like at 1 1/s: only the 5.35 s mode, about 0.1% of total modulus, has De > 1. At 100 1/s it is strongly elastic: modes holding about 3.7e4 Pa have De_i > 1.
- At 170 C and below, every mode has De > 1 at 100 1/s. The thread then responds like a rubber with an instantaneous modulus of about 1e5-5e5 Pa (sum of G_i = 4.9e5 Pa), as long as Arrhenius scaling holds.
- 1/omega_c (ms) is not the time scale that decides stringing. The long modes (about 0.3-5 s at 190 C) carry the elastic memory.

**Grade spread.** Vendor MFI for other 85A FFF TPUs (section 5) suggests the viscosity at 190 C can be about 4x lower than Estane 58206 (and therefore the relaxation times shorter), but similar at 210 C. Spectra for NinjaFlex and 95A grades could differ by a factor of a few in either direction.

### Gaps
- No G'/G'' data or relaxation spectrum was found for NinjaFlex 85A, Cheetah 95A (values only in figures), Ultimaker/Prusament/eSun/Polymaker TPU 95A, Elastollan, or Desmopan grades. I also found no numerical crossover frequencies at 150-240 C for any FFF TPU.
- I could not get the King et al. measurement frequency window, so I cannot tell how well the 5.35 s mode is constrained by low-frequency data. Spectra fitted only above about 0.1 rad/s cannot resolve modes much longer than about 10 s.
- I did not locate the work by "Kanbur" or "Yao/Frick" on TPU melt rheology named in the brief. Frick's work found in passing is DSC, not melt rheology.

## 2. Zero-shear and complex viscosity vs temperature and rate; shift factors and flow activation energy; where TTS fails

### Takeaway
"True" flow activation energies for MDI/BDO-type TPU melts are 131 kJ/mol (Hentschel & Münstedt 2001) and 144 kJ/mol (Lu, Hernandez-Hernandez & Macosko 2003). They are obtained only after removing the molar-mass change that occurs in the rheometer. Apparent values from ordinary dynamic or capillary tests are much higher (328 kJ/mol) because urethane links dissociate at higher temperature and re-form at lower temperature, so molar mass, and with it eta_0, drifts with temperature and time. Time-temperature superposition holds at high temperature but fails at the low-temperature end. That end is near hard-segment ordering or the flow onset, about 160-200 C for typical commercial elastomeric TPUs. I found no published Carreau/Cross parameters for an FFF TPU.

### Cited Findings
- Lu, Hernandez-Hernandez & Macosko, "Explaining the abnormally high flow activation energy of thermoplastic polyurethanes", Polymer 44:3309-3318 (2003) [abstract]. — [Bibliographic record with abstract](https://manuscript.isc.ac/Inventory/10/1719717.htm)
  - Apparent flow activation energy from dynamic shear and capillary rheometry: E_a = 328 kJ/mol, "much larger than expected".
  - True flow activation energy: E_eta = 144 kJ/mol. The relation is E_a = E_eta + 1.7·ΔH_deg; the excess is attributed to thermal dissociation of urethane links.
  - Batch-mixer torque gave a lower apparent value, 186 kJ/mol.
  - The TPU grade and temperature range are not given in the record.
- Hentschel & Münstedt, "Kinetics of the molar mass decrease in a polyurethane melt: a rheological study", Polymer 42:3195-3203 (2001), doi:10.1016/S0032-3861(00)00489-4 [abstract/search summary]. — [Bibliographic record](https://manuscript.isc.ac/Inventory/10/1713834.htm); [Scilit](https://scilit.com/publications/20f1c9c56d32aaa6bfc768e3369b94a8)
  - They used dynamic melt viscometry on an MDI/1,4-butanediol polyurethane elastomer.
  - Held isothermally at 180-220 C, the molar mass decreased until a thermal equilibrium was reached. The rate and extent depended strongly on temperature and time.
  - The temperature dependence of eta_0 reflects both chain mobility and molar-mass change. Separating the two gives a true flow activation energy of 131 kJ/mol.
- Molar mass recovery after a temperature drop: a melt degraded at high temperature and brought to a lower temperature regains molar mass, raising G' and G'' during the first part of a time sweep. The expected viscosity rise from Mw recovery, (87,300/53,600)^3.4 = 5.2, compared with a measured factor of 3.5 [passage]. — [J. Polym. Sci. B 2011, doi:10.1002/polb.22251](https://doi.org/10.1002/polb.22251)
- In model TPUs with 26-56 wt% hard segment, Mw rose by 40-43% during time sweeps at their transition temperatures (e.g. 26.4 wt% HS: Mw 2.85e4 to 4.06e4 g/mol). The rheological rise (up to about 3 decades) was far larger than that Mw change could explain (about 1 decade). [passage] — [Macromol. Mater. Eng., doi:10.1002/mame.201500450](https://doi.org/10.1002/mame.201500450)
- TTS in model polyurethanes:
  - At high temperatures, superposition "is seen to work for all materials in the experimental frequency range", and master curves follow Rouse theory.
  - At lower temperatures it fails for large block length or large block incompatibility. Low-frequency data show "a smaller terminal slope at low temperatures".
  - The failure is "roughly coincident with sample flow" and is attributed to proximity to the hard-segment-rich phase's Tg.
  - The apparent terminal-flow activation energy was insensitive to the degree of microphase separation.
  - Terminal viscosity scaled as about (block length)^4.5, and high-temperature shift factors followed WLF (from the Part 1 summary in the Part 3 introduction).
  - [full text] — [Velankar & Cooper 2000, Macromolecules 33:395 (Pitt archive PDF)](https://www.engineering.pitt.edu/ArchivedDocuments/21439/026dc2b298e14651b1a290aebb1c0ef6)
- Thermal hysteresis in commercial elastomeric TPUs: Estane X1175 and 58277 (93A) were heated and cooled between 130 and 220 C. G' showed two hystereses, one below 160 C (X1175) or 170 C (58277) and one above about 200 C. 175 C was the temperature at which all materials were stable long enough for frequency sweeps. [passage] — [Polym. Eng. Sci., doi:10.1002/pen.23673](https://doi.org/10.1002/pen.23673)
- Yoon & Han, "Effect of thermal history on the rheological behavior of thermoplastic polyurethanes", Macromolecules 33:2171-2183 (2000), studied ester- and ether-based commercial TPUs. Its numerical findings were not accessible; I could see only the title and scope. — [doi:10.1021/ma991741r](https://doi.org/10.1021/ma991741r) [abstract not retrieved]
- Carreau/Cross: a search for fitted parameters for TPU 95A or 85A filaments found none. A 2025 FFF flow-simulation paper used a generic Carreau placeholder (eta_0 = 1000 Pa s) for a generic thermoplastic, not TPU [search summary]. — [ScienceDirect S3050660325000080](https://www.sciencedirect.com/science/article/pii/S3050660325000080)

### Inferences
- Over the 0.1-1 s of the cooling window, almost no degradation or recombination can happen; the measured kinetics act over minutes. The shift factor should therefore use the true E_eta of about 131-144 kJ/mol, not the apparent 328 kJ/mol. Using 328 kJ/mol would make eta_0(210 C) = 470 Pa s and eta_0(150 C) = 5e7 Pa s from the 190 C anchor, which is unphysical for a fixed molar mass. [DERIVED]
- The melt's molar mass, and so the absolute eta_0 and relaxation times at a given temperature, depends on its time at temperature in the hot end. With Mw ∝ eta^(1/3.4), a 20-40% Mw shift would change eta_0 and tau by roughly 2-3x. That is a plausible grade-plus-history uncertainty band on the 210 C numbers. [DERIVED from the Mw changes above]
- Cox-Merz estimate from the Estane spectrum at 210 C [DERIVED]: abs(eta*) = 3.2e3 Pa s at 1 rad/s, 1.9e3 at 10 rad/s, 0.85e3 at 100 rad/s. That is a shear-thinning exponent of about 0.65-0.75 per decade above 10 1/s. A Cross fit to the six-mode model at 210 C gives roughly eta_0 = 3.7e3 Pa s with time constant lambda of about 0.3 s, of order tau_eta. This is my estimate, not a published fit.
- Below about 175 C the Arrhenius extrapolation in section 1 is probably a lower bound on relaxation times. Hard-segment ordering, where it happens, adds a gel-like contribution on top (section 3), and TTS fails in that range.

### Gaps
- No measured eta_0(T) for NinjaFlex or any 95A filament, and no Carreau/Cross/Cross-WLF parameters for an FFF TPU. Moldflow databases may hold Cross-WLF cards for Elastollan/Desmopan grades, but I did not access them.
- The Lu et al. (2003) grade and temperature range, and the Hentschel & Münstedt rate constants, were not visible without the full text.

## 3. Behaviour on cooling from 200 to 140 C: when and how fast hard-segment ordering makes the melt solid-like, and the modulus reached

### Takeaway
On cooling, TPU melts build a physical network: G' rises above G'' and becomes nearly frequency-independent. This is gel-like behaviour driven by hard-segment microphase separation or crystallization. The process needs tens of seconds to many minutes at the relevant temperatures, far longer than the 0.1-1 s skin-cooling window. In model TPUs the G'/G'' crossover took 348-708 s at their transition temperatures (120-195 C). In Desmopan 3485A (85A) quenched from 220 C, G' rose sharply only after an induction time at 110-130 C and crept up slowly at 160 C over a 2 h window. In cooling ramps the rheological crossover sits about 10 C above the DSC crystallization peak for aromatic hard segments. Over the first second after landing, then, the thread should stiffen mainly through the Arrhenius rise of its melt relaxation times, not through gelation.

### Cited Findings
- Model TPUs (MDI-type hard segment; 26.4, 36.8 and 55.6 wt% HS), time sweeps at 1 Hz in nitrogen [passage]. — [Macromol. Mater. Eng., doi:10.1002/mame.201500450](https://doi.org/10.1002/mame.201500450)
  - G' changed strongly near the DSC endotherm peaks at 105, 170 and 206 C respectively.
  - G' and G'' crossed while the samples were held at 120, 150 and 195 C, after 708, 664 and 348 s respectively.
  - A "sharp increase in storage modulus" followed, consistent with crystallization or restructuring.
- Same study, after isothermal recrystallization [passage; abstract and conclusions]:
  - Both moduli increased significantly, "from a viscoelastic fluid behavior to a gel-like behavior, i.e., much higher storage modulus than loss modulus", with G' showing "almost no dependence on frequency".
  - Uniaxial elongational viscosity rose 10-20x and changed from strain-hardening to strain-softening, with brittle rupture. — [doi:10.1002/mame.201500450](https://doi.org/10.1002/mame.201500450)
- Desmopan 3485A (85A polyester TPU), melted 5 min at 220 C, then cooled quickly and held. Time sweeps ran for 7200 s at gamma_0 = 0.1% and omega = 0.2 1/s [passage]. — [Polym. Eng. Sci., doi:10.1002/pen.24101](https://doi.org/10.1002/pen.24101)
  - At 90 and 100 C, G' "remained unchanged" because structure had already formed during the pre-cooling ("not fast enough to prevent the micro phase separation").
  - At 110, 120 and 130 C, G' showed "a dramatic rise" after an annealing time that grew with temperature: a liquid-to-solid-like transition from hard-domain formation.
  - At 160 C there was no pronounced transition, only "a smooth increase", because "the kinetics of microphase separation at this temperature for TPU is so slow".
- Structuring kinetics across TPU chemistries (polyether or polyester SS, aromatic or aliphatic HS) [passage]. — [J. Polym. Sci. B 2011, doi:10.1002/polb.22251](https://doi.org/10.1002/polb.22251)
  - The isothermal structuring time follows an Arrhenius-like law with a negative slope: it gets shorter as temperature falls. The process is therefore governed by a thermodynamic driving force (quench depth below T_ODT, or supercooling below T_m), not by chain mobility.
  - The structuring time could be measured over a 40-50 C wide window.
  - In cooling ramps, T_cross (G' = G'') was about 10 C higher than the DSC crystallization peak T_c for aromatic HS, and 64 C higher for one aliphatic system. Early solidification of the longest hard segments is enough to create an elastic network before most domains solidify.
  - Polyether-SS TPUs order at higher temperature than polyester-SS ones. The quoted solubility parameters are PTMO 17.8, PBA 20.2 and (MDI-BDO)n 23.1 MPa^0.5.
  - Pre-shear speeds structuring ("shear induced structuring").
- Commercial TPU, coupled rheology and DSC: isothermal crystallization from the melt can be followed through G'(t). Rheology "can give additional (and, in some cases, more accurate) information" than DSC [abstract]. — [Polym. Eng. Sci. 44:1514 (2004), doi:10.1002/pen.20148](https://doi.org/10.1002/pen.20148)
- The microphase-separation and crystallization transition "originates at a solution to gel (sol-to-gel) transition". More hard segment shifts the kinetics to higher temperatures [passage; review of earlier work in the Introduction]. — [doi:10.1002/mame.201500450](https://doi.org/10.1002/mame.201500450)
- Commercial Estane 58277 (93A) and X1175 (85A-class), cycled 130-220 C, show G' hysteresis below 160-170 C and above about 200 C [passage]. — [doi:10.1002/pen.23673](https://doi.org/10.1002/pen.23673)
- NinjaFlex 85A [vendor]: DSC melting point 216 C, Tg -35 C, recommended nozzle temperature 225-250 C. — [NinjaTek NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf) (values as recorded in the companion note `research_notes/Strand weld strength vs temperature/tpu_bonding.md`; I did not re-open the TDS this session)

### Inferences
- **No gelation within about 1 s.** Measured gel times are hundreds of seconds even at the favourable temperatures, induction periods appear even at 110-130 C, and structuring is "so slow" at 160 C. A thread skin passing from 210 to 150 C in 0.1-1 s should therefore not reach a hard-segment gel point during the pull. It stays a supercooled viscoelastic liquid. The "green" stiffness then comes from the Arrhenius growth of melt relaxation times: tau_max of about 1.2 s at 210 C, about 27 s at 170 C and about 150 s at 150 C (section 1, [DERIVED]). At 1-100 1/s, De ≫ 1 from about 170 C downward, so the cooled skin responds as an elastic solid even without gelation. Its instantaneous modulus is of order 1e4-5e5 Pa, from the Estane spectrum G(t): 1e5 Pa at t = 0.01 s and 2e4 Pa at 0.1 s at 190 C, higher when cooler.
- **Printing at 210 C may not erase hard-domain order.** NinjaFlex's DSC melting point is 216 C, and the commercial grades show structural hysteresis above about 200 C. A melt held only seconds in the nozzle at 210 C could carry surviving hard-domain crystallites. Those would give a low-frequency G' plateau, gel-like with an effectively unbounded longest relaxation time, from the moment of extrusion. This is untested for NinjaFlex. It is the main way the simple Arrhenius-Maxwell card could underestimate solid-like behaviour at 210 C.
- **Modulus after full ordering.** Once fully ordered (minutes to hours, i.e. in later layers, not during the pull), G' becomes nearly frequency-independent and approaches the rubbery solid. The model-TPU work reports moduli rising by up to about 3 decades. For orientation only: NinjaFlex's printed tensile modulus is 12 MPa (TDS, via the companion note), giving a room-temperature shear modulus of about 4 MPa [DERIVED, E/3].
- **Cooling-rate dependence.** DSC shows a large heating/cooling hysteresis (crossover about 10 C above T_c), and structuring times are thermodynamically controlled. Faster cooling should push the ordering onset to lower temperatures, so in FFF cooling (tens to hundreds of K/s) ordering would start well below the slow-ramp values. No TPU cooling-rate series at FFF rates was found.

### Gaps
- I found no numerical induction times for Desmopan 3485A at 110-130 C, and no structuring times for the polb.22251 TPUs (they are in figures and tables I could not open).
- No G'(t) or G'(T) measured under FFF-like cooling rates (10-100 K/s) for any TPU. No time sweeps at 140-200 C for NinjaFlex or 95A filaments.
- I could not test whether NinjaFlex retains residual crystallinity after a few seconds at 210 C. A rheometer test (frequency sweep at 210 C after a short hold, looking for a low-frequency G' plateau) would settle it.

## 4. Extensional rheology of TPU melts (strain hardening, Trouton ratio) relevant to stringing

### Takeaway
TPU melts above their ordering temperature strain-harden in uniaxial extension. At 175 C, in soft and rigid commercial TPUs, the extensional viscosity first strain-softens and then hardens at Hencky strains of about 2 or more, but only at strain rates above about 1 1/s. Strain hardening is weaker with more hard segment. After hard-segment recrystallization the melt becomes strain-softening and breaks brittlely. For a thread pulled at 1-100 1/s, this points to cohesive, hardening (stringing-prone) behaviour while hot and amorphous, and brittle, short-strain rupture if the material has ordered.

### Cited Findings
- Silva, Andrade, Huang, Liu, Cox & Maia, "Rheological behavior and structure development in thermoplastic polyurethanes under uniaxial extensional flow", J. Non-Newtonian Fluid Mech. (2014) [search summary; abstract not opened]. — [ScienceDirect S0377025714001554](https://www.sciencedirect.com/science/article/abs/pii/S0377025714001554); [ResearchGate record](https://www.researchgate.net/publication/265853074_Rheological_behavior_and_structure_development_in_thermoplastic_polyurethanes_under_uniaxial_extensional_flow)
  - Two TPUs (one soft, one rigid) were tested at 175 C. They strain-softened first and then strain-hardened at higher Hencky strains, only at high strain rates; the transition occurred above about 1 1/s for both.
  - Strain hardening was judged as a Trouton ratio above 3. At high rates it began at a Hencky strain of about 2.2.
  - The soft TPU showed a smoother transition at lower Hencky strain.
  - 0.23-0.57% POSS increased strain hardening at 0.01-0.1 1/s.
- Model TPUs (SER fixture) [passage; abstract and conclusions]. — [Macromol. Mater. Eng., doi:10.1002/mame.201500450](https://doi.org/10.1002/mame.201500450)
  - Before recrystallization, the extensional viscosity "indicates a strain-hardening behavior that becomes less pronounced with the increase of HS content", so it is governed by the soft segment.
  - After isothermal recrystallization, the elongational viscosity rose 10-20x and became strain-softening at all strain rates, with "brittle rupture" instead of the viscoelastic-melt rupture seen before.
- Background: the Newtonian Trouton ratio is 3, meaning extensional viscosity equals 3 times shear viscosity. — [Basic Concepts in Polymer Melt Rheology (ResearchGate)](https://www.researchgate.net/publication/267231878_Basic_Concepts_in_Polymer_Melt_Rheology_and_Their_Importance_in_Processing)

### Inferences
- In the linear regime the simulator can use Trouton ratio = 3 with eta_E,0 = 3·eta_0 (about 1.1e4 Pa s at 210 C [DERIVED]). For ε̇ > 1 1/s and Hencky strain > 2, expect extensional stresses above that linear envelope (strain hardening). This fits the Deborah numbers in section 1, where the longest modes are stretched (Wi = tau_max·ε̇ > 0.5) at ε̇ > 0.4 1/s at 210 C.
- Strain hardening in a stretched thread suppresses necking and favours long cohesive strings. A thread whose skin has ordered (not expected within 1 s; section 3) would instead break brittlely at small strain.

### Gaps
- No numerical extensional viscosity curves, Trouton ratios versus rate, or rupture strains were obtained for any FFF TPU or at 190-230 C. The Silva et al. numbers come from search summaries of the abstract.
- No capillary-breakup (CaBER) or filament-stretching data for TPU melts at FFF conditions.

## 5. Rheology measured specifically on NinjaFlex or other FFF TPU filaments

### Takeaway
Rheometer data on FFF TPU filaments are scarce and mostly only in plots. NinjaTek Cheetah 95A was measured at its 218 C print temperature with an AR2000ex from 0.01 to 10 Hz, with moduli and viscosity "significantly lower" than ABS or ASA at 240 C; no numbers are given in the text. For NinjaFlex 85A I found only a student web page (unreliable) and the vendor thermal data. Vendor melt-flow data for other 85A filaments give apparent viscosities of about 1.0-1.3e3 Pa s at about 15-20 1/s (190-210 C). That is consistent with the Estane 58206 spectrum at 210 C (abs(eta*) of about 1.6e3 Pa s at 15 rad/s) and up to about 4x lower than it at 190 C.

### Cited Findings
- **NinjaTek Cheetah 95A** [full text]. — [Frontiers Mech. Eng. 2019, 5:37, doi:10.3389/fmech.2019.00037](https://www.frontiersin.org/articles/10.3389/fmech.2019.00037/full)
  - Measured on a TA AR2000ex at 218 C with 25 mm plates and 3D-printed disks 1.5 mm thick, strain 0.01, f = 0.01-10 Hz.
  - G', G'' and abs(eta*) appear only in Figure 3. TPU's moduli and viscosity at print temperature were "significantly lower" than ABS or ASA at 240 C.
  - No crossover, relaxation time or model fit is reported.
- **NinjaFlex 85A** [vendor]: DSC melting point 216 C, Tg -35 C, specific gravity 1.19, nozzle 225-250 C. The chemistry (polyester or polyether) is not disclosed. — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf) (via the companion note)
- NinjaFlex, student project page (low reliability, conditions unclear): G' of about 1e3 Pa below 1 Hz; DSC features near -30 C (Tg) and about 215 C (melting). — [Project Polymer 2017 NinjaFlex page](https://greglbr.wixsite.com/projectpolymer2017/ninjaflex)
- NinjaFlex 85A has been compounded into TPU/MWCNT filaments, but the passage seen contained no melt rheology numbers for neat NinjaFlex [passage]. — [Adv. Sensor Res., doi:10.1002/adsr.202300198](https://doi.org/10.1002/adsr.202300198)
- TPU filaments extruded from 65A, 75A, 80A and 85A pellets (Dongsung, Dongah, Miracll) were characterized for rheology among other properties; 75A was judged most suitable for auxetic FFF. No numbers in the abstract or passage [passage]. — [Polym. Eng. Sci., doi:10.1002/pen.26075](https://doi.org/10.1002/pen.26075)
- Vendor melt-flow data for generic FFF 85A TPUs [vendor; search summary]:
  - Bambu Lab TPU 85A: melt index 8.76 ± 2.6 g/10 min at 210 C/2.16 kg; DSC melting temperature 177 C. — [Bambu TPU 85A TDS](https://store.bblcdn.eu/s8/default/7b6892a53de543c2a357415aff537f49/Bambu_TPU_85A_Technical_Data_Sheet_a7233668-497b-487f-af8a-3adb49fafaa1.pdf)
  - Bedrock 3D TPU 85A: MVR 10.7 cm3/10 min at 190 C/2.16 kg (ISO 1133). — [Bedrock 3D TPU 85A TDS](https://bedrock3d.com/wp-content/uploads/2026/08/TPU_85A_Filament_Technical_Data_Sheet_BEDROCK_3D.pdf)
- Ultimaker TPU 95A TDS [vendor; full text]: no melt-flow or viscosity data. Measured hardness 96 Shore A / 48 Shore D. Printed tensile modulus 67 ± 6 MPa (XY) and 56 ± 3 MPa (Z). Z tensile strength 6.4 MPa versus 23.7 MPa XY. — [Ultimaker TPU 95A TDS v5.00](https://um-support-files.ultimaker.com/materials/2.85mm/tds/TPU-95A/Ultimaker-TPU95A-TDS-v5.00.pdf)

### Inferences
- [DERIVED] Apparent viscosity from MFI. I used the standard ISO 1133 die (R = 1.0475 mm, L = 8.000 mm), piston diameter 9.55 mm, 2.16 kg load (wall shear stress about 1.94e4 Pa), and an assumed melt density of 1.10 g/cm3, with no Bagley or Rabinowitsch corrections.
  - Bambu TPU 85A at 210 C: apparent shear rate about 15 1/s, apparent viscosity about 1.3e3 Pa s.
  - Bedrock TPU 85A at 190 C: apparent shear rate about 20 1/s, apparent viscosity about 1.0e3 Pa s.
  - For comparison, the Estane 58206 spectrum gives abs(eta*) = 1.6e3 Pa s at 15 rad/s and 210 C, and 3.9e3 Pa s at 20 rad/s and 190 C.
  - So the placeholder (Estane-based) viscosity is a reasonable central value at 210 C. At a given temperature, FFF 85A grades may be up to about 4x less viscous, and their relaxation times correspondingly shorter, if the spectrum shape is similar.
- The DSC melting points also spread: Bambu 85A at 177 C versus NinjaFlex 85A at 216 C. Ordering behaviour and how completely 210 C erases structure probably differ strongly between "85A" brands. NinjaFlex, with the highest melting point, is the most likely to retain structure at 210 C.
- **Bottom line for the simulator** (inference): keep the Estane-58206-based Prony card (eta_0 of about 3.7e3 Pa s at 210 C, tau_max of about 1.2 s, tau_eta of about 0.34 s, E = 131-144 kJ/mol). Treat a factor of 0.25-3 on all relaxation times as the plausible grade and history band. Add a flag or a low-frequency gel term for possible residual hard-domain structure when the nozzle temperature is below the grade's DSC melting point (210 C < 216 C for NinjaFlex). On the 0.1-1 s, 1-100 1/s scale:
  - About 210 C: De_max = 1-120, so the response is viscoelastic and strongly elastic at the upper rates.
  - At or below about 170 C: De ≫ 1, so the response is effectively elastic and rubber-like at about 1e4-5e5 Pa.

### Gaps
- No numerical G', G'', viscosity or relaxation data for NinjaFlex 85A, Cheetah 95A, Prusament/eSun/Polymaker/Ultimaker TPU 95A, or Elastollan/Desmopan FFF grades at 150-240 C.
- No NinjaFlex melt flow index was found; the NinjaTek TDS lists none.
- The quickest way to close the main uncertainty is one frequency sweep (0.01-100 rad/s) of NinjaFlex at 190, 210 and 230 C after a short hold, plus a cooling ramp at 1 Hz from 220 to 120 C. That would give the actual tau_max(T), E, and the G' = G'' crossing temperature on cooling.
