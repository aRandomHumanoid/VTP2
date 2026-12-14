# Stiffness of a fast-cooled soft TPU thread (NinjaFlex 85A context) in the first seconds to minutes after a quench from the melt, 25-180 C

Scope: modulus and viscosity of a soft TPU (Shore 80A-90A) after a quench at about 20-60 K/s from 210-235 C to 25-180 C, over 0-60 s and longer. The aim is to judge whether the simulator's thread stiffens too early and how its solid-fraction and stiffening terms should be set. Melt spectra at 150-240 C and gravity sag are covered by other notes.

Tags:
- **[measured]**: experimental value from the cited work.
- **[vendor]**: manufacturer datasheet or brochure.
- **[figure]**: I read the value off a plotted curve or bar chart (log axes: about ±20-30 %; linear bar charts: about ±1 unit).
- **[abstract]**: only the abstract was available.
- **[derived]**: my own arithmetic from cited numbers.
- **[sibling note]**: the finding comes from an existing note in this repo, `research_notes/TPU melt relaxation and green strength/`, with that note's primary source given.
- **[assumed]**: no source; a modelling choice.

Shore A hardness was converted to Young's modulus with Gent's relation, E (MPa) = 0.0981(56 + 7.62336 S) / (0.137505(254 - 2.54 S)). It is an approximate conversion, good to about ±30-50 %. Two articles were retrieved through PubMed Central; they are flagged where cited.

## 1. DMA of soft TPUs (Shore 80A-90A): E' or G' and tan delta from 25 to 200 C, the rubbery modulus at 60-150 C, where it collapses near hard-domain melting, and how thermal history changes it

### Takeaway
An annealed or long-aged 85A TPU is a rubbery solid from about -20 C up to 110-130 C:
- Shear storage modulus about 8-15 MPa; tensile modulus 12-27 MPa at room temperature; tan delta about 0.05.
- The modulus falls about 2x from 25 to 100 C.
- It then collapses between about 110 and 150 C, as the amorphous hard domains soften and dissolve (Vicat A 110-114 C; G' about 3 MPa at 130 C for Elastollan 1185A).

I found no DMA curve for NinjaFlex itself. Thermal history matters a great deal. A quenched or freshly processed TPU has a much lower and more labile modulus until its hard domains re-form. As-processed parts creep badly at 70 C (compression set 82-84 %) compared with annealed parts (34 %).

### Cited Findings
**Annealed commercial 85A TPUs: modulus vs temperature**

- **Elastollan 1185 A 10 (BASF polyether 85A), torsion pendulum per DIN EN ISO 6721-2** [vendor] [figure]. Specimens were injection-molded, conditioned 20 h at 100 C, then stored ≥24 h at 23 C / 50 % RH, so these are annealed values. — [BASF, Elastollan Material Properties brochure, Fig. 11 and p. 5](https://basf.com/dam/jcr:b36f0d83-b60b-35d8-8dab-35f7f0795b37/basf/www/kr/documents/ko/product/Elastollan_Material%20Properties.pdf)

  | Temperature | G' (MPa) | G'' (MPa) | tan delta |
  |---|---|---|---|
  | -80 C | about 1e3 | | |
  | about -25 C | | | peak, about 0.4 |
  | 0 C | about 20 | | |
  | 50 C | about 13 | about 0.5 | about 0.05 |
  | 100 C | about 8-9 | about 0.4 | about 0.05 |
  | about 130 C (curve ends) | about 3 | about 0.3 | about 0.1 |

  The glass-transition step runs from about -50 to -10 C. tan delta stays near 0.05 from 25 to 110 C.
- **Elastollan 1175 A 10 W (75A), same test** [vendor] [figure]: G' is about 6 MPa at 0-50 C, about 3-4 MPa at 100 C and about 1 MPa near 130 C, where the curve ends. — [BASF Elastollan Material Properties, Fig. 12](https://basf.com/dam/jcr:b36f0d83-b60b-35d8-8dab-35f7f0795b37/basf/www/kr/documents/ko/product/Elastollan_Material%20Properties.pdf)
- **Tensile E-modulus vs temperature** (DIN EN ISO 527-1A, 1 mm/min, initial slope) [vendor] [figure]. — [BASF Elastollan Material Properties, Figs. 3-4 and p. 6](https://basf.com/dam/jcr:b36f0d83-b60b-35d8-8dab-35f7f0795b37/basf/www/kr/documents/ko/product/Elastollan_Material%20Properties.pdf)

  | Grade | -20 C | 20 C | 40 C | 60 C | 80 C |
  |---|---|---|---|---|---|
  | 1185 A (polyether 85A) | about 40 MPa | about 23 MPa | about 18 MPa | about 13 MPa | about 12 MPa |
  | C 85 A (polyester 85A) | about 50 MPa | about 23 MPa | about 18 MPa | about 13 MPa | about 11 MPa |

- **Elastollan 1185 A tensile curves at -20, 23, 60 and 100 C** [vendor] [figure]: at 100 C the material still reaches about 700 % elongation at about 13 MPa; at 60 C, about 28 MPa at about 620 %; at 23 C, about 52 MPa at about 600 %. — [BASF Elastollan Material Properties, Fig. 21](https://basf.com/dam/jcr:b36f0d83-b60b-35d8-8dab-35f7f0795b37/basf/www/kr/documents/ko/product/Elastollan_Material%20Properties.pdf)
- **Vicat A (10 N) of Elastollan C 85 A HPM**: about 110 C [vendor] [figure]. — [BASF Elastollan Material Properties, Fig. 35](https://basf.com/dam/jcr:b36f0d83-b60b-35d8-8dab-35f7f0795b37/basf/www/kr/documents/ko/product/Elastollan_Material%20Properties.pdf)

**3D-printing filaments (85A)**

- **Ultrafuse TPU 85A** (BASF Forward AM, ether-based; TDS v3.0, 15.08.2022; specimens made by FFF) [vendor]. — [Ultrafuse TPU 85A TDS](https://move.forward-am.com/hubfs/AES%20Documentation/Flexible%20Filaments/TPU%2085A/TDS/Ultrafuse_TPU_85A_TDS_EN_v2.5.pdf)
  - Thermal: Vicat 35 C at 50 N and 114 C at 10 N (ISO 306); Tg -44 C (ISO 11357-2).
  - Hardness: Shore 85A / 29D.
  - Modulus: Young's modulus 20-27 MPa (ISO 527).
  - Compression set: 26 % at 23 C / 72 h; 52 % at 70 C / 24 h.
  - Melt and printing: MVR 10.7 cm3/10 min (190 C, 2.16 kg); nozzle 200-220 C; bed 40 C.
- **NinjaFlex (NinjaTek, 2016 TDS)** [vendor]. — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)
  - Tensile (ASTM D638, printed Type IV dogbones, 100 % fill, 0.75 mm nozzle): modulus 12 MPa; yield 4 MPa at 65 %; ultimate 26 MPa at 660 %; Shore 85A.
  - Thermal: Tg -35 C and melting point 216 C (DSC).
  - HDT (ASTM D648): 60 C at 0.07 MPa and 44 C at 0.45 MPa. In the PDF text layer the value and label columns are offset by one row; I assigned values by row order.
  - The TDS contains no DMA and no statement on post-print conditioning.

**Other DMA anchors**

- **Lab TPUs, PCD-2000 / 1,4-butanediol, 32 wt % hard segment, as-molded** (pressed 24 h at 100 C, water-cooled; DMA in tension, 1 Hz, 3 C/min) [measured] (full text retrieved via PubMed Central). DSC shows a hard-segment melting endotherm at about 150 C. — [Materials 2023, 16, 1633, DOI](https://doi.org/10.3390/ma16041633)

  | Polymer | Hardness | E' at 25 C | E' at 50 C | E' at 100 C |
  |---|---|---|---|---|
  | PU-MDI | 94A | 28.9 MPa | 25.7 MPa | 18.9 MPa |
  | PU-MDIi | 69A | 5.9 MPa | 4.2 MPa | 3.8 MPa |
  | PU-IPDI | 72A | 15.1 MPa | 3.8 MPa | not given |

- **Patent US 6,790,916 (BASF)**: injection-molded 2 mm sheets (mold 40 C); DMA in tension on a Seiko DMS 210, 1 Hz, 2 C/min [measured, patent].
  - Soft TPUs (59-66 Shore A): E'(20 C) of 6-9 MPa. The temperature at which E' falls below 2 MPa, "T(2 MPa)", was 96-129 C.
  - A comparative butanediol-adipate grade (85 Shore A, rising to 95 after 4 weeks): E'(20 C) of 107 MPa and T(2 MPa) of 129 C.
  - Source: [US6790916B2, Google Patents](https://patents.google.com/patent/US6790916B2/en)
- **BASF MDI/BD/PTHF-1000 series, hard-segment content (HSC) 22-75 wt %**. Measured during a 20 K/min heat-cool cycle to 220 C [measured]. — [Stribeck et al., Macromol. Chem. Phys. 220 (2019) 1900074, accepted manuscript](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
  - For HSC ≤ 30 % the SAXS long-period peak vanishes at 185 C on heating, and crystallinity is "negligible or very low".
  - Crystallinity appears only above about 35 wt % HSC.

**Effect of thermal history**

- **High-hard-segment TPU** (1,6-hexanediol extender; this is not a soft grade) [measured]. — [Swolfs et al., Polymer 81 (2015) 1-11, KU Leuven repository](https://lirias.kuleuven.be/retrieve/345784)
  - When fast cooling avoided hard-segment crystallization, the sample was "not phase separated yet at room temperature". It was stiff only below the mixed-phase Tg of about 40 C; above it, it was "a fairly soft amorphous polymer".
  - Its modulus rose only when crystallization-induced phase separation started on reheating (from about 60 C). Even then it never reached the modulus of slowly cooled or annealed samples.
  - In samples annealed at 100 C, the crystals formed by annealing melt at about 130 C and the modulus "tumbles down" to the fast-cooled value.
- **Elastollan 1180A** (commercial 80A polyether TPU) [abstract]. — [Kong et al., Polymer (2019) 121943](https://doi.org/10.1016/j.polymer.2019.121943)
  - XRD detects no crystal structure.
  - FTIR shows "fast" hydrogen-bond association and dissociation.
  - There is a "significant difference in mechanical properties before and after thermal treatment".
- **Elastollan 11 85A 10 FHF, compression set at 70 C** [vendor] [figure]: 82 %, 83 % and 84 % after storage at 23 C for 20 h, 7 d and 35 d after molding, against 34 % after annealing (100 C / 20 h). — [BASF Elastollan Processing Recommendations, Fig. 6](https://download.basf.com/p1/8a8081c57fd4b609017fd648bf3150e4/en/Elastollan%3Csup%3E%C2%AE%3Csup%3E_-_Thermoplastic_Polyurethane_Elastomers_%28TPU%29_-_Processing_Recommendations_Brochure_English.pdf)

### Inferences
- **Fully ordered limit, G_solid(25 C)**: about 4 MPa for NinjaFlex (12 MPa / 3) and about 7-15 MPa for Elastollan-type 85A grades (tensile E about 23 MPa, torsion G' 13-15 MPa at 25-50 C). The simulator's 4 MPa sits at the soft end, which is reasonable for a printed part with rasters and voids.
- **Temperature dependence of the ordered network** [derived, from the shape of the 1185A torsion curve]. Normalized to 25 C, G'(T) is about:
  - 0.8 at 60 C
  - 0.6 at 100 C
  - 0.2-0.3 at 130 C
  - approximately 0 by about 150-185 C (dissolution of hard domains for HSC ≤ 30 %).

  NinjaFlex's higher DSC melting point (216 C) suggests its collapse may lie somewhat higher.
- **Comparison with the simulator.** The simulator's melt-only modulus at 60-120 C saturates at the sum of its Prony moduli (2.62e5 Pa). An ordered TPU at the same temperatures is 30-50x stiffer (G' 8-12 MPa). The fresh thread, however, is not ordered (section 2), so the ordered value is the long-time ceiling, not the early value.
- **Heat-resistance figures.** Low-stress values for soft TPU (HDT 44-60 C, Vicat B 35 C) mark creep under load, not a collapse of the modulus. Vicat A (110-114 C) coincides with the start of the steep G' drop of an annealed 85A grade.

### Gaps
- No E'(T) or G'(T) for NinjaFlex 85A, as-printed or annealed, and no DMA of any FFF TPU filament between 25 and 200 C, was found.
- The Elastollan torsion curves stop at about 130 C, so the moduli of the ordered material between 130 and 200 C are missing. The extent of the collapse for a grade melting at 216 C is unknown.
- All Elastollan values are read off vendor figures.

## 2. State right after a fast quench (tens of K/s) from about 220 C to 25-150 C: a supercooled phase-mixed melt? Its modulus and viscosity in the first seconds, how fast they grow, and the timescales of microphase separation and modulus recovery

### Takeaway
MDI/BD/PTHF TPUs cooled faster than about 1.7-17 K/s (100-1000 K/min) solidify fully amorphous. A single, raised glass transition shows a homogeneous, phase-mixed state. Phase separation, which in these TPUs is driven by hard-segment ordering or crystallization, has not yet happened. A thread cooled at 20-60 K/s should therefore reach 25-150 C as a supercooled, phase-mixed melt.

Near room temperature this state is a soft rubber, not a liquid:
- Soft TPUs are only 26-45 Shore A when released from a 40 C mold. That is E about 1-2 MPa, G about 0.3-0.7 MPa [derived], or 3-10x below their final modulus.
- They harden visibly within the first minute; one grade went from 29 to 45 Shore A (E from about 1.1 to 2.0 MPa [derived]).
- Hardness is essentially final after about 20 h at 23 C. The soft-phase Tg, SAXS domain structure, strength and hot compression set keep changing for days to weeks, logarithmically in time, unless the part is annealed.

At 110-160 C, hard-domain structuring takes minutes to hours. No solid network forms within the 0-60 s window above about 110 C.

### Cited Findings
**Quenched state: amorphous and phase-mixed**

- Fast scanning calorimetry on MDI/BD/PTHF TPUs: "quenched, fully amorphous samples showed a single glass transition step indicating a homogeneous mixed phase". "Phase separation during cooling of such TPUs is induced by crystallization" [abstract]. — [Balko et al., Macromolecules 50 (2017) 7672](https://doi.org/10.1021/acs.macromol.7b00871)
- "Fully amorphous TPUs form at cooling rates >100–1000 K/min". Quenched samples show a Tg "linearly dependent on HS content, suggesting partial miscibility between HS and SS" [abstract]. — [Baouch et al., Polymer 328 (2025) 128477 (CC-BY)](https://doi.org/10.1016/j.polymer.2025.128477)
- Many DSC studies "successfully quenched PUs in a single phase from the melt". Most used MDI/BD polyurethanes, "in which a high hard-segment Tg may have helped 'freeze' the sample very early during the quench". In the authors' IPDI-based PUs (hard-segment Tg 36 C), microphase separation is so rapid that "even the fastest DSC quench is not enough to 'freeze' the structure" [measured, full text]. — [Velankar & Cooper, Macromolecules 31 (1998) 9181 (Pitt archive PDF)](https://www.engineering.pitt.edu/ArchivedDocuments/21444/631d5e64443e445a9bf3513447d0a039)
- FSC isothermal crystallization slows at low temperature "due to limitations on chain mobility at the TPU's glass transition temperature, i.e., around 30 and 80 °C for TPU33 and TPU80" [measured] (full text retrieved via PubMed Central). TPU33 is a BASF MDI/BDO/PTMO-1000 TPU with 33.2 wt % HS. These are FSC temperatures and may be rate-shifted. — [Macromolecules 2026, "Polymorphic Self-Poisoning in the Isothermal Crystallization of Thermoplastic Polyurethanes", DOI](https://doi.org/10.1021/acs.macromol.5c02761)
- Stribeck et al. (2019), HSC ≤ 30 % TPUs cooled at 20 K/min [measured]. — [Stribeck et al. 2019, accepted manuscript](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
  - The hard-domain SAXS peak "returns during cooling at 145 °C". The returning peak is "diffuse" and broadens at 80 C.
  - For HSC 22 %, hard-domain formation on cooling is "blurred", and no onset could be determined.

**Recovery after a thermal treatment and quench (days)**

- After a thermal treatment, segmented urethanes have time-dependent mechanical properties; "this time-dependent period may be many days" [abstract]. — [Wilkes & Wildnauer, J. Appl. Phys. 46 (1975) 4148](https://doi.org/10.1063/1.321440)
  - Immediately after annealing above 130 C, the soft-segment Tg "may be as much as 40 °C higher than its 'long-time' value", then decreases to its original value.
- On heating, the degree of domain structure decreases. "Upon quenching to ambient temperature, there is a significant period of time required to reestablish the domain structure" (SAXS) [abstract]. — [Wilkes & Emerson, J. Appl. Phys. 47 (1976)](https://doi.org/10.1063/1.322451)
- PTMO-1000/2000 elastomers with MDI/BD and other hard segments were annealed at 120-190 C and quenched [abstract]. — [Hesketh, Van Bogart & Cooper, Polym. Eng. Sci. 20 (1980) 190](https://doi.org/10.1002/pen.760200304)
  - Right after the quench the soft-segment Tg was higher than the control, indicating more mixing.
  - It "decrease[d] and approach[ed] an equilibrium value" with time.
  - The effect was much smaller for crystalline hard segments.
- The soft-phase Tg "decreases logarithmically with time to a limiting value at each annealing temperature" [abstract]. — [Kwei, J. Appl. Polym. Sci. 27 (1982)](https://doi.org/10.1002/app.1982.070270815)
- Phase segregation proceeds in two first-order steps with two discrete relaxation times [abstract]. — [Chee & Farris, J. Appl. Polym. Sci. 29 (1984) 2529](https://doi.org/10.1002/app.1984.070290809)
  - A polyether (MDI/BD) PU recovers its domain structure faster than a polyester one.
  - The demixing activation energy is about 23 kJ/mol.
- FSC: the dependence of Tg on isothermal annealing time "illustrates that hard segments are embedded in soft segments in the molten state" [abstract]. — [Wang et al., Macromolecules 55 (2022) 8566](https://doi.org/10.1021/acs.macromol.2c01504)
- FTIR on Elastollan 1180A shows "fast hydrogen bonding association/dissociation" [abstract]. — [Kong et al. 2019](https://doi.org/10.1016/j.polymer.2019.121943)

**Hardness right after processing (minutes)**

- Patent US 6,790,916: Shore A measured "directly on release from the mold (after 0 sec)" and 60 s later [measured, patent]. — [US6790916B2](https://patents.google.com/patent/US6790916B2/en)
  - Specimens were 2 mm injection-molded sheets, 40 C mold, DIN 53505.
  - Grades whose final hardness is 59-66A read 26-37 Shore A at 0 s and 28-45 at 60 s.
  - A PTMEG-2000 grade went from 29 to 45 Shore A in 60 s; its final hardness was 64-66.
  - The 85A comparative (butanediol adipate) went from 38 to 43 Shore A; its final hardness was 85, rising to 95 after 4 weeks.
  - [derived, Gent]:
    - 26-45 Shore A corresponds to E ≈ 1.0-2.0 MPa (G ≈ 0.3-0.7 MPa).
    - The final hardness of the 59-66A grades corresponds to E ≈ 3.5-4.6 MPa.
    - 85 Shore A corresponds to E ≈ 13 MPa.

**Storage at 23 C after molding vs annealing (days to weeks)**

Source: [BASF Elastollan Processing Recommendations, Figs. 5-6](https://download.basf.com/p1/8a8081c57fd4b609017fd648bf3150e4/en/Elastollan%3Csup%3E%C2%AE%3Csup%3E_-_Thermoplastic_Polyurethane_Elastomers_%28TPU%29_-_Processing_Recommendations_Brochure_English.pdf). The brochure recommends annealing at "20 h at 100 °C" [vendor] [figure].

| Property | 23 C / 20 h | 23 C / 7 d | 23 C / 35 d | Annealed 100 C / 20 h |
|---|---|---|---|---|
| **Elastollan 11 85A 10 FHF** | | | | |
| Shore A | 91 | 91 | 91 | 88 |
| Tensile strength | 25 MPa | 26 MPa | 28 MPa | 32 MPa |
| Compression set at 70 C | 82 % | 83 % | 84 % | 34 % |
| **Elastollan 11 90A 55** | | | | |
| Shore A | 89 | 91 | 91 | 90 |
| Tensile strength | 43 MPa | 45 MPa | 46 MPa | 48 MPa |
| Abrasion | 48 mm3 | 34 mm3 | 27 mm3 | 19 mm3 |
| Compression set at 70 C | 70 % | 65 % | 65 % | 36 % |

**Hot structuring and molar mass recovery (minutes to hours)**

- Desmopan 3485A (85A polyester TPU), melted 5 min at 220 C, cooled and held; time sweeps at 0.2 rad/s [sibling note]. — [Polym. Eng. Sci., doi:10.1002/pen.24101](https://doi.org/10.1002/pen.24101)
  - At 90 and 100 C, G' "remained unchanged" because structure had already formed during pre-cooling.
  - At 110-130 C, G' showed "a dramatic rise" after an induction time that grew with temperature.
  - At 160 C there was only "a smooth increase" over 2 h.
- The isothermal structuring time follows an Arrhenius-like law with a negative slope: it is shorter at lower temperature [sibling note]. — [J. Polym. Sci. B 2011, doi:10.1002/polb.22251](https://doi.org/10.1002/polb.22251)
- A melt degraded at high temperature and then brought to a lower temperature regains molar mass, raising G' and G'' during the first part of a time sweep. Viscosity rose by a measured factor of 3.5, against 5.2 expected from Mw recovering from 53,600 to 87,300 [sibling note]. — [doi:10.1002/polb.22251](https://doi.org/10.1002/polb.22251)

### Inferences
- **Nature of the quenched thread.** It is a phase-mixed supercooled melt with hydrogen bonds that re-form quickly. It is not a semicrystalline or microphase-separated solid. Its stiffness is that of the melt's entanglement and sticker network.
  - At 25-40 C this network gives G ≈ 0.3-0.7 MPa [derived from demold hardness]. That is the same order as the simulator's glassy-limit Prony sum (2.62e5 Pa), 1.3-2.7x higher.
  - The quenched baseline therefore does not call for a lower rubbery modulus.
- **Recovery timescale map for a soft, roughly 30 % HS TPU after a quench** [derived from the findings above]:
  - 25-40 C: a measurable rise within 60 s (up to about 1.8x in E; part of that is the plaque cooling); hardness at its final value within ≤ 20 h; Tg, domain structure, strength and creep resistance over days to weeks.
  - 90-100 C: structure forms within the roughly 1-2 min that a rheometer takes to cool.
  - 110-130 C: induction of minutes, then a G' rise; tens of minutes to the gel point (model TPUs: 348-708 s).
  - ≥ 160 C: hours.
  - No temperature gives hard-domain ordering within the first few seconds.
- **The as-processed network is labile at bed temperature.** Compression set at 70 C stays at 82-84 % for 35 days at 23 C unless the part is annealed. A network formed during the first minutes on a 60 C bed would creep and relax rather than act as a permanent elastic solid.

### Gaps
- No time-resolved modulus or viscosity was found for the first 1-60 s after a 10-100 K/s quench to 60-180 C, for any TPU. The Desmopan time sweeps give no numerical starting G'.
- Paywalled kinetics papers were not read beyond their titles:
  - FTIR phase-separation kinetics: [Lee et al., Macromolecules 21 (1988) 270](https://doi.org/10.1021/ma00179a055) and [Lee & Hsu, Macromolecules 22 (1989) 1100](https://doi.org/10.1021/ma00193a017).
  - Synchrotron SAXS kinetics: [Li, Gao & Chu, Macromolecules 25 (1992) 1737](https://doi.org/10.1021/ma00032a018).
  - Annealing of a melt-quenched TPU: [Yanagihara et al., Polymer 54 (2013) 2183](https://doi.org/10.1016/j.polymer.2013.02.005).
  - Viscoelastic change during annealing: [Shan et al., Chin. J. Polym. Sci. 42 (2024) 1976](https://doi.org/10.1007/s10118-024-3219-0).
  - In-situ SAXS and NMR of a low-HS TPU: [Wang et al., Chin. J. Polym. Sci. 41 (2023) 1902](https://doi.org/10.1007/s10118-023-2988-1).

  Their time constants could not be extracted.
- No numerical Tg was found for a quenched 29-33 % HS TPU. Baouch et al. (2025) give a linear Tg-vs-HS relation whose numbers are only in the full text, and I could not retrieve it.
- In the demold-hardness tests, the part temperature at release and the in-mold cooling time are not stated.

## 3. Ordering and crystallization kinetics of TPU hard segments at high cooling rates (fast-scan or flash DSC, 1-100 K/s): onset temperatures, how far they fall below the 20 K/min values, Nakamura/Avrami parameters, and DSC of NinjaFlex or 85A filaments

### Takeaway
Fast scanning calorimetry on BASF MDI/BD/PTMO TPUs gives the following picture:
- Cooling faster than about 100-1000 K/min (1.7-17 K/s) suppresses hard-segment crystallization completely.
- TPUs with under 50 wt % HS crystallize only into the paracrystalline Form I.
- Low-HS grades (29-33 wt %) crystallize about 7x slower than an 80 wt % HS TPU at 120 C.
- In TPU33 the rate follows a single bell-shaped curve with temperature. Its low-temperature side is limited by mobility near about 30 C.

At 20 K/min, a 30 % HS TPU forms hard domains near 145 C. At a thread's 20-60 K/s (1200-3600 K/min) there is no ordering on the way down at all. Ordering happens later, isothermally, at whatever temperature the thread then sits.

No fitted Nakamura or Avrami parameters for soft TPUs at high cooling rates were found. Nor were any DSC or FSC cooling data for NinjaFlex beyond its datasheet (Tm 216 C, Tg -35 C).

### Cited Findings
- **Cooling-rate polymorph map** [abstract]. — [Baouch et al., Polymer 328 (2025) 128477](https://doi.org/10.1016/j.polymer.2025.128477)
  - For HS above 50 wt %, both polymorphs coexist at 10-30 K/min, with Form I dominating as the cooling rate rises.
  - "Fully amorphous TPUs form at cooling rates >100–1000 K/min."
  - "At HS lower than 50 wt%, only Form I crystallizes."
  - Pure Form II cannot form non-isothermally, because the TPU degrades at rates below 1-3 K/min.
- **Isothermal kinetics by DSC and FSC** [measured] (full text retrieved via PubMed Central). — [Macromolecules 2026, DOI](https://doi.org/10.1021/acs.macromol.5c02761)
  - Materials (BASF one-shot TPUs, MDI/BDO with PTMO about 1000 g/mol, annealed 100 C / 20 h before testing):
    - TPU29: 29.6 wt % HS, average MDI-BDO length 2.2 units, Mw 99 kg/mol.
    - TPU33: 33.2 wt % HS, 2.3 units.
  - TPU29 and TPU33 crystallize exclusively in Form I. Their overall crystallization rate falls monotonically as temperature rises over the DSC range, "consistent with nucleation-controlled behavior".
  - By FSC (Flash DSC 2+, specimens about 10 µm thick), TPU33 shows a single bell-shaped curve of 1/t_half against temperature. At 120 C its Form I development is "approximately 7 times slower" than in TPU80.
  - For comparison, TPU80 behaves as follows:
    - DSC isothermal peaks within "approximately 1–5 min" at 133-146 C.
    - FSC rate maxima near 120 C (Form I, absolute maximum) and near 155 C (Form II).
    - Form II spherulites grow at 3.6-5.4 µm/min between 183 and 171 C.
  - Exposure at high temperature was limited to 1 min to avoid degradation.
- **Onsets at 20 K/min** (SAXS/WAXS) [measured]. — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
  - First sharp Bragg peaks appear on cooling at 160 C for 42 % HSC, 180 C for 60 % and 210 C for 75 %.
  - For HSC ≤ 30 %, amorphous hard domains re-form at 145 C, with negligible crystallinity.
- **Fast heating** (>500 C/s) of isothermally crystallized TPUs shows a single melting peak. The multiple endotherms seen in conventional DSC come from reorganization (melting and recrystallization) during heating [abstract]. — [Balko et al. 2017](https://doi.org/10.1021/acs.macromol.7b00871)
- **Cooling ramps in rheology**: T_cross (G' = G'') lies about 10 C above the DSC crystallization peak for aromatic hard segments [sibling note]. — [doi:10.1002/polb.22251](https://doi.org/10.1002/polb.22251)
- **Filaments** [vendor]: NinjaFlex DSC melting point 216 C and Tg -35 C, cooling rate not stated ([NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)). Ultrafuse TPU 85A Tg -44 C ([Ultrafuse TDS](https://move.forward-am.com/hubfs/AES%20Documentation/Flexible%20Filaments/TPU%2085A/TDS/Ultrafuse_TPU_85A_TDS_EN_v2.5.pdf)).

### Inferences
- **Onset shift.** The 20 K/min (0.33 K/s) hard-domain formation temperature of about 145 C is never reached on the way down when the thread cools 60-180x faster. In effect the onset moves "below the quench": the solid fraction starts at about 0 on landing and grows isothermally afterwards. This supports chi of about 0 in the first seconds.
- **Where the rate peaks.** For a soft TPU the maximum lies at lower temperature than the model's 145 C. TPU33's rate keeps rising as temperature falls through the DSC range, and its FSC bell is bounded by a mobility limit near about 30 C. TPU80's Form I maximum is near 120 C, and TPU33 crystallizes at much lower temperatures. A maximum near 60-110 C for a 29-33 % HS TPU is the consistent reading [derived].
- **Half-time** [derived, rough]. If TPU80's Form I half-time near 120 C is about 0.3-1 min (DSC peaks at 1-5 min at 133-146 C; FSC maximum near 120 C), TPU33 at 120 C would take about 2-7 min. That agrees with the minutes-long rheological structuring seen at 110-130 C.
- **NinjaFlex may order higher.** Its high melting point (216 C) points to longer or more ordered hard segments than the 29-33 % BASF grades, so its ordering window could sit higher. A T_max up to about 120-140 C belongs in sensitivity runs.

### Gaps
- Not found:
  - a critical cooling rate specific to 29-33 % HS TPUs (the abstract gives only the series range);
  - non-isothermal crystallization temperatures at 1-100 K/s;
  - any fitted Avrami n or Nakamura K(T) for a soft TPU.

  Baouch et al. (2025) is CC-BY but could not be retrieved by automated fetch. Fernández-d'Arlas et al. (CrystEngComm 2017, isothermal TPU crystallization) was not checked.
- No DSC or FSC cooling-rate data for NinjaFlex or other 85A filaments. NinjaFlex's hard-segment content and its soft-segment type (ester or ether) are not disclosed.

## 4. 3D-printing evidence: how long printed TPU stays soft, tacky or deformable after deposition, and how the as-printed modulus develops over hours to days compared with annealed parts

### Takeaway
I found no study that measured the stiffness of an FFF TPU strand in the seconds to minutes after deposition. Nor did I find one that tracked the modulus of as-printed TPU over hours to days against annealed parts. Indirect evidence fits section 2:
- Heat-activated PU adhesives lose half their tack in 27-80 s, and TPU hot melts have open times of 225 s to more than 315 s.
- Injection-molded soft TPUs are only 26-45 Shore A at release and harden over the first minute. Hardness is final by about 20 h at 23 C.
- Full strength and hot creep resistance need annealing.
- Printed Ultrafuse 85A sits in between, with 52 % compression set at 70 C.

### Cited Findings
- **Tack and open time** [sibling note; original sources in `tpu_green_strength_and_tack.md`]:
  - Dispercoll U 53 lost half its probe tack in about 27 s and U 54 in about 80 s, after IR activation to about 55 C ([Adhesives & Sealants Industry](https://www.adhesivesmag.com/articles/86054-tack-measurement-of-heat-activated-polyurethane-adhesives)).
  - Open time by ASTM D4497 is 225 s for Lubrizol Pearlstick 5712 ([TDS](https://www.lubrizol.com/-/media/Lubrizol/Engineered-Polymers/Documents/Engineered-Polymer-TDS/Pearlstick-5712.pdf)) and more than 315 s for Pearlstick 5713 ([TDS](https://www.lubrizol.com:443/-/media/Lubrizol/Engineered-Polymers/Documents/Engineered-Polymer-TDS/Pearlstick-5713.pdf)).
- **Printed 85A filament** [vendor]: Ultrafuse TPU 85A, printed specimens, compression set 26 % (23 C / 72 h) and 52 % (70 C / 24 h); Young's modulus 20-27 MPa. — [Ultrafuse TDS](https://move.forward-am.com/hubfs/AES%20Documentation/Flexible%20Filaments/TPU%2085A/TDS/Ultrafuse_TPU_85A_TDS_EN_v2.5.pdf)
- **Injection molding, as a stand-in for "as-processed" TPU**:
  - Demold hardness: 26-45 Shore A, rising up to +16 points within 60 s ([US6790916B2](https://patents.google.com/patent/US6790916B2/en)).
  - Elastollan stored at 23 C after molding: hardness already final at 20 h; tensile strength +12 % from 20 h to 35 d; annealing needed to bring compression set at 70 C from 82-84 % to 34 % ([BASF Processing Recommendations](https://download.basf.com/p1/8a8081c57fd4b609017fd648bf3150e4/en/Elastollan%3Csup%3E%C2%AE%3Csup%3E_-_Thermoplastic_Polyurethane_Elastomers_%28TPU%29_-_Processing_Recommendations_Brochure_English.pdf)) [vendor] [figure].
- **NinjaFlex datasheet** tensile data come from printed specimens (TAZ5, 0.75 mm nozzle, extrusion multiplier 1.05). No conditioning or annealing step is stated. — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)
- **Printed Filaflex 70A at room temperature, stress relaxation** [measured]. — [Bruère et al., Prog. Addit. Manuf. 8 (2023) 693](https://doi.org/10.1007/s40964-023-00418-7)
  - Half of the total relaxation occurred at 92 s and 52 s for two infill configurations (C3 and C4), "the rapidity of the relaxation within the first minutes".
  - The fitted models put equilibrium about 2 days (C4) to more than 6 days (C3) away.
  - The paper does not state the time between printing and testing.
  - Even a printed soft TPU that is not freshly made relaxes noticeably on a 10-100 s scale.

### Inferences
- **Hot strands.** A freshly printed strand above about 120 C is a phase-mixed viscoelastic liquid and cannot build a hard-domain network within seconds (sections 2-3). Its stiffness in the first 10 s comes only from melt relaxation. The observer's report that loops stay floppy fits strands that stay above about 120-150 C for several seconds, for example loops lying on warm loops.
- **Strands on a 40-60 C bed** should within seconds be a soft rubber (G of about 0.3-0.7 MPa, as at demolding), not floppy. They would harden noticeably over the first minute and mostly over hours. Their modulus at 60-100 C and their creep resistance stay below those of annealed material unless later passes reheat and anneal them.

### Gaps
- No direct measurement exists of strand modulus, sag or tack against time after deposition for FFF TPU.
- No study was found comparing the modulus of as-printed and annealed TPU over hours to days. A search for annealing of FFF TPU returned only PLA, PA12 and ULTEM studies.
- The relevance of the demold-hardness and adhesive open-time data to a 0.5 mm strand is by analogy only.

## 5. Recommendation: which form the model's stiffening should take over the first ~10 s, and plausible parameter values with uncertainty

### Takeaway
Keep melt relaxation as the only stiffening mechanism for the first ~10 s. The literature supports a solid fraction of about 0 (no hard-domain ordering) above about 110 C for tens of seconds to minutes, which the model already gives. Three refinements are worth making:
- Move the ordering window to lower temperature, with a steep high-temperature flank.
- Make G_solid fall with temperature.
- Keep the quenched baseline as it is; it is not too stiff at 25-60 C.

If the simulated thread is too stiff at 120-200 C, the cooled-state literature points to the melt term, not the solid fraction. Two suspects are the Arrhenius extrapolation below 190 C and a transient drop in molar mass after 220-235 C, which can make the melt 3.5-5x less viscous for minutes.

### Cited Findings
- Fully amorphous TPUs form above 100-1000 K/min. Soft (<50 wt % HS) TPUs form only Form I. — [Baouch et al. 2025](https://doi.org/10.1016/j.polymer.2025.128477) [abstract]
- Quenched TPUs are a homogeneous mixed phase with a single Tg. — [Balko et al. 2017](https://doi.org/10.1021/acs.macromol.7b00871) [abstract]
- Low-HS TPU33 crystallizes about 7x slower than TPU80 at 120 C. Its rate rises monotonically with falling temperature in DSC. It is mobility-limited near about 30 C. — [Macromolecules 2026, via PubMed Central](https://doi.org/10.1021/acs.macromol.5c02761)
- At 20 K/min, 30 % HSC TPUs re-form hard domains only at 145 C. — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
- Desmopan 3485A structures during pre-cooling at 90-100 C, after minutes of induction at 110-130 C, and over hours at 160 C. — [sibling note; doi:10.1002/pen.24101](https://doi.org/10.1002/pen.24101)
- Demold hardness of 26-45 Shore A (E about 1-2 MPa [derived]), rising within 60 s. — [US6790916B2](https://patents.google.com/patent/US6790916B2/en)
- Annealed 85A G'(T): about 13 MPa at 50 C, 8-9 MPa at 100 C, about 3 MPa at 130 C. — [BASF Elastollan Material Properties](https://basf.com/dam/jcr:b36f0d83-b60b-35d8-8dab-35f7f0795b37/basf/www/kr/documents/ko/product/Elastollan_Material%20Properties.pdf) [figure]
- The as-processed network is labile at 70 C (compression set 82-84 % against 34 % annealed). — [BASF Processing Recommendations](https://download.basf.com/p1/8a8081c57fd4b609017fd648bf3150e4/en/Elastollan%3Csup%3E%C2%AE%3Csup%3E_-_Thermoplastic_Polyurethane_Elastomers_%28TPU%29_-_Processing_Recommendations_Brochure_English.pdf) [figure]
- Molar mass recovery after a temperature drop raised viscosity 3.5x (5.2x expected from Mw). — [sibling note; doi:10.1002/polb.22251](https://doi.org/10.1002/polb.22251)

### Inferences
**1. Form of the stiffening over 0-10 s.**
- Use pure melt relaxation (Prony series with a temperature shift).
- Keep chi of about 0 at landing and above about 110 C. This applies on the bed as well: by the parameters below, chi stays below about 0.01 for 10 s.
- Do not add an extra solid-like term in this window.
- A "lower rubbery modulus" is not needed for the quenched baseline. At 25-40 C the real quenched state (G about 0.3-0.7 MPa) is, if anything, 1.3-2.7x stiffer than the model's Prony sum (0.26 MPa).

**2. Solid-fraction (ordering) term, for 10 s to minutes and later layers.** Values are central estimates; the ranges are plausible bands. All are low-confidence inferences unless noted.

| Parameter | Current | Recommended | Plausible range | Basis |
|---|---|---|---|---|
| T_max | 145 C | about 90-100 C | 60-140 C (upper end only if NinjaFlex orders like higher-HS grades) | Desmopan structured at 90-100 C during pre-cooling; TPU33 rate monotonic in DSC; FSC mobility limit near 30 C |
| K_max | 0.01 1/s | 0.01 1/s (t_half ≈ 83 s at n = 2) | 0.002-0.05 1/s (t_half 15 s to 7 min) | minutes-scale structuring at 90-130 C; TPU33 7x slower than TPU80 |
| Window shape | symmetric, D = 40 K | asymmetric: about 25 K half-width above T_max (roughly one decade slower per 25-30 K), about 40-50 K below | high side 20-35 K | 110-130 C takes minutes, 160 C takes hours; slow ordering continues at 25 C |
| Avrami n | 2 | 2 [assumed] | 1.5-3 | no TPU fit found |
| G_solid(25 C) | 4 MPa | 4 MPa for NinjaFlex | 4-8 MPa | NinjaFlex 12 MPa tensile; Elastollan 85A 13-15 MPa torsion |
| G_solid(T) | constant | 4 MPa × f(T): f = 1 (25 C), 0.8 (60 C), 0.6 (100 C), 0.2-0.3 (130 C), 0 (≥ 150-170 C) | ±30 % | shape of 1185A torsion curve; hard domains dissolve by 185 C at 30 % HSC |
| Relaxation slow-down exp(12 chi) | as is | keep | | no data; note the as-processed network creeps at 70 C, so a finite relaxation time for the solid mode is defensible |

With the current symmetric window, the derived half-time at 145 C (83 s) is probably too fast for a 30 % HS TPU at that temperature. It does no harm over a 3 s run.

**3. Melt term, the likeliest place where early stiffening is overestimated.** The model's stiffness comes from its own placeholder card (Prony moduli 2e5, 5e4, 1e4 and 2e3 Pa at 1e-3 to 1 s, 210 C reference) and the shift [derived]:

| Temperature | Arrhenius shift a_T | G(t = 1 s) | eta_0 |
|---|---|---|---|
| 200 C | 2.1 | 1.3e3 Pa | 7.6e3 Pa s |
| 180 C | 9.6 | 5.3e3 Pa | 3.5e4 Pa s |
| 150 C | 126 | 3.4e4 Pa | 4.7e5 Pa s |
| 120 C | 2.5e3 | 1.9e5 Pa | 9.1e6 Pa s |

Sensitivity of G(1 s) [derived]:

| Temperature | Ea = 137 kJ/mol | Ea = 100 kJ/mol | 137 kJ/mol with all tau × 0.25 |
|---|---|---|---|
| 180 C | 5.3e3 Pa | 3.1e3 Pa | 1.5e3 Pa |
| 150 C | 3.4e4 Pa | 1.2e4 Pa | 1.1e4 Pa |
| 120 C | 1.9e5 Pa | 5.4e4 Pa | 9.4e4 Pa |

- Universal WLF constants with an assumed mixed-phase Tg of 0 C give apparent activation energies of only about 66-90 kJ/mol at 120-180 C [derived, assumption-laden]. With Tg = 30 C they give about 87-133 kJ/mol. The 137 kJ/mol extrapolation from 190-230 C down to 120-180 C is therefore unverified and may be too steep.
- The molar-mass effect suggests a transient multiplier m(t) on all relaxation times as a sensitivity test, recovering toward 1 over about 1e2-1e3 s [assumed]. Use 0.2-0.3 right after deposition, from the 3.5x measured and 5.2x expected viscosity recovery. The recovery time is a guess; the sibling note says only "first part of a time sweep".
- Either change reduces G(1 s) at 150-180 C by about 2-4x. The literature cannot settle which applies.

**4. What would settle it.** One fast-quench rheometer test on NinjaFlex:
- load at 220-230 C;
- cool as fast as possible to 120, 150 and 180 C;
- start creep or a single-frequency sweep immediately;
- also run a time sweep at 90-130 C for the ordering kinetics.

This would give G(t, T) of the phase-mixed melt in the first minute and decide between the shift and the m(t) options.

### Gaps
- Every recommended ordering-kinetics value (T_max, K_max, window, n) is inferred from qualitative or neighbouring-grade data. None is a fit to a soft TPU under fast cooling.
- No data were found for the modulus or viscosity of a phase-mixed TPU melt at 120-180 C within seconds of a quench. Choosing between the Arrhenius shift, a WLF-like shift and a transient molar-mass multiplier therefore needs measurement.
- NinjaFlex's composition (hard-segment content, ester or ether) is undisclosed, and its 216 C melting point suggests it may order faster and at higher temperature than the BASF 29-33 % HS reference TPUs.
