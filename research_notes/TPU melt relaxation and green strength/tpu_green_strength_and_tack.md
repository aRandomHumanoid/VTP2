# TPU hot-melt green strength, open time, hot tack and failure mode (interfacial vs cohesive) as functions of temperature, contact time and pull rate

Scope note: this note collects hot-melt adhesive and lamination data relevant to a freshly laid TPU thread (about 0.5 mm, about 200-210 C at landing, 60 C PEI or glass bed, cooling toward 150 C in about 0.1-1 s). The thermodynamic work of adhesion and effusivity contact temperatures are covered elsewhere and are not repeated here. Tags: **[vendor]** is manufacturer data. **[snippet]** means only a search-engine excerpt was available (the primary PDF returned HTTP 403 or was not opened). **[derived]** is my own arithmetic from cited numbers. **[sibling note]** points to an existing note in this repo.

## 1. Green strength and hot tack of TPU hot-melt adhesives and films: strength vs time and temperature, open and set time, and how fast strength builds as TPU recrystallizes

### Takeaway
Industrial TPU and PU hot melts build their green strength by recrystallization. That happens over **tens of seconds to minutes** once the material has cooled below a grade-specific "activation" window: about 50-80 C for crystalline-polyester-soft-segment Desmomelt/Dispercoll grades, and 105-175 C for TPU lamination films. At the 150-210 C a fresh thread sees in its first 0.1-1 s, no TPU grade found has developed any green strength. The material is a tacky viscoelastic liquid, and its open time or tack half-life (27 s to more than 300 s) is one to three orders of magnitude longer than the lift-off window.

### Cited Findings
**Covestro Desmomelt (TPU hot-melt and solvent-adhesive base resins, crystalline polyester soft segment) [vendor] [snippet]**
- The Desmomelt U range is grouped by crystallization speed:

  | Class | Activation temperature | Application temperature |
  |---|---|---|
  | Fast | 55-65 C | 200-260 C |
  | Medium | 60-70 C | 250-280 C |
  | Slow | 60-80 C | 270-290 C |

  The datasheet says open time "can be designed as needed" and gives no number. — [Covestro Desmomelt U datasheet](https://solutions.covestro.com/-/media/covestro/solution-center/brands/downloads/imported/1626423988.pdf)
- Grade descriptions:
  - Desmomelt 530: "high rate of crystallization", minimum activation temperature about 55 C, and a crystallization value of "about 30". The unit is ambiguous in the scraped table and is probably minutes. — [Covestro Desmomelt 530](https://solutions.covestro.com/en/products/desmomelt/desmomelt-530_05318297-19999170)
  - Desmomelt 540/3: "very high rate of crystallization", minimum activation about 60 C. — [Covestro Desmomelt 5403](https://solutions.covestro.com/en/products/desmomelt/desmomelt-5403_05677580-19476686)

**Covestro Dispercoll U (heat-activated crystalline polyester-PU dispersions, the same soft-segment chemistry as Desmocoll/Desmomelt) — measured probe tack [vendor-authored trade article]**
- Test method:
  - Instrument and probe: TA.XT Plus texture analyser with a 5 mm flat stainless-steel probe.
  - Contact: 100 g load, 1 s contact. That is about 50 kPa nominal contact pressure **[derived]**.
  - Withdrawal: 0.2 mm/s.
  - Film: 20 mil wet film on glass, equilibrated 5 min at each temperature.
  - Outputs: tack = peak force; work of adhesion = area under the curve.
- Tack vs temperature for Dispercoll U 54 (DSC melting 48 C):
  - Essentially no tack at 45 C.
  - Measurable tack from about 50 C, peaking at about 60 C. Work of adhesion also peaks at about 60 C.
  - Tack falls above 70 C, which the article attributes to falling cohesive strength.
- Open-time behaviour: films were IR flash-activated to about 55 C surface temperature and tested repeatedly over 4 min at 100 g / 1 s.
  - Dispercoll U 53 lost **50 % of its tack in about 27 s**.
  - Dispercoll U 54 lost 50 % in **about 80 s**.
  - Numeric tack forces appear only in figures.
- Source: [Adhesives & Sealants Industry, "Tack measurement of heat-activated polyurethane adhesives"](https://www.adhesivesmag.com/articles/86054-tack-measurement-of-heat-activated-polyurethane-adhesives)
- Other grades (qualitative): Dispercoll U 56 (lower MW) shows a rapid tack rise at about 50 C. KA 8713 has only moderate tack even hot and needs higher activation temperature and pressure. KA 8758 is amorphous and tacky at room temperature. — [same source](https://www.adhesivesmag.com/articles/86054-tack-measurement-of-heat-activated-polyurethane-adhesives)

**Lubrizol Pearlbond / Pearlstick (TPU for hot melts and solvent adhesives) [vendor] [snippet]**
- Open time measured by ASTM D4497-94: Pearlstick 5712 is **225 s**; Pearlstick 5713 is **>315 s**. The TDS PDFs returned 403, so the application temperature and substrate for the test were not seen. — [Pearlstick 5712 TDS](https://www.lubrizol.com/-/media/Lubrizol/Engineered-Polymers/Documents/Engineered-Polymer-TDS/Pearlstick-5712.pdf); [Pearlstick 5713 TDS](https://www.lubrizol.com:443/-/media/Lubrizol/Engineered-Polymers/Documents/Engineered-Polymer-TDS/Pearlstick-5713.pdf)
- Qualitative crystallization ratings: Pearlbond 1160L is "very fast". Pearlbond ECO 590 HMS is a "fast crystallization rate", "fast setting" grade. No set times in seconds were published in the accessible excerpts. — [Pearlbond 1160L solution sheet](https://www.lubrizol.com:443/-/media/Lubrizol/Engineered-Polymers/Documents/EP-Literature/Pearlbond-1160L-for-Adhesive-Films-Solution-Data-Sheet.pdf); [Pearlbond ECO 590HMS TDS](https://lubrizol.com/-/media/Lubrizol/Engineered-Polymers/Documents/Engineered-Polymer-TDS/Pearlbond-ECO-590HMS_TDS.pdf)
- Effect of crystalline TPU additives on reactive PU hot melts: high-crystallization TPU grades "slightly decreased" open and setting times, more so for lower-MW (higher-MFI) grades. They raise green strength. — [Adhesives Mag, "Advances in reactive hot melt technology with TPUs"](https://www.adhesivesmag.com/articles/97467-advances-in-reactive-hot-melt-technology-with-thermoplastic-polyurethanes) [snippet]

**TPU hot-melt lamination films (Covestro Platilon) [vendor] [snippet]**
- Activation temperatures by grade:

  | Grade | Activation temperature |
  |---|---|
  | H5 | about 105-120 C (polyester and cotton fabrics) |
  | HU2105C | 105-145 C |
  | U2100 | 140-160 C |
  | U2102 | 150-175 C |

- Bonded products are described as ready for further processing "within seconds", and the adhesive "cools and solidifies in seconds". No strength-vs-time numbers were given. — [Covestro Platilon/Bayfol hot-melt adhesive films brochure](https://solutions.covestro.com/-/media/covestro/solution-center/brochures/pdf/platilon_bayfol-hot-melt-adhesive-films-brochure.pdf); [Covestro, "TPU film for efficient textile bonding"](https://solutions.covestro.com/en/highlights/articles/stories/2021/tpu-film-for-efficient-textile-bonding)

**Mechanism and kinetics**
- Green strength of PU adhesives tracks the molecular weight and crystallization of the soft segment. Rosin raises green strength but weakens crystallization. — [Enhanced green strength in a polycarbonate-polyol reactive PU hot melt (PMC11644545)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11644545/) [snippet]
- A polyester TPU adhesive on PVC gave T-peel 3.23 N/mm, or 3.32 N/mm with polycarbodiimide. This is a final strength, not green. — [Bockorny et al., Revista Matéria](https://revistas.ufrj.br/index.php/rm/article/view/25947/13980) [snippet]
- PU reactive hot melts (MDI plus crystalline polyester polyols, processed at about 120 C) "develop initial strength in a matter of minutes through recrystallization". — [Engels et al., Angew. Chem. 2013, via sibling note](https://doi.org/10.1002/anie.201302766)
- **Hard-segment crystallization timescale.** Baouch et al. 2026 studied MDI/BDO hard segments with a PTMO-1000 soft segment.
  - TPU80 (80 wt % HS): crystallization at 133-146 C "begins within approximately 1-5 min".
  - TPU29 and TPU33 (29.6 and 33.2 wt % HS): rate increases monotonically as temperature falls (Form I only).
  - At 120 C, TPU33 develops Form I about **7x slower** than TPU80.
  - Form II (melting about 30 K higher) forms only at low supercooling or slow cooling. It does not form at all below 50 wt % HS.
  - Source: [Baouch et al., "Polymorphic self-poisoning in the isothermal crystallization of TPUs", Macromolecules 2026 (PMC12854736)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12854736/)

### Inferences
- **Hard segments do not order within the printing window.** Even an 80 wt % HS model TPU needs about 1-5 min at 133-146 C to start crystallizing. Low-HS TPU is about 7x slower still at 120 C. A Shore-95A filament TPU, which is lower in HS than TPU80, will therefore not form hard-segment crystals at 150-210 C during the 0.1-1 s window. Phase-mixed or supercooled melt is the right state for the simulator. **[derived from Baouch timescales; filament HS content not sourced here]**
- **Every measured "set" timescale is far longer than the window.** Tack half-life (27-80 s), open time (225 to >315 s) and initial-strength build ("minutes") are all 10-1000x longer than 0.1-1 s. In hot-melt terms, the thread is pulled during its open time, before any green strength has formed. **[derived]**
- **The bed sits inside the tackiest band of crystalline-polyester grades, not inside a TPU-filament band.** Peak tack at about 60 C coincides with soft-segment melting at about 48 C for crystalline-polyester grades. Filament TPUs (polyether or amorphous-polyester soft segments) generally lack that soft-segment melting. Their behaviour at 60 C is rubbery, not liquid-like. **[inference; filament soft-segment chemistry is not sourced here]**

### Gaps
- No published curve of TPU hot-melt bond strength vs time at sub-second to 10 s resolution at elevated temperature was found. Industry reports open time and set time, not hot-tack curves.
- Desmomelt and Pearlbond full TDS PDFs returned HTTP 403, so the open-time test conditions are unknown: ASTM D4497 application temperature, substrate and bead size.
- The Desmomelt 530 "crystallization about 30" figure is ambiguous (unit not legible in the scrape).
- No hot-tack (ASTM F1921-style) data for TPU films were found. Every hot-tack hit was for polyolefin sealant films.
- The Martín-Martínez immediate T-peel numbers were not obtained. A search-engine summary attributed a finding to Arán-Aís, Torró-Palau, Orgilés-Barceló and Martín-Martínez (J. Adhes. Sci. Technol., 2000): rosin slowed TPU crystallization and improved *immediate* T-peel strength of PVC and leather joints. It could not be tied to a verified URL, and the University of Alicante repository PDF in the results returned no text. It should be treated as unverified.

## 2. Peel and lap-shear strength of TPU (and PU hot melts) bonded to glass, metals, polyimide, PEI or other rigid substrates, hot and after cooling; failure modes and the temperature or rate at which the mode changes

### Takeaway
I found no measured hot peel of TPU from glass, PI or PEI at the test temperature. Hot-melt practice is consistent on the failure mode, though:
- **Molten** hot melts separate **cohesively**, leaving stringy residue on both faces, and the separation force is small.
- Near the solidification temperature, failure becomes adhesive after some deformation.
- **Cooled** TPU bonds to glass and PEI are very strong. TPU to glass is described as "extremely high", and TPU can damage smooth PEI and glass on removal.

The measured magnitudes of fully developed TPU bonds (0.02-1.2 N/mm for TPU PSAs on aluminium; 3-13 N/mm for TPU hot melts on PVC and fabric) are 100-1000x the melt-state tack energies in Section 3.

### Cited Findings
**Failure mode of molten vs set hot melts**
- When a reactive hot melt is still molten, the bond separates by **cohesive failure, leaving a stringy residue** on the separated surfaces. Once cured, it cannot be separated by heat. — [US 10800956, "Debondable reactive hot melt adhesives"](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/10800956) [snippet]
- Separating a conventional (thermoplastic) hot-melt bond requires heating it above the adhesive's melting temperature. — [US 10590310, electrical debonding of PU hot melts](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/10590310) [snippet]
- A fugitive (crystallizing) hot melt showed "decaying bond strength" attributed to a transition of failure mode **from adhesive to cohesive** as it crystallized on cooling. This is the opposite direction to the melt case and is specific to that formulation. — [US 8753467, fastener with fugitive adhesive](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/8753467) [snippet]
- Melt-on-solid probe tack (sibling note; not TPU, Tg = 73 C polymer, 1-5 s contact):
  - Well above the solidification temperature (130 C), failure was cohesive and the probe left trailing a melt filament.
  - Near it (110 C), failure was "adhesive after some deformation".
  - Below it (≤ 90 C), there was no adhesion.
  - Source: [Treffer & Khinast, Polym. Eng. Sci. 2016/2017](https://doi.org/10.1002/pen.24483)

**TPU on glass**
- TPU encapsulant shows "extremely high adhesion to glass even at lamination temperatures as low as 110 C". The compressive shear test can show cohesive failure if the encapsulant is too soft. — [Fraunhofer ISE, 38th EU PVSEC 2021 (Oez et al.)](https://www.ise.fraunhofer.de/content/dam/ise/de/documents/publications/conference-paper/38th-eupvsec-2021/Oez_4AV15.pdf) [snippet]
- **Contradiction:** for TPU films in lightweight laminated glass, "poor adhesion" limits application, and silane treatment raised tensile shear bond strength by about 28 %. — [Glass Struct. Eng. / Springer s40940-024-00274-z](https://link.springer.com/article/10.1007/s40940-024-00274-z) [snippet]
  - The discrepancy is probably grade-dependent: PV TPU encapsulants are adhesion-promoted. This is not verified.
- Steady-state debonding of laminated glass is bounded by competition between **adhesive crack propagation and cohesive failure in the interlayer**. — [Glass Struct. Eng., s40940-020-00136-4](https://dx.doi.org/10.1007/s40940-020-00136-4) [snippet]
- Raising the test temperature during 90/180 deg peel "significantly reduces adhesion" of glass/encapsulant laminates. This is for PV encapsulants, not TPU specifically. — [NREL, "Adhesion of PV encapsulants" (fy06osti/39732)](https://www.nrel.gov/docs/fy06osti/39732.pdf) [snippet]

**TPU on metal at room temperature (TPU pressure-sensitive adhesives, MDI/BDO with PPG and PTMEG soft segments)**
- 180 deg peel from aluminium 5754 at 25 C and 152 mm/min ranged from **0.21 to 12.03 N/cm** (0.02-1.2 N/mm) across formulations.
- Failure was **cohesive** for the softer formulations. It switched to **adhesive (interfacial)** for the stiffest, most PTMEG-rich formulation, which also had the highest peel (12.03 ± 2.45 N/cm).
- Probe tack (3 mm steel probe, 5 N for 1 s, that is about 0.7 MPa nominal **[derived]**, 10 mm/s) ranged from **148 to 874 kPa**.
- G' = G'' crossover moduli were about 1.2-1.6 x 10^5 Pa, with crossover temperatures of 1-49 C.
- Source: [Frontiers in Mechanical Engineering 2020, 10.3389/fmech.2020.00034](https://frontiersin.org/journals/mechanical-engineering/articles/10.3389/fmech.2020.00034/full)

**TPU hot melts after cooling and full set**
- Polyester/polyether TPU hot-melt blend on fabric: T-peel **12.68 N/mm**. — [He et al., Polym. Eng. Sci. 2026, via sibling note](https://doi.org/10.1002/pen.70412)
- Polyester TPU on PVC: T-peel **3.2-3.3 N/mm**. — [Bockorny et al.](https://revistas.ufrj.br/index.php/rm/article/view/25947/13980) [snippet]

**PU hot melts at elevated test temperature**
- 3M PUR overlap-shear values at 180 F (82 C) are noticeably lower than at 73 F on maple and FRP. Exact figures were not parsed. Glass may need priming for hot or humid service. — [3M Scotch-Weld PUR TDS](https://multimedia.3m.com/mws/media/66989O/thermoset-adhesives-te031-black-te100-black-ts230-black.pdf) [snippet; vendor]
- A polyol blend in a PU adhesive shifted the lap-shear failure on aluminium and PVC from adhesive to cohesive, which the authors attribute to better wetting. — [US 12195576](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/12195576) [snippet]

### Inferences
Simulator-facing synthesis (derived):
- **At 150-210 C during the first 0.1-1 s, the expected mode is cohesive.** The melt necks and strings while the wetted footprint stays on the bed. Every hot-melt source agrees that molten hot melts separate cohesively with strings. Treffer & Khinast see cohesive melt-filament failure well above solidification. TPU wets glass and PEI well (strong adhesion even when laminated at 110 C).
- **Where a cohesive-to-interfacial switch could happen.** The literature puts the switch near the solidification or activation temperature, in the hot-melt sense. For a TPU thread that means only the bed-side skin once it has cooled toward the bed temperature. Even then, TPU at 60 C is a rubber well above its soft-segment Tg, not a glass.
- **What a rubbery TPU skin does to the mode.** Stiffer, more crystalline TPU formulations shifted to interfacial failure at room temperature (Frontiers 2020), but only at the *highest* peel force. So a switch to interfacial failure is not a "weak release" here. In printing, cooled TPU tends to tear PEI or glass rather than release cleanly (Section 4).
- **Order of magnitude of the forces:**

  | State | Bond energy or peel per width | For a 0.5 mm footprint |
  |---|---|---|
  | Hot melt (Section 3) | G about 10-30 J/m² | F = G·b about 5-15 mN |
  | Fully set TPU bond (this section) | 0.02-13 N/mm | 0.01-6 N |

  For comparison, the room-temperature break load of a 0.5 mm TPU thread is about 26 MPa x 0.196 mm² ≈ 5 N (UTS from [sibling note](../Thread%20bed%20adhesion%20and%20deformation/adhesion_mechanisms_and_temperature.md)). A set bond can therefore approach the thread's own strength, while a hot melt bond is roughly 1000x weaker.
- **Hot or set, the interface is unlikely to be the weakest link.** When hot, the melt's flow resistance limits the force. When set, the thread or the bed coating does. This favours modelling bed contact as a non-releasing anchor with a cohesive (melt-rheology) limit while hot, plus a growing interfacial strength that only matters once the thread is rubbery.

### Gaps
- No measurement was found of TPU peeled from glass, PI, PEI or metal *at* 100-200 C test temperature with failure mode reported.
- No rate sweep locating a TPU cohesive-to-adhesive transition was found.
- Contact-time dependence of TPU-glass or TPU-PEI bond strength in the 0.1-10 s range was not found.
- The 3M high-temperature lap-shear numbers and the Fraunhofer TPU/glass peel values were not extracted from the PDFs.

## 3. Probe-tack measurements on hot-melt (and TPU or PU) melts vs temperature, contact time and debonding rate

### Takeaway
Measured melt-state probe tack of commercial hot melts gives **peak stress about 0.2-0.3 MPa and debonding work about 9-29 J/m²** at about 0.3 mm/s pull and 60 s contact (PBT copolyesters at 140-180 C). Debonding work **falls** as temperature rises above Tm+10 C, because the fibril plateau weakens. Failure proceeds by cavitation, then fibrillation, then either cohesive fibril rupture or fibril detachment. Crystalline-polyester PU tack exists only within a narrow window just above soft-segment melting, peaking about 12 C above Tm. Temperature and rate act in opposite directions.

### Cited Findings
**Misiak et al., Int. J. Polym. Anal. Charact. 30(6):691-710 (2025)**
- Materials: three commercial PBT-copolyester hot melts, EMS Griltex 2132, 1765 and 1839, with Tm 125, 144 and 138-148 C. Melt viscosity at 160 C/2.16 kg was 290, 80 and 60 Pa·s (TDS).
- Method:
  - ARES rheometer, 8 mm plates, 500 µm layer melted at Tm + 10 C.
  - Compressed at 0.1 mm/s to h0 = **50 µm**, **60 s contact**.
  - Debonded at **0.314 mm/s**, a nominal strain rate of about **6.3 s^-1** [derived from their Eq. 3: V/h0].
- Results (Table 6):

  | Material | Test temperature | E (kPa) | σmax (kPa) | W_deb (J/m²) |
  |---|---|---|---|---|
  | COPE_A | 140 C | 166.8 | 300.1 | **29.1** |
  | COPE_A | 180 C | 261.3 | 322.9 | **19.1** |
  | COPE_B | 160 C | 143.7 | 252.1 | 27.1 |
  | COPE_B | 180 C | 252.4 | 291.4 | 16.2 |
  | COPE_C | 160 C | 137.7 | 204.8 | 19.2 |
  | COPE_C | 180 C | 333.6 | 256.6 | 9.2 |

- Mechanism:
  - Debonding = (1) cavity formation at the interface or in the bulk, (2) fibril formation and elongation (stress plateau), (3) detachment "either by cohesive or adhesive failure of the fibrils from the probe surface".
  - Higher Mw gives more fibrillation and higher W_deb. Low Mw favours quick cavity coalescence and W near zero.
  - At 180 C the fibrillation plateau is much less pronounced. 180 C is described as "outside the optimal window" for these adhesives.
  - σmax rose with temperature despite the lower modulus. The authors attribute this to fewer interfacial defects (trapped air) giving better contact, so time-temperature superposition fails for σmax.
- Tack criteria and rheology:
  - Dahlquist criterion: tack requires shear modulus below about 10^5 Pa at 1 s, quoted as |G'| < 3.3 x 10^5 Pa. All three melts satisfy it, being predominantly viscous (G' < G'').
  - Complex viscosity at 140-180 C was about 10-1000 Pa·s (Figure 7).
  - COPE_A did not crystallize on cooling at 1-20 C/min. COPE_B and COPE_C crystallized at Tc = 120-85 C, falling as the cooling rate rose from 1 to 20 C/min.
- Source: [Misiak et al. 2025, doi 10.1080/1023666X.2025.2501584 (repository PDF)](https://www.ippt.pan.pl/repository/open/o10407.pdf)

**Crystalline polyester PU (Dispercoll U 54)**
- Tack window: none at 45 C, onset about 50 C, peak about 60 C, falling above 70 C (5 mm steel probe, 1 s contact, 0.2 mm/s).
- Tack half-life after activation to 55 C: 27-80 s.
- Source: [Adhesives Mag](https://www.adhesivesmag.com/articles/86054-tack-measurement-of-heat-activated-polyurethane-adhesives)

**TPU PSAs at 25 C**
- 148-874 kPa probe tack (3 mm probe, 5 N for 1 s, 10 mm/s). Tack peaks at intermediate NCO/OH (1.10) and falls for both softer and harder formulations.
- Source: [Frontiers 2020](https://frontiersin.org/journals/mechanical-engineering/articles/10.3389/fmech.2020.00034/full)

**General viscoelastic tack (model acrylics)**
- Temperature and debonding rate have **opposite** effects on adhesion energy and peak stress.
- The fracture type changed from **cohesive to adhesive** when a small amount of acrylic acid was added, that is, when the material became more elastic and more cohesive.
- Source: [Probe tack of model acrylic adhesives, APS March Meeting 1998 abstract](https://ui.adsabs.harvard.edu/abs/1998APS..MAR.C1305L/abstract)
- A combinatorial probe-tack method on transparent substrates lets the debonding mechanism be imaged as a function of temperature. — [NIST, combinatorial probe tack](https://www.nist.gov/publications/evaluation-temperature-dependent-adhesive-performance-combinatorial-probe-tack)

### Inferences
- **The cohesive-vs-interfacial switch is a matter of the melt's elasticity.** Melts that are predominantly viscous (G' < G'', far below the Dahlquist 3 x 10^5 Pa) fibrillate and fail in the fibrils, which is cohesive failure. More elastic or more cohesive materials fail at the interface. TPU at 200 C is a viscous melt; TPU at 60 C is a rubber with modulus far above Dahlquist (E about 12 MPa, [sibling note](../Thread%20bed%20adhesion%20and%20deformation/adhesion_mechanisms_and_temperature.md)). A hot thread should therefore fail cohesively and string. A cold, rubbery TPU skin would not re-tack if it were separated and re-pressed. **[derived]**
- **The best melt-state analogue is about 10-30 J/m² of debonding energy and about 0.2-0.3 MPa peak stress,** taken from the copolyester data at about 6 s^-1 and 60 s contact.
  - A landing thread has only about 0.1-1 s of contact, which argues for lower values: incomplete wetting and more trapped air.
  - A 0.5 mm thread pulled at mm/s to tens of mm/s through a contact layer of order 0.1 mm gives strain rates of order 10-100 s^-1 [derived], which argues for higher values, since tack rises with rate in a viscous melt.
- **Temperature trend.** In this melt regime W_deb *decreases* with temperature (19-29 J/m² at Tm+10 vs 9-19 J/m² at 180 C). As the thread cools from 210 toward 150 C, melt-state tack energy should rise modestly, roughly 1.5-2x. Hard-segment crystallization itself is not involved on this timescale (Section 1). **[derived]**

### Gaps
- No probe-tack data on a TPU melt (Elastollan, Estane, Desmopan, filament grades) at 150-220 C were found.
- No contact-time sweep (0.1-60 s) on a hot melt was found. The copolyester study used only 60 s and the Dispercoll study only 1 s.
- No debonding-rate sweep on a PU or TPU melt was found.

## 4. Evidence from 3D printing: TPU stringing, first-layer adhesion of TPU on PEI and glass, removal and peel from beds, nozzle-drag or lift-off observations, and when hot TPU releases

### Takeaway
The practitioner consensus is that **TPU sticks too well**, not too poorly:
- Smooth PEI can be damaged on removal unless glue stick is used as a separator.
- Glass can be chipped.
- Grip is strongest at moderate bed temperatures (40-50 C on textured PEI).

Sources disagree on whether TPU releases more easily hot or cold. **No measured TPU peel or removal force from a print bed was found**, and no quantitative lift-off or nozzle-drag measurement either. Stringing is treated as an ooze problem (moisture, temperature, retraction), and its persistence implies the melt stretches rather than snapping off.

### Cited Findings
**Smooth PEI**
- Prusa's TPU 95A guide does not recommend smooth PEI. If it is used, apply glue stick as a separator, "otherwise removing the print can damage the sheet". — [Prusa, Prusament TPU 95A material guide](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4) [vendor]

**Textured PEI and release temperature**
- Polymaker:
  - TPU's rubbery nature makes it grip textured PEI hardest at bed temperatures around **40-50 C**, so a release agent is advised.
  - General fix for over-adhesion: lower the bed 5-10 C and let it cool **below 40 C** before removal.
  - Source: [Polymaker wiki, print sticking too well](https://wiki.polymaker.com/printing-tips/common-printing-issues/print-sticking-too-well-to-build-plate) [vendor]
- MatterHackers: TPU, TPE and PETG "can peel off more easily while the plate is still hot". — [MatterHackers LayerLock PEI plate](https://www.matterhackers.com/store/l/layerlock-powder-coated-pei-build-plate-steel-sheet/sk/M9ZVX2M5) [vendor]
  - **Contradicted** by the 3DPrintForge knowledge base, which says TPU "releases well once the bed cools" and recommends flexing a cold plate, with a 30-45 C bed. — [3DPrintForge KB, textured PEI](https://skynett81.github.io/3dprintforge/en/kb/build-plates/textured-pei) [community]
- Snapmaker: for over-adhered TPU, apply alcohol around the contact area and do not pry. — [Snapmaker textured PEI plate](https://eu.snapmaker.com/products/pei-steel-plate-textured-for-snapmaker-u1) [vendor]

**Glass and PEI, vendor practitioner guides**
- PEI bonds TPU "exceptionally well — often too well", so glue stick or a release agent is standard. Glass can bond TPU strongly enough "to pull up shards" of the surface, so it is typically run at 50-60 C with a barrier layer. — [Incure, TPU/TPE bed adhesion](https://incurelab.com/wp/improving-tpu-tpe-bed-adhesion-for-prototypes-and-production) [vendor; not measured]
- Glass is disputed:
  - Wevolver recommends adhesive-coated glass and lists PEI and BuildTak as surfaces to avoid. — [Wevolver, TPU print settings](https://www.wevolver.com/article/tpu-print-settings)
  - MatterHackers calls glass with PVA glue stick reliable. — [MatterHackers TPU guide](https://www.matterhackers.com/about/printing-with-tpu-and-flexible-filaments-a-modern-and-practical-guide)
  - WCU CET makerspace says not to print TPU on glass. — [WCU CET makerspace](https://cetmakerspace.wcu.edu/?p=264)

**Bed temperatures**
- Recommended TPU bed temperatures span about 30-60 C across sources; textured PEI often works at about 35 C. — [All3DP TPU temperatures](https://all3dp.com/2/best-tpu-print-temperature-bed-filament/); [MatterHackers Bambu TPU guide](https://www.matterhackers.com/about/how-to-print-tpu-and-flexible-filament-on-your-bambu-3d-printer)
- Flashforge: no glue needed for TPU on its textured PEI. — [Flashforge AD5X build plate](https://wiki.flashforge.com/en/ad5x/manual/printing_on_the_build_plate) [vendor]

**Stringing**
- Remedies: dry the filament, lower nozzle temperature in about 5 C steps, reduce retraction. — [Prusa, stringing and oozing](https://help.prusa3d.com/article/stringing-oozing_2057); [Prusa TPU 95A guide](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4) [vendor]

**Rigid-filament analogue (sibling note)**
- Snapp et al. 2021 (PLA, lateral push-off, glass vs PI):
  - Adhesion peaks with the bed near Tg (60-70 C): about 90 N on PI and 54 N on glass.
  - Glass/PI force ratio 0.27 ± 0.10.
  - PLA on glass releases at < 5 N below 40 C.
  - TPU was not tested.
  - Source: [Snapp et al. 2021 (NSF PAR)](https://par.nsf.gov/servlets/purl/10291472)
- Prior analysis in this repo concluded TPU does not self-release on cooling (low mismatch stress, about 0.1 MPa) and can tear PEI. — [sibling note](../Thread%20bed%20adhesion%20and%20deformation/adhesion_mechanisms_and_temperature.md)

### Inferences
- **Practice agrees with the hot-melt literature.** Sheet damage, glass chipping and the need for glue-stick separators all mean that the TPU-bed interface, once cooled, is stronger than the bed coating or the glass surface. With an interfacial bond that strong, a still-molten thread pulled upward should fail in the melt (stringing or necking) rather than at the bed. **[inference]**
- **The "peels easier hot" advice is about the cooled rubber, not the melt.** It refers to whole printed parts at 35-60 C bed temperature, minutes after printing. Warmer TPU rubber is softer, so the peel arm bends more easily and the viscoelastic dissipation differs. It says nothing about the first second after landing. **[inference]**
- **Stringing points to a ductile, rate-sensitive melt.** TPU strings persistently even with retraction, which means a pulled melt thread draws out into long filaments instead of snapping. That fits cohesive, ductile melt failure. **[inference]**

### Gaps
- No quantitative TPU-on-PEI or TPU-on-glass peel, pull-off or lateral-push measurement (lab or community, such as CNC Kitchen) was found in this search budget.
- No measurement or documented observation of a freshly laid TPU line being lifted by the nozzle or by thread tension (lift-off vs stringing threshold) was found.
- The dependence of TPU bed adhesion on bed temperature (30-60 C) is described only qualitatively and inconsistently: Polymaker says grip is worst at 40-50 C, while others recommend 30-45 C.
