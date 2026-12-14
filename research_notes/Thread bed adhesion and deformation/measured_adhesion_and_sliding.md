# Thread–bed adhesion and sliding: measured numbers for one hot thread, and whether it should be modelled as no-slip

Context for the reader: thread radius R ≈ 0.25 mm. It falls 1.5 mm from the nozzle with no nozzle squash. Extrusion 30 mm/s, melt 210 °C, bed 60 °C. Material TPU (NinjaFlex 85A), with PLA, ABS, PETG and PP as references. The simulator currently uses Coulomb friction μ = 0.5 with only the thread's weight as normal force (≈2.3 mN per metre of thread), and no adhesion. Strand-to-strand welds are covered elsewhere and are not repeated here.

Markers used below: **[measured]** = number reported by the source. **[read from figure]** = read off a published plot, about ±5 N. **[derived]** = my own conversion or estimate, not in the source. **[snippet only]** = seen only in a search-engine abstract or snippet; the full text could not be opened.

---

## Q1. Measured peel, shear and pull-off strengths of printed lines and first layers on beds, vs bed and nozzle temperature, converted to force per unit thread length and to fracture energy

### Takeaway
No peer-reviewed bed-adhesion number for TPU or TPE turned up. For PLA, PETG and PP, shear-off and push-off tests of squashed first layers give 10–350 N per metre of printed line, or 10–130 kPa average shear [derived from measured forces]. Bed temperature near the polymer's Tg (PLA, ABS) and a thinner, more squashed first layer raise these numbers several-fold. For TPU, vendors and users consistently report adhesion to smooth PEI strong enough to tear the PEI coating. All of these numbers are 10²–10⁵ times the thread weight the simulator now uses as its only holding force.

### Cited Findings

**PLA on bare borosilicate glass and on polyimide (Kapton) tape vs bed temperature: Snapp, Gongora & Brown 2021, J. Manuf. Sci. Eng. 143:094502 (DOI 10.1115/1.4050177)**
- Setup **[measured]**:
  - Specimens: hollow PLA cylinders, r = 20 mm, h = 30 mm, with three solid bottom layers, so the footprint is a full disc of about 1257 mm².
  - Print settings: 0.35 mm nozzle at 220 °C; first layer 0.35 mm thick at 30 mm/s; perimeter line width 0.39 mm.
  - Bed: printed at T_p = 60 or 70 °C, then heated or cooled to a removal temperature T_r of 30–100 °C.
  - Loading: a handheld gauge (0.1 N resolution, 5 N minimum) pushed sideways at the top edge of the cylinder. Readings below 5 N were recorded as 0. — [Snapp et al. 2021 (NSF PAR copy)](https://par.nsf.gov/servlets/purl/10291472)
- Results, T_p = 60 °C **[read from figure, Fig. 3]**:

  | T_r (°C) | PI tape (N) | Bare glass (N) |
  |---|---|---|
  | 30 | ≈60 | ≈0 (<5) |
  | 40 | ≈48 | ≈0 (<5) |
  | 50 | ≈57 | ≈17 |
  | 60 | ≈97 | ≈42 |
  | 70 | ≈96 | ≈59 |
  | 80 | ≈43 | ≈13 |
  | 90 | ≈19 | ≈6 |
  | 100 | ≈23 | ≈1 |

  At T_p = 70 °C, adhesion peaked at T_r = 60 °C: about 90 N on PI and about 54 N on glass. — [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)
- Across all 90 geometry specimens, the glass/PI force ratio was 0.27 ± 0.10 **[measured]**, so parts on PI need about 3.5× more force. Adhesion is highest at 60–70 °C, close to PLA's Tg of about 60 °C. Cooling below 40 °C gave no further reduction. — [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)
- Geometry effect at T_r = 80 °C **[read from figure, Fig. 2]**: F_r on PI rose from ≈30 N (r = 16 mm) to ≈50 N (r = 20 mm). Taller cylinders gave lower F_r (≈49 N at h = 15 mm vs ≈32 N at h = 45 mm), which the authors attribute to the longer moment arm. — [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)
- **[derived]** Footprint 1257 mm². Total first-layer line length ≈ 1257 mm² / 0.39 mm ≈ 3.2 m.
  - Peak on PI (≈97 N): ≈77 kPa average shear, ≈30 N/m of line.
  - Peak on glass (≈59 N): ≈47 kPa, ≈18 N/m.
  - Glass at T_r = 80 °C (≈12 N): ≈10 kPa, ≈4 N/m.
  - These are lower bounds on interface strength. The push at 30 mm height adds an overturning moment, so failure starts as a peel at one edge.

**PP-based materials, shear-off test of single strands: Spoerk et al. 2018, Polymers 10(5):490**
- Method **[measured]**:
  - Device: a self-built shear-off device with a metal block moving 0.1 mm above the platform at 2 mm/s, parallel to the strands.
  - Specimen: 10 separate strands per setting, each 100 mm long and 0.4 mm high (two layers), 8 mm apart.
  - Print settings: 0.5 mm nozzle; default nozzle 200 °C; first layer 0.1–0.2 mm. Strand width was not reported; the paper says it depended on first-layer thickness and platform temperature. — [Spoerk et al. 2018, Polymers](https://www.mdpi.com/2073-4360/10/5/490)
- Forces **[measured]**:
  - PP composite on a homo-PP (hPP) platform at room temperature: 45.0 ± 13.0 N. With first layer < 0.1 mm the part welded on (> 1000 N).
  - On UHMW-PE at room temperature: "no adhesion". Rising with temperature to around 70 N.
  - At a 50 °C bed, a design-of-experiments study (nozzle 200/230 °C, flow 1.6/2.4 mm³/s, first layer 0.1/0.2 mm) gave mean forces from 14.5 ± 4.0 N (200 °C, 0.2 mm) to 155.5 ± 11.2–14.0 N (0.1 mm first layer).
  - Sanded UHMW-PE, 230 °C nozzle, 0.1 mm first layer: 346.2 ± 81.3 N. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490)
- First-layer squash dominates: at the same nozzle temperature and flow, 0.1 mm vs 0.2 mm first layer changes the force 2.6× to 10× **[derived from the Table 2 means]**. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490)
- The same paper summarises Spoerk et al. 2017 (Plastics, Rubber and Composites 47(1):17–24): shear-off forces above 200 N for PLA and ABS on glass or polyimide tape went with low warpage and no detachment, and forces above 1000 N indicate welding. PLA on glass adhered best at a 70 °C platform. For PLA and ABS, printing just above the filament's Tg gave the highest adhesion; this rule does not carry over to PP, whose Tg is low. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490); 2017 abstract: "significant increase in adhesion forces… at a bed temperature slightly above the glass transition temperature" — [Spoerk et al. 2017, Univ. Leoben record](https://pure.unileoben.ac.at/en/publications/effect-of-the-printing-bed-temperature-on-the-adhesion-of-parts-p/)
- Interfacial tensions from contact angles (Owens–Wendt) **[measured]**:
  - PLA on glass at 70 °C: 4.9 ± 2.1 mN/m
  - rPP on glass: 16.5 ± 1.1
  - rPP on hPP: 0.3 ± 0.9
  - rPP on UHMW-PE: 1.5 ± 0.9
  - PP composite on UHMW-PE: 3.6 ± 0.7

  Lower interfacial tension means better adhesion. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490)
- **[derived]** Total strand length is 10 × 100 mm = 1 m. If the reported force is the total over all strands, these results are 14.5–346 N/m of strand (14.5–346 mN/mm), and PLA/ABS on glass or PI is > 200 N/m. If instead the peak reflects one strand at a time, the values are 10× higher. The paper as extracted does not settle which.

**PLA on glass, dead-weight lateral pull: Spitaels et al. 2024, ESAFORM, Materials Research Proceedings 41:90–99 (DOI 10.21741/9781644903131-10)**
- Setup **[measured]**:
  - Printer and print settings: Ultimaker 2+ with glass plate; 0.4 mm nozzle at 220 °C; bed 60 °C (also held at 60 °C during the test); first layer 0.1 mm; no glue.
  - Specimen: 20 × 20 × 20 mm cube.
  - Loading: force parallel to the bed, raised by 1 N per minute. "Debonded" means 1 mm of displacement. — [Spitaels et al. 2024](https://orbi.umons.ac.be/bitstream/20.500.12907/49059/1/2024-SPITAELS-ESAFORM.pdf)
- Debonding forces **[measured]**:
  - 50.59 ± 1.97 N (95 % cubic infill, load on a whole face, no brim)
  - 33.73 N with an 8 mm brim
  - 26.09 N with 20 % infill
  - Geometry B at 100 % infill: 23.44 N concentric, 31.05 N cubic — [Spitaels et al. 2024](https://orbi.umons.ac.be/bitstream/20.500.12907/49059/1/2024-SPITAELS-ESAFORM.pdf)
- **[derived]** 50.6 N over 400 mm² ≈ 126 kPa average shear. That is ≈ 51 N per metre of first-layer line, taking 0.4 mm line width and ≈ 1 m of line. The same first layer gave half the force at 20 % infill, so these tests measure part stiffness and edge stress concentration as well as interface strength.

**PETG on four bed surfaces: Applied Sciences 2024, 14(2):945**
- PETG, nozzle 255 °C, layer 0.23 mm, 50 mm/s. Load perpendicular to the bed with a 5 kN cell, 12 trials per surface. Mean maximum tear-off force **[measured]**:
  - PI on tempered glass: 57.95 ± 5.70 N
  - Borosilicate glass: 54.65 ± 12.10 N
  - PEI on spring steel: 53.48 ± 7.95 N
  - Bare aluminium: 33.09 ± 5.52 N

  The paper does not report bed temperature, footprint or loading speed, and its tables mix "tear-off" and "shear" labels. — [Applied Sciences 2024, 14(2), 945](https://www.mdpi.com/2076-3417/14/2/945/html)

**ABS, PETG and PA12 with adhesives [snippet only]**
- A 2025 study (Fraunhofer IMWS record) tested PVA, PVP and PEI adhesion promoters. A higher bed temperature reduced displacement during printing and raised adhesion. PA12 with PVA gave the highest interfacial shear strength, 7.3 MPa. — [Fraunhofer publica record](https://publica.fraunhofer.de/entities/publication/16f2ce8a-b282-47d9-be54-0ec327d48203) (record blocked to automated access; values from the search abstract)

**TPU and TPE on beds: qualitative and vendor or community evidence only**
- Prusa (vendor), Prusament TPU 95A guide: smooth PEI is "not recommended". Without glue stick the adhesion is too strong and removing the print damages the sheet. — [Prusa Knowledge Base, Prusament TPU 95A](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653)
- Prusa (vendor), flexible materials: on smooth or satin sheets, apply a separation layer such as glue stick or Kapton tape. Some very soft flex materials bond to the bed too much and need glue stick as a separator to prevent PEI damage. Powder-coated or textured sheets need no glue. — [Prusa KB, Flexible materials](https://help.prusa3d.com/article/flexible-materials-tpu-tpe_2057); [Prusa KB, Stringing](https://help.prusa3d.com/article/stringing-oozing_2057); [Prusa blog](https://blog.prusa3d.com/how-to-print-with-flexible-filament_29672/)
- Community: a user reports flex filament ripping the clear coat off a build plate. — [Prusa forum thread](https://forum.prusa3d.com/forum/original-prusa-i3-mk3s-mk3-assembly-and-first-prints-troubleshooting/flex-filament-stuck-to-build-plate-ended-up-ripping-off-clear-coat-off-of-my-build-plate)
- Bambu Lab (vendor): TPU "exhibits strong adhesion to the build plate", which makes large-bottomed models hard to remove. — [Bambu Lab wiki, TPU guide](https://wiki.bambulab.com/en/knowledge-sharing/tpu-printing-guide). All3DP (secondary): a textured flexible sheet may give "extreme adhesion"; typical TPU bed temperature is 30–60 °C. — [All3DP](https://all3dp.com/2/3d-printing-tpu-all-you-need-to-know/)
- MatterHackers (vendor): on textured PEI, "PETG, TPU, TPE may peel off more easily while the plate is still hot", while PLA and ABS release once cooled. This is the opposite temperature trend to PLA in Snapp et al. — [MatterHackers LayerLock PEI listing](https://www.matterhackers.com/store/l/layerlock-powder-coated-pei-build-plate-steel-sheet/sk/MAU6T0V0)
- An Indonesian thesis (UGM) tested HIPS, PETG, TPU and PP on PEI, glass and another plate. PEI gave the best adhesion for HIPS, PETG and TPU; PP adhered poorly to all plates; the best bed temperature for TPU was about 50 °C. **[snippet only]**; the file could not be decoded. — [UGM repository](https://etd.repository.ugm.ac.id/home/detail_pencarian_downloadfiles/1443762)
- Only adjacent quantitative data exists: TPU printed directly onto textiles (porous; mechanical interlock with fibres).
  - Peel strengths range from 0.06 N/mm (TPU on nylon ripstop) to 2.92 N/mm (knit blend) — [ITAA proceedings](https://iastatedigitalpress.com/itaa/article/15769/galley/14544/view)
  - 3.24 N/mm for TPU on knitted fabric at a 260 °C nozzle — [PolyU](https://research.polyu.edu.hk/en/publications/evaluation-of-the-influence-of-three-dimensional-printing-conditi/)
  - About 50 N over a 25 mm sample (≈20 N/cm) for Shore 82A TPU on woven fabric (DIN 53530) — [Brunel full text](https://bura.brunel.ac.uk/bitstream/2438/22257/3/FullText.pdf)
  - **[derived]** For 90° peel, G ≈ F/b, so 1 N/mm ≈ 1 kJ/m². These give G ≈ 60–3000 J/m², an upper bound that includes fibre interlock and does not apply to smooth beds.

### Inferences
- **[derived] Force per unit length of squashed line.** Across Snapp, Spitaels and Spoerk (PLA, PP; glass, PI, polyolefin plates), bed adhesion of squashed first-layer lines ≈ 4–350 N/m (4–350 mN/mm). The low end is PLA on glass far from Tg; the high end is welded or heavily squashed PP. Average interfacial shear is ≈ 10–130 kPa. Typical "good adhesion" conditions give ≈ 20–200 N/m.
- **[derived] Scaling to a round, unsquashed thread.** If contact width scales linearly, the tests' line widths (≈ 0.4–0.5 mm) shrink to the 25–100 µm estimated in Q2. That is a factor of ≈ 0.05–0.25, giving ≈ 0.2–90 N/m (0.2–90 mN/mm). The thread weight is 2.3 mN/m and the current friction force is μ·weight ≈ 1.15 mN/m. Even the lowest scaled estimate exceeds the weight-based friction about 200-fold, and the typical estimate does so 10⁴-fold.
- **[derived] Fracture energy.** Shear-off and push-off tests cannot be converted to G without a mechanics model, because loading is mixed-mode and depends on part stiffness (Spitaels's infill effect). Order-of-magnitude bracket for a printed polymer on a smooth bed: from the thermodynamic work of adhesion (≈ 0.05–0.1 J/m², typical van der Waals; this value is assumed, not sourced here) up to 10–100 J/m² for well-bonded rubbery or viscoelastic interfaces. TPU's ability to tear PEI coatings suggests its fully developed G on smooth PEI exceeds the coating's own adhesion. The textile peel data (10²–10³ J/m²) is an upper bound with interlock.
- **Temperature trends.**
  - Glassy polymers (PLA, ABS) adhere best with the bed just above Tg and release when cooled well below Tg on glass. Snapp et al. show PLA on glass dropping below 5 N at T_r ≤ 40 °C, because thermal-mismatch stress cracks the interface.
  - TPU's soft-segment Tg is far below room temperature, so the "bed just above Tg" rule does not apply. Vendor reports suggest TPU is easier to remove hot, i.e. its adhesion is a rubbery, tack-like adhesion that weakens with temperature.
  - For a 60 °C bed, TPU is rubbery at the interface. Expect strong adhesion to smooth PEI and glass, and weaker adhesion to textured PEI, glue-stick layers and polyolefins.

### Gaps
- No measured TPU or TPE bed adhesion (peel, shear or pull-off) on any bed was found in peer-reviewed literature. NinjaTek's own surface and temperature guidance for NinjaFlex was not retrieved.
- Spoerk et al. 2017 (PLA/ABS on glass and PI vs bed temperature) was not available in full text. Only the "> 200 N means no detachment" threshold and the "slightly above Tg" trend are known. Whether Spoerk's shear-off forces are per strand or totals over 10 strands could not be confirmed.
- No smooth-bed peel test reporting G in J/m² for any FFF polymer was found. Laumann's dissertation (TU Darmstadt, 90° peel per DIN EN 28510-1) was blocked to automated access — [dissertation PDF](https://tuprints.ulb.tu-darmstadt.de/26645/1/Daniel_Laumann_genehmigte_Dissertation.pdf).
- No quantitative data for BuildTak, garolite or blue tape. CNC Kitchen's surface tests were not found in text form.

---

## Q2. Test methods and contact widths of the tested lines, and scaling to a round, unsquashed thread

### Takeaway
All published bed-adhesion tests use nozzle-squashed first layers (first layer 0.1–0.35 mm, lines ≈ 0.4–0.5 mm wide) and report total forces on whole parts or strand sets. No test resembles a round thread lying on a bed. Molten thermoplastics wet beds poorly (contact angles 110–145°), and capillary spreading is much slower than the interface quench. The contact width of a dropped, unsquashed thread is therefore probably only ≈ 25–100 µm [derived], 4–20× narrower than the tested lines.

### Cited Findings
- **Methods in use:**
  - Shear-off block 0.1 mm above the bed at 2 mm/s on 10 × 100 mm strands. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490)
  - Handheld lateral push at the top of a cylinder, recording peak force. — [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)
  - Dead-weight lateral pull via pulley at 1 N/min with a 1 mm displacement criterion. — [Spitaels et al. 2024](https://orbi.umons.ac.be/bitstream/20.500.12907/49059/1/2024-SPITAELS-ESAFORM.pdf)
  - Perpendicular tear-off device with a 5 kN load cell. — [Applied Sciences 2024](https://www.mdpi.com/2076-3417/14/2/945/html)
  - A 90° peel test per DIN EN 28510-1, argued to reproduce the failure seen in real material extrusion **[snippet only]**. — [Laumann dissertation](https://tuprints.ulb.tu-darmstadt.de/26645/1/Daniel_Laumann_genehmigte_Dissertation.pdf)
  - Spitaels et al. note that standards exist for bonded assemblies (ISO 8510, ISO 11339) but none applies directly to AM parts. — [Spitaels et al. 2024](https://orbi.umons.ac.be/bitstream/20.500.12907/49059/1/2024-SPITAELS-ESAFORM.pdf)
- **Contact geometry of tested lines:**
  - Snapp: line width 0.39 mm, first layer 0.35 mm. — [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)
  - Spitaels: first layer 0.1 mm with a 0.4 mm nozzle. — [Spitaels et al. 2024](https://orbi.umons.ac.be/bitstream/20.500.12907/49059/1/2024-SPITAELS-ESAFORM.pdf)
  - Spoerk: first layer 0.1–0.2 mm with a 0.5 mm nozzle; strand width not reported, but stated to depend on first-layer thickness and platform temperature. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490)
- **Wetting of molten PLA on a 60 °C bed** (215 °C nozzle, 0.4 mm nozzle, gap 0.2–0.3 mm, 15–30 mm/s, high-speed imaging at 3600 fps) **[measured]**:
  - Meniscus contact angle ≈ 130° ± 10° (h/d = 0.5) and 145° ± 14° (h/d = 0.75)
  - Lateral contact angles on solidified strands 110° ± 9° and 122° ± 10°
  - The authors note that thermoplastics wet substrates poorly, which is why adhesives or Kapton tape are often used. — [Polymers 2020, PLA strand deposition (PMC7760891)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7760891/)
- **Interface quench** (project's own earlier notes, effusivity model, perfect contact, strand at 230 °C): instantaneous contact temperature on a 60 °C bed is ≈ 148 °C on a polymer film or belt, ≈ 111 °C on glass and ≈ 74 °C on stainless steel. A thin polymer film on metal moves toward the metal value over t ≈ d²/α. For TPU the thermally disturbed layer is ≈ 20 µm thick at 1 ms and ≈ 63 µm at 10 ms. — internal notes: `research_notes/Strand weld strength vs temperature/interface_temperature.md` (Q1 item 6 and the semi-infinite-body section)

### Inferences
- **[derived] Contact width for a round thread, three independent estimates:**
  1. **Elastic adhesive contact after the interface freezes or turns rubbery (2D JKR, zero load):** a₀ = (32·w·R²/(π·E*))^(1/3).
     - TPU 85A, assuming E ≈ 12 MPa, ν ≈ 0.48, E* ≈ 16 MPa, w = 0.05–0.1 J/m², R = 0.25 mm: a₀ ≈ 13–16 µm, contact width 2a₀ ≈ 25–32 µm.
     - PLA (E* ≈ 4 GPa): 2a₀ ≈ 4 µm.
     - The TPU modulus is an assumption (typical datasheet order); verify against the NinjaFlex datasheet.
  2. **Capillary spreading while molten:** spreading speed ≈ γ/η ≈ 0.03 N/m ÷ 10²–10³ Pa·s ≈ 30–300 µm/s (TPU melt viscosity assumed).
     - The interface quenches toward 74–111 °C within milliseconds, so wetting adds only ≲ 3 µm of contact-line advance in the first ~10 ms.
     - Full equilibrium wetting at θ ≈ 130° would give a width of ≈ 0.41 mm (area-conserving circular-segment ridge), but the thread does not have time to reach it.
  3. **Viscous sagging under capillary pressure** (γ/R ≈ 120 Pa; weight adds only ≈ 6 Pa): with η ≈ 10³ Pa·s, a flattening δ of a few µm develops over ~0.1 s. The chord 2·sqrt(2·R·δ) then gives a width of ≈ 50–80 µm.
  - Working range for an unsquashed TPU thread: ≈ 25–100 µm, versus ≈ 400–500 µm for the tested squashed lines. Scale per-length adhesion by roughly 0.05–0.25. For PLA or PETG, which freeze to a stiff glass, the contact can be narrower still (a few µm to tens of µm).
- **Practical scaling rule [derived]:** force per unit length ≈ (interfacial strength or G) × (contact width b). A tangential shear strength τ ≈ 10–130 kPa (Q1 averages) times b ≈ 25–100 µm gives ≈ 0.25–13 N/m.
- **Why squash matters [inference]:** Spoerk's 2.6–10× gain from a 0.1 mm vs 0.2 mm first layer shows that nozzle pressure and the wider, hotter contact are the main levers. A falling thread has neither.

### Gaps
- No measurement of the bed contact width of a free-falling, unsquashed thermoplastic thread (FFF or melt electrowriting) was found.
- No measured TPU melt viscosity, surface tension or contact angle at 210 °C on PEI or glass was found in this search. The estimates above use assumed typical values.

---

## Q3. Friction of polymers on bed materials, and sliding of a molten or rubbery thread on a hot surface

### Takeaway
Measured dry friction of printed TPU on steel is μ ≈ 0.47–1.0. No values were found for TPU, PLA or ABS on glass or PEI. For a rubbery, adhesive contact such as TPU on smooth PEI or glass, Coulomb friction with weight as the normal force is the wrong model. Friction of soft adhesive contacts is adhesion-controlled: it is finite at zero normal load and proceeds by stick-slip or detachment (Schallamach) waves. Polymer melts obey no-slip on high-energy walls below a critical stress, and slip mainly on low-energy (fluoropolymer) coatings.

### Cited Findings
- **FFF-printed TPU 82A (Filaflex) against a 100Cr6 steel ball** (Ø 6 mm, 5 N, 150 mm/s, 300 m, dry, 50 % RH) **[measured]**: mean μ = 0.465 ± 0.010 (100 % infill), 1.002 ± 0.023 (50 % infill, μ_max 1.057), 0.504 ± 0.015 (10 % infill). Starting μ was 0.472, 0.981 and 0.614. The paper is internally inconsistent about which infill has which Shore A hardness (44.3 vs 86.3). — [Brăileanu, Mocanu & Pascu 2025, Future Transportation 5(4):184](https://www.mdpi.com/2673-7590/5/4/184)
- TPU against non-polished steel under dry reciprocating sliding follows Coulomb and Archard laws at room temperature (Yahiaoui et al., Wear 2014) **[snippet only]**. — [HAL record](https://hal.archives-ouvertes.fr/hal-01095493)
- FDM ABS and PLA against steel (Hanon, Kovács & Zsidai 2019): static and kinetic COF measured; "white ABS and PLA specimens showed insignificant differences". Numbers were not retrieved. Other studies disagree on whether PLA or ABS has the lower COF. — [Hanon et al. 2019, Debrecen repository](https://dea.lib.unideb.hu/items/c9b6a293-469c-4e5e-8a4e-9a97e14d03d2/full)
- **Schallamach waves** (review):
  - Schallamach's experiments slid a glass hemisphere against a rubber flat, and a rubber hemisphere against a glass flat. Above a critical sliding velocity V₀ > V₀ᶜ, the interface did not move uniformly. It slipped intermittently via detachment waves that cross the contact and travel much slower than elastic waves.
  - "The aforementioned Coulomb friction model for the onset of steady sliding applies only to perfectly rigid solids."
  - With significant interface adhesion, "reattachment is easily effected following local detachment, leading to localized pockets that can then move and cause slip." — [Viswanathan & Chandrasekar 2022, "Fifty years of Schallamach waves", arXiv:2206.03209](https://arxiv.org/pdf/2206.03209)
- A model estimate in a 2026 preprint: if a smooth soft adhesive interface slid uniformly, the friction coefficient would be of order 10. Instability-mediated motion lowers the effective value. This is a model estimate, not a measurement. — [arXiv:2605.03607](https://arxiv.org/pdf/2605.03607) **[snippet only]**
- Roberts & Jackson 1975 (Nature 257:118): rubber sliding on glass analysed with a surface-energy (adhesion) approach to friction. — [Nature](https://www.nature.com/articles/257118a0)
- **Polymer melts on walls:**
  - The standard boundary condition is the no-slip approximation, with adhesive slip at the wall–polymer interface treated as a separate case. — [3M/NIST technical paper on sharkskin](https://multimedia.3m.com/mws/media/991384O/sharkskin-through-ppas-coating-and-polymerpolymer-slippage.pdf)
  - In sliding-plate rheometry of LLDPE, fluoropolymer coatings raised slip velocity markedly. The critical shear stress for slip onset scales with the work of adhesion, i.e. slip is adhesive failure at the interface. — [Hatzikiriakos et al., Intern. Polymer Processing (De Gruyter)](https://www.degruyterbrill.com/document/doi/10.3139/217.930030/pdf)
- **Rolling of elastic cylinders on adhesive surfaces:** Kendall 1975 ("Rolling friction and adhesion between smooth solids", Wear 33:351–358) treats rolling resistance through energy conservation: new surface is created at the trailing edge and destroyed at the leading edge. Rolling a PDMS hemicylinder on silicon showed a large adhesion hysteresis between loading and unloading. — [Scilit record of Kendall 1975](https://scilit.com/publications/b1059deb1fd2bb3fe044312121ec81aa); [She & Chaudhury 2000, Langmuir (PDF)](https://www.lehigh.edu/~mkc4/our%20papers/She_rolling.langmuir2000.pdf)

### Inferences
- **[derived] Coulomb friction from weight is negligible beside adhesion.** μ·weight ≈ 0.5 × 2.3 mN/m ≈ 1.2 µN per mm. Adhesion-controlled tangential resistance τ·b ≈ (10–130 kPa) × (25–100 µm) ≈ 0.25–13 mN per mm, which is 200–10⁴ times larger. Raising μ from 0.5 to 1.0 (the measured TPU-on-steel range) changes nothing material.
- **[derived] Sideways rolling.** By Kendall's energy argument, the force per unit length to roll a cylinder is about the adhesion hysteresis ΔG = G_open − G_close. With ΔG ≈ 0.05–10 J/m², that is 0.05–10 N/m (0.05–10 mN/mm), which is 40–8000 times the weight-based friction. A landed thread will not roll under the µN-level lateral loads from its neighbours or its own bending.
- **[inference] When sliding could happen:** (a) on low-energy, non-stick surfaces (PTFE, silicone, polyolefins such as UHMW-PE at room temperature, glue-stick or talc release layers), where melt wall slip and weak adhesion coincide; (b) under tangential loads near τ·b, e.g. strong nozzle drag on the most recently landed millimetre (see Q4); (c) through Schallamach-type stick-slip if a soft TPU contact is dragged continuously. For a thread in this setup, (b) is the only plausible route.
- For a hard, glassy thread (PLA, PETG) on a cold, non-wetting bed, plain Coulomb friction with μ ≈ 0.3–0.6 is more defensible, but adhesion still dominates the weight load at these scales.

### Gaps
- No measured static or kinetic friction coefficients were found for TPU, PLA, ABS or PETG on glass, PEI or PI, either at room temperature or at bed temperature.
- No quantitative critical wall-slip stress for TPU or PLA melts on glass, PEI or steel was retrieved. Hatzikiriakos's papers state the scaling with work of adhesion, but the MPa values were not obtained here.
- No direct measurement of a molten thermoplastic thread sliding on a hot bed was found.

---

## Q4. Does a freshly deposited hot thread slide or roll on the bed? Evidence from FFF imaging, liquid-rope coiling on plates and belts, viscous-thread printing and melt electrowriting

### Takeaway
Every model of falling viscous threads on plates or belts uses a no-slip condition at the contact point, and FFF deposition CFD does the same. These include the fluid-mechanical sewing machine simulations and geometric models (Brun, Ribe, Audoly, Lister) and melt electrowriting's "critical translation speed" concept. The no-slip assumption is mostly stated without justification. It is validated only indirectly: the simulations reproduce 9 of 10 experimental sewing-machine patterns and the Morris et al. 2008 phase diagram. No study was found that observed a landed thread sliding or rolling on a normal bed. The evidence, plus the order-of-magnitude force balance, supports modelling a landed hot thread as stuck from first contact. A peel (lift-off) criterion is still needed, because normal (peeling) loads can detach a fresh, narrow contact at µN–mN forces.

### Cited Findings
- **Brun, Ribe & Audoly 2012, numerical sewing machine (Discrete Viscous Threads):**
  - Belt contact is handled by "detecting penetration of vertices into the belt at the end of every time-step, and constraining their velocity to match the belt's velocity at any subsequent time". A roll-back technique removes acceleration spikes.
  - Collisions of the thread with its own trace are not prevented, and self-contact is not modelled.
  - Experimental reference: silicone oil, ν = 0.0277 m²/s, 8 mm nozzle (Morris et al.). The simulations reproduce 9 of 10 experimental patterns and "agree closely with the experimental phase diagram of Morris et al. (2008)". — [arXiv:1201.1378 (ar5iv)](https://ar5iv.arxiv.org/html/1201.1378)
- **Brun, Audoly, Ribe, Eaves & Lister 2015, PRL, "Liquid ropes":** the patterns arise as the heel is set in motion "to satisfy the no-slip boundary condition at the contact point between thread and belt". The heel is a small region at the lower end where the thread bends and twists at constant radius and is "laid down quasi-statically onto the belt". No justification for the no-slip condition is given. — [arXiv:1410.5382 (ar5iv)](https://ar5iv.labs.arxiv.org/html/1410.5382); [Cambridge repository](https://www.repository.cam.ac.uk/bitstream/1810/248080/1/Brun%20et%20al%202015%20Physical%20Review%20Letters.pdf)
- Sze, Doedel, Karimfazli & Yousefzadeh 2024: the geometric model "is developed based on the no-slip boundary condition at the contact point". In Ribe's steady-coiling theory, the coil accommodates the no-slip condition at the substrate mainly through bending and twisting. — [arXiv:2410.21503](https://arxiv.org/html/2410.21503v1)
- **Viscous-thread printing (Lipton & Lipson 2016, Sci. Rep.):**
  - Material: Dow Corning 732 silicone.
  - Process: nozzle "elevated from the build surface", offset heights 3–5 mm, path speeds 10–20 mm/s, 0.41 mm tip, 70 psi.
  - Patterns: W's, meanders, alternating loops, translating coils.
  - The paper contains no slip, friction or adhesion analysis; no-slip is implicit. — [Lipton & Lipson 2016 (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4977543)
- **Melt electrowriting** (PCL, 75 °C melt, 3.5 mm nozzle–collector distance, 4 kV, CTS 1.3 mm/s):
  - "As the jet speed is equivalent to the collector speed, jet is perpendicular to the collector, known as critical translation speed (CTS)." Printing at or above CTS is a basic principle of MEW.
  - From 1× to 2.2× CTS the jet-lag angle rose from 4° to 27°, and fibre diameter fell from 92 to 65 µm.
  - The lag is not zero even at CTS, because the jet bends near the landing point. — [Ashour & Xu, arXiv:2211.04688](https://arxiv.org/pdf/2211.04688)
  - Above CTS the jet lands behind the nozzle, and fibre placement deviates when direction changes; geometric models predict the laid path from the coded path, CTS and collector speed. — [Hrynevich dissertation, Würzburg](https://opus.bibliothek.uni-wuerzburg.de/files/24764/Hrynevich_Andrei_Dissertation.pdf) **[snippet only]**
- **FFF strand deposition** (PLA, 215 °C, bed 60 °C, 3600 fps imaging): the CFD model imposes "no-slip for the substrate and the nozzle walls", with the substrate as a moving wall. The imaging study reports no sliding or detachment on the substrate. — [Polymers 2020 (PMC7760891)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7760891/)
- **Non-stick surfaces:**
  - PP composite on UHMW-PE at room temperature showed "no adhesion" in shear-off tests. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490)
  - PLA on bare glass below 40 °C released at < 5 N. — [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)
  - Fluoropolymer coatings promote melt wall slip. — [Hatzikiriakos et al.](https://www.degruyterbrill.com/document/doi/10.3139/217.930030/pdf)
  - None of these sources observed a thread sliding during deposition.

### Inferences
- **[derived] Forces at the landing point are tiny compared with adhesion.**
  - In the coiling or buckling regime, the axial force at the contact is about the weight of the hanging column: ρ·g·A·H ≈ 1200 kg/m³ × 9.81 m/s² × 1.96×10⁻⁷ m² × 1.5 mm ≈ 3.5 µN. Bending and twisting forces are of the same order or smaller.
  - These are 10²–10⁴ times below the tangential holding capacity of even 1 mm of landed thread (0.25–13 mN/mm, Q3). No-slip is therefore justified by a wide margin in coiling and meandering regimes.
- **[derived] Nozzle drag is the exception.** If the nozzle moves faster than the extrusion speed (stretching, "drag" regime), the thread in the gap carries a viscous tension F ≈ 3·η·A·(dU/dx).
  - With η ≈ 10³ Pa·s (assumed), A = 1.96×10⁻⁷ m² and strain rate ≈ 30 mm/s ÷ 1.5 mm = 20 s⁻¹: F ≈ 12 mN.
  - That is comparable to the tangential capacity of the last ~1–10 mm of thread. It can also exceed the peel capacity of a fresh contact if the thread leaves the bed at a steep angle (next bullet). Expect the newest contact to peel back or the landing point to shift in drag-dominated runs, not elsewhere.
- **[derived] Peel vs shear asymmetry for a narrow contact** (thin-film peel mechanics):
  - 90° peel force ≈ G·b. With b ≈ 50 µm and G = 0.1–10 J/m²: 5–500 µN.
  - Zero-angle pull along the thread (Kendall lap limit): F ≈ sqrt(2·E·A·b·G). With E ≈ 12 MPa: ≈ 5–50 mN.
  - So a landed TPU thread strongly resists being dragged along the bed, but a lifting load (nozzle rising, an overlying loop pulling up, curl from residual stress) can peel a fresh contact at µN–sub-mN forces.
- **Modelling recommendation [inference]:**
  - Treat bed contact like the existing strand ties. On first contact, the thread vertex is tied to the bed with no slip, with no Coulomb sliding.
  - Give the tie (i) a tangential strength ≈ τ·b·(segment length), with τ ≈ 10–130 kPa and b ≈ 25–100 µm, i.e. ≈ 0.25–13 mN per mm, and (ii) a much smaller normal (peel) strength ≈ G·b per unit length, with G ≈ 0.1 J/m² at first contact rising to ~1–10 J/m² once cooled, i.e. ≈ 5–500 µN per mm.
  - Release the tie only when these are exceeded. Keep Coulomb friction (μ ≈ 0.5–1) only for untied or explicitly non-stick beds (PTFE, glue-stick or talc release layer, UHMW-PE).
  - These ranges are order-of-magnitude derived values and should be treated as tunable parameters.
- Rolling: by the Kendall hysteresis argument (Q3), a landed thread does not roll under neighbour or bending loads. No source reports rolling of a deposited thread.

### Gaps
- No high-speed imaging study of an unsquashed FFF or thermoplastic thread landing from a raised nozzle (≈ 1–5 mm gap) was found, so sliding has not been directly ruled out by observation. Chiu-Webster & Lister 2006 and Morris et al. 2008 were not opened directly; their experimental statements about the thread sticking to the belt are known only through the simulation papers.
- No study of liquid-rope coiling or MEW on deliberately non-stick or low-friction plates was found. Behaviour on PTFE or silicone surfaces is unknown.
- The FFF raised-nozzle foam work (Emery & Lipton, Nakura et al., thermoplastic versions of viscous-thread printing) was not examined for slip observations.

---

## Q5. How long does a hot contact take to become load-bearing (wetting time), and what holds before then?

### Takeaway
No direct measurement of how quickly a thread–bed contact becomes load-bearing was found. The interface quenches within milliseconds: TPU at about 210 °C meets a 60 °C bed at ≈ 74–111 °C on steel-backed or glass beds. Capillary wetting is far slower (tens to hundreds of µm/s), so the contact area is essentially fixed at landing and no "wetting period" with large spreading happens. Adhesion is van der Waals contact that forms at once, possibly strengthening over seconds as the rubbery TPU creeps and the interface cools. Before that, the only "holding" is the no-slip of the viscous melt itself plus the tiny weight and coiling forces, which need no strength.

### Cited Findings
- Contact temperature of a 230 °C strand on a 60 °C bed (effusivity model, perfect contact): ≈ 148 °C on a polymer film or belt, ≈ 111 °C on glass, ≈ 74 °C on stainless steel. TPU's thermally disturbed layer is ≈ 20 µm at 1 ms, ≈ 63 µm at 10 ms and ≈ 0.2 mm at 0.1 s. — internal notes: `research_notes/Strand weld strength vs temperature/interface_temperature.md`
- Molten PLA forms 110–145° contact angles on a 60 °C bed, i.e. poor wetting. — [Polymers 2020 (PMC7760891)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7760891/)
- Adhesion depends on bed temperature during printing and at removal:
  - PLA–bed adhesion peaks when the bed is near Tg (60–70 °C), and parts on glass release when cooled to ≤ 40 °C. — [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)
  - Printing slightly above Tg gives a significant increase for PLA and ABS. — [Spoerk et al. 2017 record](https://pure.unileoben.ac.at/en/publications/effect-of-the-printing-bed-temperature-on-the-adhesion-of-parts-p/)
  - Like-on-like (PP on PP platform) welds at > 1000 N, i.e. interdiffusion if the substrate polymer is the same. — [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490)
- Hot-melt contacts that do not wet or fuse adhere weakly. Commercial practice uses tape, glue stick or PVA/PVP/PEI adhesion layers to control this. — [Polymers 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7760891/); [Prusa KB](https://help.prusa3d.com/article/flexible-materials-tpu-tpe_2057); [Fraunhofer record](https://publica.fraunhofer.de/entities/publication/16f2ce8a-b282-47d9-be54-0ec327d48203) **[snippet only]**
- Soft adhesive contacts show large adhesion hysteresis: separation energy exceeds approach energy, as in the PDMS rolling experiments. Adhesion therefore strengthens once contact is made and dwell has occurred. — [She & Chaudhury 2000](https://www.lehigh.edu/~mkc4/our%20papers/She_rolling.langmuir2000.pdf)

### Inferences
- **[derived] Timescales:**
  - Interface quench: ≈ 1–10 ms to reach the contact temperature (74–111 °C on metal- or glass-backed beds).
  - Capillary spreading: ≈ 30–300 µm/s, i.e. ≲ 3 µm in 10 ms and ≲ 30 µm in 0.1 s.
  - Bulk cooling of a 0.25 mm-radius TPU thread on the bed: ≈ 0.1–1 s, from the thermal diffusion length.
  - Hence the contact width is set at landing (Q2) and does not grow much, and the bond is load-bearing from first contact at van der Waals level (w ≈ 0.05–0.1 J/m²; assumed typical value).
- **[inference] Strengthening over seconds:** TPU at 70–110 °C is rubbery, not glassy, so its practical adhesion should rise with dwell time (viscoelastic creep into bed roughness, hysteresis) and as it cools toward 60 °C. That is consistent with vendors reporting that TPU releases more easily hot. A simulator could ramp G (peel strength) from ≈ 0.1 J/m² at first contact toward ≈ 1–10 J/m² over ~1 s. The ramp shape is an assumption with no measured basis.
- **What holds before the bond matures:**
  1. The melt's own no-slip at a solid wall. Polymer melts slip only above a critical wall stress, which is low only on fluoropolymer-like surfaces.
  2. The kinematics of laying down: material arrives with near-zero relative velocity in the coiling regime.
  3. Instant van der Waals adhesion over the landed width.

  The loads at the contact point are µN-level, so even this immature contact suffices, except under strong nozzle drag or a lifting (peel) load.
- For glassy PLA, ABS or PETG on a bed below their Tg (PLA on a 60 °C bed is near Tg; ABS and PETG are below), the interface freezes glassy within milliseconds. Adhesion is then limited to the narrow elastic contact (a few µm to tens of µm wide). Thermal-mismatch stress on cooling can release it, as PLA on glass does below 40 °C.

### Gaps
- No measured time evolution of thread–bed (or line–bed) adhesion strength after deposition, i.e. strength vs dwell time from milliseconds to seconds, was found for any FFF polymer.
- No TPU-specific data on tack or adhesion vs temperature on PEI or glass was found. The "releases more easily hot" observation is vendor-level only.
- The thermodynamic work of adhesion values (≈ 0.05–0.1 J/m²) and the TPU modulus and viscosity used in the derivations are typical-order assumptions, not values sourced for NinjaFlex on PEI or glass.
