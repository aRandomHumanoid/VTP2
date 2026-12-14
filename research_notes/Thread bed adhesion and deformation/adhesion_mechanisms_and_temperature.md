# Molten-polymer adhesion to 3D-printer beds: mechanisms, interface temperature, and how adhesion depends on temperature, contact time and cooling (TPU NinjaFlex 85A focus; PLA, ABS, PETG as references)

Scope and conventions for the report writer:
- Target case: a TPU thread (radius ~0.25 mm) falls 1.5 mm from the nozzle onto the bed with no squash, extruded at 30 mm/s. Melt is at 210 °C, bed at 60 °C. NinjaFlex 85A has a soft-segment Tg of about −35 °C.
- Strand-to-strand welding is out of scope (covered in `research_notes/Strand weld strength vs temperature/`). Some thermal-contact sources below were first found by that sibling work and are cited here by their original DOI.
- Flags used below:
  - **[SNIPPET]**: verified only from a search-engine summary or abstract, not the full text.
  - **[SECONDARY]**: a number taken from a review that quotes the original paper.
  - **[VENDOR]**: a manufacturer or vendor note.
  - **[FORUM]**: user reports.
  - **"Derived"**: my own arithmetic or simulation, done in this session with stated inputs (pure-Python 1-D implicit finite-volume conduction model). Derived numbers appear only under "Inferences".
- Access problems: the key paper Spoerk et al. 2018 (PLA/ABS bed temperature) returned HTTP 403, so its numbers come from two reviews and the abstract. Laumann's TU Darmstadt dissertation on FFF bed adhesion was blocked by an anti-bot wall. PMC pages were blocked; the MDPI mirror of Spoerk's PP paper was read in full.

---

## 1. Mechanisms: why does a molten thread stick to a print bed? (work of adhesion, surface energies, viscoelastic amplification, interlocking, TPU's strong bond to PEI and glass, release agents)

### Takeaway
A thread sticks because the hot, low-viscosity melt wets the bed and makes molecular contact (van der Waals plus polar and hydrogen-bond interactions). On cooling, that contact is frozen in place.
- The thermodynamic work of adhesion W_a (Dupré, Owens–Wendt) is only about 0.05–0.10 J/m² for every common polymer–bed pair. It differs little between PEI, polyimide and glass.
- What is measured on peel or shear-off is far larger, typically 10²–10³ × W_a. That is the Gent–Schultz amplification G = G0[1 + φ(a_T·v)], driven by viscoelastic dissipation in the polymer and set by temperature relative to Tg and by debond rate. Surface roughness and texture add mechanical interlocking; roughening doubled PP adhesion in one study.
- TPU is soft (E ≈ 12 MPa) and rubbery at bed temperature, with polar urethane groups. It wets well, its peel energy is strongly amplified, and it builds almost no thermal-shrinkage stress on cooling. It therefore stays fully bonded and can out-pull the PEI film's own lamination (Prusa [VENDOR]).
- Glue stick (PVA/PVP) works as a well-wetted but weak, water-soluble boundary layer, a deliberate weak link.

### Cited Findings
**Dupré, Young and Owens–Wendt (OWRK)/Fowkes/Wu relations**
- Work of adhesion W_a = γ1 + γ2 − γ12 (Dupré). Young's equation γ2 = γ1·cosθ + γ12 combines with it into Young–Dupré: W_a = γ1(1 + cosθ). In the Fowkes/OWRK model, W_a = W_a^D + W_a^P with W_a^D = 2(γ1^D γ2^D)^½ and W_a^P = 2(γ1^P γ2^P)^½. The interfacial tension is then γ12 = γ1 + γ2 − 2(γ1^D γ2^D)^½ − 2(γ1^P γ2^P)^½. Wu's model uses harmonic means instead, W_a^i = 4γ1^i γ2^i/(γ1^i + γ2^i), and Wu considered it better suited to low-energy surfaces such as polymers. The extended Fowkes and van Oss–Chaudhury–Good (acid–base) models add hydrogen-bond and acid–base terms, W_a^AB = 2(γ1⁺γ2⁻)^½ + 2(γ1⁻γ2⁺)^½. Fowkes' additivity of components "has been discussed and criticized heavily in the literature." — [EPFL CMi / Krüss DSA-30 Surface Free Energy Theory (2024)](https://epfl.ch/research/facilities/cmi/wp-content/uploads/2024/11/Kruss_SFE_theory_2024.pdf)
- Probe-liquid components used in OWRK: water 21.8 (dispersive) + 51.0 (polar) mN/m. Diiodomethane is about 50.8 mN/m, essentially all dispersive. — [Yadav et al. 2026, Adv. Eng. Mater., DOI 10.1002/adem.71457](https://doi.org/10.1002/adem.71457)

**Solid surface energies (room temperature, mJ/m² = mN/m)**
- Accu Dyne polar/dispersion averages (total / dispersive / polar):

  | Material | Total | Dispersive | Polar |
  |---|---|---|---|
  | Polyurethanes (generic) | 39.3 | 30.8 | 8.6 |
  | Polyimide (Kapton) | 47.0 | 38.2 | 8.8 |
  | ABS | 43.6 | 35.8 | 8.0 |
  | PET | 43.7 | 36.6 | 7.2 |
  | PC | 43.4 | 38.2 | 5.2 |
  | PS | 41.7 | 37.0 | 5.0 |
  | PP | 30.1 | 27.7 | 2.4 |
  | PE | 34.2 | 32.8 | 1.4 |
  | PTFE | 22.2 | 21.3 | 0.9 |
  | Nylon 6,6 | 44.8 | 36.3 | 9.8 |
  | Epoxies | 45.0 | 37.2 | 7.8 |

  The PEI row in the polar/dispersion table is blank ("-"). The table has no rows for PLA, PETG or glass. — [Accu Dyne Test, polymer surface energy table (polar/dispersive)](https://www.accudynetest.com/polytable_02.html)
- FFF-specific contact-angle data (OWRK), Hirsch et al. 2025:
  - Bare FR-4 (glass-fibre epoxy, "garolite-type") bed: total 13.99 mN/m, polar 1.35.
  - PVA glue layer: total 63.16, polar 25.17. PVP glue: polar 16.05. PEI film: polar 4.5 (total not stated in the text).
  - ABS, PETG and PA12 filaments: totals 42.9–47.2, polar 2.08–5.04.
  - The authors attribute ABS's failure on the PEI film below 100 °C bed to the film's low polar component, compared with PVA and PVP. — [Hirsch et al. 2025, Macromol. Symp. 414, DOI 10.1002/masy.70120](https://doi.org/10.1002/masy.70120)
- PLA [SNIPPET]:
  - Melt at 270 °C (extrapolated): surface tension 27.3 mN/m, split 8.2 dispersive + 19.2 polar. That split is unusually polar and should be treated with caution.
  - Water and diiodomethane contact angles were 61.6° and 63.0°. — [PMC6645286 (table)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6645286/table/tbl1)
  - Thermoformed PLA film: SFE about 47.9 mJ/m² (water 66.3°, diiodomethane 42.6°). The column alignment in the snippet was ambiguous. — [PMC8269815 table](https://pmc.ncbi.nlm.nih.gov/articles/PMC8269815/table/materials-14-03672-t002)
- Polyurethanes [SNIPPET]: one study calls PU "a polar polymer with SFE exceeding 50 mJ/m² in many cases". A different review puts polyaddition PUs at or below 40 mJ/m². Water contact angle on PU fell from 94.2° to 71.1° as hard-segment content rose from 22 to 77 wt%, so PU polarity tracks hard-segment content. — [Król et al., Colloid Polym. Sci. / PMC3602622](https://pmc.ncbi.nlm.nih.gov/articles/PMC3602622); [Springer s00396-012-2826-4](https://link.springer.com/article/10.1007/s00396-012-2826-4)
- Glass: clean soda-lime glass is a high-energy surface. Adsorbed water, increasing with relative humidity (1–95 % RH studied), converts it into one that "behaves as a low-energy surface". Its critical surface tension then falls progressively toward that of bulk water. The authors relate this to "the effect of moisture on the spreading or adhesion of resins to glass". — [Shafrin & Zisman 1967, J. Am. Ceram. Soc. 50:478, DOI 10.1111/j.1151-2916.1967.tb15166.x](https://doi.org/10.1111/j.1151-2916.1967.tb15166.x)
- Interfacial tensions measured by Spoerk et al. (room temperature unless noted, mN/m):

  | Pair | γ12 |
  |---|---|
  | PLA on glass mirror (70 °C platform) | 4.9 ± 2.1 |
  | rPP on glass mirror | 16.5 ± 1.1 |
  | rPP on rPP | ≈ 0 ("extensive welding") |
  | rPP on hPP | 0.3 ± 0.9 |
  | rPP on UHMW-PE | 1.5 ± 0.9 |
  | PP composite on UHMW-PE | 3.6 ± 0.7 |

  PP welds onto PP-based platforms "because the two materials have comparable polar and disperse fractions." — [Spoerk et al. 2018, Polymers 10:490 (MDPI)](https://www.mdpi.com/2073-4360/10/5/490/htm)

**Viscoelastic amplification (Gent–Schultz, Maugis–Barquins, Andrews–Kinloch family)**
- Gent and Schultz (1972) wrote the separation energy as G = W0[1 + Φ(v, T)]. Here W0 is the thermodynamic work of adhesion and Φ a dissipation function of crack speed v and temperature T. The thermodynamic part depends on the surface properties of both solids. The rheological part governs both spreading during contact and dissipation during separation. — [Huault et al. 2019, J. Food Sci. 84:499 (review of Gent & Schultz 1972), DOI 10.1111/1750-3841.14462](https://doi.org/10.1111/1750-3841.14462)
- Measured on interlinked SBR sheets: G = G0[1 + f(R, T)], with f "usually much larger than unity". As peel rate rose and temperature fell, G reached "as much as 1000 × G0 near the glass transition". f is "mainly governed by two parameters: peel rate R and temperature difference (T − Tg)". G0 scaled as ΔN·L^3/2 (Lake–Thomas), where ΔN is the density and L the length of interlinking chains. — [Chun & Gent 1996, J. Polym. Sci. B 34:2223, DOI 10.1002/(SICI)1099-0488(19960930)34:13<2223::AID-POLB11>3.0.CO;2-7](https://doi.org/10.1002/(SICI)1099-0488(19960930)34:13%3C2223::AID-POLB11%3E3.0.CO;2-7)
- Maugis–Barquins form, verified on two polyurethane strips: G − w = w·Φ(a_T·v). Here w is Dupré's energy and Φ depends on temperature only through the WLF shift factor a_T and the crack speed v. Peeling kinetics were predicted to better than 3 % reproducibility. — [Barquins 1984, J. Appl. Polym. Sci. 29:3269, DOI 10.1002/app.1984.070291106](https://doi.org/10.1002/app.1984.070291106)
- Pull-off of a viscoelastic adhesive from a rigid substrate collapsed onto one WLF rate–temperature master curve. "the strength of adhesion is due mainly to dynamic effects in the adhesive of a viscous nature." Strength increased as the adhesive layer got thinner. — [Gent 1971, J. Polym. Sci. A-2 9:283, DOI 10.1002/pol.1971.160090205](https://doi.org/10.1002/pol.1971.160090205)
- Example of the magnitude near Tg, for pressure-sensitive adhesives peeled at 5 mm/s:
  - Liquid-crystal-elastomer PSA: peak ≈ 2.1 kJ/m² at 0 °C (≈ Tg), 500 J/m² at 10 °C and 120 J/m² at room temperature, a 75 % drop within 10 K above Tg.
  - BPA PSA: peak 2.1 kJ/m² at 10 °C, 760 J/m² at room temperature.
  - Typical PSAs follow Γ ∝ V^n with n ≈ 0.1–0.6. The authors note "contact time has been found to significantly affect the adhesion strength of PSAs." — [Annapooranan et al. 2023, Adv. Funct. Mater. 34, DOI 10.1002/adfm.202309123](https://doi.org/10.1002/adfm.202309123)
- Rate switching in practice: a PDMS stamp/ink interface follows G_c = G0[1 + φ(v)]. It picks up inks at about 10 cm/s peel and releases them at about 1 mm/s. — [Li, Zhang & Wang 2024, Interdiscip. Mater. 3:29, DOI 10.1002/idm2.12139](https://doi.org/10.1002/idm2.12139)
- "Rheological model" framing: the Gent–Schultz model extends thermodynamic adhesion with energy dissipated in viscoelastic and plastic deformation in the adherends and at the crack tip. Pull-out of entangled connector chains adds further dissipation. — [Gutowski 2000, Angew. Makromol. Chem. 272:51](https://doi.org/10.1002/(SICI)1522-9505(19991201)272:1%3C51::AID-APMC51%3E3.0.CO;2-V)

**Mechanical interlocking and roughness**
- On a UHMW-PE platform, sanding raised Ra from 1.3 ± 0.1 to 9.7 ± 0.4 µm (irregularities up to ~130 µm). PP-composite shear-off force rose from 155.5 ± 11.2 N to 346.2 ± 81.3 N (>100 % increase). The authors cite better wetting, mechanical interlocks, larger contact area and more interfacial diffusion. — [Spoerk et al. 2018, Polymers 10:490](https://www.mdpi.com/2073-4360/10/5/490/htm)
- Prusa states that the powder-coated textured PEI sheet "does not need any separation layer" for very soft flex materials, and that prints "can be easily removed without damaging the surface". [VENDOR] — [Prusa Knowledge Base: Flexible materials](https://help.prusa3d.com/article/flexible-materials-tpu-tpe_2057)

**TPU bonding strongly to PEI (and glass); release agents**
- "Some very soft flex materials can bond to the bed too much and require the use of glue stick on the bed as a separator to prevent PEI damage." On smooth or satin sheets, apply glue stick or Kapton tape as a separation layer. Recommended bed for flex is 60–75 °C, with "bigger objects tend[ing] to need higher bed temperature". [VENDOR] — [Prusa: Flexible materials](https://help.prusa3d.com/article/flexible-materials-tpu-tpe_2057)
- Prusament TPU 95A guide [VENDOR] — [Prusa TPU 95A material guide](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4):
  - Nozzle 220–240 °C, bed 55–75 °C.
  - Smooth PEI is "Not recommended". Without a glue-stick separation layer, adhesion is too strong and removal damages the sheet.
  - Textured PEI is "Recommended", but adhesion may be too strong. If a part sticks, heat the sheet to 40 °C and use a spatula.
- A user printing TPU directly on the smooth sheet without glue pulled part of the sheet's PEI cover off when removing the print. [FORUM] [SNIPPET] — [Prusa forum: "sheet cover ripped off with tpu flex print"](https://forum.prusa3d.com/forum/english-forum-original-prusa-i3-mk4-assembly-and-first-prints-troubleshooting/sheet-cover-ripped-off-with-tpu-flex-print)
- PETG behaves the same way on clean smooth PEI: "great adhesion to a clean, degreased, smooth PEI sheet, making it extremely hard to remove". A PVA glue stick is the suggested separation layer; "the PVA glue melts at relatively low temperatures". [VENDOR] — [Prusa: Print surface preparation](https://help.prusa3d.com/article/print-surface-preparation_686951?product=mk3-9)
- NinjaTek recommends a bed from room temperature to 50 °C for NinjaFlex, with glue suggested. [VENDOR] — [NinjaTek NinjaFlex product page](https://ninjatek.com/products/filaments/ninjaflex) (as retrieved by the sibling TPU-bonding notes)
- Review statement: "TPUs show good adhesion to the build platform", but "high extrusion temperatures are required to overcome strong hydrogen bonding in TPUs." — [Bean & Long 2023, Polym. Int. 73:5, DOI 10.1002/pi.6584](https://doi.org/10.1002/pi.6584)
- Glue layers as release agents (Hirsch et al. 2025):
  - "Both PVA and PVP served as release agents for the printed part."
  - Applying glue raised bed surface energy from 13.99 to 63.16 mN/m. This increased wetting and contact area.
  - "Adhesives can also work as a release agent when the component is completed... In contrast, if the adhesion is very high, it can also make difficulties to remove the part."
  - For PETG, bed temperatures above 80 °C led to failure on PVA and PVP glue layers. — [Hirsch et al. 2025, DOI 10.1002/masy.70120](https://doi.org/10.1002/masy.70120)
- NinjaFlex 85A datasheet: tensile modulus 12 MPa, elongation at break 660 %, Tg −35 °C, melting point 216 °C (DSC), density 1.19 g/cm³. — [NinjaTek NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)
- PEI (Ultem) Tg = 217 °C, cited as the reason PEI's own printing beds run near 217 °C. — [Pritchard et al. 2026, Polym. Eng. Sci., DOI 10.1002/pen.71018](https://doi.org/10.1002/pen.71018)

**Other bed surfaces (weakly sourced)**
- BuildTak's composition is not disclosed. A RepRap wiki entry suggests glass-fibre-reinforced PEI with adhesive backing. It also cites an FTIR analysis indicating unfilled polycarbonate. Hobby guides describe Garolite (glass/epoxy laminate) as the best surface for nylon. They also say smooth PEI "works poorly" with nylon and that BuildTak and PEI can "permanently weld" to a print if the first layer is too close. [FORUM/VENDOR-grade] — [RepRap wiki: Bed material](https://reprap.org/wiki/Bed_material); [All3DP bed guide](https://all3dp.com/2/3d-printer-bed-how-to-choose-the-right-build-plate/); [MatterHackers bed surfaces](https://www.matterhackers.com/articles/3d-printing-essentials-bed-surface)
- The Spoerk et al. 2018 abstract states that inadequate first-layer adhesion "can result in poor printing quality or destroyed bed surfaces." — [Spoerk et al. 2018, Plast. Rubber Compos. 47:17, DOI 10.1080/14658011.2017.1399531](https://doi.org/10.1080/14658011.2017.1399531) [SNIPPET]

### Inferences
- **Derived OWRK work of adhesion** (W_a = 2[(γ1^Dγ2^D)^½ + (γ1^Pγ2^P)^½]), using Accu Dyne values with PU = TPU (30.8/8.6). Units mJ/m²:

  | Pair | W_a | γ12 |
  |---|---|---|
  | TPU–Kapton | 86.0 | ≈ 0.4 |
  | TPU–PET | 82.9 | – |
  | TPU–TPU (cohesion 2γ) | 78.8 | – |
  | ABS–Kapton | 90.7 | – |
  | PET–Kapton | 90.7 | – |
  | TPU–PVA glue layer (Hirsch 63.16 total / 25.17 polar) | 97.8 | 4.8 |
  | TPU–bare FR-4 (13.99 / 1.35) | 46.3 | 7.1 |
  | TPU–PEI film (polar 4.5; dispersive ASSUMED 40, not sourced) | ≈ 83 | – |

  Conclusion: W_a for TPU, PLA, ABS or PETG on PEI, polyimide or clean glass lies in roughly 0.07–0.10 J/m², varying by less than about ±15 % between beds. The near-zero TPU–polyimide γ12 says these surfaces are thermodynamically very compatible, much like the PP-on-PP "welding" case. Thermodynamics alone cannot explain the large practical differences between beds. Those come from contact formation (temperature and time), viscoelastic amplification, roughness, and thermal stresses.
- **Acid–base / hydrogen bonding (not captured by OWRK).** TPU carries urethane N–H donors and C=O acceptors. PEI has imide carbonyl and ether acceptors. Glass carries silanols. TPU therefore probably gains a specific acid–base contribution on PEI and clean glass beyond the dispersive/polar estimate. This is an inference consistent with the PU polarity–hard-segment trend and with the van Oss–Good framework above, but no measured TPU–PEI acid–base data were found.
- **Why TPU can tear PEI.** Four factors combine:
  - (i) W_a is as high as for any polymer.
  - (ii) TPU at 20–60 °C sits 55–95 K above its soft-segment Tg. Peeling a soft, highly extensible rubber dissipates energy in a large volume, so G ≫ W_a (Chun & Gent: f ≫ 1, up to 10³ near Tg).
  - (iii) TPU's low modulus (12 MPa) means almost no shrinkage stress on cooling (see Q4), so nothing pre-loads the interface.
  - (iv) The TPU itself does not fail cohesively (UTS 26 MPa, 660 % elongation).

  The weakest link is then the PEI film's lamination to the steel, or the PEI itself. A glue stick works because PVA/PVP is well wetted (high SFE, W_a ≈ 98 mJ/m²) yet soluble and cohesively weak, so failure moves into the glue layer.
- **Magnitude check for the simulator (derived, Kendall-type peel balance; standard formula recalled, not fetched).** For a thread bonded over contact width b and peeled at angle θ, F/b = G/(1 − cosθ). At 90° and b = 0.1–0.3 mm:

  | Interface G | F per contact |
  |---|---|
  | G = W_a ≈ 0.085 J/m² | ≈ 8.5–25 µN |
  | G = 10 J/m² | ≈ 1–3 mN |
  | G = 1000 J/m² | ≈ 0.1–0.3 N |

  For comparison, the thread's own weight is ρgπr² = 1190 × 9.81 × π × (0.25 mm)² ≈ 2.3 mN/m (2.3 µN per mm). Even purely thermodynamic adhesion over a 0.2 mm wide contact would hold several mm of hanging thread. Once viscoelastic amplification acts, a tie to the bed is effectively unbreakable by gravity or the thread's own tension.

### Gaps
- No measured surface energy (or OWRK split) was found for NinjaFlex or any TPU filament, nor for Ultem PEI sheet, textured powder-coated PEI, BuildTak, "PEO" sheets or borosilicate glass. Accu Dyne leaves the PEI polar/dispersive row blank. Hirsch gives only the PEI film's polar part (4.5 mN/m).
- No measured peel energy or shear strength for TPU on PEI, glass or textured PEI was found. Amplification factors for TPU at 20–60 °C are inferred from the Chun & Gent and PSA literature, not measured.
- Nothing citable was found on "PEO" build plates (composition or adhesion data).
- Glass chipping by PETG or TPU on removal is widely reported by users, but I found no citable source in this session.

---

## 2. The contact temperature at the polymer–bed interface: effusivity-weighted value, thin PEI coatings on spring steel, and its time evolution (worked numbers for a 210 °C melt on a 60 °C bed)

### Takeaway
At first contact the interface jumps to the effusivity-weighted mean T_i = (e_p·T_p + e_b·T_b)/(e_p + e_b) with e = (kρc_p)^½. For a 210 °C TPU melt on a 60 °C bed (derived):
- Thick PEI: ≈ 142 °C.
- Polyimide: ≈ 151 °C.
- Glass or borosilicate: ≈ 106 °C.
- Stainless steel: ≈ 71 °C.
- Carbon spring steel: ≈ 67 °C.
- Aluminium: ≈ 65 °C.

A 0.10–0.20 mm PEI film on spring steel holds the PEI value (~142 °C) only until the heat front crosses the film, about d²/α_PEI. The interface then falls toward the steel value. With d = 0.15 mm it reads ≈ 141 °C at 30 ms, ≈ 135 °C at 0.1 s, ≈ 117 °C at 0.3 s and ≈ 95 °C at 1 s. A thinner coat (0.05 mm) drops to ~120 °C by 30 ms. Glass a few mm thick holds ~106 °C for seconds.

At first touch the contact is not yet intimate. With contact conductances of 250–5000 W/m²K, the polymer-side surface stays 20–140 K hotter than the bed-side surface for 1–100 ms. This contact resistance keeps the melt's skin fluid long enough to wet.

### Cited Findings
- Effusivity e = (λρc_p)^½. For semi-infinite bodies in perfect contact, the contact temperature T_m = (e1T1 + e2T2)/(e1 + e2) is "valid for all times". It is "a good first guess for the initial contact temperature for finite bodies" (Carslaw & Jaeger; Baehr & Stephan). Tabulated effusivities in kJ·m⁻²·K⁻¹·s^−½: PVC 0.6, fused silica 1.5, stainless steel 316 7.23, aluminium 23.7, copper 36.9. — [Wikipedia: Thermal effusivity](https://en.wikipedia.org/wiki/Thermal_effusivity)
- PEI (Ultem 1000) thermal data:
  - Conductivity 0.22 W/m·K (ASTM C177) and 0.21 W/m·K (ISO 8302). Specific gravity 1.27.
  - Specific heat conflicts between sources: one datasheet gives 2000 J/kg·K (solid), SABIC lists 1800 J/kg·K for the melt, and a reference database gives 1050–1220 J/kg·K. [SNIPPET]
  - — [Plastics International Ultem datasheet](https://www.plasticsintl.com/media/d0wpdl3m/ultem-data-sheet.pdf); [SABIC Ultem (Material Data Center)](https://www.materialdatacenter.com/ms/en/tradenames/Ultem/Saudi+Basic+Industries+Corporation+%28SABIC%29/ULTEM™++Resin+3452+-+Americas/569db8c1/1140); [MakeItFrom PEI](https://www.makeitfrom.com/compare/Polyetherimide-PEI/Polyetherimide-PEI)
- TPU (Covestro Desmopan) thermal data: k 0.20–0.25 W/m·K at 20 °C and 0.17–0.20 at 80 °C; c_p 1.45–1.70 J/g·K at 20 °C, rising to 1.70–1.90 at 80 °C. No melt values were given. [SNIPPET, as retrieved by the sibling notes] — [Covestro: Thermal properties of TPU](https://solutions.covestro.com/en/highlights/articles/theme/product-technology/thermal-properties-tpu)
- Smooth PEI build-sheet film thickness [VENDOR]: 0.15 mm (Ultem PEI, 130 °C continuous rating) on 0.4 mm spring steel (3DEA). 0.17 mm on 0.5 mm spring steel (Fabreeko). Industrial PEI film is 0.175 mm ± 20 % (Goodfellow). No powder-coat thickness for textured PEI was given. — [3DEA double-sided PEI sheet](https://www.3dea.co.nz/shop/product/double-sided-pei-powder-coated-spring-steel-magnet-build-surface/); [Fabreeko dual PEI bed](https://fabreeko.com/collections/pei/products/fabreeko-cr-6-se-254-245-sized-dual-pei-bed); [Goodfellow PEI coil](https://www.goodfellow.com/usa/pei-coil-1000039272)
- Thermal contact conductance (h_c) values relevant to first contact:
  - Polymer melt on metal moulds (meta-analysis of 224 TCR values): "Typical values of TCR are on the order of 0.0002 m²K/W, corresponding to heat transfer coefficients of 5000 W/(m²K)". TCR falls with higher temperature and pressure and rises sharply once an air gap forms on cooling. — [Masato, Kazmer & Gruber 2023, Polym. Eng. Sci., DOI 10.1002/pen.26496](https://doi.org/10.1002/pen.26496)
  - Raising polymer melt temperature cut TCR from about 2.2×10⁻³ to 0.3×10⁻³ m²K/W (h_c ≈ 450 → 3300 W/m²K), attributed to lower viscosity giving more true contact. Solid ABS on Al6061 at 0.5–2.8 MPa gave h_c of about 140–190 W/m²K. — [Gruber et al. 2025, Polym. Eng. Sci., DOI 10.1002/pen.70028](https://doi.org/10.1002/pen.70028)
  - FFF: an ABS melt filament on a solid filament gave h_c ≈ 250 W/m²K (Costa et al., quoted by Thézé et al. [SECONDARY]). A calibrated filament–build-plate conductance of 86 W/m²K was used for ABS. — [Thézé et al. 2021, Polym. Eng. Sci. 62:336, DOI 10.1002/pen.25781](https://doi.org/10.1002/pen.25781); [Kapusuzoglu et al., arXiv 2608.18431](https://arxiv.org/abs/2608.18431)
  - With TCR, a 210 °C filament on a 100 °C substrate raised the substrate-side interface only to about 130 °C, versus a 155 °C perfect-contact mean. Thézé et al. describe "a large temperature discontinuity just after the contact". — [Thézé et al. 2021](https://doi.org/10.1002/pen.25781)

### Inferences
- **Derived effusivities** (W·s^½·m⁻²·K⁻¹; inputs k [W/m·K], ρ [kg/m³], c_p [J/kg·K]):

  | Material | k, ρ, c_p | e | α (m²/s) | Input status |
  |---|---|---|---|---|
  | TPU melt | 0.20, 1150, 1900 | ≈ 660 | 9.2×10⁻⁸ | Assumed melt values; Covestro solid data give 590–715 |
  | PEI | 0.22, 1270, 1100 | ≈ 550 | 1.6×10⁻⁷ | Sourced |
  | Kapton | 0.12, 1420, 1090 | ≈ 430 | – | Typical values, not verified this session |
  | Soda-lime glass | 1.0, 2500, 840 | ≈ 1450 | – | Wikipedia's fused silica 1.5 k agrees |
  | Borosilicate | 1.2, 2230, 830 | ≈ 1490 | 6.5×10⁻⁷ | Typical values, not verified |
  | Carbon spring steel | 50, 7850, 470 | ≈ 13,600 | 1.4×10⁻⁵ | Typical values, not verified |
  | Stainless | – | ≈ 7,200–8,000 | – | Wikipedia 7.23 k |
  | Aluminium | – | ≈ 20,000–23,700 | – | – |

  PLA, ABS and PETG melts have e ≈ 430–660 (sibling notes), so the numbers below apply to them within a few kelvin.
- **Derived instantaneous interface temperature** for a 210 °C melt on a 60 °C bed (perfect contact, semi-infinite):

  | Bed | T_i |
  |---|---|
  | Thick PEI | 141.6 °C |
  | Kapton | 150.8 °C |
  | Soda-lime glass | 107.0 °C |
  | Borosilicate | 106.1 °C |
  | Stainless | 71.4 °C |
  | Carbon steel | 67.0 °C |
  | Aluminium 6061 | 64.8 °C |

- **Derived transient through a PEI film on spring steel.** 1-D implicit finite-volume model with perfect contact. The TPU starts at 210 °C, either a 5 mm quasi-semi-infinite layer or a 0.5 mm slab (≈ thread diameter, insulated top). PEI is on 0.5 mm steel with the steel bottom held at 60 °C. Convection is neglected.

  Interface temperature (°C) vs time, 5 mm polymer:

  | Bed | 1 ms | 3 ms | 10 ms | 30 ms | 0.1 s | 0.3 s | 1 s | 3 s |
  |---|---|---|---|---|---|---|---|---|
  | PEI 0.05 mm / steel | 141.6 | 141.5 | 136.4 | 120.5 | 98.8 | 83.6 | 73.2 | 67.6 |
  | PEI 0.10 mm / steel | 141.6 | 141.6 | 141.5 | 138.7 | 123.0 | 102.8 | 85.1 | 74.8 |
  | PEI 0.15 mm / steel | 141.6 | 141.6 | 141.6 | 141.4 | 135.1 | 117.4 | 96.0 | 81.8 |
  | PEI 0.20 mm / steel | 141.6 | 141.6 | 141.6 | 141.6 | 139.8 | 127.5 | 105.5 | 88.4 |
  | PEI 0.30 mm / steel | 141.6 | 141.6 | 141.6 | 141.6 | 141.5 | 137.9 | 120.4 | 100.4 |
  | PEI 0.50 mm / steel | 141.6 | 141.6 | 141.6 | 141.6 | 141.6 | 141.5 | 136.1 | 118.9 |
  | Bare steel 0.5 mm | 67.0 | 67.0 | 66.2 | 63.8 | 61.8 | 61.0 | 60.6 | 60.3 |
  | Borosilicate 4 mm | 106.1 | 106.1 | 106.1 | 106.1 | 106.1 | 106.1 | 106.1 | 106.1 |
  | Aluminium 6 mm | 64.8 | 64.8 | 64.8 | 64.8 | 64.8 | 64.2 | 62.3 | 61.2 |

  With the 0.5 mm polymer slab the values are identical up to 0.3 s. At 1 s / 3 s they are lower because the thread's finite heat content drains:

  | Bed | 1 s | 3 s |
  |---|---|---|
  | PEI 0.05 mm | 72.1 | 62.7 |
  | PEI 0.10 mm | 83.7 | 66.5 |
  | PEI 0.15 mm | 94.5 | 71.3 |
  | PEI 0.20 mm | 104.1 | 76.5 |
  | PEI 0.30 mm | 119.0 | 87.3 |
  | PEI 0.50 mm | 134.7 | 105.5 |
  | Borosilicate | 104.8 | 94.9 |

  Rules of thumb (derived):
  - The plateau at the PEI value lasts about 0.1–0.2·d²/α_PEI. With α_PEI ≈ 1.6×10⁻⁷ m²/s, d²/α ≈ 16 ms (0.05 mm), 64 ms (0.10), 0.14 s (0.15), 0.26 s (0.20), 0.57 s (0.30) and 1.6 s (0.50).
  - Late-time, the film acts as a series resistance d/k_PEI. For 0.15 mm that is 6.8×10⁻⁴ m²K/W, equivalent to h ≈ 1500 W/m²K.
  - The image-reflection coefficient Γ = (e_PEI − e_steel)/(e_PEI + e_steel) ≈ −0.92, so once the front reaches the steel the interface is pulled almost all the way to the steel value.
  - Cautions: in reality the steel sheet sits on a magnetic sticker and an aluminium heater, which adds resistance below the steel. The 1-D model is valid while the TPU penetration depth √(α_TPU·t) (≈ 30 µm at 10 ms, 95 µm at 0.1 s, 0.3 mm at 1 s) is smaller than the contact half-width. For a round thread with a narrow contact strip, the polymer side therefore cools faster than shown after roughly 0.1 s (2-D effect).
- **Derived effect of first-contact conductance** (0.5 mm polymer on 0.15 mm PEI over steel). Each cell is polymer-side / bed-side surface temperature in °C:

  | h_c (W/m²K) | 0.1 ms | 1 ms | 10 ms | 0.1 s | 1 s |
  |---|---|---|---|---|---|
  | 5000 | 199/73 | 183/92 | 162/117 | 145/127 | 103/93 |
  | 1000 | 208/63 | 203/69 | 191/83 | 169/103 | 127/88 |
  | 250 | 209/61 | 208/62 | 204/67 | 194/78 | 167/76 |

  The polymer-side skin therefore stays above about 160–200 °C for the first ~10–100 ms however cold the bed's effusivity would pull a perfect contact. Wetting, which reduces TCR, and cooling are coupled. This is the same physics as the injection-moulding TCR literature, where hotter melt gives lower TCR.
- **Comparing beds for the simulator.**
  - On PEI-coated steel, a perfectly wetted interface sees ~140 °C for tens of ms, then decays to ~100 °C by ~0.3–1 s and toward the bed set-point over seconds.
  - On glass it stays near ~105 °C for seconds, until the thread itself cools.
  - On bare metal or aluminium it is within ~5–7 K of the set-point immediately.

  The heated bed's set-point mainly sets the late-time interface temperature, the one that matters for the interface's viscoelastic state at removal and for shrinkage stress. The coating and the melt temperature set the early-time temperature, the one that matters for wetting.

### Gaps
- No measured interface temperatures for a polymer thread or road on PEI-coated spring steel or on glass beds were found (no thermocouple or IR data at the bed interface).
- Powder-coat (textured PEI) thickness and thermal properties, BuildTak thickness and conductivity, magnetic-sticker resistance, and borosilicate bed thickness were not found in citable form. The thermal properties of spring steel, borosilicate and Kapton used above are typical values not verified this session.
- No TPU melt k, ρ or c_p at 200–230 °C, and no latent heat of hard-domain ordering, were found. Ordering exotherms would slightly slow the interface cooling.

---

## 3. How adhesion depends on bed temperature (relative to Tg), melt temperature, contact/wetting time and contact pressure

### Takeaway
For rigid amorphous polymers, bed adhesion rises with bed temperature and jumps when the bed is set slightly above the polymer's Tg (PLA ~60 °C, ABS ~105–110 °C), plateauing about 10–20 K above Tg (Spoerk et al. 2018 [SECONDARY]). Above Tg the first layer stays rubbery: it keeps spreading, increases true contact area, and relaxes rather than accumulating shrinkage stress.

Practical optima:

| Material | Bed temperature |
|---|---|
| PLA | 60–70 °C |
| PETG | 70–80 °C (weak below 60 °C) |
| ABS | 100–130 °C (on PEI film, 120–130 °C needed) |
| TPU | 50–75 °C (vendors); one thesis found ~50 °C optimal |

TPU's soft phase is rubbery at any bed temperature (Tg −35 °C), so the "above Tg" rule is automatically met. Higher bed temperatures for TPU mostly help large parts.

Higher melt temperature and a thinner, more squashed first layer raise adhesion through hotter, longer wetting and more contact area. First-layer thickness was the strongest single factor for PP. A free-falling thread has none of the nozzle squash: its contact pressure is only capillary (~100 Pa, derived). Its bond therefore depends on wetting during the brief hot window.

### Cited Findings
**Bed temperature relative to Tg**
- Spoerk et al. 2018 studied PLA and ABS on two standard beds (glass and polyimide film) with an in-house adhesion device and contact angles. They found a "significant increase in adhesion forces" when the bed is slightly above the material's glass transition temperature. — [Spoerk et al. 2018, Plast. Rubber Compos. 47:17, DOI 10.1080/14658011.2017.1399531](https://doi.org/10.1080/14658011.2017.1399531) [SNIPPET; full text 403]
- Review of that paper [SECONDARY], with Tg drawn at 60 °C for PLA and 110 °C for ABS:
  - "In the case of PLA, the adhesion force linearly increases up to the Tg of 60 °C, due to continuously enhanced chain mobility... whereas above Tg, an abrupt increase in the adhesion force can be observed, reaching a plateau above 70 °C–80 °C."
  - Generally "the deposition plate temperature is generally set at temperatures slightly higher than the Tg of the printed polymer." — [Zerriouh et al. 2025, Macromol. Mater. Eng. 310, DOI 10.1002/mame.202500172](https://doi.org/10.1002/mame.202500172)
- Second review of the same work [SECONDARY]:
  - PLA on glass at a 50 °C bed showed gaps, a reduced contact area and an adhesion force of 55 ± 16 N.
  - "ABS printed on PI film at 70 °C had a better contact... and a good adhesion force (650 ± 17 N)".
  - "elevating the bed temperature above the glass transition temperature enhances the contact area and minimizes the surface tension between the printed layers of materials and the bed surface."
  - Possible transcription error in the review: 70 °C is well below ABS's Tg, so this pairing probably refers to PLA on PI. The original was not accessible to check. — [Pazhamannil et al. 2022, Polym. Eng. Sci. 62:1356, DOI 10.1002/pen.25948](https://doi.org/10.1002/pen.25948)
- Spoerk's group treats 200 N (their shear-off device) as the minimum for reliable adhesion, based on the PLA/ABS work. Forces above 1000 N indicate welding. Printing "directly above the glass transition temperature" gave the highest adhesion for PLA and ABS. This "cannot be used for PP because of PP's low Tg." — [Spoerk et al. 2018, Polymers 10:490](https://www.mdpi.com/2073-4360/10/5/490/htm)
- Hirsch et al. 2025, FR-4 base with PVA, PVP or PEI-film surfaces:
  - "print bed adhesion is especially dependent on the print bed temperature." This is attributed to chain mobility, "better diffusion and interaction at the interface", and to the observation that "increasing the bed temperature above the Tg of the printing materials reduces the surface tension between the printing bed and the part."
  - ABS on PEI film failed below 100 °C. It still failed at 110–120 °C with a 260 °C nozzle, and succeeded only at 120–130 °C bed with a 270 °C nozzle.
  - PETG: bed below 60 °C gave weak adhesion. The PEI film needed 70 °C, and PVA/PVP layers failed above 80 °C.
  - PA12 on PEI film could not be printed below about 130 °C; parts detached during or just after printing.
  - Maximum interfacial shear strengths, all with PVA: ABS 5.3 MPa (bed 120 °C, nozzle 260 °C); PETG 2.5 MPa (bed 80 °C, nozzle 245 °C); PA12 7.3 MPa (bed 110 °C, nozzle 275 °C).
  - The first layer was 0.35 mm, printed at 20 mm/s. — [Hirsch et al. 2025, DOI 10.1002/masy.70120](https://doi.org/10.1002/masy.70120)
- HIPS reached "optimal and stable" adhesion only on PEI at 105 °C. Ultrabed and glass plates did not perform adequately. A companion thesis reports optimal bed temperatures of 70 °C for PETG and 50 °C for TPU. PP did not adhere well to any plate tested. [SNIPPET] — [Santoso & Sugijopranoto, J. Rekayasa Mesin 20(3)](https://jurnal.polines.ac.id/index.php/rekayasa/article/view/6716); [UGM thesis](https://etd.repository.ugm.ac.id/home/detail_pencarian_downloadfiles/1443762)
- TPU vendor windows [VENDOR]: Prusa flex 60–75 °C, Prusament TPU 95A 55–75 °C, NinjaFlex room temperature to 50 °C with glue. — [Prusa flex](https://help.prusa3d.com/article/flexible-materials-tpu-tpe_2057); [Prusa TPU 95A](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4); [NinjaTek](https://ninjatek.com/products/filaments/ninjaflex)
- In PEI (Ultem) printing itself, beds are conventionally run near PEI's own Tg (217 °C) "to maximize adhesion". For a TLCP composite, "acceptable adhesion could be achieved at bed temperatures as low as 80 °C, although adhesion was inconsistent", and 120 °C (near the TLCP Tg of ~140 °C) was chosen. — [Pritchard et al. 2026, DOI 10.1002/pen.71018](https://doi.org/10.1002/pen.71018)

**Melt (nozzle) temperature, flow, first-layer thickness (pressure), roughness**
- PP composite on UHMW-PE at a 50 °C platform. Shear-off force (N) by nozzle temperature, flow and first-layer thickness:

  | Flow | Layer | 200 °C | 230 °C |
  |---|---|---|---|
  | 1.6 mm³/s | 0.1 mm | 68.0 ± 16.9 | 116.8 ± 17.7 |
  | 1.6 mm³/s | 0.2 mm | 26.3 ± 5.4 | 45.4 ± 8.4 |
  | 2.4 mm³/s | 0.1 mm | 155.5 ± 14.0 | 155.5 ± 11.2 |
  | 2.4 mm³/s | 0.2 mm | 14.5 ± 4.0 | 88.4 ± 15.9 |

  Regression: F_ad^0.5 = 21.22 − 0.05A + 2.79B − 231.17C + 0.84AC (R² = 0.90), with A = nozzle temperature, B = flow, C = first-layer thickness. First-layer thickness has the largest, negative effect. On an hPP platform, layers thinner than 0.1 mm welded (>1000 N), and layers thicker than 0.2 mm warped. Adhesion rose with platform temperature (around 70 N in the lower range, called insufficient). — [Spoerk et al. 2018, Polymers 10:490](https://www.mdpi.com/2073-4360/10/5/490/htm)
- Nozzle temperature can act either way: for ABS "a higher printing temperature led to a reduced interfacial shear strength", whereas for PETG "an increase in the printing temperature resulted in higher interfacial shear strength values." — [Hirsch et al. 2025](https://doi.org/10.1002/masy.70120)
- The contact-angle-derived interfacial tension between PLA and glass was measured with the platform at 70 °C (4.9 ± 2.1 mN/m). — [Spoerk et al. 2018, Polymers](https://www.mdpi.com/2073-4360/10/5/490/htm)

**Contact (dwell) time, rate, and the PSA analogy**
- For pressure-sensitive adhesives, "contact time has been found to significantly affect the adhesion strength". Peel energy depends on rate as Γ ∝ V^n, with n ≈ 0.1–0.6 for ordinary PSAs. — [Annapooranan et al. 2023](https://doi.org/10.1002/adfm.202309123)
- Dahlquist criterion: tack is lost when the storage modulus G′ exceeds about 10⁵ Pa (at contact time scales of ~1 s). A PSA is characterized by its "ability to interact with the surface of another material after a brief contact at low pressure". — [Huault et al. 2019](https://doi.org/10.1111/1750-3841.14462)
- Injection-moulding contact (melt on metal): TCR falls with higher melt temperature and pressure, through lower viscosity and better surface replication. That is, true contact area grows with temperature and pressure. — [Masato et al. 2023](https://doi.org/10.1002/pen.26496); [Gruber et al. 2025](https://doi.org/10.1002/pen.70028)

### Inferences
- **Why "just above Tg" is optimal for PLA, ABS and PETG.** After the first ~0.1–1 s the interface temperature relaxes to roughly the bed set-point (Q2). If the bed is below Tg, the polymer at the interface vitrifies within that time, while the rest of the road is still shrinking. Stress then concentrates at road ends and edges and peels them, and contact is lost at gaps. If the bed is above Tg, the first layer stays rubbery: it keeps creeping into contact (larger true area, lower apparent γ12) and shrinkage stresses relax. Far above Tg the polymer becomes so soft that the part sags or the gain plateaus; also, peel energy in the Gent–Schultz sense falls with T − Tg, as in the PSA data. The plateau 10–20 K above Tg is consistent with this picture.
- **TPU.** The soft phase is ≥ 85 K above Tg at any bed from 50 to 75 °C. The relevant transitions are hard-domain softening and ordering instead: H-bond dissociation begins around 60 °C, and on cooling, hard-domain re-formation occurs around 145–160 °C (sibling TPU notes, citing [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)). A 50–75 °C bed therefore keeps the soft TPU compliant (helping contact and relaxation) without any glass-transition effect. Its main job is to keep large flat parts from curling. The vendor note that bigger objects need hotter beds is consistent with this. Raising the bed further mainly lengthens the time the interface spends above ~100 °C, but the PEI or glass side never softens (PEI Tg 217 °C). There is no interdiffusion into PEI or glass, so no welding regime analogous to PP-on-PP exists. The bond remains a surface-contact (physisorption plus hydrogen-bond) bond amplified by TPU's viscoelastic losses.
- **Contact pressure for a falling thread (derived).**
  - Thread weight per unit length is 2.3 mN/m. Over a contact width of ~0.1–0.3 mm that is ~8–23 Pa of apparent pressure.
  - Momentum flux of the arriving thread: ρU² ≈ 1190 × (0.03)² ≈ 1 Pa. The thread also falls 1.5 mm, giving a free-fall speed ≈ √(2gh) ≈ 0.17 m/s if not tension-limited, so ρv² ≲ 35 Pa.
  - Capillary (Laplace) pressure γ/r ≈ 0.03 N/m / 0.25 mm ≈ 120 Pa, taking γ ≈ 27–35 mN/m from the PLA melt value. This dominates.

  These pressures are 3–4 orders of magnitude below the squash pressures in nozzle-pressed FFF first layers, where Spoerk found first-layer thickness to be the strongest factor. For the simulator, bed adhesion of a falling thread should therefore be modelled as wetting-limited, not pressure-limited.
- **Wetting-time scales (derived, order of magnitude).**
  - Viscous filling of surface asperities of size λ under capillarity takes t ≈ ηλ/γ. With η = 10²–10³ Pa·s (assumed hot-TPU range) and γ ≈ 0.03 N/m: λ = 1 µm (smooth PEI or glass) needs ~3–30 ms; λ = 10–50 µm (textured powder coat) needs ~0.03–1.7 s.
  - So smooth surfaces reach molecular contact within the first tens of ms, while the polymer-side skin is still at 160–200 °C (Q2). Textured surfaces are only partly filled before the melt stiffens, giving contact on peaks plus interlocking. That matches Prusa's experience that textured PEI holds TPU well but releases it without damage.
  - Macroscopic spreading of the whole contact patch by capillarity (speed ~γ/η ≈ 0.03–0.3 mm/s) is much slower than the hot window. The contact width of a non-squashed thread is therefore set by its landing/settling mechanics and gravity, not by spreading.

### Gaps
- The original Spoerk et al. (2018) curves (adhesion force vs bed temperature for PLA and ABS on glass and polyimide) could not be read. Values above are from two reviews, one with a probable transcription error.
- Kujawa ("The influence of first layer parameters on adhesion between the 3D printer's glass bed and ABS") was found only as a reference title [SNIPPET]. Laumann's TU Darmstadt dissertation (FFF bed adhesion) was blocked. A Fischer study on bed adhesion was not found.
- No study measured TPU bed adhesion versus bed temperature, nozzle temperature or dwell time beyond the vendor windows and one thesis value (50 °C optimum).
- No TPU melt surface tension was found. γ ≈ 27–35 mN/m is borrowed from PLA melt and solid PU values.
- No measured viscosity or G′(T) for NinjaFlex between 60 and 210 °C was found (see sibling `tpu_bonding.md` gaps). This is the most important missing input for a wetting or tack threshold.

---

## 4. What happens on cooling: does bed adhesion grow or fall as the part cools? Is a hot, freshly laid thread weaker or stronger than after cooling to bed temperature?

### Takeaway
Two effects compete on cooling. First, the interface's intrinsic toughness G rises as the polymer stiffens and its viscoelastic losses grow toward Tg (Gent–Schultz). Second, thermal-contraction mismatch builds stress that loads the interface from the edges.
- Rigid polymers (PLA, ABS, PETG): mismatch stress on cooling from bed to room temperature can reach several MPa. This produces warping during printing if the bed is below Tg, and makes PLA "pop off" glass or flexed PEI when cold. Their effective adhesion falls on cooling to room temperature.
- TPU (E ≈ 12 MPa): mismatch stress is ~0.1 MPa (derived) and the stored energy far too small to debond. Adhesion grows monotonically on cooling, from a liquid-like, cohesively weak contact at 200 °C to a strongly amplified rubber bond at 60 °C and room temperature. That is why TPU parts do not self-release and can tear PEI.
- A freshly laid hot thread is therefore weaker than after cooling to bed temperature. It fails cohesively and flows; it does not debond at the interface.

### Cited Findings
- Warping and detachment in FFF stem from "shrinkage of the cooling component just after the first layers are deposited onto the printing bed, creating warping deformations, especially around the edges of the first base layer," leading to lift-up at corners. PA12 parts detached "during or just after the printing was completed" at bed temperatures of 100–120 °C on PEI film. — [Hirsch et al. 2025](https://doi.org/10.1002/masy.70120)
- "A low temperature increases the risk of contraction and detachment of the first layer due to the internal stresses." Keeping the plate near Tg "allows the part to cool gradually, helping to reduce thermal gradients and internal stresses," whereas below Tg "the lower layers of the part cool rapidly and become rigid, creating significant thermal gradients... uneven contractions and increases internal stresses, leading to warping." — [Zerriouh et al. 2025](https://doi.org/10.1002/mame.202500172)
- Prusa removal instruction [VENDOR]: "always remove the prints by removing and bending the sheet only after they are cooled down." For TPU on textured PEI that resists removal, Prusa says to reheat the sheet to 40 °C and use a spatula. — [Prusa: Print surface preparation](https://help.prusa3d.com/article/print-surface-preparation_686951?product=mk3-9); [Prusa TPU 95A guide](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4)
- User reports [FORUM]: PLA "just pops off the clean glass when cooled to room temp" if the bed was ≥ 45 °C during printing. Glass with salt-water or hairspray films releases parts "by themself after cooling". Freezing the plate releases stubborn parts through the contraction cycle. PETG "probably doesn't shrink enough to release on its own". (A claimed "~2 % PLA, ~8 % ABS" shrinkage in one post is not credible as thermal contraction and should not be used.) — [Ultimaker community: PLA stuck to glass](https://community.ultimaker.com/topic/43904-pla-print-stuck-to-glass-plate/); [Ultimaker community: "crazy stuck"](https://community.ultimaker.com/topic/6769-crazy-stuck/); [Simplify3D forum](https://forum.simplify3d.com/viewtopic.php?p=57031)
- TCR between a polymer and a metal mould "rises sharply once an air gap forms on cooling", i.e. once shrinkage separates the surfaces. — [Masato et al. 2023](https://doi.org/10.1002/pen.26496)
- Thermoplastics have linear expansion coefficients of about 0.6–2.3 × 10⁻⁴ K⁻¹ (60–230 µm/m·K). — [Omnexus/SpecialChem CLTE guide](https://omnexus.specialchem.com/polymer-property/coefficient-of-linear-thermal-expansion). Among 3D-printed thermoplastics, PP, TPU and polyamide had the highest CLTE, and semicrystalline polymers exceeded amorphous ones. [SNIPPET] — [Thermal properties of 3D printed products from the most common polymers](https://www.bohrium.com/paper-details/thermal-properties-of-3d-printed-products-from-the-most-common-polymers/817406942996594689-4134)
- Peel energy of soft adhesives rises as temperature falls toward Tg, by up to 10³ × G0 (Chun & Gent). In PSAs it peaks near Tg and falls steeply above it. — [Chun & Gent 1996](https://doi.org/10.1002/(SICI)1099-0488(19960930)34:13%3C2223::AID-POLB11%3E3.0.CO;2-7); [Annapooranan et al. 2023](https://doi.org/10.1002/adfm.202309123)
- NinjaFlex 85A: tensile modulus 12 MPa, elongation at break 660 %. — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)

### Inferences
- **Derived mismatch stress, cooling 60 → 20 °C (ΔT = 40 K).** Stress σ ≈ E·Δα·ΔT for a bonded film on a rigid bed. Inputs except TPU's modulus are typical values, not verified this session: E_PLA ≈ 3.5 GPa, α_PLA ≈ 70×10⁻⁶ K⁻¹, α_TPU ≈ 150–200×10⁻⁶ K⁻¹, α_soda-lime glass ≈ 9×10⁻⁶, α_borosilicate ≈ 3.3×10⁻⁶, α_steel ≈ 12×10⁻⁶ K⁻¹.

  | Case | Δα (×10⁻⁶ K⁻¹) | σ | Strain energy release rate G_th ≈ σ²h/(2E) |
  |---|---|---|---|
  | PLA on glass | ≈ 60 | ≈ 3.5 GPa × 60×10⁻⁶ × 40 ≈ 8 MPa | ≈ 2 J/m² for a 0.2 mm layer |
  | TPU on steel or glass | ≈ 140–190 | ≈ 12 MPa × (140–190)×10⁻⁶ × 40 ≈ 0.07–0.09 MPa | ≈ 0.1–0.2 J/m² for a 0.5 mm strand |

  A G_th of ~2 J/m² for PLA is comparable to the interfacial toughness of a glassy polymer on glass, so self-release on cooling is plausible. TPU's G_th is below even W_a once amplification is counted, so it never self-releases. Flexing a spring-steel sheet adds a large bending mismatch strain. That releases rigid parts but not a compliant TPU layer, which just follows the bend.
- **Hot vs cooled thread (inference).**
  - At ~200 °C the TPU is a liquid of low viscosity. Pulling it off the bed fails cohesively in the melt (necking and flow) at forces ~ viscous stress × area. There is no interfacial debond, and "adhesion" in the fracture sense is small.
  - As it cools through ~150 °C, hard domains re-form and G′ rises steeply (sibling notes report up to ~10³ × in model TPUs). The contact made while hot is frozen in, and G = W_a(1 + Φ) grows because Φ rises as T falls toward Tg.
  - At bed temperature (60 °C) TPU is still rubbery and lossy, and at room temperature more so (55 K above Tg). Adhesion should keep increasing toward room temperature, with no glassy transition to embrittle the interface.
  - For PLA, PETG and ABS, adhesion during printing peaks with the interface held above Tg. After the part cools below Tg to room temperature, mismatch stress lowers the effective adhesion and can trigger release. Prusa's advice to remove only after cooling exploits this.
- **Simulator implication.** A bed contact for TPU should strengthen monotonically with time after landing. It is weak and fluid-like for the first ~0.01–0.1 s (the thread can still slide or roll, or detach if pulled), then becomes effectively a no-slip, unbreakable tie once the contact skin drops below ~150 °C. No release on cooling should be modelled for TPU. For PLA-like materials on glass, release is a room-temperature post-print effect, irrelevant during printing.

### Gaps
- No measured bed-adhesion force versus time after deposition (or versus cooling temperature) was found for any material. No measurement compares hot versus cooled adhesion for the same sample.
- CTE values for NinjaFlex, PLA, PETG and the bed materials were not obtained from primary datasheets in this session (only ranges and rankings).
- No source quantifies how much PEI-sheet flexing reduces adhesion, or the PEI film's lamination strength to steel. That lamination strength sets the "TPU tears PEI" limit.

---

## 5. Is there a threshold below which a landed thread does not stick (e.g., interface temperature below a flow temperature)? For TPU, what is it likely to be?

### Takeaway
No source gives a measured sticking threshold for FFF bed contact. The literature supports a soft threshold, not a sharp one:
- For rigid polymers, adhesion collapses when the bed (and hence the late interface) is below Tg. Spoerk's PLA data show only low adhesion below 60 °C, and PLA at a 50 °C glass bed gave 55 N against a 200 N reliability threshold [SECONDARY].
- Cold, glassy contact gives essentially no tack, by the Dahlquist rule: modulus above ~10⁵ Pa means no tack.

For TPU, three regimes are inferred:
- (a) Wetted bond: the polymer-side skin stays above roughly the hard-domain re-formation range (~150–180 °C) for the first ~10–100 ms. This happens on PEI or glass, helped by first-contact TCR, and gives a strong, permanent bond.
- (b) Partial bond: the thread arrives already skinned and cooled, with a surface temperature of roughly 100–150 °C. Wetting is incomplete, so the bond is weaker and patchy.
- (c) Dry elastic contact: a fully cooled thread, with E ≈ 12 MPa ≫ 10⁵ Pa. This gives only JKR-type van der Waals adhesion (~W_a ≈ 0.08 J/m² over a small contact). It holds µN per mm, enough to hold a thread lying on the bed against gravity but trivially peeled.

For a 210 °C TPU thread that has fallen only 1.5 mm (≈ 0.02–0.2 s in flight), the skin is still near the melt temperature on landing. Every bed type from steel to glass should therefore stick.

### Cited Findings
- Dahlquist criterion: adhesive (tack) properties are lost when the storage modulus exceeds 10⁵ Pa. — [Huault et al. 2019](https://doi.org/10.1111/1750-3841.14462)
- PLA on glass at a 50 °C bed (below Tg): visible gaps, reduced contact, 55 ± 16 N [SECONDARY]. Spoerk's group sets 200 N as the minimum for reliable adhesion. — [Pazhamannil et al. 2022](https://doi.org/10.1002/pen.25948); [Spoerk et al. 2018, Polymers](https://www.mdpi.com/2073-4360/10/5/490/htm)
- A PP composite "does not adhere to UHMW-PE at room temperature" platform under settings that gave 45.0 ± 13.0 N on hPP. That is a practical no-stick threshold set by platform temperature and chemistry. — [Spoerk et al. 2018, Polymers](https://www.mdpi.com/2073-4360/10/5/490/htm)
- ABS on PEI film did not adhere below a 100 °C bed, and needed 120–130 °C plus a 270 °C nozzle. PETG adhered weakly below 60 °C. — [Hirsch et al. 2025](https://doi.org/10.1002/masy.70120)
- Strand-sintering analogue: for ABS P400, "neck growth becomes negligible at temperatures below 200 °C", called the "critical sintering temperature". The analogous flow-limited threshold exists for any viscous contact. — [Sun et al. 2003, SFF Symposium](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf) (as retrieved by sibling notes)
- TPU structure [as retrieved by sibling notes]:
  - In a ~30 wt % hard-segment MDI/BDO TPU, hard domains dissolve at ~185 °C on heating and re-form at ~145 °C on cooling (20 K/min).
  - Hard-domain H-bonds begin dissociating around 60 °C. — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
  - 10–20 °C below the TPU melting temperature, hard-block morphology keeps evolving, raising elasticity and viscosity with time. — [Lu, Kalyon et al. 2003, Polym. Eng. Sci. 43:1863, DOI 10.1002/pen.10158](https://doi.org/10.1002/pen.10158)
  - NinjaFlex DSC melting peak is 216 °C, and the recommended nozzle temperature 225–250 °C. — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)
- Users print TPU successfully on room-temperature to 50 °C beds with glue (NinjaTek) and on 55–75 °C PEI and textured sheets (Prusa) [VENDOR]. In practice, a hot TPU thread sticks to essentially every common bed surface. — [NinjaTek](https://ninjatek.com/products/filaments/ninjaflex); [Prusa TPU 95A](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4)

### Inferences
- **Which temperature controls sticking?** For a glassy or ceramic bed (PEI Tg 217 °C, glass), the bed never softens. Sticking is decided on the polymer side: is its skin fluid enough, for long enough, to replicate the bed surface at the asperity scale? The relevant temperature is the polymer-side surface temperature during the first ~1–100 ms, set by melt temperature, flight cooling and first-contact TCR. It is not the perfect-contact effusivity mean. The later interface temperature (≈ bed set-point after ~1 s) controls the viscoelastic amplification and the shrinkage stress (Q3, Q4), not whether contact forms.
- **Likely TPU thresholds (inferred, to be calibrated).**
  - Full wetting needs the skin to stay above roughly 150–180 °C for at least the asperity-filling time (~3–30 ms on smooth PEI or glass). Below ~145–160 °C, hard domains re-form on cooling and G′ rises steeply. NinjaFlex's DSC peak (216 °C) suggests its hard phase orders somewhat higher than the 30 wt % model TPU. The range is uncertain by ±20 K.
  - Below ~100–120 °C the TPU skin is a physically cross-linked rubber. Further contact growth is elastic or JKR-like and slow creep, not flow.
  - A cold (≤ 60 °C) TPU thread pressed lightly on PEI or glass gives only weak, dry rubber–glass adhesion (W_a-level, µN/mm). It is not zero, because a soft rubber on a smooth surface always has some JKR adhesion.
- **Flight cooling check (derived, rough).** A material element needs ~0.02–0.2 s to reach the bed: ≈ 0.018 s in free fall over 1.5 mm, ≈ 0.05 s for a straight 1.5 mm path at 30 mm/s, and longer if the hanging thread is curved or coiled, making its path longer than 1.5 mm. With h ≈ 100–200 W/m²K (sibling notes) and lumped time constant τ = ρc_pR/(2h) ≈ 2.2×10⁶ × 0.25 mm / (2 × 150) ≈ 1.8 s, the thread loses only ~3–10 % of its excess temperature in flight. Surface cooling is a bit faster than the lumped estimate. It lands with its skin near 200 °C, well inside regime (a) for every bed type, including bare steel or aluminium, where first-contact TCR keeps the skin hot for ~10 ms.
- **Suggested rule set for the discrete-rod simulator (derived synthesis; parameters to calibrate):**
  1. At landing, compute the polymer-side skin temperature T_s(t). Use the effusivity mean as the floor and add a first-contact TCR with h_c ≈ 250–5000 W/m²K. Alternatively, use the tables in Q2 for the bed type.
  2. Mark the node as wetted (bonded) if T_s stays above T_wet ≈ 150–180 °C (TPU) for at least t_wet ≈ 5–30 ms on a smooth bed. Use ≈ 0.1–1 s, or a reduced bond fraction, on textured coats. Equivalently, integrate a wetting degree D_w = ∫ dt / t_wet(T_s) with t_wet(T) ∝ η(T). For PLA, PETG and ABS, use T_wet ≈ the strand-weld "critical sintering"-type temperature, plus the requirement that the bed set-point be ≥ Tg for a lasting bond.
  3. Bond strength grows with time after wetting: G(t) = G_W·[1 + Φ(T_i(t))], with G_W ≈ 0.08 J/m² and Φ growing from ~0 at the melt temperature to ~10²–10³ at bed temperature for TPU. In practice, switch the node to a no-slip, unbreakable tie once T_i falls below ~150 °C. This matches the existing "no-slip strand ties" approach in the codebase.
  4. Non-wetted contacts (cold or skinned thread) get JKR-level adhesion only: G ≈ W_a ≈ 0.08 J/m², i.e. tens of µN per contact, plus friction.
  5. Model no release on cooling for TPU. Rigid materials' cold release happens only after printing.

### Gaps
- No direct measurement exists of a minimum interface or skin temperature for bed adhesion, for any FFF material or for TPU.
- No G′(T) or viscosity data for NinjaFlex between 60 and 210 °C were found. These are needed to place T_wet (Dahlquist crossing) and t_wet(T) quantitatively.
- No data exist on first-contact TCR for a falling (unpressed) melt thread on PEI, glass or steel. The 250–5000 W/m²K range is borrowed from FFF road and injection-moulding studies.
- The effect of thread skin oxidation or moisture (TPU is hygroscopic) on bed wetting was not investigated.
