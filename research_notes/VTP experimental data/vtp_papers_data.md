# VTP papers from the Lipton lab: process settings and quantitative results

Compiled 2026-12-14 for comparing the VTP2 thread-printing simulator against experiment.

Conventions in these notes:
- **[est.]** means I read the value off a figure (scale bar, axis or photo). It is not printed in the paper. Uncertainty is roughly ±15–25 % unless I say otherwise.
- **[computed]** means I derived the value from numbers the paper gives. The assumptions are stated next to it.
- Page numbers are the proceedings or journal page numbers printed on the page.

---

## 0. Definitions used across the group (read this first)

| Paper | V* | H* | Thread diameter |
|---|---|---|---|
| Lipton & Lipson 2016 (Sci Rep) | not defined | not defined | Reports "offset height" (nozzle elevation) and measured "strand diameter" |
| Emery, Revier, Lipton 2021 (SFF) | V* = F/C. F = "linear translation speed of the printhead", C = "linear velocity of the material being extruded" | H* = H/(αD). H = print height, D = nozzle diameter, α = die swell | α = **1.18 measured** for NinjaFlex 85A |
| Emery et al. 2023 (SFF), Eqs. 1–2, p. 1669 | V* = F/C | H* = H/(αD) | α "determined empirically", value not given |
| Nakura et al. 2024 (SFF), p. 1832 | V* = F/C | H* = H/(αD) | not given |
| Emery et al. 2024 (arXiv 2407.06051 / Adv. Sci. 11:2408062), Eqs. 1–2 | V* = F/C. F = "translation speed of the printhead", C = "exit speed of the material from the nozzle" | H* = H/D_t. H = "height of the nozzle above the substrate" | D_t = α·D_n. α is a material- and process-dependent constant determined empirically; its value is not reported |
| Revier et al. 2025 (Adv. Eng. Mater.) | V* = F/U. U = filament extrusion speed at the nozzle exit | H* = H/D_T. D_T = extruded filament diameter | not given |
| Miske et al. 2025 (SFF) | "ratio of extruder translation speed to thread extrusion speed" | "ratio of extruder height to filament width" | — |
| Cao et al. 2026 AugPrint (SCF), Fig. 2 | V* = V/C ∝ 1/coil density | H* = H/(αD_n) = H/D_t ∝ coil diameter | They convert **H = 0.4 mm × H*** (H* = 0.5 → 0.2 mm, H* = 20 → 8 mm, H* = 40 → 16 mm), which implies D_t ≈ 0.4 mm on a 0.4 mm nozzle [computed] |

**Answer to the "which way round" question:** in every paper, V* = **nozzle (head) translation speed ÷ thread exit speed**. So V* < 1 means thread is fed faster than the head moves and slack piles up as coils. V* ≥ 1 gives a straight line with no coiling. Every paper also uses H* = **nozzle height ÷ swollen thread diameter** (D_t = αD_n), not ÷ nozzle diameter. The two are the same only when α = 1.

How the group's own G-code generators use H and V* (SFF 2023 Eqs. 3–5, p. 1670; SFF 2024 p. 1837):
- z_offset = α·D_N·H* − dz is added to the slicer's layer-top z. The nozzle therefore sits a height H = α·D_N·H* above the *nominal top of the previous layer* (above the bed for layer 1). The nozzle is **not** re-referenced to the measured top of the foam.
- Δe = (L/V*)·(A_T/A_F) and f = V*·C (SFF 2024 writes f = V*·C·A_F/A_T, and SFF 2023 writes f = V*·Ė·A_F/A_T with Ė the constant filament feed speed). Here A_T is the swollen thread cross-section, A_F the filament cross-section, L the move length and f the head speed. **The filament feed rate is held constant and the head speed carries V*.** C is computed from the swollen area A_T, by volume conservation from filament to thread.
- Kinematics stated in the papers: V* is "inversely proportional to linear coil density" and has a first-order effect on coil wavelength λ_c. H* is "directly proportional to coil diameter D_c" and has a second-order effect on λ_c (Adv. Sci. §2.1).

Coiling modes named by the group: translating coiling, alternating coiling, meanders and "W"s (Sci Rep), equidimensional (Adv. Sci.), accumulation (SFF 2021, 2023).

---

## 1. Lipton & Lipson 2016, "3D Printing Variable Stiffness Foams Using Viscous Thread Instability", Sci. Rep. 6:29996

- DOI 10.1038/srep29996. PMC4977543. PDF: https://www.nature.com/articles/srep29996.pdf
- Access: the PMC web page is behind a bot check. I got the full text through the PubMed API and the nature.com PDF.
- **Supplementary information and movies: none exist.** The nature.com article HTML has no Supplementary Information section. The PMC open-data bucket (`pmc-oa-opendata/PMC4977543.1/`) holds only the PDF, XML, TXT and three figure JPGs. The Methods say "Some of the more interesting combinations are listed in the appendix", but no appendix is published. The same text appears as Chapter 3 of Lipton's 2015 dissertation, which has no appendix of the 60 patterns either.

**Material and settings (Methods, Table 2)**
- Material: Dow Corning Silicone 732 (RTV sealant, room-temperature cure, not a melt). Bulk density 1040 kg/m³.
- Printers: Fab@Home Model 3 and Seraph Scientist, valve head, **22-gauge tapered tip, diameter 0.4064 mm**. The Discussion quotes the nozzle as 406 µm.
- They printed 60 parameter combinations and tested 3. Layer offset was set by printing one layer, recording its average height, and offsetting the next layer by that amount.
- No temperatures apply (room-temperature silicone).

Table 2, process parameters ("robocasting system"):

| Pattern | Path width (line spacing) mm | Path speed mm/s | Pressure psi | Offset height (nozzle above surface) mm | Tip diameter mm | Path height (layer height used) mm | Strand diameter mm | H* = offset/strand [computed] |
|---|---|---|---|---|---|---|---|---|
| 29 | 1.0 | 10 | 70 | 3 | 0.4064 | 0.85 | 0.40 | 7.5 |
| 39 | 0.9 | 20 | 70 | 3 | 0.4064 | 0.80 | 0.40 | 7.5 |
| 60 | 0.5 | 20 | 70 | 5 | 0.4064 | 1.30 | 0.35 | 14.3 |

V* cannot be computed because the flow is set by pressure and the flow rate is not given. The measured strand diameter is ≤ the tip diameter, so there is no die swell for this silicone.

**Results (Table 1)**

| Pattern | Density kg/m³ | Pore size µm | E compression MPa (SE) | E tension MPa (SE) |
|---|---|---|---|---|
| Bulk | 1040 | NA | 0.608 (0.005) | 0.79 (0.07) |
| 29 | 900 | 100–200 | 0.38 (0.05) | 0.216 (0.003) |
| 39 | 700 | 300–600 | 0.077 (0.004) | 0.13 (0.02) |
| 60 | 500 | 500–1800 | 0.0092 (0.0004) | 0.102 (0.004) |
| 50/50 alternating layers of 29 and 39 | 800 | 100–600 | 0.124 (0.003) | 0.36 (0.01) |

- Tests: tension 4 × 6 × 115 mm strips at 50 mm/min, in-plane (XY). Compression to ASTM 575, 3 cycles at 12 mm/min along Z, third cycle analysed.
- Patterns 39 and 60 show three-region compression curves: buckling, transition, densification. Pattern 29 and bulk show one nonlinear region.
- Lowest modulus is 1.5 % of bulk (pattern 60). Pore size is of the order of the nozzle size.
- Figures 1–3 have **no scale bars**, so coil sizes cannot be estimated. Fig. 1c–e show meanders, translated coils and alternating loops.

Earlier, qualitative only: Lipton, Boban, Hiller, Lipson 2010 SFF, "Freeform Fabrication of Stochastic and Ordered Cellular Structures" (10.26153/tsw/15240). Silicone 732 on a Fab@Home Model 2 syringe tool. "The relative height of the nozzle and the flow rate control the radius of the spiral... Path speed relative to fluid flow determines the linear spiral density." No numbers for viscous thread instability (VTI). (The 80 psi figure in that paper is for chemically foamed silicone, not VTI.)

---

## 2. Emery, Revier, Lipton 2021, "Applied Viscous Thread Instability for Manufacturing 3D Printed Foams", SFF 2021 pp. 33–44

- DOI 10.26153/tsw/17490. PDF: https://repositories.lib.utexas.edu/server/api/core/bitstreams/68ca81b3-d9cc-45a1-98be-9ecaf4b86819/content
- Read in full.

**Material and settings (p. 38)**
- NinjaTek NinjaFlex TPU 85A, density 1.19 g/cc, **die swell α = 1.18 (measured)**.
- **Nozzle 235 °C, build plate 40 °C**, "a feed rate (F) of 60 mm/min" (verbatim). In this paper F is the head translation speed, so F = 1 mm/s. That reading is consistent with the V* values used: for example C = F/V* = 4.3 mm/s at V* = 0.23 [computed].
- Not stated: nozzle diameter, printer, firmware, bed surface. The bed in Fig. 1 photos is a dark speckled sheet that looks like textured powder-coated PEI [my inference].
- Cubes are 50 × 50 × 50 mm nominal, with no top, bottom or walls. Layers are a zig-zag rectilinear path rotated 90° per layer. Δz is "measured by hand" from a single layer.

**1D regime map for TPU (p. 35, Fig. 1: lines swept over V* 0.1–1 and H* 5–10, 40 mm scale bar)**
- "V* within the range of 0.12–1.0 and H* > 5 for 1D lines produced the variety of coiling behaviors."
- **V* < 0.12: accumulation (over-extrusion)**, with no significant coiling.
- **V* > 1: no coiling**, and TPU often failed to stick to the plate.
- **H* < 5: very high coiling frequency, bordering on accumulation.**
- **H* > 10: poor bed sticking for many V* > 0.45**, so regular coiling is hard to control.
- Fig. 1 estimates [est.]: 9 rows (V*) × 5 columns (H*). I assume rows run V* ≈ 0.1…0.9 bottom to top and columns H* ≈ 5…10 left to right; the paper does not label them. Bottom two rows are translating coils. The coil band width at H* ≈ 10 is ≈ 2.3–2.4 mm, and the ring pitch at the second row, H* ≈ 10, is ≈ 1.7 mm. The third row from the bottom is alternating or irregular loops ≈ 3 mm wide. The top rows are straight or wavy lines with adhesion gaps.

**2D/3D behaviour (pp. 36–37)**
- Foam homogeneity is "very sensitive" to Δz.
- If Δz is too large, effective H* grows layer by layer, giving lower coil frequency and lower density towards the top. If Δz is too small, the result is accumulation and density rising with height.
- Density ≤ 20 % loses shape. Density > 50 % gives accumulation, and layers peel apart ("onion" effect).

**Table 1, foam settings (p. 39).** λ here is the **line spacing** of the zig-zag (ΔL in later papers), not coil wavelength.

| Sample | Nominal density | Actual density ratio | V* | H* | Δz mm | Line spacing λ mm |
|---|---|---|---|---|---|---|
| 24 | 15 % | 12 % | 0.23 | 7.5 | 0.9 | 6.5 |
| 9.3 | 15 % | 18 % | 0.12 | 15 | 2.0 | 2.5 |
| 11 | 25 % | 29 % | 0.23 | 7.5 | 1.3 | 1.65 |
| 18 | 25 % | 24 % | 0.23 | 7.5 | 1.1 | 2.5 |
| 19 | 40 % | 36 % | 0.23 | 7.5 | 1.2 | 1.35 |

At fixed V* = 0.23 and H* = 7.5, the measured layer increment rises as line spacing shrinks: ΔL 6.5 → 0.9 mm, 2.5 → 1.1 mm, 1.65 → 1.3 mm, 1.35 → 1.2 mm.

**Table 2, measured cube dimensions and modulus (p. 44, "Supplemental")**

| Sample | Density ratio | Orientation | L × W × H mm (measured) | E kPa |
|---|---|---|---|---|
| 24 | 12 % | V / H | 51.7 × 51.7 × 48 | 20.12 / 5.72 |
| 9.3 | 18 % | V / H | 50 × 50 × 46 | 32.91 / 31.05 |
| 11 | 29 % | V / H | 50 × 50 × 49.5 | 193.89 / 216.54 |
| 18 | 24 % | V / H | 50 × 50 × 49.7 | 124.63 / 98.36 |
| 19 | 36 % | V / H | 52 × 52 × 51.5 | 589.58 / 708.52 |

(Grid and cubic infill comparisons are in the same table and are not needed here.)

- Foam modulus vs density ratio x: **E = 1.3873·e^(17.435·x) kPa, R² = 0.9846** (Fig. 7).
- Testing: Instron 68SC-2, 1750 N limit, 5 trials, linear fit at small strain.
- Measured vs programmed height [computed, assuming the programme printed 50/Δz layers to 50 mm]:

| Sample | Mean layer height | vs Δz |
|---|---|---|
| 24 | 0.86 mm | −4 % |
| 9.3 | 1.84 mm | −8 % |
| 11 | 1.29 mm | −1 % |
| 18 | 1.09 mm | −0.6 % |
| 19 | 1.24 mm | +3 % |

- Mass-balance check [computed]: relative density ≈ A_T/(V*·ΔL·Δz), with D_t = 1.18 × 0.4 mm assumed (A_T = 0.175 mm²). This predicts 13 %, 29 %, 36 %, 28 % and 47 % for samples 24, 9.3, 11, 18 and 19. Measured: 12 %, 18 %, 29 %, 24 %, 36 %. Only sample 24 agrees, so the real flow was probably lower, or D_n was below 0.4 mm. Useful as a sanity check on simulator mass bookkeeping.

---

## 3. Emery & Revier 2022, SCF '22 two-page abstract (DOI 10.1145/3559400.3565596)

**Not reached.** It is behind the ACM paywall, and Unpaywall lists no open-access copy. It appears to summarise the SFF 2021 work.

---

## 4. Emery, Revier, Sarkar, Nakura, Lipton 2023, "3D Printed Intelligently Graded Functional Stiffness Foam for Sturdier Multi Stiffness Materials", SFF 2023 pp. 1667–1680

- URL (as given in the brief): https://utw10945.utweb.utexas.edu/sites/default/files/2023/132%203DPrintedIntelligentlyGradedFunctionalStiffnessFoamforSturdierMultiStiffnessMaterials.pdf
- Read in full. The equations are images, which I checked visually.

**Settings**
- NinjaTek NinjaFlex TPU (85A).
- Not stated: nozzle diameter, temperatures, H*, layer height, line spacing, printer.
- Slicer: Slic3r toolpath, refined into short segments, with V*/H* interpolated across mesh boundaries.
- Specimens: ASTM D638-10 Type III dogbones split at mid-length.

**Coiling regimes (p. 1669–1670, Fig. 3).** The paper names three regimes:
- **Translating coiling:** "continuous path of overlapping loops", the densest porous structure.
- **Alternating coiling:** "coils that are further spaced apart", fewer interconnections, less dense.
- **Accumulation:** "low V* and low H*", nearly 100 % dense, extrusion widths many times the nozzle diameter.

Fig. 3 is a photo grid of 9 rows (V*) × 4 columns (H*), annotated top to bottom as alternating (yellow), translating (green) and accumulation (red). **It has no axis values and no scale bar**, so the boundaries are not quantified.
- Accumulation (red) covers the bottom 3 rows, except the highest-H* column of row 3, which is translating.
- Alternating (yellow) covers the top row and the right three columns of row 2.

**Fig. 2 (p. 1669):** a single 1D line with V* ramped from ≈ 0.11 (x < 100 mm) to 0.40 (x ≥ 150 mm).
- Coil wavelength plotted: **λ_c ≈ 1.4 mm at V* ≈ 0.11 and ≈ 6.0 mm at V* = 0.40** [est., read from plot]. The plot is linear in V*, about 15 mm per unit V*. It is unclear whether this is measured or modelled.
- Fig. 2a photo (white TPU, 8 mm scale bar): coil spacing ≈ 1.0 mm [est.].

**Results**
- Local compressive modulus (10 mm probe at 5 mm steps, Fig. 4): **≈ 10–20 MPa at V* = 0.15 and ≈ 0.5–1 MPa at V* = 0.40** [est. from log plots].
- General fit in the transition zone: **E_c(x, L) = 2.268·e^(−3.003·x/L) MPa** for −L/2 ≤ x < L/2, with V* linear from 0.15 to 0.40. This gives 10.2 MPa at V* = 0.15 and 0.51 MPa at V* = 0.40. In terms of V*: E ≈ 2.268·exp(−12.0·(V* − 0.275)) MPa [computed].
- Tensile (Table 1, 5 tests each): homogeneous **V* = 0.15: E = 12.70 ± 3.44 MPa; V* = 0.40: E = 0.982 ± 0.069 MPa**. Neither fractured.

| Specimen | E MPa | Fracture stress MPa | Fracture strain % | Toughness MJ/m³ |
|---|---|---|---|---|
| Graded (mean of 7 families) | 2.046 ± 0.115 | 0.850 | 129.9 | 0.843 |
| Zipped | 2.185 | 0.706 | 87.7 | 0.457 |

- Fig. 5 side view (8 mm scale bar): dogbone foam thickness ≈ 5 mm (5.5 mm on the V* = 0.15 side). The V* = 0.15 side shows ≈ 6 stitch rows about 1 mm apart, and thread ≈ 0.6–0.7 mm across [all est.].

---

## 5. Nakura, Sarkar, Revier, Emery, Lipton 2024, "An Interpolative Slicing Algorithm for Continuously Graded Stiffness in Viscous Thread Printed Foams", SFF 2024 pp. 1830–1843

- PDF: https://par.nsf.gov/servlets/purl/10629069. Also https://utw10945.utweb.utexas.edu/sites/default/files/2024/M190292%20-%20addendum%20version%20%2008.pdf
- Built on libslic3r and libigl. The G-code equations are those given in §0.
- **Not stated:** material, temperatures, H*, Δz, ΔL. It reuses the SFF 2023 dogbone experiment design and its Fig. 2 (λ_c from ≈ 1.4 to 6 mm as V* goes 0.1 → 0.4).
- The text cites stiffnesses of 10–400 kPa, but that refers to other work (direct foam writing).
- Results (Fig. 6), dogbone with a 40 mm transition over a 60 mm neck, V* 0.15 → 0.40:
  - Linear V* gives **E(x) = 4.79·e^(−3.11·x) MPa, R² 0.987** (x is normalised position −0.5…0.5). That is ≈ **22.7 MPa at V* = 0.15 and ≈ 1.0 MPa at V* = 0.40** [computed]. These are about twice the SFF 2023 values.
  - Logarithmic V* (0.1415 → 0.3795) gives a linear profile, E(x) = −24.13·x + 11.47 MPa, R² 0.977.

---

## 6. Emery, Snapp, Revier, Sarkar, Nakura, Brown, Lipton 2024, "Foams with 3D Spatially Programmed Mechanics Enabled by Autonomous Active Learning on Viscous Thread Printing"

- arXiv 2407.06051 (v1, 8 Jul 2024): https://arxiv.org/abs/2407.06051
- Published in **Adv. Sci. 11(44):2408062 (2024)**, DOI 10.1002/advs.202408062, PMC11600193. Published PDF: https://pmc-oa-opendata.s3.amazonaws.com/PMC11600193.1/PMC11600193.1.pdf
- Read in full, both versions. The published version adds Fig. S1, power-law fits, a normalised Ashby plot and the data statement.

**Data, SI and code**
- Data Availability (published): "openly available in VTP-BEAR at https://bit.ly/VTP-Data". That link resolves to a Dropbox folder: https://www.dropbox.com/scl/fo/sxmhlumztyyqel4wn72ft/AEcLZjLfeVADTo18FJ9DdSg?rlkey=bsr9b657vfcabxz656kduczb2&st=ayn7qkka&dl=0
- I downloaded the folder on 2026-12-14 (40 MB zip). **It contains only two images:**
  - `Cov2.png`: journal cover art, 2805 × 3463.
  - `DSC_0176-Enhanced-NR (2).jpg`: photo of a white TPU sheet grading from dense coils at the bottom to a straight crosshatch grid at the top. No scale bar and no parameters.
  - **There is no tabular data for the 300 PLA and 155 TPU experiments.**
- The arXiv version instead says "All data will be available through the Northeastern University data repository service (DRS)". I found no DRS record.
- Supporting Information: https://pmc-oa-opendata.s3.amazonaws.com/PMC11600193.1/ADVS-11-2408062-s001.docx. It holds only Fig. S1 (see Results).
- Code: none public. G-code comes from a custom Python script and a custom slicer covered by patent application 63/527,296 (filed 17 Jul 2023).
- **No supplementary movies.**

**Settings (§4 Experimental)**
- Printer: Prusa MK3S+ driven through OctoPrint/OctoRest by a UR5e robot arm in the BEAR self-driving lab. Firmware is stock Prusa (not stated explicitly; no Klipper).
- Orthotic printed on a Prusa MK4.
- Nozzle diameter not stated; the Prusa default would be 0.4 mm.
- **PLA:** eSun PLA+ grey, **215 °C nozzle, 60 °C bed.**
- **TPU:** NinjaTek NinjaFlex blue, **230 °C nozzle, 50 °C bed.**
- Parts removed after the bed cooled below 32 °C. Bed surface not stated.
- Test cubes 30 × 30 mm cross-section, rectilinear 90°-rotated toolpath, parameters V*, H*, ΔL, ΔZ, α. Prints with mass more than 5 % off nominal were discarded.
- H_L = final height ÷ number of layers. A part counts as "homogeneous" if H_L is within 5 % of ΔZ.
- Density normalisation uses volume = measured height × (nominal width + ΔL)², which accounts for coils overhanging the toolpath edge.
- Compression: platens at 2 mm/min, stop at 4.5 kN or 0.4 mm gap. Modulus is a fit between 5 and 15 % strain.
- Coiling is started at the home position before entering the part, so that coiling has stabilised.

**Results**
- PLA campaign, 300 experiments (Fig. 2A): **V* ≈ 0.3–1.0, H* = 2–6, ΔL ≈ 0.5–3.5 mm** [est. from colorbar]. ΔZ is shown by marker size, with no scale.
  - Measured H_L across the campaign ≈ 0.8–2.6 mm; Y ≈ 0.1–300 MPa [est., Fig. 2B–C].
  - Gaussian-process (GPR) predictions under leave-one-out cross-validation: H_L R² = 0.980, Y R² = 0.946.
- **Homogeneous subspace (PLA, ΔL = ΔZ = 1.5 mm; Fig. 2D):** the predicted H_L = 1.5 mm line passes through (V*, H*) ≈ (0.30, 2), (0.40, 3), (0.50, 4), (0.60, 5), (0.69, 6) [est.].
  - Over that slice, Ĥ_L ranges 1.3–1.63 mm, **increasing with H* and decreasing with V***.
  - Validation modulus along the line: model 105 → 11 MPa; measured ≈ 94 (±~60), 75, 28, 15, 9 MPa from A to B [est., Fig. 2E]. The text says "~10 and 100 MPa".
- **Layer-height self-stabilisation (Fig. 2F; §2.2 and §4.2):**
  - Three PLA prisms, 60 mm tall, 30 mm cross-section, **V* = 0.3, ΔL = 1.5 mm, ΔZ = 2.2 mm, H* = 3, 6, 9**. Layers were removed one at a time from the bottom and the height re-measured on the UTM at a 1 N threshold.
  - Layer 1 (on the bed) H_L ≈ **0.6 mm (H* = 3), 0.8 mm (H* = 6), 2.0 mm (H* = 9)** [est.].
  - Layer 2 ≈ 1.7 / 2.5 / 2.4 mm. Layers 3–5 ≈ 1.8–2.5 mm [est.].
  - "Stabilizing" lasts about 10 layers. Layers 10–26 are "stable" at H_L = 2.2 mm = ΔZ, with per-layer scatter ≈ 1.6–2.8 mm [est.].
  - Mechanism as stated: H* and H_L are positively correlated. If ΔZ is too large, H_L < ΔZ and effective H* grows each layer until H_L = ΔZ; if ΔZ is too small, the reverse. The paper calls this a "basin of attraction".
- **Coiling-to-non-coiling slab (Fig. 1C):** H* ≈ 5.1 constant, V* ramped 0.2 → 0.8 between x = 25 and 75 mm on a 100 mm slab (40 mm scale bar). The right-hand third (V* ≈ 0.8) is a straight, non-coiling grid. Material not stated; the slab is grey, the same colour as eSun PLA+ grey.
- **1D line with dynamic V* and H* (Fig. 1D, ruler in cm)**, measured from the high-resolution published figure [all est.]. This is the best single 1D comparison case. Material not stated (grey filament).

| x (mm) | Conditions | Observation |
|---|---|---|
| 0–50 | H* = 10, V* = 0.10 | Tightly stacked coils, band width ≈ 3 mm |
| 50–100 | H* = 10, V* ramps to 0.20 | Coils open up |
| 100–150 | H* = 10, V* = 0.20 | **Outer D_c ≈ 3.5 mm, λ_c ≈ 2.0 mm** (24 rings in 50 mm) |
| 150–200 | V* = 0.20, H* ramps 10 → ≈ 25 | Coil diameter grows |
| 200–250 | H* ≈ 25, V* = 0.20 | **Outer D_c ≈ 6.6–7 mm, λ_c ≈ 4.2 mm** |

  - Check: λ_c ≈ π·D_c(centreline)·V* holds in both cases (π × 3.0 × 0.2 = 1.9 mm; π × 6.2 × 0.2 = 3.9 mm) [computed].
- Fig. 1A photo (7 mm scale bar) shows translating coiling of a single line.
- **Graded slabs (Fig. 3)** use homogeneous-subspace pairs **(V*, H*) = (0.20, 5.1) ↔ (0.40, 7.7)** as a step and as a linear ramp over x = 25–75 mm.
  - Ŷ goes from 2 MPa to ≈ 0.1 MPa (the stiffness scale suggests TPU).
  - ΔL and ΔZ are not given. The diagonal stripe spacing suggests ΔL ≈ 1.5 mm [rough est.].
- **TPU campaign: 155 experiments.** Parameter ranges are not given.
  - Fig. S1 (TPU, average density): **in-plane (X) modulus 0.33 MPa vs out-of-plane (Z) 0.17 MPa.** The material is isotropic within XY: 0°, 30°, 45° and 60° toolpath clocking all give 0.33 MPa.
  - Fig. 7A shows a TPU cube compressed to 4.5 kN at ≈ 18 mm displacement.
- **Ashby data (Fig. 7H):**
  - arXiv version, absolute: TPU VTP density ≈ 170–1000 kg/m³ with modulus ≈ 0.01–20 MPa; PLA ≈ 200–1100 kg/m³ with ≈ 0.1–300 MPa [est.].
  - Published version, normalised to bulk: relative density ≈ 0.13–1.2; Y/Y_bulk spans about 3 decades.
  - Power-law exponents B in Y_rel = ρ_rel^B: PLA (Z) 3.87 (R² 0.75); TPU (Z) 3.57 (R² 0.97); TPU (X) 3.62 (R² 0.96); combined 3.70 (R² 0.89).
- **Orthotic:** NinjaFlex on a Prusa MK4, ≈ 6 mm thick. Local probe (10 mm diameter) every 20 mm, 199 points.

---

## 7. Miske, Emery, Brown, Lipton 2025, "Compression, Shear, and Flexural Durability of VTP Foams Produced from TPU for Consumer Goods", SFF 2025 pp. 105–127

This is the NinjaFlex 85A durability study.

- DOI 10.26153/tsw/63393. PDF: https://repositories.lib.utexas.edu/bitstreams/9e60b183-5d11-4a1e-ab5d-2d6135785f77/download
- Read in full. **No print settings are given:** no V*, H*, temperatures or printer.

**Material and specimens**
- NinjaTek NinjaFlex TPU **85A, 12 MPa tensile modulus, 1.19 g/cm³**.
- Five homogeneous VTP densities: **0.020, 0.050, 0.101, 0.202 and 0.504 g/cm³**, labelled very low, low, medium, high and very high.
- Specimens bandsawed from homogeneous blocks: 30 mm cubes, and bars 85 × 40 × 10 mm.

**Results**
- Compression at 220 N, cycled to 1×10⁵ cycles. **Linear modulus at 10 % strain: 800 ± 5 kPa for "high" (0.202 g/cm³) and 50 ± 5 kPa for "low" (0.050 g/cm³)** (Fig. 5).
- The low-density modulus *rises* with cycling, attributed to densification (Fig. 6).
- Shear: 15 % strain, 10–10⁴ cycles, negligible change in shear modulus. The low-density strip showed > 10 % plastic shear strain after 1000 cycles.
- Flexural: equivalent to 10 N at mid-span, negligible change.
- **Compression set at 50 % strain:** 5–10 % after 1 day; after more than 2.5 months, 16 % (high density) and 26 % (low density).
- Failure mode: "interlayer bonding was the primary point of failure. Individual threads of TPU did not sever... thinner interthread bonds... severed first."
- Annealing changed the modulus negligibly.

**Image estimates**
- Fig. 2 microscope image of VTP foam (1 mm scale bar) [est.]: **thread diameter ≈ 0.7–0.9 mm, coil outer diameter ≈ 2.9 mm, coil pitch ≈ 1.8 mm** (translating-coil column). Print conditions for this image are unknown. The thread is thicker than expected for a 0.4 mm nozzle with α = 1.18.
- Fig. 1C shows foam cubes with 1 cm scale bars.

Note: 800 kPa at 17 % relative density is about 20× stiffer than the SFF 2021 cubes at 18 % (≈ 33 kPa). The protocols differ, so treat cross-paper modulus comparisons with care.

---

## 8. Miske, Emery, Lipton 2025, "Viscous Thread Printing (VTP) for Production of Soft Robotic Fingers", IEEE RoboSoft 2025

- DOI 10.1109/ROBOSOFT63089.2025.11020838.
- **Not reached:** closed IEEE access, no arXiv or NSF PAR copy. Abstract only: variable-stiffness TPU fingers, force vs angular displacement curves, validated against FEA.

---

## 9. Revier, Emery, Miske, Lipton 2025, "Fabrication-Directed Entanglement for Designing Chiral and Anisotropic Metamaterial Foams", Adv. Eng. Mater. 28(2):e202501225

- DOI 10.1002/adem.202501225.
- Wiley blocks direct download, so I got the Experimental section and key text through the Wiley Scholar Gateway full-text index. Supporting Information (Table S4 and others) was not retrieved.

**Settings (Experimental section)**
- NinjaTek NinjaFlex TPU (85A, 1.19 g/cc, 12 MPa), printed from a filament dryer.
- **Extrusion 240 °C, bed 70 °C, Prusa MK4, 0.4 mm nozzle.**
- Toolpath at 45° to the sample axes.
- The two (V*, H*) pairs were chosen with the Adv. Sci. GPR model so that both share the same layer height:

| Phase | V* | H* | Line spacing dL | Layer height dz |
|---|---|---|---|---|
| Low density (LD) | 0.40 | 14.81 | 1.2 mm | 1.27 mm |
| High density (HD) | 0.15 | 6.93 | 1.2 mm | 1.27 mm |

- Cubes ≈ 40 mm took ≈ 15 h to print. 6 × 6 metamaterial arrays ≈ 150 × 150 × 28 mm took ≈ 40 h. The first 3 mm was printed at uniform LD.

**Results**
- **E_HD ≈ 3.4 MPa, E_LD ≈ 0.11 MPa (ratio ≈ 31:1); minimum feature width ≈ 1.2 mm.**
- Compression to 10 % strain over 60 s (≈ 0.17 %/s), with DIC.
- Metamaterials: Poisson's ratio 0.06–0.56; E1/E2 ≈ 1.87; normal-shear coupling η212 ≈ 0.72 (Table 1).
- Relative density by mass balance with D_t = 0.472 mm [computed, assumes α = 1.18 and no losses]: HD ≈ 0.77, LD ≈ 0.29.

Revier's dissertation (UW 2025, "Algorithmic Design-for-Manufacturing and Programmability of Metamaterials", https://hdl.handle.net/1773/53983) contains this work plus a VTP "foam lithophane" chapter. **Not reached:** the PDF (https://digital.lib.washington.edu/researchworks/bitstreams/cb49a485-6e99-40ea-b0fe-e3fa4f8682ef/download, 93 MB) returns 403 to automated download.

---

## 10. Cao, Peng, Wu, …, Emery, Lipton, …, Patel 2026, "AugPrint: 3D Printing Foam Augmentations Directly Onto Objects Using Viscous Thread Printing", SCF '26

- DOI 10.1145/3828611.3845659. Author PDF: https://jerrycao22.github.io/files/pdf/research/2026_SCF_AugPrint.pdf
- Read in full. Companion demo: "Demonstrating SensiPrint", SCF Adjunct '25, DOI 10.1145/3774746.3779262, PDF https://jerrycao22.github.io/files/pdf/research/2025_SCF_SensiPrintDemo.pdf
- **Supplementary material** lists "every parameter combination used in this paper and the complete print settings for each artifact". It is on the ACM page, which returns 403 to automated fetch, so **not reached**.

**Settings**
- **Unmodified Prusa MK4, 0.4 mm nozzle, part-cooling fan disabled, bed 60 °C**, inside an enclosure vented outdoors.
- Materials: PLA, NinjaFlex 85A, NinjaTek Eel (conductive TPU, 90A).
- VTP parameters are taken from the Adv. Sci. predictive model or table.

**Results**
- **H* = 20 ↔ H = 8 mm ↔ coil diameter "roughly 4 mm" (NinjaFlex 85A); H* = 40 ↔ H = 16 mm ↔ coil diameter "roughly 8 mm".** So D_c ≈ H/2 at these heights; whether this was measured or is a rule of thumb is not stated.
- H* = 0.5 corresponds to conventional FFF (H = 0.2 mm).
- Recommended H* for collision tolerance: ≥ 10 for gently curved objects, ≥ 20 for poor scans; a computer mouse needed 40–50.
- Self-stabilisation is used on purpose: printing at a fixed planar height over uneven objects gives a flat top surface. "Coils deposited closer to the object are smaller and occupy less volume." Discrepancies on curved substrates were "damped rather than compounded".
- Higher H* gives weaker interlayer adhesion, because the thread cools before landing.
- Conductive Eel foam: 20 mm cubes, **density 93.25 kg/m³** used for the sensors. Monotonic resistance response to 50 N, recovery to 90 % of baseline within 0.35 s, full stabilisation ≈ 240 s.

---

## 11. Other items checked

- **Lipton PhD dissertation**, Cornell 2015, "3D Printing Food, Foam and Forces". PDF: https://ecommons.cornell.edu/server/api/core/bitstreams/b01c0b4c-180d-4e67-8188-a1bafecc4216/content
  - Chapter 3 = Sci Rep paper. Appendix A = SFF 2010 paper. Appendix B = needle-injection simulator using the same silicone patterns: construct E values S 0.608, 29 0.380, 39 0.077, 60 0.010 MPa.
  - No extra VTI process tables. The nozzle is quoted as "644 mm" there, a typo; Sci Rep says 406 µm.
- **US 9,079,337 B2** (Lipton & Lipson, Cornell, priority 2011): qualitative only; no VTI numbers.
- **UW CoMotion technology listing**, "Viscous Thread Printing for Foams with Continuously Varying Stiffness": https://els2.comotion.uw.edu/product/viscous-thread-printing-for-foams-with-continuously-varying-stiffness. No numbers.
- **Code repositories:** none found on GitHub, Zenodo, figshare or OSF.
  - The slicers are built on Slic3r/libslic3r (https://github.com/slic3r/Slic3r) and libigl.
  - AugPrint uses the open-source TRAvel Slicer (Gould et al., UIST '24) for travel ordering.
- **Other groups, not extracted:** Willemstein, van der Kooij, Sadeghi (Twente) do liquid-rope-coiling sensors and grippers (Soft Matter 2022; Adv. Intell. Syst. 2024) and are cited by the Lipton lab. Possibly useful later.

---

## Numbers a simulation can be compared against

Each row gives the quantity, the conditions and the source. [est.] means read from a figure; [computed] means derived from stated values. Unless noted, nozzle = 0.4 mm and D_t = α·D_n.

### A. Regime boundaries (1D lines)

| # | Quantity | Value | Conditions | Source |
|---|---|---|---|---|
| A1 | Lower V* limit of coiling (accumulation below) | **V* ≈ 0.12** | NinjaFlex 85A, 235 °C nozzle, 40 °C bed, H* 5–10, α = 1.18, F = 1 mm/s | SFF 2021 p. 35 |
| A2 | Upper V* limit (no coiling above, poor adhesion) | **V* ≈ 1.0** | as A1 | SFF 2021 p. 35 |
| A3 | Low-H* limit (coiling frequency very high, borders on accumulation) | **H* < 5** | as A1 | SFF 2021 p. 35 |
| A4 | High-H* adhesion failure | **H* > 10 with V* > 0.45** | as A1 | SFF 2021 p. 35 |
| A5 | Coiling → straight non-coiling grid | Non-coiling at **V* ≈ 0.8**, coiling at 0.2 | H* ≈ 5.1, rectilinear slab, grey filament (probably PLA, 215 °C) | Adv. Sci. Fig. 1C [est.] |
| A6 | Accumulation at low V* and low H* | Qualitative only: bottom 3 of 9 V* rows | NinjaFlex; no axis values | SFF 2023 Fig. 3 |

### B. Coil geometry (1D lines and foams)

| # | Quantity | Value | Conditions | Source |
|---|---|---|---|---|
| B1 | Outer D_c and λ_c | **3.5 mm, 2.0 mm** | H* = 10, V* = 0.20, single line, grey filament (material unstated), Prusa MK3S+ setup | Adv. Sci. Fig. 1D [est.] |
| B2 | Outer D_c and λ_c | **6.6–7 mm, 4.2 mm** | H* ≈ 25, V* = 0.20, as B1 | Adv. Sci. Fig. 1D [est.] |
| B3 | Coil packing at low V* | Tightly stacked coils, band ≈ 3 mm | H* = 10, V* = 0.10 | Adv. Sci. Fig. 1D [est.] |
| B4 | Kinematic check | λ_c ≈ π·D_c(centreline)·V* holds for B1 and B2 | — | [computed] |
| B5 | Coil diameter | **≈ 4 mm** | NinjaFlex 85A, H* = 20 (H = 8 mm), Prusa MK4, fan off, 60 °C bed | AugPrint §6 (text, "roughly") |
| B6 | Coil diameter | **≈ 8 mm** | NinjaFlex 85A, H* = 40 (H = 16 mm), as B5 | AugPrint §6 |
| B7 | Coil wavelength vs V* | **≈ 1.4 mm at V* ≈ 0.11 → ≈ 6 mm at V* = 0.40**, linear | NinjaFlex 85A line; H* not given | SFF 2023 / 2024 Fig. 2 [est.; may be modelled] |
| B8 | Coil band width and pitch | Width ≈ 2.3–2.4 mm; pitch ≈ 1.7 mm | NinjaFlex 85A, H* ≈ 10, V* ≈ 0.1–0.2 (row values assumed), 235 °C | SFF 2021 Fig. 1 [est.] |
| B9 | Thread, coil and pitch in a foam | Thread ≈ 0.75 mm, coil outer ≈ 2.9 mm, pitch ≈ 1.8 mm | NinjaFlex 85A foam; conditions unknown | SFF 2025 Fig. 2 [est.] |
| B10 | Strand diameter | **0.40, 0.40, 0.35 mm** (no swell) | Silicone 732, 0.4064 mm tip | Sci Rep Table 2 |
| B11 | Die swell | **α = 1.18** | NinjaFlex 85A, 235 °C | SFF 2021 p. 38 |

### C. Layer height: programmed vs measured, and self-stabilisation

| # | Quantity | Value | Conditions | Source |
|---|---|---|---|---|
| C1 | Stable layer height | **H_L → ΔZ = 2.2 mm** after ≈ 10 layers, scatter ≈ 1.6–2.8 mm | PLA (eSun PLA+, 215/60 °C), V* = 0.3, ΔL = 1.5 mm, ΔZ = 2.2 mm, H* = 3, 6, 9; 30 × 30 × 60 mm prism | Adv. Sci. Fig. 2F |
| C2 | First-layer H_L on the bed | **0.6 / 0.8 / 2.0 mm** at H* = 3 / 6 / 9; layer 2: 1.7 / 2.5 / 2.4 mm | as C1 | Adv. Sci. Fig. 2F [est.] |
| C3 | Homogeneous pairs (H_L = ΔZ = 1.5 mm) | (V*, H*) ≈ (0.30, 2), (0.40, 3), (0.50, 4), (0.60, 5), (0.69, 6) | PLA, ΔL = 1.5 mm | Adv. Sci. Fig. 2D [est.] |
| C4 | Trend of H_L with V* and H* | Ĥ_L 1.3–1.63 mm; rises with H*, falls with V* | PLA, ΔL = 1.5 mm, V* 0.3–1, H* 2–6 | Adv. Sci. Fig. 2D |
| C5 | Range of H_L over the campaign | ≈ 0.8–2.6 mm | PLA, V* 0.3–1, H* 2–6, ΔL ≈ 0.5–3.5 mm | Adv. Sci. Fig. 2A–B [est.] |
| C6 | Homogeneous pairs with equal layer height | **(0.15, 6.93) and (0.40, 14.81) both give dz = 1.27 mm** | NinjaFlex 85A, 240/70 °C, Prusa MK4, 0.4 mm nozzle, dL = 1.2 mm | FDE paper, Experimental |
| C7 | Homogeneous pairs | **(0.20, 5.1) and (0.40, 7.7)**; ΔL and ΔZ not given | Probably TPU | Adv. Sci. Fig. 3 |
| C8 | Measured layer increment vs line spacing | Δz = 0.9 / 1.1 / 1.3 / 1.2 mm at ΔL = 6.5 / 2.5 / 1.65 / 1.35 mm | NinjaFlex 85A, V* = 0.23, H* = 7.5, 235/40 °C | SFF 2021 Table 1 |
| C9 | Measured layer increment | **Δz = 2.0 mm** | NinjaFlex 85A, V* = 0.12, H* = 15, ΔL = 2.5 mm | SFF 2021 Table 1 |
| C10 | Final cube height vs 50 mm nominal | 48, 46, 49.5, 49.7, 51.5 mm (−4 to −8 % up to +3 %) | Samples 24, 9.3, 11, 18, 19 | SFF 2021 Table 2 |
| C11 | Layer height used | 0.85, 0.80, 1.30 mm | Silicone 732: offset 3 / 3 / 5 mm, path speed 10 / 20 / 20 mm/s, spacing 1.0 / 0.9 / 0.5 mm, 70 psi | Sci Rep Table 2 |
| C12 | Footprint growth beyond toolpath | Edge coils add ≈ ΔL to the part width (used in the density normalisation); 50 mm cubes measured 50–52 mm | — | Adv. Sci. §4; SFF 2021 Table 2 |

### D. Density and stiffness (for a later mechanics layer)

| # | Quantity | Value | Conditions | Source |
|---|---|---|---|---|
| D1 | Relative density | **12 %, 18 %, 29 %, 24 %, 36 %** | NinjaFlex; settings in SFF 2021 Table 1 | SFF 2021 |
| D2 | E (vertical / horizontal) | 20 / 6, 33 / 31, 194 / 217, 125 / 98, 590 / 709 kPa | as D1 | SFF 2021 |
| D3 | Modulus–density fit | E = 1.387·e^(17.435·ρ_rel) kPa | as D1 | SFF 2021 |
| D4 | Local compressive modulus | ≈ 10–20 MPa at V* = 0.15; ≈ 0.5–1 MPa at V* = 0.40 | NinjaFlex dogbones | SFF 2023 [est.] |
| D5 | Transition-zone fit | E_c = 2.268·exp(−12.0·(V* − 0.275)) MPa | as D4 | SFF 2023 [computed form] |
| D6 | Tensile E | 12.7 MPa at V* = 0.15; 0.98 MPa at V* = 0.40 | as D4 | SFF 2023 Table 1 |
| D7 | Local compressive modulus | ≈ 22.7 MPa at V* = 0.15; ≈ 1.0 MPa at V* = 0.40 | Dogbone, 40 mm transition | SFF 2024 [computed from fit] |
| D8 | E_HD / E_LD | 3.4 / 0.11 MPa | FDE settings in C6 | FDE paper |
| D9 | Validation modulus along the homogeneous line | Model 105 → 11 MPa; measured ≈ 94, 75, 28, 15, 9 MPa | PLA, ΔL = ΔZ = 1.5 mm, pairs as in C3 | Adv. Sci. Fig. 2E [est.] |
| D10 | Anisotropy | E_X = 0.33 MPa, E_Z = 0.17 MPa; isotropic within XY | TPU, average density | Adv. Sci. Fig. S1 |
| D11 | Power-law exponents | 3.57 (TPU Z), 3.62 (TPU X), 3.87 (PLA Z) | All SDL data | Adv. Sci. Fig. 7H |
| D12 | Modulus at 10 % strain | 800 ± 5 kPa at 0.202 g/cm³; 50 ± 5 kPa at 0.050 g/cm³ | NinjaFlex 85A, 30 mm cubes | SFF 2025 Fig. 5 |
| D13 | Compression set at 50 % strain | 5–10 % after 1 day; 16 % / 26 % (high / low density) after 2.5 months | as D12 | SFF 2025 |
| D14 | Silicone foams | Density 500–900 kg/m³; E_compression 0.0092–0.38 MPa; pore size 0.1–1.8 mm | Silicone 732, Table 2 settings | Sci Rep Table 1 |
| D15 | Conductive TPU foam density | 93.25 kg/m³ | NinjaTek Eel, 20 mm cubes | AugPrint §7 |

### E. Process settings worth copying into the simulator's test cases

| Source | Material | Nozzle °C | Bed °C | Printer | Other |
|---|---|---|---|---|---|
| SFF 2021 | NinjaFlex 85A | 235 | 40 | — | α = 1.18; F = 60 mm/min (1 mm/s). Implied C = F/V* = 4.3 mm/s at V* = 0.23 and 8.3 mm/s at V* = 0.12. Implied flow ≈ 0.76 and 1.46 mm³/s if D_n = 0.4 mm [computed] |
| Adv. Sci. 2024 | NinjaFlex blue | 230 | 50 | Prusa MK3S+ | — |
| Adv. Sci. 2024 | eSun PLA+ | 215 | 60 | Prusa MK3S+ | — |
| FDE 2025 | NinjaFlex 85A | 240 | 70 | Prusa MK4, 0.4 mm | — |
| AugPrint 2026 | NinjaFlex 85A / Eel / PLA | not stated | 60 | Prusa MK4, 0.4 mm | Part fan off |

- Firmware: stock Prusa (Marlin-derived) driven through OctoPrint. **No paper uses Klipper.**
- Bed surface: never stated.
- Nozzle height convention: H is measured above the *nominal* previous-layer top (z = (n − 1)·ΔZ + H), not above the measured foam top. This is what makes the layer height self-correct.
