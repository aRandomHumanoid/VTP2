# Bed-side thermal resistance: molten TPU thread on PEI-coated spring steel

Scope and conventions. This note covers the bed side of heat flow from a freshly landed 0.5 mm TPU thread (NinjaFlex 85A, about 200-230 °C at landing) into a PEI-on-spring-steel sheet at 40-110 °C (default 60 °C), in still 25 °C air. Units: h (per area) in W/m²K, thermal contact resistance (TCR) in m²K/W, conductance per unit thread length G' in W/m/K. TPU properties are taken from the assignment (ρ 1200 kg/m³, c_p 1800 J/kg/K, k 0.2 W/m/K, which gives effusivity e ≈ 657 W·s^½/m²K, diffusivity α ≈ 9.3×10⁻⁸ m²/s and heat capacity per length C' = 0.424 J/m/K). Labels: [MEASURED] means a measurement in the source, [VENDOR] a manufacturer or retailer specification, [USER] a forum measurement, [MODEL-ASSUMED] or [TUNED] a value someone assumed or fitted in a model, [SNIPPET] a value seen only in a search-engine summary, and [PRIOR NOTE] a source already collected in the sibling notes of this repository. Everything under "Inferences" is my own derivation or calculation; the 2D conduction calculation behind several numbers is described in Q5.

## 1. How are common PEI spring-steel build sheets constructed (layers and thicknesses)?

### Takeaway
A removable sheet is 0.4-0.5 mm spring steel (one vendor says stainless). The smooth version carries a laminated PEI (Ultem) film 0.125-0.175 mm thick. The textured version carries a PEI powder coat, about 0.075 mm per the only vendor figure found. The sheet sits on a magnetic base sheet, about 1.5 mm in one listing, stuck to the aluminium heater plate. No manufacturer publishes the adhesive layer under smooth PEI films on spring steel. Stick-on PEI sheets for glass or aluminium beds use 3M 468MP adhesive, 0.13 mm thick.

### Cited Findings
- MatterHackers LayerLock sheets [VENDOR]:
  - Smooth: "Smooth PEI Sheet + Stainless Steel Plate", PEI layer "0.125mm".
  - Textured: "PEI Powder Coating + Stainless Steel Plate", PEI layer "0.075mm".
  - Steel thickness "0.5/0.4mm" for both. "Smooth PEI is a sheet while the Textured PEI is a coating."
  - Surface temperature rating: smooth up to 120 °C, textured up to 180 °C. TPU/TPE bed temperature 35-45 °C.
  - No adhesive or magnetic-base specification is given.
  — [MatterHackers LayerLock PEI plate](https://www.matterhackers.com/store/l/layerlock-powder-coated-pei-build-plate-steel-sheet/sk/MAU6T0V0)
- Smooth double-sided sheet [VENDOR, PRIOR NOTE]: 0.15 mm Ultem PEI sheet on 0.4 mm spring steel. — [3DEA double-sided PEI sheet](https://www.3dea.co.nz/shop/product/double-sided-pei-powder-coated-spring-steel-magnet-build-surface/)
- [VENDOR, PRIOR NOTE] 0.17 mm PEI on 0.5 mm spring steel. — [Fabreeko dual PEI bed](https://fabreeko.com/collections/pei/products/fabreeko-cr-6-se-254-245-sized-dual-pei-bed)
- Industrial PEI film stock is 0.175 mm ± 20 % [VENDOR, PRIOR NOTE]. — [Goodfellow PEI coil](https://www.goodfellow.com/usa/pei-coil-1000039272)
- Prusa describes its smooth sheet as covered on both sides by a "sticker" of PEI plastic, i.e. a film with adhesive. The MINI version has PEI-Ultem sheets "mounted and fixed" on the steel. No thicknesses are published [VENDOR, SNIPPET]. — [Prusa KB: Smooth steel sheet](https://help.prusa3d.com/article/smooth-steel-sheet_196550)
- Prusa's textured sheet is a PEI powder coat on spring steel; the product page gives no thickness [VENDOR]. — [Prusa textured powder-coated sheet](https://www.prusa3d.com/product/double-sided-textured-pei-powder-coated-spring-steel-sheet/)
- An unverified retail listing for a textured plate gives "PEI Coating Thickness: Approx. 0.25mm" on about 0.4 mm steel. That is over 3× the MatterHackers figure and may include something other than the coat. I could not confirm which page the search engine took it from [SNIPPET]. — [retail listing, Bambu-size textured plate](https://ubbthreads.com/store/item/Dual-Sided-Textured-PEI-Plate-Sheet-Spring-Steel-Build-Plate-For-Bambu-X1C-_386904250649.html)
- Magnetic base [VENDOR]: one large-format kit lists "magnetic base is 1.5mm thick". — [3D Printing Canada 377×370 mm PEI spring steel kit](https://3dprintingcanada.com/a/p/products/377mm-x-370mm-flexible-smooth-textured-pei-spring-steel-surface-with-magnet)
- Stick-on PEI sheets (for glass or aluminium beds, not spring steel) [VENDOR, SNIPPET]:
  - Gizmo Dorks Ultem 1000: "PEI thickness: 0.56mm … 3M 468MP adhesive thickness: 0.13mm". — [Gizmo Dorks listing](https://ubbcentral.com/store/item/Gizmo-Dorks-PEI-Sheet-3D-Printer-Bed-Build-Plate-with-3M-468MP-Adhesive_324305139528.html); [Newegg listing](https://www.newegg.com/p/298-00MU-00172)
  - Other sheets are 0.4 mm, 0.8 mm and 1 mm, also with 468MP. — [Digitec 0.4 mm PEI with 468MP](https://www.digitec.ch/en/s1/product/3d-printerstorech-pei-sheet-254x254-protective-foil-3d-printer-accessories-13523503)
- Generic open-hardware guidance [SNIPPET]: about 1 mm steel for a flexible plate; "Printerware is 0.6 mm". — [Open Source Ecology wiki](https://wiki.opensourceecology.org/wiki/Spring_Steel_Sheet)

### Inferences
- Representative stacks for modelling, top to bottom:
  - **Smooth:** PEI film 0.125-0.175 mm, then adhesive (assumed 0.025-0.13 mm), then steel 0.4-0.5 mm, then magnetic sheet about 0.75-1.5 mm, then aluminium heater plate.
  - **Textured:** PEI powder coat 0.075 mm (plausible range 0.05-0.25 mm), then steel 0.4-0.5 mm, then magnet, then aluminium.
- Only the polymer layers and the steel matter for the first seconds after a thread lands. The magnet and aluminium only set the steady surface temperature and remove accumulated heat over minutes (Q2, Q3).

### Gaps
- No manufacturer thickness was found for Prusa, Bambu Lab, Creality or Wham Bam sheets: steel, PEI film, adhesive or powder coat. The only powder-coat figure is MatterHackers' 0.075 mm.
- The laminating adhesive under PEI films on spring steel (type, thickness, k) is not published anywhere I found.
- Magnetic base sheets: no thermal conductivity was found, and only one thickness.
- No roughness data (Ra or Rz) was found for textured powder-coated PEI.

## 2. Thermal properties of each layer, effusivity-based interface temperature, and penetration time of the PEI layer

### Takeaway
PEI's effusivity (≈540-750 W·s^½/m²K) is almost the same as TPU's (≈657). So at first contact the PEI surface jumps about halfway from bed to thread temperature: ≈133, 142 and 161 °C for a 215 °C thread on 40, 60 and 100 °C beds. Bare steel would give 48-72 °C. The PEI acts as a semi-infinite insulator only briefly. The steel starts to pull the surface back after roughly 0.1-0.25·L²/α (about 4-10 ms for a 75 µm coat, 15-40 ms for a 150 µm film). It dominates after about L²/α: 0.04 s for the coat and 0.16-0.3 s for film plus adhesive. Under a 25-70 µm contact strip, sideways (2D) spreading shortens these further.

### Cited Findings
- PEI (Ultem 1000) density is 1.27 g/cm³ (specific gravity 1.27, ASTM D792) and thermal conductivity 0.22 W/m/K (ASTM C177) [VENDOR, SNIPPET]. — [SABIC Ultem 1000 Americas datasheet (Protolabs copy)](https://Protolabs.com/media/1020056/ultem-resin_1000_americas_technical_data_sheet.pdf)
- [VENDOR, SNIPPET] Natural Ultem 1000 by ISO 8302: 0.24 W/m/K. — [Protolabs Ultem 1000 natural](https://www.protolabs.com/media/cpkl05ij/ultem-1000-natural.pdf)
- [VENDOR] Ensinger TECAPEI (Ultem 1000 series stock shapes): density 1.27 g/cm³; thermal conductivity 1.5 BTU·in/(h·ft²·°F), which is ≈0.22 W/m/K; CLTE 3.1×10⁻⁵ in/in/°F (≈5.6×10⁻⁵ /K). The PDF's table columns are garbled in text extraction; this pairing of values with properties is mine and agrees with SABIC. — [Curbell/Ensinger TECAPEI datasheet](https://www.curbellplastics.com/wp-content/uploads/2022/11/TECAPEI-Natural-Data-Sheet.pdf)
- Sources disagree on PEI specific heat:
  - 2000 J/kg/K in one datasheet, with no test method or temperature given. — [RS datasheet](https://docs.rs-online.com/1806/A700000014077904.pdf)
  - 1800 J/kg/K for the melt (SABIC). — [SABIC Ultem (Material Data Center)](https://www.materialdatacenter.com/ms/en/tradenames/Ultem/Saudi+Basic+Industries+Corporation+%28SABIC%29/ULTEM™++Resin+3452+-+Americas/569db8c1/1140)
  - 1050-1220 J/kg/K in a reference database. — [MakeItFrom PEI](https://www.makeitfrom.com/compare/Polyetherimide-PEI/Polyetherimide-PEI)
  - [PRIOR NOTE, SNIPPET]
- PEI (Ultem) glass transition is 217 °C, far above any bed temperature used here [PRIOR NOTE]. — [Pritchard et al. 2026, Polym. Eng. Sci.](https://doi.org/10.1002/pen.71018)
- Reference effusivities (kJ·m⁻²·K⁻¹·s^-½): PVC 0.6, stainless steel 316 7.23, aluminium 23.7. The contact temperature T_c = (e₁T₁ + e₂T₂)/(e₁ + e₂) holds for semi-infinite bodies in perfect contact [PRIOR NOTE]. — [Wikipedia: Thermal effusivity](https://en.wikipedia.org/wiki/Thermal_effusivity)
- A tool steel (P20) measured by laser flash and MDSC: 7800 kg/m³, 29.0 W/m/K, 460 J/kg/K [MEASURED]. This is not spring steel but shows typical steel ρ·c_p. — [Bendada et al. 2004, Appl. Therm. Eng. 24:2029 (NRC accepted manuscript)](https://nrc-publications.canada.ca/eng/view/accepted/?id=d60a65d8-538d-4dc5-88d1-fe43244420d6)
- In 2D FFF modelling with a contact resistance, a 210 °C filament on a 100 °C substrate raises the substrate-side interface only to about 130 °C. The perfect-contact mean is 155 °C. So a TCR lowers the substrate-side jump [PRIOR NOTE]. — [Thézé et al. 2021, Polym. Eng. Sci. 62:336](https://doi.org/10.1002/pen.25781)

### Inferences
**Property set used below.** Spring-steel values are typical handbook values, not sourced this session; the adhesive and magnet values are assumed.

| Layer | k (W/m/K) | ρ (kg/m³) | c_p (J/kg/K) | e (W·s^½/m²K) | α (m²/s) |
|---|---|---|---|---|---|
| TPU (given) | 0.20 | 1200 | 1800 | 657 | 9.3×10⁻⁸ |
| PEI (Ultem 1000) | 0.22 (0.22-0.24) | 1270 | 1200 (1050-2000) | 579 (542-748) | 1.44×10⁻⁷ (0.87-1.65×10⁻⁷) |
| Acrylic PSA adhesive (assumed) | ≈0.18 | ≈1050 | ≈1600 | ≈550 | ≈1.1×10⁻⁷ |
| Stainless spring steel (typical) | ≈16 | 7900 | 500 | ≈7950 | 4.1×10⁻⁶ |
| Carbon spring steel (typical) | ≈45 | 7850 | 475 | ≈12950 | 1.2×10⁻⁵ |
| Aluminium heater plate | - | - | - | 23700 (Wikipedia) | - |
| Magnetic base sheet | unknown (assumed 0.3-1) | - | - | - | - |

**Perfect-contact interface temperature** (semi-infinite bodies, °C; PEI at c_p = 1200, with the c_p = 1050-2000 range in brackets).

| Thread / bed | PEI 40 °C | PEI 60 °C | PEI 100 °C | bare stainless 60 °C | bare carbon steel 60 °C |
|---|---|---|---|---|---|
| 200 °C | 125 [115-128] | 134 [126-137] | 153 [147-155] | 71 | 67 |
| 215 °C | 133 [122-136] | 142 [133-145] | 161 [154-163] | 72 | 67 |
| 230 °C | 141 [129-144] | 150 [140-153] | 169 [161-171] | 73 | 68 |

- The TPU weight in the effusivity mean is 0.53 (0.47-0.55) on PEI, against 0.05-0.08 on steel and 0.03 on aluminium. The PEI coating is what makes the bed "feel" like another polymer to the thread at early times.

**When does the steel start to matter?**
- Characteristic time L²/α_PEI:
  - 75 µm coat: 0.039 s (0.034-0.065)
  - 125 µm film: 0.11 s
  - 150 µm: 0.16 s
  - 200 µm polymer total (film plus adhesive): 0.28 s (0.24-0.46)
  - 560 µm stick-on sheet: 2.2 s
- The surface follows the semi-infinite (effusivity) value until about 0.1-0.25·L²/α and approaches the steel-backed steady state after about 1-2·L²/α.

**The 2D result under a 50 µm strip, perfect contact** (Q5 model). Normalised PEI-surface temperature θ = (T − T_bed)/(T_thread − T_bed) under the strip centre:

| Sheet | 1-10 ms | 0.1 s | 0.3 s | 1 s | 3 s |
|---|---|---|---|---|---|
| Smooth (150 µm PEI + 50 µm adhesive) | 0.50-0.52 | 0.47 | 0.40 | 0.25-0.28 | 0.08-0.12 |
| Powder coat (75 µm) | 0.50-0.52 | 0.35 | 0.26 | 0.15-0.17 | 0.04-0.06 |
| Thick stick-on (560 + 130 µm) | 0.50-0.52 | 0.47 | 0.43 | 0.34 | 0.16 |

- For a 215 °C thread on a 60 °C bed, θ = 0.5, 0.4, 0.28 and 0.12 correspond to about 138, 122, 103 and 79 °C. The PEI under a fresh thread therefore stays above 100 °C for about 1 s on a smooth laminated sheet and about 0.3 s on a powder coat.
- With an interface conductance of 500 W/m²K, the PEI surface rises more slowly: θ = 0.05 at 1 ms, 0.26 at 10 ms, peaking at about 0.37 near 0.1 s. Meanwhile the TPU side of the strip stays hot: θ = 0.97 at 1 ms and 0.58 at 0.1 s.

**Steady 1D resistances per area** (for reference):
- PEI film 125-175 µm: 5.7-8.0×10⁻⁴ m²K/W (h ≈ 1250-1750)
- Adhesive 50-130 µm: 2.8-7.2×10⁻⁴ (assumed k)
- Powder coat 75 µm: 3.4×10⁻⁴ (h ≈ 2900)
- Steel 0.4-0.5 mm: 1-3×10⁻⁵ (negligible)
- Magnet sheet: about 0.75-5×10⁻³ (assumed k)
- These 1D numbers do not apply to a 25-70 µm strip: there the constriction resistance dominates (Q5).

### Gaps
- No measured specific heat or effusivity of PEI film with temperature (40-110 °C) was found. Sources range from 1050 to 2000 J/kg/K.
- No thermal data were found for PEI powder coats. They may contain fillers or pigments; I assumed bulk PEI.
- No thermal data were found for 3M 468MP / 200MP or other laminating adhesives, or for magnetic base sheets.
- The thermal conductivity of the TPU melt at 200-230 °C was not found. The sibling notes give 0.17-0.20 W/m/K at 80 °C.

## 3. Actual PEI surface temperature versus set point, and local warming under freshly deposited plastic

### Takeaway
Only user and vendor measurements exist; no peer-reviewed data were found.
- A Bambu Lab textured PEI plate read 9 K below set point at 70 °C and 16 K below at 110 °C (clamped probe).
- A Prusa MINI+ sheet read 9 K low at 60 °C (non-contact probe).
- A Prusa MK3S user reports about 20 K low at 100 °C (taped thermocouple), and Prusa says the sheet runs 5-10 K below the heater underside.
- In model terms: T_surface ≈ T_set − f·(T_set − T_room) with f ≈ 0.1-0.25. That is 51-56 °C at a 60 °C set point and 81-92 °C at 100 °C, with cooler edges.

Locally, the PEI under a fresh thread heats strongly: about halfway to the thread temperature at contact, still tens of K above the bed after 0.3-1 s (Q2 table). The steel beneath warms only a few K per thread.

### Cited Findings
- Bambu Lab X1C, black textured PEI plate [USER]:
  - Set 70 °C: "IR measures ±60.1°C", "Probe measures 61°C".
  - Set 110 °C: "IR measures ±91.7°C", probe 94 °C.
  - The probe was "clamped between the bed and PEI sheet", i.e. under the steel plate, and warmed "a few minutes". The IR readings followed about an hour of warm-up.
  - The probe was checked against boiling water, and the IR thermometer against body temperature and a 70 °C oven.
  — [Bambu Lab forum: Real bed temperature is way off (up to 20 °C)](https://forum.bambulab.com/t/real-bed-temperature-is-way-off-up-to-20-c/125787)
- Prusa MINI+ [USER]: set 60 °C, measured 51 °C with a "non-contact probe" (sheet type not stated). — [Prusa forum: actual temperature of steel sheet](https://community.prusa3d.com/forum/assembly-and-first-prints-troubleshooting/actual-temperature-of-steel-sheet)
- Prusa MK3S [USER, SNIPPET; thread not opened]:
  - With a taped Type K thermocouple, "from 100°C the temperature on top of the sensor is approximately 20°C lower".
  - More than 5 °C difference between places.
  - Another user at an 85 °C set point measured 65-70 °C, with cooler edges and corners.
  — [Prusa forum: heat bed reaching temperatures 20 °C lower than target](https://forum.prusa3d.com/forum/original-prusa-i3-mk3s-mk3-hardware-firmware-and-software-help/heat-bed-reaching-temperatures-20c-lower-than-target)
- Prusa Knowledge Base [VENDOR]:
  - "There is a difference between the steel sheet temperature and heatbed bottom temperature (~5-10°C)."
  - A contact probe with thermal paste "may still measure around 5°C lower than the actual temperature."
  - IR thermometers are "not the correct way", because they average a large spot and use a fixed emissivity.
  - A user comment reports the left side 6-10 °C cooler.
  — [Prusa KB: Heatbed not heating up properly](https://help.prusa3d.com/article/heatbed-not-heating-up-properly_2086?product=mk3s)
- [VENDOR, SNIPPET] Polymaker advises checking the real bed surface temperature with an IR thermometer, because internal sensors "can read off by 5–10°C". — [Polymaker wiki: build plate temperature](https://wiki.polymaker.com/the-basics/3d-slicers/build-plate-temperature)
- [USER, SNIPPET] A Duet user reports that the surface can take 10-20 minutes to reach the requested temperature and that the thermistor can be up to 10 °C off. — [Duet3D forum: Heat bed temp off](https://forum.duet3d.com/post/4201)
- **Local warming of metal under a polymer melt (injection moulding)** [MEASURED]:
  - Under injected PP (220 °C melt, 25 °C P20 mould, 38-40 MPa cavity pressure), the mould surface temperature "increases by almost 20 °C just after polymer injection". — [Bendada et al. 2004](https://nrc-publications.canada.ca/eng/view/accepted/?id=d60a65d8-538d-4dc5-88d1-fe43244420d6)
  - In a separate study, "the polymer temperature at the surface can be 20°C higher than the mold surface temperature" because of the TCR. — [Delaunay et al. 2000, Polym. Eng. Sci. 40:1682 (abstract via OpenAlex)](https://openalex.org/W2015756669)
- **FFF substrate heating by the nozzle** [MEASURED/MODEL, SNIPPET]: in FFF of metal-filled feedstock, nozzle radiation raised the substrate by about 1.1-1.4 °C at 0.45 mm depth, with a model predicting about 3.5-5 °C at the surface. I saw only the title, abstract metadata and a search summary. — [Thézé et al. 2021, Int. J. Mater. Form. 14:1511](https://doi.org/10.1007/s12289-021-01645-5)
- **FFF first-layer FE model** (PLA, 52 °C bed) [MODEL-ASSUMED]:
  - The bed's maximum nodal temperature reached 56.7 °C (100×100×18 mm bed) and 58.8 °C (60×10×0.2 mm bed), i.e. about 5-7 K local warming in the model.
  - Fixing the attached nodes at bed temperature "may result in errors of up to 7 °C" in those nodes.
  — [Huseynov, Al-Shaikh Ali & Fidan 2023, SFF Symposium](https://utw10945.utweb.utexas.edu/sites/default/files/2023/071%20ThermalSimulationoftheMaterialExtrusionProcesswithDifferentPrintBedBoundaryConditions.pdf)

### Inferences
**Where the steady offset sits.**
- With top losses of about 10-15 W/m²K (natural convection plus radiation), the steady heat flux through the sheet is only about 0.3-1 kW/m².
- The temperature drop across the PEI itself is therefore well below 1 K. The drop across the magnet sheet (assumed 0.75-5×10⁻³ m²K/W) is about 1-5 K.
- A pure 1D estimate gives offsets of only about 3-6 % of (T_set − T_room): 1-2 K at 60 °C and 2-5 K at 100 °C.
- The larger reported offsets (9-20 K) therefore come mostly from:
  - thermistor placement in or under the hot aluminium,
  - a steel-to-magnet contact resistance,
  - edge losses,
  - and partly from measurement bias (taped thermocouples and IR on PEI read low).
- So the PEI surface and the steel are at practically the same steady temperature. The offset should be applied to the steel/bed sink temperature, not across the coating.

**Suggested model parameter.**
- T_sink = T_set − f·(T_set − T_air).
- The raw user data give f ≈ 0.19-0.27: Bambu 9/45 and 16/85, Prusa MINI 9/35, MK3S 20/75.
- Allowing for the ≈5 K low reading of contact probes that Prusa notes, and IR bias on PEI, suggests f ≈ 0.1-0.2. Suggested default f ≈ 0.15 (range 0.1-0.25).
- Default 60 °C → about 55 °C (51-56). 100 °C → about 89 °C (81-92). 110 °C → about 97 °C.
- Subtract a few K more near the plate edges.

**Local warming of the PEI under a fresh thread** (2D, Q5): ≈ +75-80 K at contact on a 60 °C bed, then about +60, +40 and +12-18 K at 0.3, 1 and 3 s (smooth sheet). The powder coat decays about 2× faster.

**Local warming of the steel** (derived):
- Heat into the bed in the first 3 s is about C'·(T_0 − T_bed)·0.75 ≈ 50 J per metre of thread.
- Spread through 0.5 mm stainless over ±√(α t) ≈ ±3.5 mm, this warms the steel by about 3 K, before the magnet sheet drains it.
- A single thread hardly changes the steel. Many loops piled within a few mm in a few seconds add up linearly and can raise the local sink by several K.
- The PEI surface itself (low effusivity) shows the stronger, shorter-lived local rise.

**Warm air above the bed.**
- The natural-convection boundary layer over a hot upward-facing plate is several mm thick: Ra_L ≈ 3×10⁵ for L = 50 mm and ΔT = 35 K, so δ ~ L·Ra^-¼ ≈ 2 mm times an O(1-5) factor.
- A thread lying on the bed (0-0.5 mm high) is therefore surrounded by air close to the bed temperature, not 25 °C (derived scaling; no measurement found).

### Gaps
- No peer-reviewed or vendor measurement was found of PEI surface temperature against set point, and none that separates smooth from textured sheets at the same set point. The textured data come from one Bambu Lab user, the smooth or unknown data from Prusa users.
- No measured PEI surface temperature history under a freshly deposited thread or road was found (thermocouple or IR).
- No measured air temperature profile was found within 1 mm of a heated print bed.

## 4. Thermal contact conductance between a polymer melt and a solid surface at low or zero pressure: values, and dependence on wetting, roughness, temperature and solidification

### Takeaway
Melt-on-metal contact conductances measured in injection moulding are about 1000-5000 W/m²K while the melt is pressurised and in contact (typical TCR ≈ 2×10⁻⁴ m²K/W). They are lower, about 450-1600 W/m²K, for more viscous or colder melts, and once shrinkage opens an air gap at zero cavity pressure. Even then they stay of order 10³, not 10¹-10². Solid polymer pressed on metal gives only 140-190 W/m²K. No measurement exists for a free-falling melt thread on PEI at zero pressure. FFF models use 30-1500 W/m²K for the bed, all assumed or tuned. Lower viscosity (hotter melt) improves conformity. A rough (textured) surface at zero pressure gives contact on asperity peaks across air gaps of order the texture depth: h ≈ k_air/δ ≈ 600-3000 W/m²K for δ = 10-50 µm (derived).

### Cited Findings
- Injection-moulding meta-analysis (224 TCR values from 17 studies, polymer melts on metal moulds) [PRIOR NOTE]:
  - "Typical values of TCR are on the order of 0.0002 m²K/W, corresponding to heat transfer coefficients of 5000 W/(m²K)".
  - TCR falls with higher temperature and pressure and rises sharply once an air gap forms on cooling.
  — [Masato, Kazmer & Gruber 2023, Polym. Eng. Sci.](https://doi.org/10.1002/pen.26496)
- Gruber, Masato & Kazmer 2025 [MEASURED, PRIOR NOTE]:
  - At 10-50 MPa, raising polymer temperature cut TCR from about 2.2×10⁻³ to 0.3×10⁻³ m²K/W (h ≈ 450 to 3300). The authors attribute this to lower viscosity giving more true contact.
  - TCR falls by about 5.35×10⁻⁵ m²K/W per MPa.
  - Solid ABS on Al6061 at 0.5-2.8 MPa and 10-80 °C gave TCR 0.0053-0.0071 m²K/W (h ≈ 140-190).
  — [Gruber, Masato & Kazmer 2025, Polym. Eng. Sci.](https://doi.org/10.1002/pen.70028)
- Bendada et al. 2004: PP injected into a P20 steel mould (220 or 275 °C melt, 25 or 50 °C mould, 2.5 or 16 MPa hydraulic holding pressure, 38-40 MPa cavity pressure). TCR came from an IR waveguide pyrometer on the polymer surface plus an inverse method on two thermocouples [MEASURED; values read off their Figs. 4-5, so approximate]:
  - About 4×10⁻⁴ m²K/W (h ≈ 2500) while the cavity is pressurised.
  - When cavity pressure reaches zero (≈12 s), "a sudden rise in TCR" from the air gap, peaking at about 6-9×10⁻⁴ (h ≈ 1100-1650) and settling near 5-6×10⁻⁴ (h ≈ 1700-2000).
  - With a 50 °C mould the gap was negligible and TCR stayed about 2.2-3.2×10⁻⁴ (h ≈ 3100-4500).
  - Further statements: TCR is "insensitive to the change in the melt temperature as long as the contact at the interface is maintained", but higher melt temperature gives "closer proximity and a better conformity with the wall". "Mold temperature is probably the most influent parameter on air gap development".
  - Real contact during filling and packing is "only [on a] few points" yet TCR is "low and relatively constant".
  — [Bendada et al. 2004 (NRC accepted manuscript)](https://nrc-publications.canada.ca/eng/view/accepted/?id=d60a65d8-538d-4dc5-88d1-fe43244420d6)
- Delaunay et al. 2000 [MEASURED; abstract only]: TCR between polymer and mould is "not negligible and not constant with time". "Asymmetric air gaps have been observed when cavity pressure becomes equal to atmospheric pressure". — [Delaunay et al. 2000 (OpenAlex record)](https://openalex.org/W2015756669)
- Yu, Sunderland & Poli 1990 [MEASURED; abstract only]: because of thermal expansion, melt compressibility and mould deformation, in-cavity shrinkage is smaller in thicker parts, "therefore, the TCR value of a thicker part is lower than that of a thinner part". — [Yu et al. 1990, Polym. Eng. Sci. 30:1599](https://doi.org/10.1002/pen.760302408)
- Sridhar, Yin & Narh 2000 [abstract only]: post-filling TCR "is shown to depend on the gap formed between the part and the mold wall due to" shrinkage. — [Sridhar et al. 2000 (OpenAlex record)](https://openalex.org/W2522973112)
- Somé et al. 2015 model the time evolution of TCR during solidification. Keywords include crystallization and mould surface roughness; no numbers were accessible. — [Somé et al. 2015, Appl. Therm. Eng. 84:150](https://doi.org/10.1016/j.applthermaleng.2015.03.037)
- FFF bed boundary conditions, PLA first-layer FE study (Huseynov et al. 2023) [MODEL-ASSUMED]:
  - Two bed contact conductances were compared: h_contact = 30 W/m²K, attributed to Costa et al. 2015, and 1500 W/m²K as the other extreme.
  - Their conclusion: because polymers have k of order 0.1 W/m/K, a bed conductance of order 1500 W/m²K behaves much like a fixed bed temperature and is cheaper to compute. Otherwise "the thermal contact resistance must be calculated precisely by curve fitting to experimental results".
  — [Huseynov et al. 2023, SFF Symposium](https://utw10945.utweb.utexas.edu/sites/default/files/2023/071%20ThermalSimulationoftheMaterialExtrusionProcesswithDifferentPrintBedBoundaryConditions.pdf); original: [Costa, Duarte & Covas 2015, Virtual Phys. Prototyp. 10:35](https://doi.org/10.1080/17452759.2014.984042)
- ABS Costa-type lumped model calibrated to IR data [TUNED, PRIOR NOTE]: filament-plate conductance 86 W/m²K and filament-filament 200 W/m²K, with plate 110 °C, nozzle 240 °C, road 0.8 × 0.7 mm and total contact fraction 0.15. — [Kapusuzoglu et al., arXiv 2608.18431](https://arxiv.org/abs/2608.18431)
- Costa et al., as reported by Thézé et al., measured "low" contact conductances by thermography plus an analytical solution [MEASURED/FITTED, secondary, PRIOR NOTE]: about 250 W/m²K for an ABS melt filament on a solidified filament and about 50 W/m²K between adjacent filaments. — [Thézé et al. 2021, Polym. Eng. Sci.](https://doi.org/10.1002/pen.25781)
- Lepoivre, Boyard, Levy & Sobotka (ESAFORM 2020) built an instrumented FFF heat-transfer and adhesion study: Creality CR-10, ABS and CF-PEKK, thermally controlled bench. I could not access the full text or any contact-resistance value. — [HAL record hal-02865305](https://hal.archives-ouvertes.fr/hal-02865305)
- Film casting and lamination (qualitative only) [SNIPPET]:
  - An air layer carried by a rotating chill roll causes uneven heat removal. Reducing the entrained air's velocity below about 50 % of its initial value "greatly improve[s] the heat transfer". — [US patent 4,988,471](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4988471)
  - Air knives, vacuum boxes and pressure rolls are used to pin the web, so that air is not entrained between web and roll. — [SPE Extrusion Division: film and sheet pinning](https://www.4spe.org/files/Chapters/D22/ConsultantsCorner/Vol16/Vol16-01-03-Film%20and%20Sheet%20Pinning%20Techniques%20to%20Promote%20Heat%20Transfer%20to%20Cooling%20Rolls%20-%20SPE%20Extrusion%20Division.pdf)

### Inferences
**Wetted strip on smooth PEI.**
- A 200-230 °C TPU melt wets PEI within milliseconds to tens of milliseconds. The sibling note on adhesion estimates asperity filling in about 3-30 ms on smooth PEI.
- Molecular contact over the wetted strip should therefore resemble the pressurised injection-moulding regime: h_c ≈ 1000-5000 W/m²K, perhaps higher, since there is no oxide or mould-release layer and both sides are polymer.
- The present placeholder of 2000 W/m²K is inside this range.

**Textured PEI.**
- At zero applied pressure the thread rests on the coat's peaks. The sibling note estimates 0.03-1.7 s to fill 10-50 µm features, longer than the time the melt stays mobile.
- The contact is then peak contacts plus air in the valleys: h_c ≈ k_air/δ_eff, with k_air ≈ 0.03 W/m/K at 100-150 °C. That gives about 3000 W/m²K for δ = 10 µm and 600 W/m²K for δ = 50 µm.
- These are still not small compared with the other resistances (Q5).

**Shrinkage and air-gap formation.**
- The injection-moulding mechanism needs the part to shrink away from a confining wall once pressure is gone. A thread lying on a bed has no confining wall.
- Its strip stays bonded unless it peels: TPU adheres strongly to PEI (sibling notes).
- Thermal contraction (TPU CLTE about 10⁻⁴ /K against PEI 5.6×10⁻⁵ /K and steel about 1-2×10⁻⁵ /K) mostly loads the bond in shear rather than opening a normal gap.
- If a 5-20 µm gap did open, the 2D calculation (Q5) shows the bed conductance falls by only 15-30 %. Injection moulding likewise shows only a 1.5-2× rise in TCR when the gap opens.

**Temperature dependence.**
- Expect h_c to fall as the melt cools and stiffens, mainly through less conformity (Gruber: 450-3300 W/m²K across the temperature range).
- But once the strip is wetted and frozen in place, the contact area does not shrink. The main temperature effect in the model is the stop on further spreading, which the simulator already handles.

### Gaps
- No measured contact conductance exists for a polymer melt thread or droplet lying on PEI, or on any polymer-coated surface, at zero applied pressure.
- No FFF bed contact conductance specific to PEI-coated steel was found. The 30 W/m²K value attributed to Costa et al. 2015 and the 1500 W/m²K value are bounding or assumed. The 86 W/m²K value is a lumped-model fit for squashed ABS roads.
- Full texts of Costa et al. 2015, Lepoivre et al. 2020, Dawson et al. 2008 (NPL melt-mould HTC versus pressure) and Delaunay et al. 2000 could not be accessed. Their numerical TCR histories are therefore missing here.
- No numerical chill-roll or film-lamination heat transfer coefficients were retrieved (only qualitative statements on air entrainment and pinning).

## 5. Combining the stack: total conductance from the thread through the interface and PEI into the steel, and comparison with conduction inside the thread near a narrow contact strip

### Takeaway
The interface conductance is not the bottleneck; geometry is. A 2D conduction calculation (described below) of a 0.5 mm TPU thread touching the bed over a 25-70 µm strip gives:
- ≈0.19 W/m/K for a perfect strip on an ideal isothermal bed. This is the limit set by conduction inside the thread toward the strip; the analytic πk/ln(4R/a) gives 0.14-0.19.
- ≈0.08-0.12 W/m/K for the same strip on PEI-coated steel, because the PEI under the strip adds a constriction about as large as the thread's own.
- ≈0.17-0.25 W/m/K once air conduction across the thin gap beside the strip is included. That near-contact air roughly doubles the strip-only value.

These results hardly depend on h_c (≥ 500 W/m²K) or on strip width. The current 0.1 W/m/K (2000 W/m²K × 50 µm) is therefore at or below the physical estimate. A weaker bed path cannot be justified from the bed side. Bed-side effects that would keep a real thread warm longer than the simulator are:
- the warm air around a thread lying on a hot bed (convective sink ≈ T_bed rather than 25 °C),
- cumulative local heating of the PEI and steel under piled loops.

One bed-side correction works the other way: the measured bed surface is 5-15 K below the set point, which slightly speeds cooling.

### Cited Findings
- FE study conclusion [MODEL-ASSUMED]: with polymer k of order 0.1 W/m/K, a bed conductance of order 1500 W/m²K behaves like a fixed-temperature bed. In other words, the polymer's own conduction, not the interface, controls the first-layer temperature once h ≳ 10³ W/m²K. — [Huseynov et al. 2023](https://utw10945.utweb.utexas.edu/sites/default/files/2023/071%20ThermalSimulationoftheMaterialExtrusionProcesswithDifferentPrintBedBoundaryConditions.pdf)
- Validated FFF thermal models treat each filament as nearly lumped. Each loses heat through a fraction λ of its perimeter to the plate or neighbours with conductance h_i [PRIOR NOTE]. — [Kapusuzoglu et al., arXiv 2608.18431](https://arxiv.org/abs/2608.18431)
- Costa et al. found the filament cross-section temperature "relatively uniform except when the heat contact between the filament and the substrate is considered perfect" [PRIOR NOTE, secondary]. — [Thézé et al. 2021](https://doi.org/10.1002/pen.25781)
- The sibling landing-deformation note made a similar order-of-magnitude argument (no external source):
  - The air wedge beside the strip conducts about πk_air·√(2R/δ) ≈ 2 W/m/K for δ ≈ 1 µm, more than the thread's internal conduction (≈0.1-0.2 W/m/K), which therefore limits bed cooling.
  - "do not tie thermal conductance linearly to 2a".
  [PRIOR NOTE, derived]

### Inferences
**2D conduction model (my calculation).**
- Geometry and method:
  - Cross-section of a round TPU thread (R = 0.25 mm) lying on a bed. Finite volume, implicit Euler, non-uniform grid with 1 µm cells near the contact.
  - Halving every cell changed G' by less than 1 %, so the grid is converged.
  - The problem is linear: results are in θ = (T − T_bed)/(T_landing − T_bed) and apply to any landing and bed temperature.
- Materials:
  - TPU as given.
  - PEI: k 0.22, ρc_p 1.52×10⁶ J/m³K.
  - Adhesive: k 0.18, ρc_p 1.7×10⁶ (assumed).
  - Stainless steel 0.5 mm: k 16. Carbon steel (k 45) tested: no difference.
  - The steel underside is tied to the heater through 500 W/m²K, standing for the magnet sheet (assumed).
- Contact:
  - The circle is truncated to a wetted strip of width w (25, 50 or 70 µm) with interface conductance h_c (∞, 2000, 1000, 500).
  - Textured analogue: the thread is lifted 5-20 µm with no wetted strip, so contact is only through the air gap.
- Air: k 0.03 W/m/K. Three variants:
  - (i) none: "strip only";
  - (ii) air conducting only within 50 or 100 µm of the bed: the near-contact "wedge", where the gap is under about 50 µm, i.e. |x| ≲ 0.16 mm;
  - (iii) all still air in a box reaching 0.25 mm above the thread: an upper bound that overlaps with convection.
- The free surface is otherwise adiabatic, so the result is the bed path alone.
- Outputs: G'_avg(t) = −C'·ln θ̄(t)/t, the constant lumped conductance that reproduces the thread-mean temperature at time t, and G'_inst = −C'·(dθ̄/dt)/θ̄.

**Results.** G'_avg in W/m/K at 0.3, 1 and 3 s; then G'_inst at 1-3 s; then the time t₁₅₀ for the bed path alone to cool the mean from 215 to 150 °C on a 60 °C bed.

| Case (w = 50 µm unless noted) | G'_avg 0.3 s | G'_avg 1 s | G'_avg 3 s | G'_inst | t₁₅₀ |
|---|---|---|---|---|---|
| Isothermal bed, perfect, strip only | 0.236 | 0.206 | 0.196 | 0.19 | 1.14 s |
| Isothermal bed, h_c = 2000, strip only | 0.070 | 0.067 | 0.066 | 0.066 | 3.5 s |
| Isothermal bed, perfect, + wedge < 100 µm | 0.429 | 0.356 | 0.331 | 0.31-0.32 | 0.62 s |
| Smooth PEI 150 + adh 50 µm on steel, perfect, strip only, w = 25 | 0.095 | 0.086 | 0.083 | 0.081 | 2.8 s |
| Same, w = 50 | 0.122 | 0.109 | 0.104 | 0.101 | 2.2 s |
| Same, w = 70 | 0.140 | 0.123 | 0.117 | 0.113 | 2.0 s |
| Same, h_c = 2000, strip only | 0.055 | 0.052 | 0.051 | 0.050 | 4.6 s |
| Smooth, perfect, + wedge < 50 µm | 0.229 | 0.193 | 0.179 | 0.17 | 1.22 s |
| Smooth, perfect, + wedge < 100 µm | 0.262 | 0.221 | 0.204 | 0.19-0.20 | 1.06 s |
| Smooth, h_c = 2000, + wedge < 100 µm | 0.254 | 0.215 | 0.200 | 0.19 | 1.08 s |
| Smooth, h_c = 500, + wedge < 100 µm | 0.252 | 0.214 | 0.198 | 0.19 | 1.10 s |
| Smooth, perfect, all air (upper bound), w = 25-70 | 0.34-0.35 | 0.30 | 0.28 | 0.26-0.27 | 0.75 s |
| Powder coat 75 µm on steel, perfect, strip only | 0.139 | 0.127 | 0.121 | 0.118 | 1.9 s |
| Powder coat, perfect, + wedge < 100 µm | 0.314 | 0.270 | 0.249 | 0.23-0.24 | 0.84 s |
| Powder coat, thread lifted 5 µm (textured), + wedge | 0.274 | 0.240 | 0.225 | 0.21 | 0.96 s |
| Powder coat, lifted 10 µm, + wedge | 0.247 | 0.219 | 0.206 | 0.20 | 1.06 s |
| Powder coat, lifted 20 µm, + wedge | 0.204 | 0.185 | 0.176 | 0.17 | 1.28 s |
| Thick stick-on 560 + 130 µm, perfect, all air | 0.338 | 0.268 | 0.217 | 0.21 → 0.18 | 0.84 s |

**Reading the table as a resistance stack** (per unit length, long-time):
- Inside the thread to a 50 µm strip: R'_int ≈ 5.1-5.3 m·K/W (G' ≈ 0.19). This is the internal-constriction limit.
- PEI under the strip: R'_PEI ≈ 4.7 m·K/W (G' ≈ 0.21) for 150 µm film + 50 µm adhesive, and ≈3.1 m·K/W (G' ≈ 0.33) for a 75 µm powder coat. That is, 1/0.104 − 1/0.19 and 1/0.121 − 1/0.19.
- Interface on the strip: R'_c = 1/(h_c·w), i.e. 10 m·K/W for 2000 W/m²K × 50 µm, and 40 m·K/W for 500 W/m²K.
  - In a strip-only model this term exceeds the thread and PEI terms combined (≈9.7 m·K/W) when h_c ≲ 2000 W/m²K, and is comparable up to about 4000. The series sum at h_c = 2000 is 0.051 W/m/K, matching the 2D value.
  - With the near-contact air wedge in parallel, the heat simply bypasses the strip interface. The answer then becomes insensitive to h_c ≥ 500 W/m²K (0.198 against 0.204).
- Near-contact air: adds ≈0.08-0.13 W/m/K, about as much as the wetted strip itself. The values are 0.075 (smooth, air below 50 µm), 0.10 (smooth, below 100 µm), 0.13 (powder coat) and 0.135 (isothermal bed).
- Steel and below: negligible on these time scales. Carbon versus stainless steel changes G' by under 3 %.
- Equivalent per-area values over a 50 µm strip, for the simulator's G' = h·w form:
  - G' = 0.20 corresponds to h ≈ 4000 W/m²K (range 3400-5000 for 0.17-0.25).
  - The current 0.1 W/m/K (h = 2000) equals the strip-only, perfect-contact value on smooth PEI-on-steel (0.10).
  - The conductance is not proportional to w. Varying w from 25 to 70 µm changed G' by about ±1 % with air conduction (the all-air runs) and by −20 %/+12 % in strip-only runs.

**Time dependence.**
- G' is higher in the first 0.1 s: G'_avg ≈ 0.34 at 0.1 s for smooth plus wedge, falling to ≈0.20 by 1-3 s.
- The thick stick-on sheet keeps falling (0.18 at 3 s) because its 0.7 mm polymer layer heats up.
- For a lumped vertex, a constant G' of 0.20 W/m/K (smooth) or 0.23 (powder coat) is adequate. The early excess only matters for the first 0.1-0.3 s, during which the mean drops by under 10-20 % of its excess.
- If time dependence is wanted, the computed G'_inst (W/m/K) at 0.03, 0.1, 0.3, 1, 3 and 6 s after landing is:

  | Case | 0.03 s | 0.1 s | 0.3 s | 1 s | 3 s | 6 s |
  |---|---|---|---|---|---|---|
  | Smooth + wedge | 0.34 | 0.25 | 0.21 | 0.20 | 0.19 | 0.18 |
  | Powder coat + wedge | 0.37 | 0.31 | 0.26 | 0.24 | 0.23 | 0.22 |
  | Textured, lifted 10 µm | 0.29 | 0.25 | 0.22 | 0.20 | 0.20 | 0.19 |
  | Smooth, strip only, w = 70 | 0.17 | 0.13 | 0.12 | 0.11 | 0.11 | 0.11 |

  Interpolate in log t. The decay is faster than t^-½, so a simple √t correction overstates the early excess.

**What to program (inference, PEI-on-steel, thread lying on the PEI).**
- Bed conductance: G'_bed ≈ 0.20 W/m/K (0.15-0.25) for smooth PEI film and 0.20-0.24 for textured powder coat. Use 0.08-0.12 only if near-contact air conduction is deliberately excluded.
- Do not scale G' linearly with contact width. If a width dependence is wanted, use G'_bed ≈ [1/G'_int(a) + 1/G'_PEI(a)]⁻¹ + G'_air with:
  - G'_int ≈ πk_TPU/ln(4R/a),
  - G'_PEI ≈ 0.2-0.33 W/m/K,
  - G'_air ≈ 0.1 W/m/K,
  - and the interface term 1/(h_c·2a) placed in series with the strip branch only.
- Sink temperature: T_set − f·(T_set − T_air), with f ≈ 0.15 (Q3). The 2D G' values already include the transient heating of the PEI under the thread, so the sink is the steel/bed temperature.
- Multi-shell vertices: apply G'_bed to the outer shell but keep the 2D value.
  - The axisymmetric shell model's own mean-to-surface resistance (≈1/(8πk) ≈ 0.2 m·K/W) is small against the strip constriction (≈5 m·K/W).
  - The shell model cannot represent the constriction, so do not shrink G' expecting the shells to add it.
- Avoid double counting with convection. The near-contact air zone covers |x| ≲ 0.16 mm, about ±40° or 20-25 % of the perimeter. If G'_bed includes it, remove about 20-25 % of the perimeter from the convective and radiative area of bed-lying vertices.

**What it means for "the real thread stays floppy longer than simulated"** (lumped check, using the simulator's own convection correlation).

Context from the code:
- `vtp2/simulation.py` sets the bed conductance to h_contact·2r·ℓ·0.1 at T_bed.
- `vtp2/thermal.py` applies Churchill-Chu or Churchill-Bernstein convection plus ε = 0.9 radiation over the full perimeter to 25 °C, including vertices lying on the bed. For a 0.5 mm thread in still air that is h_conv ≈ 47-54 W/m²K and h_rad ≈ 8-12 W/m²K, i.e. G'_conv+rad ≈ 0.09-0.10 W/m/K.

Times for a 215 °C thread to reach 150, 120, 100 and 80 °C, lumped:

| Bed 60 °C | 150 °C | 120 °C | 100 °C | 80 °C |
|---|---|---|---|---|
| (A) Current model | 1.0 s | 1.7 s | 2.4 s | 3.4 s |
| (B) G'_bed = 0.20 with current convection | 0.7 s | 1.2 s | 1.7 s | 2.5 s |
| (C) G'_bed = 0.20, convection on the upper 70 % to local air at T_bed − 5 K, radiation split room/bed | 0.8 s | 1.4 s | 2.1 s | 3.1 s |
| (E) Strip-only G'_bed = 0.10 with warm-air convection | 1.3 s | 2.3 s | 3.2 s | 4.9 s |

| Bed 100 °C | 150 °C | 120 °C | 100 °C |
|---|---|---|---|
| (A) Current model | 1.2 s | 2.1 s | 3.2 s |
| (C) | 1.2 s | 2.6 s | 6.0 s |

Interpretation:
- From the bed side alone, the physically estimated bed path makes cooling on PEI faster, not slower, than the current model.
- The two bed-side effects that slow late-stage cooling are both about the sink temperature, and both are absent from the code:
  - the warm air near the bed (it matters most at high bed temperature and late times),
  - cumulative heating of the PEI and steel under piled loops.
- If the observed slow stiffening is real, its main causes probably lie outside the bed contact:
  - convection overestimated for a thread inside the bed's warm boundary layer,
  - loops resting on earlier loops instead of on PEI,
  - TPU melt properties or rheology.

**Reconciliation with the FFF literature values.**
- The 86 W/m²K plate conductance (tuned) and the 30 W/m²K value attributed to Costa are per-area h applied over a perimeter fraction in lumped models. With a contact length of 0.3-0.6 mm they give G' ≈ 0.01-0.05 W/m/K, well below this 2D estimate.
- They were fitted to squashed ABS roads with internal and convective effects lumped together, or assumed. They are not measurements of the bed interface, and they should not be transferred to a round free-falling TPU thread.

### Gaps
- No experimental cooling curve was found for a single thread or road lying on PEI-coated steel (IR or thermocouple) that could validate G'_bed ≈ 0.2 W/m/K. A simple check would be IR-filming a single straight TPU line laid from 5-20 mm height on the user's bed. Compare the decay time with the predicted t₁₅₀ ≈ 0.8-1.1 s for the bed path plus warm-air loss, against about 1.0 s in the current model.
- The 2D model assumes constant properties, a truncated-circle neck, still air with no rarefaction correction below about 1 µm, and an assumed adhesive and magnet sheet. TPU k falling to about 0.17 W/m/K in the melt would lower G'_int by about 15 %.
- The thread temperature profile (hot top, cool bottom) and its effect on bending stiffness are not captured by a single lumped temperature. This matters for "floppiness" and is outside this note.
