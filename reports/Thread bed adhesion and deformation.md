# Landed TPU threads stick instantly, stay round

A 210 °C TPU thread that falls 1.5 mm onto a 60 °C bed sticks where it lands from the first contact, and its cross-section stays almost perfectly round. Before any bond has matured, the melt itself holds the thread in place. Molten polymers do not slip on high-energy walls, and a shear load the size of the thread's weight drags a molten contact at only about 0.1–1 µm/s. Within the 0.01–1 s that the thread's skin stays above about 150 °C, the melt wets the bed. The thermodynamic work of adhesion is only 0.05–0.10 J/m² on PEI, polyimide or clean glass. As TPU cools toward bed temperature, however, viscoelastic dissipation multiplies the energy needed to separate the interface 100–1000-fold. That is why vendors warn that TPU tears the coating off smooth PEI. The simulator's current bed law is Coulomb friction with μ = 0.5 acting on the thread's weight, which allows 1.15 µN of resistance per millimetre. It underestimates the sideways holding capacity of even a narrow contact 200–8000-fold. Worse, it has the wrong form: the resistance comes from viscosity and adhesion and scales with contact width, not with normal force. Deformation is minor. Inertia (Weber number 0.009) and gravity (Bond number 0.024) are negligible. Capillary spreading runs on an 8–80 s clock, which cooling stops within about a second. The final contact is a strip only 25–70 µm wide, and the rod centreline drops by about a micron, less than the contact barrier's 5 µm range. No peer-reviewed bed-adhesion measurement exists for any TPU, and no published test resembles an unsquashed thread, so every strength value below is derived or borrowed. The recommended model makes the existing no-slip ties the bed contact. Every vertex that touches the bed with its skin at or above 150 °C is anchored. The anchor gets a cohesive capacity scaled by a 30 µm contact width and a wetting state, and its damage is updated between Newton solves. Coulomb friction is kept only for cold touchdowns and non-stick beds. In practice the only failure mode that matters is the newest contact peeling under lifting or nozzle-drag loads. A fresh contact gives way to these at forces from about 2 µN to a fraction of a millinewton.

## Wetting supplies 0.08 J/m², and viscous loss multiplies it up to a thousandfold

A molten thread sticks because the hot melt wets the bed and makes molecular contact; cooling then freezes that contact in place. The thermodynamic part of this is small and nearly the same on every common bed. The work of adhesion follows Dupré's relation W_a = γ₁ + γ₂ − γ₁₂. In the Owens–Wendt–Rabel–Kaelble (OWRK) model it becomes W_a = 2[(γ₁ᴰγ₂ᴰ)^½ + (γ₁ᴾγ₂ᴾ)^½], where D and P are the dispersive and polar parts of each surface energy ([Krüss surface free energy theory](https://epfl.ch/research/facilities/cmi/wp-content/uploads/2024/11/Kruss_SFE_theory_2024.pdf)). Accu Dyne lists averages of 39.3 mJ/m² for polyurethanes (30.8 dispersive, 8.6 polar) and 47.0 mJ/m² for polyimide (38.2 and 8.8) ([Accu Dyne](https://www.accudynetest.com/polytable_02.html)). With these, **TPU on polyimide gives W_a ≈ 86 mJ/m² and an interfacial tension of only about 0.4 mN/m** (derived). That makes the pair about as compatible as PP on a PP plate, a combination Spoerk et al. found to weld ([Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490/htm)). For TPU, PLA, ABS and PETG on PEI, polyimide or clean glass, W_a falls between 0.07 and 0.10 J/m² and varies by less than about ±15% from bed to bed (derived).

FFF measurements show the same pattern. Hirsch et al. measured a polar component of only 4.5 mN/m on a PEI film and a total surface energy of 13.99 mN/m on bare FR-4, against 63.16 mN/m on a PVA glue layer. They attribute ABS's failure to stick to PEI film below a 100 °C bed to that low polar fraction ([Hirsch et al. 2025](https://doi.org/10.1002/masy.70120)). Glass stands out only when it is wet: adsorbed water makes clean soda-lime glass behave "as a low-energy surface" ([Shafrin & Zisman 1967](https://doi.org/10.1111/j.1151-2916.1967.tb15166.x)). TPU's urethane N–H groups should also form hydrogen bonds with PEI's imide carbonyls and with the silanol groups on glass. OWRK does not capture this acid–base contribution, and nobody has measured it for TPU on PEI. Either way, thermodynamics alone cannot explain why beds differ so much in practice.

What a peel or shear-off test measures is a different and much larger quantity. Gent and Schultz wrote the separation energy as G = W₀[1 + Φ(v, T)], where Φ is a dissipation function of crack speed and temperature ([Huault et al. 2019](https://doi.org/10.1111/1750-3841.14462)). On interlinked rubber sheets, Chun and Gent measured **G up to about 1000 × G₀ near the glass transition**. The factor depended mainly on peel rate and on T − Tg ([Chun & Gent 1996](https://doi.org/10.1002/%28SICI%291099-0488%2819960930%2934%3A13%3C2223%3A%3AAID-POLB11%3E3.0.CO%3B2-7)). Barquins confirmed the form G − w = w·Φ(a_T·v), with temperature entering only through the WLF shift factor a_T. On polyurethane strips it predicted peeling kinetics to within 3% ([Barquins 1984](https://doi.org/10.1002/app.1984.070291106)). Gent showed that pull-off of a viscoelastic adhesive falls on a single WLF master curve, with strength "due mainly to dynamic effects in the adhesive of a viscous nature" ([Gent 1971](https://doi.org/10.1002/pol.1971.160090205)).

Pressure-sensitive adhesives (PSAs) show the scale. Their peel energy peaks near 2.1 kJ/m² at Tg and falls 75% within 10 K above it. It also follows Γ ∝ Vⁿ in peel speed V, with n ≈ 0.1–0.6 ([Annapooranan et al. 2023](https://doi.org/10.1002/adfm.202309123)). The same physics lets a PDMS stamp pick up ink at 10 cm/s and release it at 1 mm/s ([Li, Zhang & Wang 2024](https://doi.org/10.1002/idm2.12139)). Practical bed adhesion is therefore 10²–10³ times W_a, and most of it is set by the polymer's viscoelastic state, not the bed's chemistry.

Beds differ mainly in how they affect contact and dissipation. Roughness adds interlocking and contact area. Sanding a UHMW-PE plate from Ra 1.3 to 9.7 µm raised PP shear-off force from 155.5 to 346.2 N ([Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490/htm)). Prusa rates smooth PEI "Not recommended" for TPU 95A, because adhesion is too strong and removal damages the sheet. It recommends textured PEI instead, while warning that adhesion there can also be too strong ([Prusa TPU 95A guide](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4)). It says the powder-coated textured sheet needs no separation layer even for very soft flex, and that prints come off "without damaging the surface" ([Prusa flexible materials](https://help.prusa3d.com/article/flexible-materials-tpu-tpe_2057)). One user pulled part of a sheet's PEI cover off while removing a TPU print ([Prusa forum](https://forum.prusa3d.com/forum/english-forum-original-prusa-i3-mk4-assembly-and-first-prints-troubleshooting/sheet-cover-ripped-off-with-tpu-flex-print)). PETG behaves the same way on clean smooth PEI ([Prusa surface preparation](https://help.prusa3d.com/article/print-surface-preparation_686951?product=mk3-9)). Glue stick works as a deliberate weak link: PVA and PVP raise the bed's surface energy, yet "served as release agents for the printed part" ([Hirsch et al. 2025](https://doi.org/10.1002/masy.70120)). BuildTak's composition is not disclosed. A RepRap wiki entry suggests glass-fibre-reinforced PEI and also cites an FTIR analysis that points to polycarbonate ([RepRap wiki](https://reprap.org/wiki/Bed_material)). No adhesion data for BuildTak were found.

Four properties together let TPU out-pull the bond between a PEI film and its steel sheet:

- Its W_a is as high as any polymer's.
- At 20–60 °C it sits 55–95 K above its −35 °C soft-segment Tg, so peeling dissipates energy in a large rubbery volume.
- Its tensile modulus of 12 MPa builds almost no cooling stress to pre-load the interface.
- With 26 MPa ultimate strength and 660% elongation ([NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)), it does not fail internally first.

The weakest link is then the coating itself.

## A PEI film holds the interface near 140 °C for a tenth of a second

### Effusivity sets the first temperature; film thickness sets how long it lasts

When two thick bodies touch, their interface jumps to the effusivity-weighted mean T_i = (e_p·T_p + e_b·T_b)/(e_p + e_b), where effusivity is e = (kρc_p)^½. For perfect contact between semi-infinite bodies it stays there indefinitely ([Wikipedia: Thermal effusivity](https://en.wikipedia.org/wiki/Thermal_effusivity)). TPU melt has e ≈ 660 W·s^½/m²K; Covestro's data for the solid give 590–715 ([Covestro](https://solutions.covestro.com/en/highlights/articles/theme/product-technology/thermal-properties-tpu)). PEI, with k = 0.22 W/m·K ([Ultem datasheet](https://www.plasticsintl.com/media/d0wpdl3m/ultem-data-sheet.pdf)), has e ≈ 550. A 210 °C melt on a 60 °C bed therefore meets the interface temperatures in Table 1. PLA, ABS and PETG melts have similar effusivities, so the same values apply to them within a few kelvin.

**Table 1.** Interface temperature at perfect contact, 210 °C melt on a 60 °C bed (derived; steel, glass and Kapton properties are typical values, not verified for these beds)

| Bed | Effusivity (W·s^½/m²K) | Interface temperature |
|---|---|---|
| Polyimide (Kapton) | ≈ 430 | 151 °C |
| Thick PEI | ≈ 550 | 142 °C |
| Soda-lime or borosilicate glass | ≈ 1450–1490 | 106–107 °C |
| Stainless steel | ≈ 7200 | 71 °C |
| Carbon spring steel | ≈ 13,600 | 67 °C |
| Aluminium | ≈ 20,000–23,700 | 65 °C |

Real PEI sheets are thin films, 0.15–0.175 mm of PEI on 0.4–0.5 mm of spring steel ([3DEA](https://www.3dea.co.nz/shop/product/double-sided-pei-powder-coated-spring-steel-magnet-build-surface/); [Fabreeko](https://fabreeko.com/collections/pei/products/fabreeko-cr-6-se-254-245-sized-dual-pei-bed)). Such a film holds the PEI value only until heat has crossed it. After that the steel, whose effusivity is far higher, pulls the interface down toward the bed set-point. A one-dimensional conduction model (Table 2) shows **a 0.15 mm film holding about 141 °C at 30 ms, 135 °C at 0.1 s, 117 °C at 0.3 s and 95 °C at 1 s**. The plateau lasts about 0.1–0.2·d²/α, where d is the film thickness and α the PEI's thermal diffusivity. Glass a few millimetres thick holds about 106 °C for seconds, until the thread itself cools. The model has two limitations. It leaves out the magnetic sticker and heater under the steel. And after about 0.1 s, heat in the TPU has penetrated further than the contact strip's half-width (about 95 µm at 0.1 s and 0.3 mm at 1 s). A round thread on a narrow strip therefore cools faster than this one-dimensional picture shows.

**Table 2.** Interface temperature (°C) against time for a 0.5 mm TPU slab at 210 °C on a 60 °C bed, perfect contact (derived, 1-D implicit conduction)

| Bed | 10 ms | 30 ms | 0.1 s | 0.3 s | 1 s |
|---|---|---|---|---|---|
| PEI 0.05 mm on steel | 136 | 121 | 99 | 84 | 72 |
| PEI 0.10 mm on steel | 142 | 139 | 123 | 103 | 84 |
| PEI 0.15 mm on steel | 142 | 141 | 135 | 117 | 95 |
| PEI 0.20 mm on steel | 142 | 142 | 140 | 128 | 104 |
| Bare steel 0.5 mm | 66 | 64 | 62 | 61 | 61 |
| Borosilicate 4 mm | 106 | 106 | 106 | 106 | 105 |

Contact is not perfect at first touch, and that matters more than the bed material. Polymer melt on a metal mould typically has a thermal contact resistance of 0.0002 m²K/W, equivalent to a **contact conductance h_c ≈ 5000 W/m²K**. The resistance rises sharply once an air gap opens ([Masato et al. 2023](https://doi.org/10.1002/pen.26496)). A hotter melt cut it from 2.2×10⁻³ to 0.3×10⁻³ m²K/W, because a less viscous melt makes more true contact ([Gruber et al. 2025](https://doi.org/10.1002/pen.70028)). FFF filament contacts sit at 86–250 W/m²K ([Thézé et al. 2021](https://doi.org/10.1002/pen.25781); [Kapusuzoglu et al.](https://arxiv.org/abs/2608.18431)). Thézé et al. describe "a large temperature discontinuity just after the contact". Over this range of conductance, the polymer side of the interface stays well above the bed side (Table 3). **The thread's skin stays above 160 °C for about 10 ms at 5000 W/m²K, about 0.1 s at 1000 W/m²K, and more than 1 s at 250 W/m²K.** Wetting and cooling are coupled in the same way as in injection moulding.

**Table 3.** Polymer-side / bed-side surface temperatures (°C) for a 0.5 mm TPU slab on 0.15 mm PEI over steel with finite first-contact conductance (derived)

| h_c (W/m²K) | 1 ms | 10 ms | 0.1 s | 1 s |
|---|---|---|---|---|
| 5000 | 183 / 92 | 162 / 117 | 145 / 127 | 103 / 93 |
| 1000 | 203 / 69 | 191 / 83 | 169 / 103 | 127 / 88 |
| 250 | 208 / 62 | 204 / 67 | 194 / 78 | 167 / 76 |

This decides which temperature should gate bed bonding. The bed never softens: PEI's Tg is 217 °C ([Pritchard et al. 2026](https://doi.org/10.1002/pen.71018)), and glass and steel do not soften at all. Nothing diffuses into it either. Sticking therefore depends only on whether the polymer's own skin stays fluid long enough to fill in the bed's surface. The governing temperature is the thread's skin temperature at touchdown, which contact resistance keeps high for the first moments. It is not the perfect-contact mean, which on PEI is already below 150 °C at the first instant. This is where bed contact differs from strand welds. For two strands of the same TPU, the mean of the two skin temperatures is the right weld temperature, because both sides soften. For a bed it is the wrong one. Bed effusivity still matters at the margin. PETG tore off bare aluminium at 33.09 N, against 53.48–57.95 N on PEI, borosilicate and polyimide ([Applied Sciences 2024](https://www.mdpi.com/2076-3417/14/2/945/html)). That is consistent with the metal quenching the skin fastest (inference).

### Bed temperature acts through Tg, and TPU's soft phase is already far above it

For rigid amorphous polymers, adhesion jumps when the bed sits just above the polymer's Tg. Spoerk et al. reported a "significant increase in adhesion forces" for PLA and ABS on glass and polyimide at a bed temperature slightly above Tg ([Spoerk et al. 2017 record](https://pure.unileoben.ac.at/en/publications/effect-of-the-printing-bed-temperature-on-the-adhesion-of-parts-p/)). One review of that work describes PLA adhesion rising linearly up to 60 °C, then jumping and levelling off above 70–80 °C ([Zerriouh et al. 2025](https://doi.org/10.1002/mame.202500172)). Another reports PLA on glass at a 50 °C bed with visible gaps and only 55 ± 16 N ([Pazhamannil et al. 2022](https://doi.org/10.1002/pen.25948)). The group itself treats 200 N as the minimum for reliable adhesion ([Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490/htm)). Snapp et al. found PLA adhesion peaking with the bed at 60–70 °C ([Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)). Hirsch et al. needed a 120–130 °C bed and a 270 °C nozzle to hold ABS on PEI film, and found PETG adhesion weak below a 60 °C bed ([Hirsch et al. 2025](https://doi.org/10.1002/masy.70120)).

The mechanism is the same throughout. After the first 0.1–1 s the interface relaxes to roughly the bed set-point. Above Tg the first layer stays rubbery: it keeps creeping into contact and relaxes its shrinkage stress. Below Tg it turns glassy, and its edges peel. TPU's soft phase, with Tg at −35 °C, is rubbery at any bed temperature, so the condition is always met. Vendor windows are:

- 55–75 °C for Prusament TPU 95A ([Prusa TPU 95A](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4));
- 60–75 °C for flexible filaments generally, with "bigger objects" needing hotter beds ([Prusa flexible materials](https://help.prusa3d.com/article/flexible-materials-tpu-tpe_2057));
- room temperature to 50 °C with glue for NinjaFlex ([NinjaTek](https://ninjatek.com/products/filaments/ninjaflex)).

For TPU, the bed's job is to keep large flat parts compliant and flat, not to carry the material across a transition.

Melt temperature and nozzle squash both act through contact. A higher melt temperature lowers the contact resistance and lengthens the hot window. In Spoerk's PP study, first-layer thickness had the largest single effect: going from 0.2 to 0.1 mm raised shear-off force 2.6–10-fold ([Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490/htm)). A falling thread gets none of that squash. Its contact pressure comes mostly from capillarity, Γ/R ≈ 120 Pa with surface tension Γ ≈ 0.03 N/m. Its weight adds about 8–23 Pa and its momentum about 1 Pa (derived). That is three to four orders of magnitude below the pressure under a nozzle-pressed first layer. **A dropped thread's bed adhesion is therefore limited by wetting, not pressure.**

Viscous filling of surface bumps of size λ takes t ≈ ηλ/Γ. At the given melt viscosity of 10³–10⁴ Pa·s, that is 10–330 ms for the 0.3–1 µm roughness of smooth PEI or glass, comparable to the hot window. For the 10–50 µm texture of a powder coat it is 0.3–17 s (derived). Smooth beds therefore wet almost completely. Textured beds wet only on the peaks of their texture and hold mostly by interlocking, which matches the "holds but releases" behaviour Prusa describes.

Contact time is known to matter for PSAs ([Annapooranan et al. 2023](https://doi.org/10.1002/adfm.202309123)). The Dahlquist criterion says tack disappears once the storage modulus exceeds about 10⁵ Pa ([Huault et al. 2019](https://doi.org/10.1111/1750-3841.14462)). Solid NinjaFlex, with a shear modulus near 4 MPa, exceeds that forty-fold, so cold TPU is not tacky.

### Cooling strengthens a TPU bond and releases a PLA bond

Two effects compete as a printed part cools. The interface gets tougher as the polymer stiffens and its losses grow toward Tg. At the same time, the polymer and bed contract by different amounts, which loads the interface from its edges.

For PLA on glass, cooling from 60 to 20 °C builds a mismatch stress of roughly 8 MPa. In a 0.2 mm layer that stores about 2 J/m² of releasable energy (derived with typical expansion coefficients ([Omnexus](https://omnexus.specialchem.com/polymer-property/coefficient-of-linear-thermal-expansion))), enough to break a glassy interface. Snapp et al. measured exactly this: PLA on bare glass needed about 42–59 N to remove at 60–70 °C, but less than 5 N once cooled to 30–40 °C ([Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472)). Users report PLA that "just pops off the clean glass when cooled to room temp" ([Ultimaker community](https://community.ultimaker.com/topic/43904-pla-print-stuck-to-glass-plate/)).

TPU's 12 MPa modulus cuts the mismatch stress to about 0.07–0.09 MPa and the stored energy to about 0.1–0.2 J/m² (derived). That is comparable to TPU's bare work of adhesion and far below the interface's toughness once viscoelastic dissipation multiplies it. **TPU's adhesion therefore keeps growing as it cools, and TPU never releases on its own.** That is why Prusa's fix for a stuck TPU part is to warm the sheet to 40 °C ([Prusa TPU 95A](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4)), and why one vendor notes that TPU and PETG "may peel off more easily while the plate is still hot" ([MatterHackers](https://www.matterhackers.com/store/l/layerlock-powder-coated-pei-build-plate-steel-sheet/sk/MAU6T0V0)).

A freshly landed thread is therefore at its weakest. At about 200 °C it fails by flowing within the melt rather than by separating at the interface. As it cools through the hard-segment ordering range, its modulus climbs. Hard domains re-form at about 145 °C on cooling at 20 K/min in a TPU with ~30 wt% hard segment, and dissolve at about 185 °C on heating ([Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)). The contact made while hot is frozen in and then amplified.

No source measures a threshold below which a landed thread fails to stick. The inferred rule for TPU is that the skin must stay above roughly 150–180 °C for long enough to fill the bed's surface roughness. A thread falling 1.5 mm takes about 0.02–0.05 s to land, longer if its path is curved. With a lumped air-cooling time of 2–4 s, it loses only a few percent of its excess temperature in flight and lands with its skin near 200 °C (derived). **Every bed type, from bare aluminium to glass, should therefore bond a fresh thread.** Only material that has cooled for more than about 1–1.6 s in still air (derived) touches down below 150 °C. Such material makes only a dry rubber contact, held by surface energy at the W_a level and described by JKR contact theory (the standard model of elastic contact with adhesion).

## Nobody has measured TPU, and squashed-line data overstate a thread

Every published bed-adhesion test uses nozzle-squashed first layers 0.1–0.35 mm thick, with lines about 0.4–0.5 mm wide, and loads whole parts or sets of strands (Table 4). Converted to force per metre of printed line, the results span **4–350 N/m, or 10–130 kPa of average shear** (derived), with typical "good adhesion" conditions giving 20–200 N/m. These are lower bounds on the interface's strength. Pushing or pulling a part sideways starts a peel at one edge. Spitaels et al. halved the measured force by cutting infill to 20% without changing the first layer at all ([Spitaels et al. 2024](https://orbi.umons.ac.be/bitstream/20.500.12907/49059/1/2024-SPITAELS-ESAFORM.pdf)). The interface's intrinsic shear strength is far higher. With a PVA layer, Hirsch et al. measured 5.3 MPa for ABS, 2.5 MPa for PETG and 7.3 MPa for PA12 ([Hirsch et al. 2025](https://doi.org/10.1002/masy.70120)).

**Table 4.** Measured bed adhesion, converted where possible to force per metre of first-layer line (conversions derived)

| Material and bed | Test | Result | Per metre of line | Source |
|---|---|---|---|---|
| PLA on polyimide tape vs bare borosilicate | sideways push on a 20 mm-radius cylinder, printed on a 60 °C bed | peak ≈ 97 N (PI) and ≈ 59 N (glass) at 60–70 °C; glass < 5 N at 30–40 °C; glass/PI ratio 0.27 ± 0.10 | ≈ 30 N/m (PI), ≈ 18 N/m (glass) | [Snapp et al. 2021](https://par.nsf.gov/servlets/purl/10291472) |
| PLA cube on glass | sideways dead-weight pull, 60 °C bed, 0.1 mm first layer | 50.59 ± 1.97 N at 95% infill; 26.09 N at 20% infill | ≈ 51 N/m (≈ 126 kPa) | [Spitaels et al. 2024](https://orbi.umons.ac.be/bitstream/20.500.12907/49059/1/2024-SPITAELS-ESAFORM.pdf) |
| PP composite strands on polyolefin plates | shear-off block, ten 100 mm strands | 14.5–155.5 N at 50 °C bed; 346.2 N on sanded plate; none on UHMW-PE at room temperature; > 1000 N means welding | 14.5–346 N/m if totals (10× if per strand) | [Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490/htm) |
| PETG on four beds | perpendicular tear-off, 255 °C nozzle | PI on glass 57.95 N, borosilicate 54.65 N, PEI on steel 53.48 N, bare aluminium 33.09 N | footprint not reported | [Applied Sciences 2024](https://www.mdpi.com/2076-3417/14/2/945/html) |
| ABS, PETG, PA12 on PVA glue layer | interfacial shear | 5.3, 2.5 and 7.3 MPa | — | [Hirsch et al. 2025](https://doi.org/10.1002/masy.70120) |
| TPU printed on textiles | peel | 0.06–3.24 N/mm | G ≈ 60–3000 J/m², includes fibre interlock | [ITAA](https://iastatedigitalpress.com/itaa/article/15769/galley/14544/view); [PolyU](https://research.polyu.edu.hk/en/publications/evaluation-of-the-influence-of-three-dimensional-printing-conditi/); [Brunel](https://bura.brunel.ac.uk/bitstream/2438/22257/3/FullText.pdf) |
| TPU on PEI, glass or textured PEI | — | no measurement; vendor reports of damaged PEI | — | [Prusa TPU 95A](https://help.prusa3d.com/article/prusament-tpu-95a-material-guide_899653?product=mk4) |

For TPU on a smooth bed there is no peer-reviewed number of any kind. Prusa and its users report adhesion strong enough to damage PEI, and Bambu Lab says TPU "exhibits strong adhesion to the build plate" ([Bambu Lab wiki](https://wiki.bambulab.com/en/knowledge-sharing/tpu-printing-guide)). The only quantitative TPU peel data are for prints on fabric, where fibre interlock dominates. The fracture energy of a TPU–PEI interface can therefore only be bracketed. At the low end is W_a ≈ 0.05–0.1 J/m², for a contact that has wetted but not yet gained any viscoelastic amplification. At the high end is 10–100 J/m² for a cooled, well-bonded rubbery interface. The textile data set an upper bound.

Scaling to a round thread goes with the contact width. The tested lines are 0.4–0.5 mm wide, while an unsquashed TPU thread touches the bed over only 25–70 µm (see the deformation section below), roughly 0.05–0.15 times as wide. Multiplying the measured average shear strengths by that width gives **0.25–9 mN of sideways holding capacity per millimetre of thread**. The thread weighs 2.3 µN per millimetre, so the current friction limit, μ × weight, is about 1.15 µN/mm: 200–8000 times less (derived).

Peel is different, because the contact is so narrow. A steady 90° peel needs a force F = G·b, where b is the contact width. That is **2.4 µN at G = W_a and b = 30 µm, and 0.3 mN at G = 10 J/m²** (derived). Pulling straight along the thread needs F ≈ (2·E·A·b·G)^½ ≈ 5–50 mN, where E is the modulus and A the thread's cross-section area. Lifting the whole contact off evenly needs 3–5 N per metre, from the JKR theory for a cylinder on a flat ([Chaudhury et al. 1996](https://www.lehigh.edu/~mkc4/our%20papers/Chaudhury_cylinder_JAP.pdf), applied with an effective modulus E* ≈ 16 MPa). A landed thread is hard to drag but easy to lift by its end.

## The thread sticks where it lands, held by viscosity before adhesion

Every model of a viscous thread falling onto a plate or belt assumes no slip at the contact, and these models match experiments. Brun, Ribe and Audoly's discrete viscous threads detect vertices that penetrate the belt and constrain "their velocity to match the belt's velocity at any subsequent time". With that rule they reproduce 9 of 10 experimental sewing-machine patterns and "agree closely with the experimental phase diagram of Morris et al. (2008)" ([Brun et al. 2012](https://ar5iv.arxiv.org/html/1201.1378)). In liquid-rope theory, the bottom of the thread moves "to satisfy the no-slip boundary condition at the contact point between thread and belt" ([Brun et al. 2015](https://ar5iv.labs.arxiv.org/html/1410.5382)). Geometric models are likewise "developed based on the no-slip boundary condition" ([Sze et al. 2024](https://arxiv.org/html/2410.21503v1)).

Two printing processes assume no slip without stating it. Viscous-thread printing of silicone from 3–5 mm nozzle heights ([Lipton & Lipson 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4977543)) contains no slip analysis at all. In melt electrowriting, printing at or above a critical translation speed is a basic rule, and the jet trails the nozzle by 4–27° at 1–2.2 times that speed ([Ashour & Xu](https://arxiv.org/pdf/2211.04688)). FFF deposition simulations impose no slip on the substrate, and 3600 frame-per-second imaging of PLA strands landing on a 60 °C bed shows no sliding ([Polymers 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7760891/)). None of these sources justifies the assumption. No imaging study exists of an unsquashed thermoplastic thread landing from a raised nozzle, so the support is indirect. A force balance supplies the missing justification.

Before the contact has wetted, the melt itself holds it. Polymer melts do not slip on walls. Wall slip is a failure of adhesion, its critical stress scales with the work of adhesion, and it comes easily only on fluoropolymer coatings ([Hatzikiriakos et al.](https://www.degruyterbrill.com/document/doi/10.3139/217.930030/pdf); [3M/NIST](https://multimedia.3m.com/mws/media/991384O/sharkskin-through-ppas-coating-and-polymerpolymer-slippage.pdf)). A molten contact sheared by a load f per unit length creeps at roughly V ≈ f/(2η) (derived). **A load the size of the thread's weight moves it only 0.1–1 µm/s** at 10³–10⁴ Pa·s. Van der Waals adhesion acts across the touching width from the first instant.

The loads it must resist are tiny. When the thread coils or meanders, the force along it at the contact is about the weight of the hanging thread, roughly 3.5 µN, and bending and twisting forces are of the same order or smaller (derived). Coulomb friction plays no part. It describes dry, rigid solids: "The aforementioned Coulomb friction model for the onset of steady sliding applies only to perfectly rigid solids" ([Viswanathan & Chandrasekar 2022](https://arxiv.org/pdf/2206.03209)). Soft adhesive contacts that do slide move by travelling detachment waves, and they resist sliding even with no normal load. Measured dry friction of printed TPU on steel is μ ≈ 0.47–1.0 ([Brăileanu et al. 2025](https://www.mdpi.com/2673-7590/5/4/184)); no value exists on PEI or glass. Raising μ from 0.5 to 1.0 would change nothing, because the normal force it multiplies is the wrong quantity.

Rolling is ruled out as well. Kendall treated rolling resistance as the energy needed to open new surface at the trailing edge, minus the energy recovered at the leading edge ([Kendall 1975](https://scilit.com/publications/b1059deb1fd2bb3fe044312121ec81aa)). PDMS cylinders rolling on silicon show a large gap between the two ([She & Chaudhury 2000](https://www.lehigh.edu/~mkc4/our%20papers/She_rolling.langmuir2000.pdf)). For an adhesion hysteresis ΔG ≈ 0.05–10 J/m², the rolling resistance is 0.05–10 mN per millimetre. That is 40–8700 times the weight-based friction (derived), while the loads from neighbouring strands and bending are micronewtons. An anchor on the rod's centreline blocks both sliding and rolling, since both move the centreline, but leaves the rod free to twist. Brun et al.'s validated model constrains vertex velocities in the same way.

There are three exceptions:

- **Non-stick surfaces let threads move.** PP showed "no adhesion" to UHMW-PE at room temperature ([Spoerk et al. 2018](https://www.mdpi.com/2073-4360/10/5/490/htm)). Fluoropolymer, silicone, talc or glue-stick layers should behave the same way.
- **Lifting loads can peel a fresh contact**, at forces from micronewtons to a fraction of a millinewton (previous section).
- **Nozzle drag.** When the nozzle moves faster than the thread is extruded, the thread in the gap carries a viscous tension F ≈ 3ηA·(dU/dx), where dU/dx is the stretching rate. That is about 12 mN at η = 10³ Pa·s and a stretching rate of 20 s⁻¹ (derived). It matches the sideways capacity of the last few millimetres of thread, and is well above what a fresh contact can resist when the thread leaves it at a steep angle.

**In drag-dominated runs, expect the newest contact to peel back or the landing point to trail behind the nozzle. Nowhere else should the thread move.**

## The cross-section stays round; only a 25–70 µm strip touches the bed

Landing has no inertial effect. At 30 mm/s the Weber number is 0.009, the Reynolds number 10⁻⁵–10⁻⁶ and the Ohnesorge number 10⁴–10⁵ (derived). The thread's momentum flux is 2×10⁻⁷ N. A coiling thread also meets the bed tangentially, with its contact point stationary, so it does not approach the bed head-on at all. Gravity barely matters. The Bond number ρgR²/Γ is 0.024, the 1.6 mm capillary length is 6.4 thread radii, and the viscous slumping time η/(ρgR) is 343–3430 s (derived). The thread is laid down, not dropped, and it lands round. This agrees with FFF deposition simulations, in which the cross-section becomes "nearly cylindrical" at large nozzle gap and fast printing ([Comminal et al. 2018](https://orbit.dtu.dk/en/publications/numerical-modeling-of-the-strand-deposition-flow-in-extrusion-bas/); [Serdeczny et al. 2018](https://www.euspen.eu/knowledge-base/ICE18344.pdf)). Those simulations, however, cover only gaps up to the nozzle diameter.

Capillarity then widens the contact in the same way two viscous cylinders merge. Hopper solved that merger exactly in two dimensions ([Paulsen](https://arxiv.org/abs/1308.5720)). By mirror symmetry, his solution is exactly a cylinder on a perfectly slippery plane with a 90° contact angle. Eddi, Winkels and Snoeijer showed that early viscous spreading on a solid follows the same dynamics as merging drops, with "contact line dissipation and wetting effects ... unimportant during the initial stages". The early dynamics were the same on substrates with contact angles from 0° to 105° ([Eddi et al. 2013](https://ar5iv.arxiv.org/html/1209.6150)). Integrating Hopper's solution gives a growth law for the contact half-width a that is accurate to ±3% for 0.05 ≤ a/R ≤ 1 (derived):

`da/dt ≈ (Γ/(π·η)) · ln(7.1·R/a) · (1 − a²/(2R²))`

The contact edge moves at the capillary velocity Γ/η times a logarithmic factor of 1–2.5. That is about 30 µm/s at 10³ Pa·s and 3 µm/s at 10⁴ Pa·s, almost independent of R. The capillary time ηR/Γ is **8.3 s at 10³ Pa·s and 83 s at 10⁴ Pa·s**. Frenkel-type square-root laws overpredict the early contact 2.4–13-fold here, because they assume uniform strain while the flow actually concentrates at the neck.

A normal load f per unit length adds a viscous version of Hertz contact, obtained with Lee and Radok's elastic–viscoelastic correspondence ([Lee & Radok 1960](https://cir.nii.ac.jp/crid/1362262944536588672)) applied to the Hertz solution for a cylinder ([Chaudhury et al. 1996](https://www.lehigh.edu/~mkc4/our%20papers/Chaudhury_cylinder_JAP.pdf)): `da/dt = f·R/(2π·η·a)`. The thread's weight (2.3 mN/m) outweighs capillarity for the first 0.05 s at 10³ Pa·s. A coil's compressive load, estimated at f ≈ Γ ≈ 0.03 N/m from viscous bending (derived), roughly triples the early width. Table 5 gives the numbers at constant temperature.

**Table 5.** Contact half-width a (µm) at constant temperature, 90° contact angle, R = 0.25 mm (derived from Hopper's solution plus the load term)

| Melt viscosity | Normal load | 10 ms | 0.1 s | 1 s |
|---|---|---|---|---|
| 10³ Pa·s | none (capillary only) | 0.82 | 6.2 | 43 |
| 10³ Pa·s | own weight, 2.3 mN/m | 1.9 | 8.6 | 48 |
| 10³ Pa·s | coil scale, 0.03 N/m | 5.3 | 18.8 | 74 |
| 10⁴ Pa·s | none | 0.10 | 0.82 | 6.2 |
| 10⁴ Pa·s | own weight | 0.48 | 1.9 | 8.6 |
| 10⁴ Pa·s | coil scale | 1.6 | 5.3 | 18.8 |

Cooling stops the spreading long before equilibrium. TPU's flow activation energy is about 144 kJ/mol ([Lu, Hernández-Hernández & Macosko 2003](https://doi.org/10.1016/s0032-3861(03)00223-4)). With that value, spreading slows tenfold by 181 °C and a hundredfold by 155 °C (derived), and hard-domain ordering steepens the rise further. If the thread cools with time constant t_c, its viscosity grows by a factor e in about 0.09·t_c. The contact then freezes at these half-widths (derived):

- 2–19 µm for a viscosity of 10³ Pa·s at 210 °C and t_c = 0.3–1 s;
- up to 35 µm at t_c = 3 s or under coil load;
- 0.3–9 µm for 10⁴ Pa·s at 210 °C.

The rubbery thread then sets a minimum. A TPU cylinder adhering to a rigid bed with no load has a JKR half-width a₀ = (32·W·R²/(π·E*))^⅓ ≈ 12–15 µm for W = 0.04–0.08 J/m² and E* ≈ 16 MPa ([Chaudhury et al. 1996](https://www.lehigh.edu/~mkc4/our%20papers/Chaudhury_cylinder_JAP.pdf)); the thread's weight changes this by less than 0.1%. **The final contact half-width is the larger of the frozen value and a₀, about 12–35 µm. That is a strip 25–70 µm wide**, 5–15% of the thread's diameter. The equilibrium shapes are never reached: a half-cylinder 0.71 mm wide at a 90° contact angle, or 1.17 mm wide at 45°. They would need tens to hundreds of seconds of molten flow.

The effect on geometry is negligible. Hopper's solution lowers the centreline by Δz ≈ 0.25·a²/R (derived):

- about 0.2 µm at a = 15 µm;
- 1.2 µm at a = 35 µm;
- 5 µm at an extreme a = 70 µm.

All of these are at or below the barrier's 5 µm range. A round, fixed-radius rod with a contact width stored at each vertex is enough, and a deformable cross-section is not needed.

Heat flow needs care. The air wedge on either side of the strip conducts as much heat as the strip itself. The thread's own internal conduction, about 0.1–0.2 W/(m·K) per unit length, is what limits cooling into the bed (derived). Thermal conductance should therefore not scale in proportion to the contact width. The simulator's current bed conductance, 2000 W/m²K over an effective 50 µm width in `vtp2/simulation.py`, comes to 0.1 W/(m·K), inside that range.

## Robust simulators update adhesion damage between Newton solves

Cohesive zone models (CZMs), the standard engineering treatment of a bonded interface, describe it with two physical parameters. One is a peak traction σ_max. The other is a fracture energy G_c, the area under the curve of traction against separation. Exponential, bilinear, trapezoidal and parabolic curve shapes behave similarly ([Sepasdar & Shakiba 2019](https://arxiv.org/abs/1911.12311)). For the bilinear law, the separation at final failure is δ_f = 2G_c/σ_max, whatever the initial stiffness. Engineering codes add what is needed to track history. In Abaqus a damage variable D "monotonically evolves from 0 to 1", no damage occurs under pure compression, and a damaged interface unloads linearly back to the origin. Modes are combined with a power-law or Benzeggagh–Kenane fracture-energy rule ([Abaqus 32.5.6](https://ceae-server.colorado.edu/v2016/books/usb/pt06ch32s05alm45.html)). The Park–Paulino–Roesler potential handles mixed normal and shear loading consistently, where earlier potential-based models had problems ([Park, Paulino & Roesler 2009](https://paulino.scholar.princeton.edu/publications/unified-potential-based-cohesive-model-mixed-mode-fracture)).

Softening, the falling branch after the peak, is the weak point of all these models. Once the surrounding structure is softer than the interface's softening slope, the solution jumps. Newton's starting point is then far from the answer, and the method "may enter an infinite cycle of iterations" ([Sepasdar & Shakiba 2019](https://arxiv.org/abs/1911.12311)). The usual remedies are viscous regularisation (the most popular), arc-length control, full dynamics, or quasi-Newton methods. Simulations of adhesive fibres hit the same problem. Grill, Meier and Wall found that Newton could not find equilibria near snap-off and snap-into-contact, and "conducted dynamic simulations with artificial viscous damping forces" instead ([Grill et al. 2019](https://arxiv.org/abs/1907.13021)).

The state of the art in graphics, for the barrier-based contact (IPC) this simulator uses, is Fang et al.'s augmented IPC ([Fang et al. 2024](https://doi.org/10.1109/TVCG.2023.3295656)). Its normal adhesion is a smooth piecewise-quadratic potential in distance. The attractive force peaks at distance d̂_p, with pressure Y·ε_c (the softer body's modulus times a critical strain), and vanishes at d̂_a. In effect this is a bilinear law, and the recommended settings are d̂_p equal to the barrier range d̂_b and d̂_a = 2·d̂_b. The IPC Toolkit implements it in squared distance ([IPC Toolkit source](https://github.com/ipc-sim/ipc-toolkit/blob/main/src/ipc/potentials/normal_adhesion_potential.cpp)). Its tangential adhesion is a lagged, per-step term that "damps sliding while still permitting [it]". Robustness comes from three things: projecting every Hessian to positive semi-definite form, a filtered line search, and continuous collision detection. Even so, the number of iterations rises with adhesion strength. The authors abandoned the Raous–Cangemi–Cocou adhesion-intensity equation, because tuning its six parameters was "a laborious process" and large time steps (h = 0.01 s) made it "prone to temporal discretization errors".

Three properties make Fang's model a poor primary choice for a printed thread (derived):

- **It has no memory**, so it cannot tell a hot thread that wetted the bed from a cold one lying on it.
- **Its energy is tied to the barrier range.** G = ½σ_max(d̂_a − d̂_p) fixes G/σ_max at 2.5 µm for this simulator's 5 µm barrier range.
- **Its tangential term lets the thread creep** under sustained shear.

The simulator's existing tack well, −k(d_adh − d)² with its Hessian projected to zero, is Fang's softening branch without the inner convex branch, and it carries the same iteration cost.

Ties are the right tool. Part-scale additive-manufacturing codes tie the part to the baseplate ([3DS 2018](https://www.3ds.com/fileadmin/PRODUCTS-SERVICES/SIMULIA/Resources-center/PDF/2018-SaoE-Additive_Manufacturing_Part_Level_Distortion_Sensitivity_Analysis_within_Abaqus_on_a_Thin-walled__Tubular_Structure.pdf)), and explicit modelling of detachment is rare ([Farh & Gribniak 2025](https://mdpi.com/1996-1944/18/19/4537)). For a vertex on a flat plane the log-barrier is convex in position, and so is a zero-rest-length tie. Barrier plus ties is therefore a convex sub-problem that needs no Hessian projection; only softening breaks convexity (derived). Softening can be kept out of the Newton solve entirely by freezing damage during a step and updating it from the converged state. This costs a lag of one step, which a cap on the damage increment per step keeps under control.

Energy consistency follows from standard mechanics. A linear tie of stiffness k that breaks at force F_cap releases F_cap²/(2k) of energy. Matching G_c over the tie's area A_i therefore needs k = σ_max²·A_i/(2G_c). A stiffer tie that breaks abruptly releases too little energy, and the peel force it gives depends on the vertex spacing unless the tie has a softening branch.

Kendall's peel law, F(1 − cos θ) + F²/(2EA) = G_c·b ([arXiv:1905.04687](https://arxiv.org/abs/1905.04687); [Kendall 1975](https://scilit.com/publications/6c2adf511d885c7f1e1391393804ea83)), and the elastica detachment condition B·κ²/2 = G_c·b ([arXiv:1607.01524](https://arxiv.org/abs/1607.01524)) give targets to verify against. Here B is the bending stiffness and κ the curvature at the detachment front. Their characteristic length (B/(G_c·b))^½ is about 12 cm at G_c = W_a, 11 mm at 10 J/m² and 1.1 mm at 1000 J/m² (derived, for B = E·πR⁴/4 with E = 12 MPa and b = 30 µm). The printing driver inserts a vertex about every 50 µm (two steps of 0.8 ms per vertex at 30 mm/s), comfortably fine enough to resolve the peel front.

## Recommended bed model: wetting-gated cohesive anchors

The bed contact for hot TPU thread should switch from weight-based Coulomb friction to the no-slip anchors that `vtp2/contact/ties.py` already provides. The anchors gain a cohesive capacity, a wetting state and damage updated between steps. Friction stays only where the evidence supports it. The model is a synthesis of the cited mechanics and has not been published as a recipe.

**Formation.** When a vertex enters bed contact, meaning its gap is below the barrier range with a compressive barrier force, and its skin temperature T_s from the thermal model is at or above T_tack, anchor it at its current position. This creates no preload. The gate should use the thread's own skin temperature, as the material card's tack gate already does, not the mean of the thread and bed temperatures used for strand welds. With T_tack = 150 °C, a thread landing straight from the nozzle always passes the gate. The gate decides only for material that touches down after cooling in air for more than about a second. Vertices that touch below T_tack, and all vertices on a bed flagged as non-stick (glue stick, PTFE, UHMW-PE), stay in frictional contact with μ = 0.5.

**Energy within a step.** Each anchor stores E_i = (1 − D_i)·[½k_n⟨δ_n⟩₊² + ½k_t·δ_t²]. Here δ_n and δ_t are the normal and tangential parts of x_i − p_i, the offset of the vertex from its anchor point. The bracket ⟨δ_n⟩₊ counts only tension, leaving compression to the barrier. This replaces the current isotropic spring, which fights the barrier in compression. Freezing D_i during the step keeps every anchor's Hessian constant and positive semi-definite. The stiffness can keep the scaling used for M1 in `cases/m1_viscous_coiling.py`, the viscous axial stiffness 3ηA/(ℓ·h), evaluated at the landing temperature. The opening at which damage starts, δ⁰ = F_cap/k, should stay far below the opening at final failure, δ_f.

**Capacity and damage.** Each anchor's effective area is A_i = w_i·b·ℓ_i, where w_i is the wetting degree, b the contact width and ℓ_i the vertex's share of thread length. The capacities follow from it: τ_max·A_i in shear and σ_max·A_i in tension, with fracture energies G_Ic·A_i (peel) and G_IIc·A_i (shear). Damage starts when (⟨F_n⟩/(σ_max·A_i))² + (F_t/(τ_max·A_i))² ≥ 1. It then grows along a bilinear law with δ_f = 2G/σ_max, combining the two modes linearly in energy. After each converged step:

1. Update the history variable: κ_i becomes the larger of κ_i and the current mixed opening.
2. Update D_i, never letting it decrease.
3. Delete the anchor once D_i ≥ 1 − ε.
4. Reject and retry the step if any ΔD_i exceeds 0.1–0.2.

The simplest variant breaks an anchor abruptly when the force criterion is reached. It is acceptable for coiling runs, where anchor forces stay far below capacity, but its peel force depends on the vertex spacing.

**Wetting and maturation.** While the contact is compressive and T_s is above T_freeze, update the wetting degree as w ← 1 − (1 − w)·exp(−h/τ_w). The time constant is the roughness-filling time τ_w = η(T_s)·λ/Γ, with η(T) = η₀·exp[(E_a/R_g)(1/T − 1/T₀)] and E_a ≈ 144 kJ/mol. On smooth PEI or glass (λ ≈ 0.3 µm), w reaches nearly 1 within tens of milliseconds. On textured PEI (λ ≈ 20 µm) it stays partial, which is the intended difference between beds. If neither textured beds nor re-contact matter, set w = 1 at formation. The peel energy rises with cooling as G_Ic(T_s) = W + (G_∞ − W)·s(T_s), where s rises linearly from 0 at T_freeze to 1 at the bed temperature. That ramp is the simplest monotone choice and has no measured basis.

Whether a hot contact can fail at the interface at all is unknown. The default lets damage act at every temperature, with G = W while hot. This is conservative and lets the newest contact peel under drag. The alternative suppresses damage while T_s ≥ T_freeze, which treats a molten contact as a liquid bridge that only the rod's own viscosity can yield. The two settings bracket the behaviour in drag-dominated runs.

**Friction and re-bonding.** Keep the lagged IPC friction active at anchored vertices. It adds little, and the breaking test uses the anchor force alone. After an anchor breaks, the vertex is in plain frictional contact. It may re-anchor only if T_s is still at or above T_tack, so hot material can re-bond but cold material cannot. Leave the tack well off (k_adh = 0). Anchors take over its role for hot vertices. For cold contacts, the dry adhesion it would represent peels at about 2 µN and is not worth its Newton cost.

**Contact width.** Use a constant b = 30 µm by default. If the contact width matters, add one scalar a_i per bed vertex that grows as da/dt = (Γ/(πη(T_s)))·ln(7.1R/a)·[1 − a²/a_eq²] + f_n·R/(2πη(T_s)·a). The symbols are:

- a_eq = R·sin θ_e·[π/(θ_e − sin θ_e·cos θ_e)]^½, the equilibrium half-width for contact angle θ_e;
- f_n, the vertex's normal contact force divided by its Voronoi length, taken as zero under tension.

Start a at 0.1–1 µm; the result does not depend on this choice. Never let a decrease. Stop the growth once η/η₀ exceeds 10²–10³ (about 150–155 °C), then raise a to at least the JKR value of 12–15 µm. Do not lower the centreline, do not change the collider, and do not tie thermal conductance to b.

**Verification.** Five tests check the implementation:

- 90° and low-angle peel of a straight anchored thread against Kendall's law;
- lap shear against τ_max times the bonded area;
- moment-driven lift-off of a thread end against M_c = (2·B·G_c·b)^½;
- a vertex-spacing refinement of the peel force;
- a coiling run confirming that anchor forces stay orders of magnitude below capacity.

For the PLA, ABS and PETG reference cards the same structure applies with three changes. T_tack becomes the material's flow-arrest temperature; for ABS, necks stop growing below about 200 °C ([Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)). A lasting bond requires the bed at or above Tg. The contact width falls to a few micrometres (the glassy JKR width is about 4 µm for PLA, derived). Release on cooling happens after printing and can be ignored during deposition.

**Table 6.** Recommended bed-adhesion and bed-contact parameters

| Parameter | Default | Range to explore | Basis | Status |
|---|---|---|---|---|
| T_tack, thread skin temperature at touchdown | 150 °C | 130–180 °C | hard domains re-form near 145 °C on cooling and dissolve near 185 °C ([Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)) | unmeasured for bed contact |
| T_freeze, end of wetting and start of maturation | 150 °C | 145–180 °C | viscosity ×100 near 155 °C (Arrhenius); hard-domain ordering | unmeasured |
| Contact width b | 30 µm | 25–70 µm | JKR minimum 23–29 µm; frozen Hopper width | derived; unmeasured |
| W, fresh peel energy at w = 1 | 0.08 J/m² | 0.05–0.10 J/m² | OWRK with generic PU and polyimide surface energies | derived; unmeasured for NinjaFlex |
| G_∞, mature peel energy at bed temperature | 10 J/m² | 1–100 J/m² | Gent–Schultz amplification 10²–10³ × W; TPU damages PEI; textile peel 60–3000 J/m² as upper bound | unmeasured |
| G_IIc, shear fracture energy | equal to G_Ic | at least G_Ic | none | placeholder |
| τ_max, shear strength | 0.1 MPa | 0.01–4 MPa | squashed PLA/PP lines 10–130 kPa (lower bound); 2.5–7.3 MPa intrinsic on PVA; TPU yield about 4 MPa | not measured for TPU |
| σ_max, normal strength | equal to τ_max | — | none | placeholder |
| λ, wetting roughness scale | 0.3 µm smooth PEI or glass; 20 µm textured PEI | 0.1–1 µm; 10–50 µm | roughness filling t = ηλ/Γ | unmeasured; BuildTak unknown |
| Γ, melt surface tension | 0.03 N/m | 0.027–0.035 N/m | borrowed from PLA melt and solid PU | unmeasured for TPU |
| η₀, zero-shear viscosity at 210 °C | 3.7×10³ Pa·s (current card) | 10³–10⁴ Pa·s | problem statement; card Prony sum | unmeasured for NinjaFlex |
| E_a, flow activation energy | 144 kJ/mol | 131–186 kJ/mol | [Lu, Hernández-Hernández & Macosko 2003](https://doi.org/10.1016/s0032-3861(03)00223-4) | measured on other TPUs |
| μ, friction for cold or non-stick contacts | 0.5 | 0.47–1.0 | printed TPU on steel ([Brăileanu et al. 2025](https://www.mdpi.com/2673-7590/5/4/184)) | measured on steel only |
| E*, rubber modulus for JKR | 16 MPa | — | 12 MPa tensile ([NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)) | measured |
| Anchor stiffness | 3ηA/(ℓ·h), as in M1 | — | numerical conditioning | numerical |
| Damage increment cap per step | 0.1–0.2 | — | bounds the one-step lag | numerical |
| Tack well k_adh | 0 | — | replaced by anchors | — |
| Bed conductance per unit length | 0.1 W/(m·K), current | 0.1–0.2 W/(m·K) | limited by conduction inside the thread | derived |

Four measurements would replace the placeholders that matter most:

1. **Peel tests of a dropped thread.** Lay a thread from a raised nozzle onto PEI, glass and textured PEI at controlled skin temperature and dwell time, then peel it. This fixes G(T) and b, and checks T_tack.
2. **Rheology.** An oscillatory frequency sweep of NinjaFlex from about 150 to 240 °C gives η₀(T), the viscosity that sets every wetting and spreading time.
3. **Surface tension and contact angle.** A pendant-drop measurement of the melt's surface tension, plus its contact angle on PEI, fixes Γ and W.
4. **Landing imaging.** High-speed side-view imaging of a landing thread would test the no-slip assumption directly and measure the contact strip.

## Conclusion

The evidence turns bed adhesion from a strength problem into a kinematic one. During deposition, an anchored thread's sideways capacity exceeds every load it meets by two to four orders of magnitude. Its strength values therefore matter only when something lifts the thread: nozzle drag in stretched runs, an overlying loop pulling up, or a virtual peel test. The peel resistance that governs those cases depends on the least-known number in the problem, the fracture energy of a contact a few tens of milliseconds old, which lies anywhere from 2 µN to a fraction of a millinewton. Calibration effort should go there, not into τ_max or μ. The weight-based friction law is not a weak version of the right model. It scales with the wrong variable, normal force, where the real resistance scales with contact width and melt viscosity. Swapping the friction law for anchors therefore changes the predicted physics, not just the numbers.

Two findings run against intuition carried over from strand welding. For the bed, the thread's own skin decides bonding, not the mean of two temperatures. As a result, a fresh TPU thread bonds to steel, glass and PEI alike, and the bed set-point matters for warping and removal rather than for whether the thread sticks. And the thread's deformation reduces to a single number rather than a shape. A contact strip a few percent of the diameter wide, with a centreline drop smaller than the barrier range, means the simulator's round rod is already geometrically correct. Contact width belongs in the adhesion model, not the collision model.
