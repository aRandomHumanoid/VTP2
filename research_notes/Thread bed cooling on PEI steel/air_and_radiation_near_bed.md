# Air and radiation environment of a 0.5 mm molten TPU thread on or just above a heated PEI bed

Labels used throughout: **[measured]** = value measured in the cited source; **[source model]** = correlation or fit from the cited source; **[derived]** = my own calculation from cited inputs (scripts in the session scratchpad; method stated); **[assumed]** = an input I chose with no source.

Simulator baseline, for comparison (read from `vtp2/thermal.py` and `materials/ninjaflex85a_placeholder.yaml`): Churchill-Chu horizontal-cylinder natural convection with mixed-convection blending, everywhere in T_air = 25 C; linearised grey radiation with emissivity 0.9 to T_room = 25 C; rho = 1200 kg/m^3, cp = 1800 J/kg/K, k = 0.2 W/m/K (all placeholders). For D = 0.5 mm this gives Ra_D = 0.53-0.67, Nu = 0.79-0.81, **h_c = 46-54 W/m^2/K** and **h_r = 8-13 W/m^2/K** for a thread at 100-220 C [derived with the simulator's own formulas]. The Biot number h_total*r/k ≈ 65 × 0.00025/0.2 ≈ 0.08, so a lumped (uniform-temperature) estimate of cooling time is accurate to a few percent [derived].

## 1. Air temperature and boundary-layer thickness above a heated, upward-facing bed (40-110 C, 200-250 mm, room 25 C), 0-20 mm

### Takeaway
In an open FFF printer, the air temperature above a 60 C bed was measured to fall roughly exponentially from about 54 C at the surface toward room temperature, with an e-folding length of 9.4 mm (95% CI 7.2-11.7 mm). The near-wall gradient was 6-10 C/mm. Above about 20-30 mm there is a slowly decaying warm tail of +3 to +11 C, depending on bed temperature. Textbook correlations for heated plates give a conduction thickness k/h of 3.4-4.9 mm and h_bed of 5.5-8.7 W/m^2/K for 200-250 mm beds at 40-110 C, consistent with the measured wall gradient.

### Cited Findings
- **Key FFF measurement (Zhang, Neeckx, Van Hooreweder, Ferraris 2021, KU Leuven)** — [Zhang et al. 2021, Additive Manufacturing Letters 1:100013](https://doi.org/10.1016/j.addlet.2021.100013) (open-access copy: [Lirias](https://lirias.kuleuven.be/retrieve/ff75f868-3e55-4481-9fa2-99a4271b97e9)):
  - Model [source model]: T_a(z) = (T_p − T_∞)·exp(−z/l_c) + T_∞. It is derived from the Malurkar-Ramdas (1931) surface-layer theory, a radiation/conduction balance written for hot road surfaces.
  - Machines: three printers with the plate set to 60 C. Measurement started only after the bed reading had stabilised.
  - Sensor [measured setup]: an 800 µm diameter thermistor (EPCOS B57540G0104J, time constant 3 s), checked against an Omega CHAL-002 fine-gauge thermocouple over 0-100 C. It was sampled at 1.7 Hz and attached to the **unheated** nozzle, which moved it.
  - Spacing: the smallest height step was 500 µm, and a reading with the thermistor touching the plate was assigned z = 100 µm. At each height, 9 or 16 positions (3×3 or 4×4 grid) were averaged, with at least 2 min of settling after each move.
  - Fit results [measured, fitted]:

    | Machine | Enclosure | Plate | Fit | l_c (mm) | T_∞ (C) | R² |
    |---|---|---|---|---|---|---|
    | Prusa i3 MK3 (250×210×210 mm build volume) | open | PEI sheet | (53.86 − T_∞)·exp(−z/l_c) + T_∞ | 9.443 [7.205, 11.68] | 19.12 | 0.96 |
    | Monoprice MakerUltimate 2 | closed | glass | (54.83 − T_∞)·exp(−z/l_c) + T_∞ | 3.843 [3.158, 4.529] | 38.10 [37.05, 39.14] | 0.97 |
    | Discovery 3D | closed | aluminium | (53.94 − T_∞)·exp(−z/l_c) + T_∞ | 2.168 [1.051, 3.285] | 38.64 [36.98, 40.29] | 0.89 |

  - Surface temperature: the maximum measured air temperature at the plate (about 54 C) was below the 60 C set point. The authors attribute this to the temperature gradient through the plate thickness and to imperfect thermistor-plate contact.
  - Gradient: the maximum temperature gradient was 6-10 C/mm in the measurements and 4-7 C/mm in the fits. Room temperature was 20 C.
  - Scope stated by the authors: for open machines, "most of the temperature decay happens roughly within the first 10 mm", and the result "is assumed to be valid for open systems in general". With closed chambers, l_c is 2-4 mm, but T_∞ rises to about 38 C with a 60 C bed and 20 C room. The enclosure's effect is "noticeable for the portion above 10 mm only".
  - Caveats stated by the authors: a single exponential fits less well over wide height ranges, because the assumptions of no scattered radiation and no horizontal air movement fail above a finite plate. Also, "the real air temperature during printing could be higher, as the deposited parts and the hot-end also heat the air."
  - Effect on part temperature: in simulations of PLA walls with 0.3 mm layers (h = 60 W/m^2/K, ε = 0.78, plate 60 C), using T_a(z) instead of a constant 19 C changed part temperatures by up to 22-27 C and prolonged the time above T_g. Below about 3 mm, plate conduction dominated part cooling.
- **Second FFF data set (Szymanski & Pelle 2026)** — [Szymanski & Pelle 2026, Electronics 15:976](https://doi.org/10.3390/electronics15050976):
  - Method [measured setup]: vertical air-temperature profiles from 30 to 200 mm above the bed, taken with a PT100 RTD on a slender probe while the hot end was at operating temperature. The first point was placed "a short distance above the plate to avoid direct radiative influence".
  - Open-frame Ender 3 V1 [measured]:

    | Bed | 30 mm | 50 mm | 100 mm | 200 mm |
    |---|---|---|---|---|
    | 50 C | 27.43 C | 26.95 C | 24.89 C | 23.87 C |
    | 75 C | 31.76 C | 31.32 C | 28.92 C | 25.53 C |
    | 100 C | 34.98 C | 32.85 C | 31.56 C | 27.83 C |

  - Range of local air temperature over 30-200 mm with a 100 C bed [measured]: fully enclosed Raise3D Pro2 56-48 C; partially enclosed Ultimaker 2+ 40-26 C; open Ender 3 35-28 C.
- **Flow structure over an upward-facing plate** — [Jaffer, "Natural Convection Heat Transfer From an Isothermal Plate"](https://people.csail.mit.edu/jaffer/convect/thermo.pdf):
  - Upward-facing plates "do not form conventional boundary-layers". Natural convection "pull[s] fluid horizontally from above the plate's perimeter into a rising central plume".
  - The area-to-perimeter ratio L = A/P correlates data for disks, rectangles and triangles with aspect ratios 1:1 to 10:1 to within about ±5% (Lloyd and Moran).
  - Lloyd and Moran placed the laminar-turbulent transition at Ra ≈ 8×10^6.
- **Standard correlation** [source model] — [Lloyd & Moran 1974, J. Heat Transfer 96:443](https://doi.org/10.1115/1.3450224), as tabulated in Incropera: Nu_L = 0.54·Ra_L^(1/4) for 10^4-10^7 and 0.15·Ra_L^(1/3) for 10^7-10^11, with L = A/P.

### Inferences
- **Heated-bed convection [derived; Lloyd-Moran with simulator air properties, film temperature, room 25 C]:**
  - For 200×200 to 250×250 mm beds, L = A/P = 50-62.5 mm and Ra_L = 1.6×10^5 to 1.1×10^6. That is the laminar branch, so a bed of this size alone stays laminar.
  - Results:

    | Bed | h_bed (W/m^2/K) | Conduction thickness δ = k/h (mm) | Wall gradient (C/mm) |
    |---|---|---|---|
    | 40 C | 5.5-5.8 | 4.6-4.9 | 3.1-3.3 |
    | 60 C | 6.7-7.1 | 3.9-4.1 | 8.6-9.0 |
    | 80 C | 7.5-7.9 | 3.6-3.8 | 14.5-15.4 |
    | 110 C | 8.2-8.7 | 3.4-3.6 | 23.8-25.2 |

  - The 8.6-9.0 C/mm predicted at 60 C matches the 6-10 C/mm measured by Zhang et al. The e-folding length (9.4 mm) is about 2.4 times δ, which is consistent with a profile whose tail is longer than its wall slope suggests.
  - Bed radiation (ε 0.9) adds h_r ≈ 6-8 W/m^2/K at the bed surface.
- **Proposed air-temperature model for an open printer [derived from Zhang's fit, two assumptions]:** T_a(z) = T_room + 0.85·(T_bed − T_room)·exp(−z/l_c), with l_c = 9.4 mm × [(T_bed − T_room)/41 K]^(−1/4).
  - The factor 0.85 is the measured surface-to-set-point excess ratio: (53.86 − 19.12)/(60 − 19.12) = 0.85.
  - The −1/4 power is my assumption, from laminar scaling (thickness ∝ Ra^−1/4). It gives l_c ≈ 12.1, 9.8, 8.8 and 7.9 mm for 40, 60, 80 and 110 C beds (room 25 C).
  - Resulting air temperatures (C):

    | Bed | z = 0.25 mm | 1 mm | 2 mm | 5 mm | 10 mm | 20 mm |
    |---|---|---|---|---|---|---|
    | 40 C | 37.5 | 36.7 | 35.8 | 33.4 | 30.6 | 27.5 |
    | 60 C | 54.0 | 51.9 | 49.3 | 42.9 | 35.7 | 28.9 |
    | 80 C | 70.4 | 66.7 | 62.2 | 51.4 | 39.9 | 29.8 |
    | 110 C | 95.0 | 88.6 | 81.0 | 63.2 | 45.3 | 30.7 |

- **Warm tail:** Szymanski's open-frame readings at 30-50 mm are 3-11 C above room. That is more than the single exponential predicts (it gives about +1-2 C at 30 mm). An optional tail term of about 0.13·(T_bed − T_room) brackets this. Treat it as an upper estimate, because their hot end was on and their probe position relative to the bed centre is not stated. Over 0-20 mm the tail changes T_a by at most +4 C (60 C bed) to +10 C (110 C bed).
- **Thermistor reading as an effective temperature:** Zhang's 0.8 mm thermistor is a body of similar size to the 0.5 mm thread. Its reading is therefore close to the "effective environment temperature" a sub-mm body feels. For a 0.8 mm bead, h_c is about 70 W/m^2/K and h_r about 6 W/m^2/K, so the radiative bias against true air temperature is only about ±1-2 C [derived].
- **Bed surface temperature:** the PEI surface runs several C below the bed set point (measured about 54 C vs 60 C). Whatever bed-surface temperature the simulator uses should allow for this offset.

### Gaps
- There are no FFF measurements of air temperature at 40, 80 or 110 C beds in the 0-30 mm range. Zhang measured only 60 C; Szymanski starts at 30 mm.
- No data were found on how a moving bed (bed-slinger) or a moving gantry and head disturbs the bed's boundary layer. Zhang measured with a static, unheated nozzle.
- No measurement resolves the near-wall profile at better than 0.5 mm, nor at the thread's own scale (0.25 mm). The profile is smooth there, so this matters little.

## 2. Convection from a 0.5 mm horizontal cylinder lying on, or just above, a heated plate: Nusselt numbers near or touching a wall, effect of rising warm air, reference temperature

### Takeaway
At Ra_D ≈ 0.5-0.7, a 0.5 mm thread is in the conduction-dominated natural-convection regime. Its effective conduction "halo" reaches about 3 mm from its axis. Any surface within roughly 1-3 mm (bed, neighbouring strands, nozzle) therefore takes over part of the air-side heat exchange, and that surface's temperature, not 25 C room air, becomes the right reference. Above the bed, the reference air temperature should be the local T_a(z) from Section 1. Using it while keeping Churchill-Chu barely changes h (typically −0.2% to −5%) but cuts the driving ΔT by up to 30 K at 60 C.

### Cited Findings
- **Free horizontal cylinder** [source model]: [Churchill & Chu 1975, IJHMT 18:1049](https://doi.org/10.1016/0017-9310(75)90222-7) gives the correlation the simulator uses. It is the widely accepted correlation for isolated horizontal cylinders in unobstructed free convection, alongside Morgan's ([Huynh 2007](https://people.eng.unimelb.edu.au/imarusic/proceedings/16/Huynh.pdf)).
- **Film (halo) concept:** heat loss from fine wires in gas behaves like "conduction of heat through a film of gas of definite thickness ... outside of which the temperature is maintained uniform because of convection currents" — [Langmuir 1912, Phys. Rev. 34:401](https://scilit.com/publications/3d2fa15d3db628a4d378e0018ceaa3d5).
- **Cylinder above a horizontal plane** — [Huynh 2007, 16th Australasian Fluid Mechanics Conference](https://people.eng.unimelb.edu.au/imarusic/proceedings/16/Huynh.pdf):
  - In the laminar case, the plane's thermal condition (adiabatic vs isothermal) changes the heat transfer, unlike at Ra = 10^9-10^11. As the gap narrows, convection is reduced, "and before conduction" takes over.
  - "Infinite heat transfer by conduction would happen between the cylinder and the plane if it is isothermal and h/D = 0".
  - Prior laminar studies were few: an experiment by Jones & Masson (1955), and numerical work for an isothermal plane at low Grashof number (Gr ≤ 8000) by Sesterhenn & Müller (1976) and Jungbluth & Müller (1978). Huynh notes those heat-transfer results were too low compared with Churchill-Chu.
- **Conduction shape factor** [source model]: a long isothermal cylinder (diameter D, axis at depth z) in a semi-infinite conducting medium bounded by an isothermal plane has S = 2πL/cosh⁻¹(2z/D) (Incropera Table 4.1, case 2) — [Waterloo ME353 shape-factor table](https://www.mhtlab.uwaterloo.ca/old/courses/me353/maple/condshpfactor/shptable4p11.html).
- **Ambient air in FFF models:** treating the air above the plate at T_a(z), rather than at the room temperature, is needed "to describe the convection on the boundary for small and accurate printing" — [Zhang et al. 2021](https://doi.org/10.1016/j.addlet.2021.100013).
- **Warmer local air slows filament cooling (measured):**
  - Source: [Prajapati et al. 2021, Additive Manufacturing 40:101917](https://doi.org/10.1016/j.addma.2021.101917) ([open copy](https://mtl.uta.edu/files/2021/03/Prajapati-AddManu2021.pdf)). Conditions: ABS, bed 90 C, nozzle 230 C, print speed 3600 mm/min, IR camera with ε = 0.92 calibrated in the 3-5 µm band.
  - Blowing 200 C air at 6 L/min from small nozzles beside the hot end (flow speeds under 0.1 m/s) left the deposited road 20 C hotter at t = 0.63 s and the underlying road about 45 C hotter.
  - The authors attribute this mainly to the raised air temperature near the filament. They judged the extra forced convection to be weaker at these speeds.

### Inferences
- **Regime and halo [derived]:** with the simulator's properties, Ra_D = 0.53-0.67 for a 100-220 C thread in 25-95 C air. The Churchill-Chu Nu of 0.79-0.81 equals a pure-conduction film Nu = 2/ln(b/a) with outer radius b ≈ 12a ≈ 3 mm. The thread therefore "feels" surfaces out to about 3 mm from its axis.
- **Reference temperature above the bed [derived]:** for a free thread at height z above the bed, using T_a(z) from Section 1 changes Churchill-Chu h by only about −0.2% to −5% (h depends on ΔT only as about ΔT^(1/6)). The exception is a thread within a few K of the local air, where h drops by up to −18% but the flux is tiny anyway. Total heat flux then falls as follows. Higher beds give larger reductions: at 110 C, 47-64% of free at z ≈ 0.25 mm and 82-88% at z = 10 mm for a 150-200 C thread.

  | Case (60 C bed) | Thread 200 C | Thread 150 C | Thread 100 C |
  |---|---|---|---|
  | z = 10 mm, % of free-air flux | 94% | 91% | 84% |
  | z ≈ 0.25 mm, % of free-air flux (still full perimeter) | 85% | 78% | 63% |

- **Bed proximity raises air-side conductance; reference becomes T_bed [derived from the shape-factor formula]:** treat the bed as an isothermal plane and the air between them as a pure conductor (k_air ≈ 0.034 W/m/K at 130 C).
  - The conductance per unit length is k·2π/cosh⁻¹(c/r), where c is the height of the thread axis.

    | Gap | c/r | Conductance (W/m/K) |
    |---|---|---|
    | 0.25 mm | 2 | ≈ 0.16 |
    | 1 mm | 5 | ≈ 0.09 |
    | 2.25 mm | 10 | ≈ 0.07 |

  - Compare h·πD ≈ 0.083 W/m/K for Churchill-Chu free convection at 200 C.
  - So for gaps up to about 1 mm, air conduction to the bed is as large as, or about 2 times larger than, the whole free-convection loss. Its reference is the bed surface (about 54-60 C at a 60 C set point), not 25 C air.
  - For gaps above about 2-3 mm, the bed lies outside the halo and the free-convection value with T_a(z) applies.
  - The same logic applies to a thread lying near or on **other strands**: their surface temperature (assumed often 80-180 C just after laying) becomes the reference. That is a strong brake on cooling which a 25 C reference misses.
- **Thread actually touching the bed:** the conduction singularity at the contact line (Huynh's "infinite" conduction at h/D = 0) is the gas-gap part of thread-to-bed contact conductance, which the other researcher covers. To avoid double counting, the air-convection term should cover only the exposed perimeter, about the upper half for a round thread on a flat bed, with reference about T_a(z ≈ r) ≈ T_bed − 6 C. The wedge region near the contact should be left to the contact-conductance model.
  - As an illustration of size: if the simulator applies full-perimeter Churchill-Chu to 25 C air on a lying thread, it overstates the air-side loss by about 2 to 2.5 times at 60 C (half the perimeter × smaller ΔT).
- **Rising warm air from the bed:** the bed plume's velocities are small (laminar, Ra_L below 10^6). Its effect enters mainly through T_a(z), not through forced convection. The mixed-convection term in the simulator can stay as it is.

### Gaps
- No experimental or numerical Nusselt numbers were found for a cylinder at Ra_D ≈ 1 touching or within 0-2 D of a horizontal plane, or for a cylinder lying on a heated plate. The only accessible study (Huynh) is CFD at Ra = 10^9-10^11. The laminar studies it cites (Jones & Masson 1955; Sesterhenn & Müller 1976; Jungbluth & Müller 1978) were not accessed.
- The shape-factor estimate is a pure-conduction idealisation with no far-field air boundary. It is an upper bound for small gaps and only indicative for gaps of 1-3 mm.
- No correlation was found for natural convection from tightly packed piles of sub-mm hot strands (shielding and mutual heating).

## 3. Radiation: view factors thread to bed and to room, PEI and TPU emissivity, net radiative flux over a 60 C bed vs free space

### Takeaway
Any convex thread above a large flat bed sends exactly half its diffuse radiation to the bed (F = 0.5), whether lying on it or 20 mm above it. With bed ε ≈ 0.9, the effective radiant temperature the thread sees is about 32, 42, 53 and 71 C for 40, 60, 80 and 110 C beds (room 25 C). Net radiative loss of a 200 C thread then drops by about 5% (60 C bed) to 15% (110 C bed), and by 17-53% for a 100 C thread. Radiation is only about 15-20% of a free 0.5 mm thread's total loss, so these corrections are second-order next to the convective reference temperature. Plastics are listed at ε ≈ 0.95 for 5-14 µm. No TPU-specific or PEI-specific value was found.

### Cited Findings
- **Plastics and rubber** [measured, vendor table] — [Raytek Emissivity Table for Non-Metals](https://uploads-ssl.webflow.com/631ec5c0b4ef9e7821e5dce1/64238f3b3d90a4581a57c3fe_raytek_Emissivity_Table_For_Non_Metals.pdf):

  | Material | 5.0 µm | 7.9 µm | 8-14 µm |
  |---|---|---|---|
  | Plastic, opaque, over 20 mils (0.5 mm) | 0.95 | 0.95 | 0.95 |
  | Rubber | 0.9 | 0.95 | 0.95 |
  | Paint (non-Al) | 0.9-0.95 | 0.9-0.95 | — |

  - The table also warns that "semi-transparent materials such as plastic film" need a uniform, cooler background, meaning thin films can transmit IR.
- **Other polymer entries** — [FLIR E53 manual emissivity table](https://www.manualslib.com/manual/2397721/Flir-E53.html?page=322) lists dull PVC floor at 70 C as 0.93 (LW) and 0.94 (SW), and "polyurethane insulation board" at 70 C as 0.29 (SW). That board is a foam product, not solid TPU, and the extracted table text was partly scrambled.
- **PEI:** no measured PEI/Ultem emissivity was found. A vendor states that PEI is "transparent to visible, infrared and microwave radiation" — [Polymershapes PEI page](https://polymershapes.com/product/pei/). This is an unverified marketing claim that conflicts with PEI's strong mid-IR absorption bands; treat with caution.
- **Practical IR thermography of polymers:** emissivity must be characterised for each detector, spectral band and condition, and effective emissivity can differ significantly from material emissivity — [Druiff et al., SAMPE 2020](https://research-information.bris.ac.uk/ws/files/301171376/PDruiff_Effective_emissivity_SAMPE_Ams_2020.pdf). Prajapati et al. used ε = 0.92 (3-5 µm, calibrated) for ABS — [Prajapati et al. 2021](https://doi.org/10.1016/j.addma.2021.101917).
- **IR readings of PEI beds:** forum users report surface thermocouples reading several C below printer set points. One user suggested IR readings can be skewed by PEI surface emissivity — [Prusa forum](https://forum.prusa3d.com/forum/original-prusa-i3-mk3s-mk3-hardware-firmware-and-software-help/heatbed-temp-is-15-deg-lower-than-what-printer-says/). This is anecdotal.

### Inferences
- **View factors [derived, exact geometric result]:**
  - For any convex body above an infinite plane, each surface element with outward normal n sends a fraction (1 − n_z)/2 of its diffuse emission downward. Averaged over a closed surface (∫n_z dA = 0), this gives **F_body→plane = 1/2 exactly, at any height**.
  - For a 200-250 mm bed and heights of 20 mm or less, the finite-plate correction is below a few percent.
  - For a thread **lying** on the bed: its upper half sees the bed with F ≈ 0.18 and the room with 0.82 [average of (1 − cosθ)/2 over the upper half]. Its lower half sees the bed with about 0.82.
  - In a pile, neighbouring strands replace part of the bed or room view with surfaces at 60-180 C.
- **Effective radiant temperature [derived]:**
  - T_rad^4 = F_bed·[ε_b·T_b^4 + (1 − ε_b)·T_room^4] + (1 − F_bed)·T_room^4. The bed's reflected room radiation is included; the thread's own reflection is neglected.
  - With F_bed = 0.5, ε_b = 0.9 and room 25 C: **T_rad = 32.0, 42.2, 53.2 and 71.1 C** for 40, 60, 80 and 110 C beds.
  - Implementation: the simulator can keep its linearised radiation term by replacing T_room with T_rad,eff.
- **Net radiative flux, ε_thread = 0.9 [derived]:**

  | Case | Thread 200 C | Thread 100 C |
  |---|---|---|
  | Free space, 25 C | 2155 W/m^2 | 586 W/m^2 |
  | Over 60 C bed | 2053 W/m^2 (−5%) | 485 W/m^2 (−17%) |
  | Over 110 C bed | 1841 W/m^2 (−15%) | 273 W/m^2 (−53%) |

  - Compare the convective flux of a free 200 C thread in 25 C air: about 9.3 kW/m^2.
- **Emissivity choice:** ε = 0.9-0.95 for a 0.5 mm opaque TPU thread is supported by the generic plastic and rubber values (0.95 at 5-14 µm). Total hemispherical emissivity for polymers is usually a little below the normal value, so the simulator's 0.9 is reasonable.
- **Bed emissivity:** a PEI-coated bed probably has ε of 0.85-0.95 if the PEI layer is IR-opaque (smooth sheet about 0.1-0.3 mm; textured powder coat). A thin, partly transparent film over bright steel could be lower. Sensitivity is weak: going from ε_b = 0.9 to 0.5 lowers T_rad over a 60 C bed from 42 C to 35 C. That changes the radiative loss of a 200 C thread by about 2%, under 0.5% of its total loss [derived].

### Gaps
- No measured total hemispherical or band emissivity was found for TPU (NinjaFlex or similar), for PEI/Ultem films, or for textured PEI powder-coated spring-steel sheets.
- Whether a smooth or textured PEI layer is partly IR-transparent was not resolved.

## 4. Heated nozzle and heater block above the landing point (block ≈ 235 C, tip 3-20 mm above the bed, no part fan): air temperature under and around the nozzle; radiation onto the thread

### Takeaway
No published measurement of air temperature under or around an FFF hot end was found. Derived estimates:
- **Block radiation onto the thread** is small. Even at the most favourable geometry (a 3-5 mm nozzle height and a high-emissivity block or sock surface) it adds at most about 0.6 kW/m^2: about 5% of a 200 C thread's free loss, or about 15% at 100 C. A bare aluminium block contributes under 1-2%.
- **The block's hot underside layer** is a few mm thick and reaches the nozzle tip, but it matters at the landing point only for very low nozzle heights.
- **The plume from the freshly laid hot coils and from the hanging thread itself** is likely the larger local effect. A 0.1-0.2 W laminar plume would sit tens of K above the bed-only profile at 5-20 mm. This is unmeasured and sensitive to drafts and head motion.

### Cited Findings
- No direct measurement found: a targeted search found no study measuring air temperature under or around an FFF nozzle or in the plume (see Gaps). Related observations:
  - **Air near the block:** unheated hot-air nozzles mounted on the heater block appeared "below 80 C" in IR (bed 90 C, nozzle 230 C). In the baseline cooling curve, a small temperature "bump" was "likely due to heat transfer directly from the hot filament nozzle" as it passed over the deposited road — [Prajapati et al. 2021](https://doi.org/10.1016/j.addma.2021.101917).
  - **The hot end heats the air:** Zhang et al. note that during printing "the deposited parts and the hot-end also heat the air" — [Zhang et al. 2021](https://doi.org/10.1016/j.addlet.2021.100013).
  - **Heat-creep tests:** with the fan off and natural convection only, steady cold-end temperatures were 91.3 C (PLA settings) and 108.0 C (ABS settings), against 57.7 and 77.2 C with the fan on — [Szymanski & Pelle 2026](https://doi.org/10.3390/electronics15050976). These are temperatures above the block, not under the nozzle.
- **Downward-facing heated surface** [source model]: the corrected Schulenberg formula for a level isothermal strip of width 2L facing down is Nu = 0.544·Ra^(1/5)/[1 + (0.477/Pr)^(3/5)]^(1/3). Below such a surface, flow "flows outward closely below the plate, and flows upward upon reaching the plate edge" — [Jaffer, thermo.pdf](https://people.csail.mit.edu/jaffer/convect/thermo.pdf).
- **Metal emissivities** (values as given in the search snippets; pages not opened):
  - From the [Optris emissivity table](https://optris.com/us/technology/emissivity-table/):

    | Surface | Emissivity |
    |---|---|
    | Polished brass, 200 C | 0.03 |
    | Brass oxidised at 600 C | 0.59-0.61 |
    | Polished aluminium, 50-100 C | 0.04-0.06 |
    | Heavily oxidised aluminium, 50-500 C | 0.2-0.3 |
    | Anodised aluminium sheet, 100 C | 0.55 |
    | Black dull anodised aluminium, 70 C, LW | 0.95 |

  - From [Engineering Toolbox](https://www.engineeringtoolbox.com/emissivity-coefficients-d_447.html): dull brass plate 0.22, anodised aluminium 0.77, heavily oxidised aluminium 0.2-0.31.
- **Laminar point-source plume theory:** the steady similarity solutions are due to Fujii (1963), with explicit forms found by Yih for two Prandtl numbers — see the plume literature summarised in [MIT 1.63 notes on buoyant plumes](https://ocw.mit.edu/courses/1-63-advanced-fluid-dynamics-of-the-environment-fall-2002/5a822c243fcf47df9ad539be01ce4cf7_44buoplum.pdf) and [Cambridge, "The temperature outside a heated plume"](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/E815EBBDDFEA4A31D04AEBE7598D6163/S000497270004692Xa.pdf/the-temperature-outside-a-heated-plume.pdf).

### Inferences
- **View factor thread → block underside [derived]:**
  - Assumed geometry: a 20 × 16 mm V6-class block underside, with the nozzle tip 4.5 mm below it. Computed by numerical integration over the rectangle, averaged over the cylinder's circumference, with no occlusion by the nozzle.
  - **Thread lying on the bed directly under the nozzle**, by nozzle height H:

    | Nozzle height H | F (directly under) | F at 6 mm sideways offset |
    |---|---|---|
    | 3 mm | 0.22-0.23 | 0.19-0.20 |
    | 5 mm | 0.18 | 0.15-0.16 |
    | 10 mm | 0.11 | 0.09-0.10 |
    | 20 mm | 0.05 | 0.04 |

  - **Vertical hanging thread on the nozzle axis**, by distance below the tip:

    | Below tip | F to block |
    |---|---|
    | 0.5 mm | 0.22 |
    | 1 mm | 0.20 |
    | 2 mm | 0.17 |
    | 5 mm | 0.10 |
    | 10 mm | 0.04 |

    The nozzle body would hide part of the block at these points. The nozzle itself (a disk about 7 mm across) subtends a sphere-equivalent F of about 0.2-0.02 over the same 0.5-10 mm range.
- **Absorbed block radiation [derived]:** q = ε_t·F·ε_blk·σ·(T_blk^4 − T_room^4), with T_blk = 235 C.

  | Case | Absorbed flux | % of free loss, 200 C thread | % of free loss, 100 C thread |
  |---|---|---|---|
  | F = 0.15, ε_blk = 0.8 (anodised, painted, or a sock assumed at block temperature) | 360 W/m^2 | 3% | 9% |
  | F = 0.22, ε_blk = 0.9 | about 0.6 kW/m^2 | 5% | 15% |
  | Bare or oxidised aluminium (ε_blk 0.1-0.3), F = 0.15 | 45-135 W/m^2 | 0.4-1.2% | 1-3% |

  - The 200 C reference loss is 11.4 kW/m^2 and the 100 C reference loss is 4.0 kW/m^2.
  - A silicone sock's outer surface is cooler than the block (no data found), so the sock case is an upper bound.
  - Polished brass nozzles (ε ≈ 0.03) radiate negligibly. Oxidised brass or hardened steel (ε about 0.2-0.6) over a small area adds at most about 1-3% near the tip.
  - Including the block in T_rad,eff would add about F·ε_blk·(T_blk^4 − T_room^4) to the T_rad^4 sum.
- **Air layer under the block [derived]:**
  - With the Schulenberg strip formula (strip width 16 mm, block 235 C, room 25-45 C): Ra_L ≈ 2.2-2.7×10^3, Nu ≈ 2.1-2.2, **h ≈ 9 W/m^2/K, k/h ≈ 3.7 mm**.
  - A stationary block therefore keeps a hot, stably stratified layer a few mm thick. A crude exponential estimate gives roughly 85 C air at the nozzle-tip level (4.5 mm down), roughly 50 C at 7.5 mm (landing point for H = 3 mm), and under 30 C at 15 mm or more (H ≥ 10 mm).
  - The head moves (tens of mm/s). For a 16-20 mm block, the residence time over a point is about 0.5-1 s, comparable to the diffusion time δ²/α ≈ 0.5 s, so the moving-head values will be lower. These are order-of-magnitude numbers only.
  - The block's own buoyant plume rises upward, away from the thread.
- **Plume from the fresh coil pile and the hanging thread [derived]:**
  - Heat budget: the extrudate carries about 2.5 W relative to 25 C (0.5 mm diameter at 30 mm/s = 5.9 mm^3/s = 7.1 mg/s; × 1800 J/kg/K × 195 K). The air-side loss of the hanging section plus the freshly laid coils (last 1 s or so) is about 0.1-0.4 W [derived, assumed geometry].
  - Plume solution: I solved the Fujii-type laminar point-plume similarity equations numerically. The solver was checked against Yih's exact Pr = 2 solution (h0 = 0.625, G0 = 0.79, reproduced to 4 digits). For Pr = 0.71: centreline excess ΔT_c = 0.688·Q/(2π·k·x) ≈ 0.11·Q/(k·x), with centreline velocity u_c = ν·a²·1.116, where a = (gβQ/2πkν²)^(1/4).
  - Results:

    | Q | ΔT_c at 20 mm | ΔT_c at 10 mm | ΔT_c at 5 mm | u_c | Half-width |
    |---|---|---|---|---|---|
    | 0.1 W | 18 K | 36 K | 73 K | 0.14 m/s | 1.4-3.6 mm |
    | 0.2 W | 36 K | 73 K | — | 0.20 m/s | 1.2-3.0 mm |

  - Near the pile (heights below its size of a few mm), the point-source result breaks down and air temperature is bounded by the pile surface temperature (about 80-200 C).
  - This suggests the hanging thread and the top of the pile sit in air tens of K warmer than the bed-only profile, with only a modest h increase (counterflow at about 0.1-0.2 m/s along a vertical thread).
  - A room draft of about 0.1 m/s or the head's motion could bend the plume away. This needs measurement before it is used quantitatively.

### Gaps
- No measurement (thermocouple, schlieren or CFD validated by measurement) of air temperature under or beside an FFF nozzle, or above freshly deposited strands, was found.
- The user's hot-end geometry is unknown: block size, nozzle protrusion, sock or no sock, surface finish.
- The silicone sock's outer-surface temperature and emissivity are unknown.
- No source covered heatsink-fan exhaust or shroud airflow reaching the nozzle region with the part fan off.
- The plume estimate treats the source as a point. A line-source or CFD treatment, accounting for head motion, is needed for real numbers.

## 5. Recommended effective ambient temperatures and coefficients vs bed temperature and height, and expected change in cooling time compared with 25 C air everywhere

### Takeaway
The changes, from smallest to largest:
- **Free threads, open printer, 60 C bed:** replacing 25 C air with the measured bed air profile T_a(z) and a bed-aware radiant temperature lengthens cooling to 100 C by about 5-26% (z = 20 → 2 mm) and to 80 C by 6-35%.
- **Hotter beds:** at 110 C the cooling time near the bed doubles or more.
- **Enclosure:** the far-field air rises (measured 38 C with a 60 C bed; 48-56 C with a 100 C bed in a fully enclosed machine). That adds about +14-20% at 10-20 mm, where the open-printer correction is small. Within 2-5 mm of the bed it gives about the same as an open printer.
- **Threads lying on the bed or on hot strands:** the largest corrections. Only part of the perimeter is exposed, and the reference becomes hot neighbouring surfaces, which can double the air-side cooling time or more.
- **Plume above the fresh pile:** may add tens of K locally near the landing point.

Together these plausibly explain part of the observed "stays floppy longer". The hot-end radiation term is minor.

### Cited Findings
- Using a constant ambient instead of the decaying near-plate air temperature T_a(z) changed simulated part temperatures by up to 22-27 C for 0.3 mm layers. Closed chambers raise T_∞ to about 38 C with a 60 C bed and 20 C room, but act mainly above 10 mm — [Zhang et al. 2021](https://doi.org/10.1016/j.addlet.2021.100013).
- Air temperature in a fully enclosed printer with a 100 C bed was 56-48 C over 30-200 mm, against 35-28 C for an open frame — [Szymanski & Pelle 2026](https://doi.org/10.3390/electronics15050976).
- Raising the local air temperature around just-deposited filament measurably slows its cooling (20-45 C hotter in IR with 200 C air at under 0.1 m/s) — [Prajapati et al. 2021](https://doi.org/10.1016/j.addma.2021.101917).

### Inferences
- **Recommended model, per vertex [derived from Sections 1-4]:**
  1. **Convection reference temperature:** T_air,i = T_far + (T_s,eff − T_far)·exp(−z_i/l_c).
     - z_i is the height of the vertex's axis above the bed.
     - Open printer: T_far = T_room and T_s,eff = T_room + 0.85·(T_bed − T_room).
     - Enclosed: T_far is the chamber air, about 38 C at a 60 C bed (measured in two machines), and l_c = 2-4 mm.
     - l_c ≈ 9.4 mm × [(T_bed − T_room)/41 K]^(−1/4), giving about 12, 10, 9 and 8 mm for 40, 60, 80 and 110 C beds.
     - Optional open-printer upper bound: add a tail of about 0.13·(T_bed − T_room).
  2. **Convection coefficient:** keep Churchill-Chu (Ra_D ≈ 0.5-0.7) with ΔT = T_s − T_air,i. This h changes by under about 5%, except when T_s is close to T_air.
     - For a vertex in contact with the bed, apply convection only on the exposed perimeter fraction: about 0.5 on a flat bed, less inside a pile.
     - For a vertex within about 1-3 mm of another hot strand, use as reference a perimeter- or view-weighted mean of T_air,i and the neighbour's surface temperature.
  3. **Radiation:** replace T_room with T_rad,i, where T_rad^4 = 0.5·[ε_b·T_b^4 + (1 − ε_b)·T_room^4] + 0.5·T_room^4 for free threads.
     - Results: 32, 42, 53 and 71 C for 40, 60, 80 and 110 C beds.
     - Optionally add F_blk·ε_blk·(T_blk^4 − T_room^4) for vertices within about 10 mm under the hot end, using the F values in Section 4.
     - For the far-field term in an enclosed printer, use the chamber wall or air temperature.
  4. **Do not double count:** the gas-gap conduction in the contact wedge belongs to the bed and strand contact-conductance model, which the other researcher covers.
- **Effective coefficients, illustrative [derived; open printer, room 25 C, thread 200 C → 100 C]:**
  - h_c ≈ 53 → 45 W/m^2/K, essentially the same as now.
  - h_r ≈ 13 → 8 W/m^2/K.
  - Free threads: T_air from the table in Section 1, T_rad = 42 C (60 C bed) or 71 C (110 C bed), at every height of 20 mm or less.
- **Cooling times, lumped, air plus radiation only [derived]:**
  - Inputs: 0.5 mm TPU, rho·cp = 1200 × 1800, ε = 0.9, from 220 C. Bed conduction is excluded throughout.
  - Times to reach 150 / 120 / 100 / 80 C:

    | Case | 150 C | 120 C | 100 C | 80 C |
    |---|---|---|---|---|
    | Simulator now (free, 25 C air and room) | 1.90 s | 3.18 s | 4.35 s | 5.95 s |
    | Free, 20 mm over 60 C bed | 1.96 s | 3.31 s | 4.55 s (+5%) | 6.31 s (+6%) |
    | Free, 10 mm over 60 C bed | 2.04 s | 3.47 s | 4.82 s (+11%) | 6.79 s (+14%) |
    | Free, 5 mm over 60 C bed | 2.13 s | 3.66 s | 5.14 s (+18%) | 7.39 s (+24%) |
    | Free, 2 mm over 60 C bed | 2.22 s | 3.85 s | 5.47 s (+26%) | 8.05 s (+35%) |
    | Free, 2 mm over 40 C bed | 2.03 s | 3.45 s | 4.78 s (+10%) | 6.70 s (+13%) |
    | Free, 2 mm over 80 C bed | 2.45 s | 4.37 s | 6.43 s (+48%) | 10.3 s (+72%) |
    | Free, 2 mm over 110 C bed | 2.90 s | 5.50 s | 8.94 s (+106%) | 27.3 s (+359%) |
    | Free, 5 mm over 110 C bed | 2.52 s | 4.53 s | 6.75 s (+55%) | 11.2 s (+88%) |
    | Free, 10 mm over 110 C bed | 2.22 s | 3.86 s | 5.48 s (+26%) | 8.09 s (+36%) |
    | Enclosed, 60 C bed, z = 10 mm (Zhang closed-chamber fit, 38 C surroundings) | 2.10 s | 3.59 s | 5.02 s (+15%) | 7.15 s (+20%) |
    | Lying on 60 C bed, half perimeter convecting, no bed conduction | 3.81 s | 6.69 s | 9.62 s (×2.2) | 14.4 s (×2.4) |
    | Lying on 110 C bed, same | 5.27 s | 10.5 s | 19.0 s | never (air ≈ 95 C) |
    | Pile, z = 3 mm over 60 C bed, half of halo and view at 80 C | 2.48 s | 4.44 s | 6.56 s (+51%) | 10.6 s |
    | Same, neighbours at 120 C | 3.01 s | 5.81 s | 9.80 s (×2.3) | never |
    | Same, neighbours at 160 C | 3.92 s | 9.12 s | never | never |

  - The "lying" rows show only the air-plus-radiation share. The real lying thread also loses heat to the bed by conduction, which the other researcher covers.
  - The "pile" rows rest on an assumed neighbour layout (illustrative, not measured).
- **For the hanging section:** its residence time in the air is short (3-20 mm at about 30 mm/s, roughly 0.1-0.7 s). The initial cooling rate at 220 C is about 49 K/s in 25 C air, so the fall costs about 5-34 K. The environment corrections (+10-25 C air near the bed, block radiation, plume) change the landing temperature by only a few K. The environmental effects matter most after landing, for thread lying on the bed or the pile.
- **Ranking against "stays floppy longer than simulated":**
  1. Shielding and mutual heating in contact and in piles (exposed-perimeter fraction plus hot-neighbour reference): the largest effect, ×2 or more on air-side cooling time.
  2. The fresh-pile plume near the landing point: possibly tens of K of extra air temperature, unmeasured.
  3. The bed's warm boundary layer: +5-35% at 60 C, up to ×2 or more at 110 C close to the bed.
  4. Enclosure, if present: about +15-20%.
  5. Radiation corrections: 5-17% of the radiative share.
  6. Hot-end radiation: a few percent, up to about 15% at 100 C right under a low nozzle with a dark block.
  - Material-side causes (cp, latent heat, rheology of NinjaFlex) are outside this scope but could be of similar size.

### Gaps
- None of the combined recommendations has been validated against a measured cooling curve of a 0.5 mm TPU thread on a heated bed. No IR or thermocouple data for a single thin thread on a heated bed were found.
- The hot-neighbour reference and the fresh-pile plume magnitude are the two least-constrained and most important terms. Both need either a fine-thermocouple or IR measurement during real VTP printing, or a coupled CFD estimate.
- The bed-temperature scaling of l_c (ΔT^−1/4) and of the surface offset (0.85 factor) rest on one measured bed temperature (60 C) in one open printer.
- Head and bed motion, and drafts in an open room, can shift every air-side number. No quantitative data were found for these.
