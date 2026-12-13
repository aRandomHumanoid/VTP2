# TPU-to-TPU strand bonding versus temperature (soft grades, Shore 85A-95A; NinjaFlex 85A context)

Source-access note: several key papers were paywalled, so some numbers come from abstracts or from search-result summaries of abstracts. These are marked "(abstract only)" or "(search summary; full text not opened)". Everything under "Inferences" is reasoning by the researcher and is not sourced.

## 1. TPU microstructure and thermal transitions (soft-segment Tg, hard-domain melting and mixing, re-ordering on cooling), including NinjaFlex 85A datasheet values

### Takeaway
A soft TPU is a microphase-separated rubber. Its soft phase is far above its glass transition (about -35 to -50 C) at every temperature that matters for printing. Physical cross-links come from MDI/BDO hard domains. In a BASF model TPU with about 30 wt% hard segment (HS), these domains dissolve on heating at about 185 C (at 20 K/min), but they reappear on cooling only at about 145 C. That is roughly 40 K of hysteresis, and below about 35 wt% HS the domains form without crystallizing. Harder grades with more HS segregate, crystallize and melt higher, around 160-225 C. NinjaFlex 85A has a DSC melting point of 216 C, Tg of -35 C, density of 1.19 g/cm3, and a recommended nozzle temperature of 225-250 C. Its chemistry (polyester or polyether) is not disclosed.

### Cited Findings
**NinjaFlex 85A, manufacturer data**
- Technical data sheet values: specific gravity 1.19 g/cc (ASTM D792); Shore hardness 85A (D2240). Melting point 216 C and glass transition -35 C, both by DSC. HDT is 60 C at 0.07 MPa and 44 C at 0.45 MPa. On printed D638 Type IV bars (100% fill, diagonal line fill, TAZ5 printer, 0.75 mm nozzle): tensile yield 4 MPa, ultimate 26 MPa, modulus 12 MPa, elongation at yield 65% and at break 660%. Notched Izod is 4.2 kJ/m2. Melting point, Tg and tensile data were "prepared by Fenner Drives, Inc." — [NinjaTek NinjaFlex TDS (2016_04_NF_MSPEC)](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)
- The TDS calls the material a "specially formulated thermoplastic polyurethane (TPU)" and does not say whether it is polyester- or polyether-based — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf)
- Recommended settings: extruder 225-250 C; bed from room temperature to 50 C (glue suggested). Speeds are 10-20 mm/s for top and bottom layers and 15-35 mm/s for infill, with the cooling fan on from layer 2. The product page says only "Polyurethane composition" — [NinjaTek NinjaFlex product page](https://ninjatek.com/products/filaments/ninjaflex)

**Comparable 85A grade**
- Lubrizol ESTANE 58315 is an 85A polyether TPU for film and sheet, listed with Tg -50 C and a minimum extrusion temperature of 190 C — [Lubrizol Film & Sheet NA Product Selection Guide](https://www.lubrizol.com/-/media/Lubrizol/Engineered-Polymers/Documents/EP-Literature/Lubrizol-Film-and-Sheet-NA-Product-Selection-Guide.pdf) (search summary; full text not opened)
- One FFF TPU study gives TPU's Tg as about -40 C. The authors argue this "allows for much better interlayer bonding between print lines as TPU is above Tg for the entire printing process" — [Hohimer et al., Proc. SPIE 10165 (2017)](https://doi.org/10.1117/12.2259810) (abstract only)

**General microstructure**
- Hard segments (diisocyanate plus short-chain diol chain extender) "form a crystalline phase at room temperature". This is a generalization; see Stribeck below for low-HS grades. Soft segments are polyethers or polyesters. TPUs can show order-disorder transitions, microphase separation and hard-segment solidification. Thermal history strongly affects microstructure, and heating/cooling hysteresis is common — [Polym. Eng. Sci. 54:1383 (2014), DOI 10.1002/pen.23673](https://doi.org/10.1002/pen.23673)
- Raising temperature weakens hydrogen bonding and leads to microphase mixing. A phase-mixed or homogeneous melt makes processing easier. On cooling, microphase separation starts and keeps progressing toward equilibrium — [J. Polym. Sci. B 56:182 (2018), DOI 10.1002/polb.24532](https://doi.org/10.1002/polb.24532)

**Quantitative transitions in BASF MDI/BD/PTHF1000 TPUs (Stribeck et al. 2019)**
These samples have 22-75 wt% HS. They were heated and cooled at 20 K/min to Tmax = 220 C, with in-situ SAXS/WAXS.
- For the 29-30 wt% HS materials (H30, h29), "the long period peak vanishes during heating at 185 C and returns during cooling at 145 C". The 22 wt% material also "melts at 185 C" — [Stribeck et al., Macromol. Chem. Phys. 220:1900074 (2019), accepted version](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
- At HS ≤ 30 wt%, the morphology is similar before and after heating, but afterwards "many hard blocks are dissolved in the soft phase". No sharp WAXS Bragg peaks (crystals) appear in unstressed material. Only materials with HS of about 35% or more show sharp Bragg peaks after thermal treatment — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
- On cooling at 20 K/min, segregation followed by immediate crystallization starts at 160 C for HS = 42% and at 210 C for HS = 75%. Crystal reflections appear at 160 C (h42), 180 C (h60) and 210 C (h75). The h75 material is not completely melted at 220 C. Crystals form "in freshly segregating, sufficiently big hard domains, while the temperature decreases slowly enough" — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
- Citing other studies, Stribeck notes that hydrogen bonds in the hard domains "dissociate already at low temperatures around 60 C". Citing Briber & Thomas for a 77% HS MDI/BD TPU: paracrystalline Type I hard domains melt at 207 C and Type II crystals at about 225 C — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
- In the melt, Stribeck observes "multiple homogenization and segregation processes", attributed to agglomeration of hard blocks of different lengths in a "colloidal fluid" — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)

**Other transition data**
- TPU injection-molded at 205, 215 and 235 C shows two DSC melting endotherms. Melts kept below the second peak stay phase-separated — [Stribeck et al., Macromol. Chem. Phys. (2011), DOI 10.1002/macp.201100193](https://doi.org/10.1002/macp.201100193) (abstract only)
- Low-HS MDI-BD/PTHF TPU (synchrotron SAXS and NMR): a distribution of MDI-BD sequence lengths gives a distribution of crystal sizes and a wide melting range. Melting is accompanied by mixing of MDI-BD into the PTHF phase, and above 180 C the melt is homogeneous at scales above a nanometre — [Chinese J. Polym. Sci. (2023), DOI 10.1007/s10118-023-2988-1](https://doi.org/10.1007/s10118-023-2988-1) (search summary; full text not opened)
- Model TPUs with 26.4, 36.8 and 55.6 wt% HS were compression-molded at 140, 175 and 225 C, chosen to be above their endothermic transitions. Time sweeps at 100, 150 and 195 C respectively showed a fast rise in G' and a change from liquid-like to solid-like behavior, interpreted as a phase transition or recrystallization. For 55.6 wt% HS the rheological increase was "almost three orders of magnitude", while the about 40% rise in Mw could explain only about one order — [Macromol. Mater. Eng. 301:953 (2016), DOI 10.1002/mame.201500450](https://doi.org/10.1002/mame.201500450)
- Commercial ester-based (MDI-BDO/poly(tetramethylene adipate)) and ether-based (MDI-BDO/PTMO) TPUs show heating/cooling hysteresis in isochronal temperature sweeps. The authors conclude that the microphase-separation or order-disorder transition "cannot be determined from the isochronal dynamic temperature sweep". Morphology changed with temperature across the whole range studied, 110-190 C — [Yoon & Han, Macromolecules 33:2171 (2000)](https://doi.org/10.1021/ma991741r) (abstract only)
- Strain applied during or just before structuring changes the kinetics. Pre-shear above a critical shear rate "largely diminishes the structuring time" (Mourier et al., cited) — [Polym. Eng. Sci. 54:1383 (2014)](https://doi.org/10.1002/pen.23673)
- A hydrogen-bonded analog from different chemistry (a poly(urea-siloxane) TPE, not a TPU) shows the G'/G'' crossover at 57 C on cooling (2 K/min) and 67-68 C on heating. That 10 K hysteresis "reflects the kinetics in assembling and disassembling hydrogen bonds" — [Macromol. Rapid Commun. 39:1800055 (2018)](https://doi.org/10.1002/marc.201800055)
- MDI/1,5-pentanediol hard-segment energetic TPEs show a drop in DMA modulus around 70 C from hard-segment softening, and a shoulder at about 100 C from the microphase separation transition at 32 wt% HS. Complex viscosity falls suddenly near that transition — [Polym. Int. 62:158 (2013), DOI 10.1002/pi.4271](https://doi.org/10.1002/pi.4271)

### Inferences
- NinjaFlex's DSC melting peak of 216 C is about 30 K above the 185 C at which hard domains dissolve in the ~30 wt% HS BASF PTHF1000 TPU. NinjaFlex may therefore have more ordered or longer hard blocks, or a different soft segment. Treat hard-domain dissolution in a NinjaFlex-like grade as a range of roughly 180-216 C (onset to DSC peak), not a single number.
- The hysteresis (dissolves on heating at ~185 C, re-forms on cooling at ~145 C at 20 K/min) means a strand's state depends on its thermal history, not only on its current temperature. An old strand that has never cooled below its re-segregation temperature is still a disordered, supercooled melt. Once it has re-segregated, it needs reheating to the dissolution range before its chains are free again.
- Thin strands (0.1-0.5 mm radius) in air cool at hundreds of K/s or more, far faster than 20 K/min. Supercooling should then be larger than 40 K, so domain re-formation may be pushed well below 145 C and/or delayed by seconds. This is an extrapolation; no high-rate data were found.
- Shore 85A grades probably sit at a hard-segment content where Stribeck saw no quiescent crystallization (≤30-35 wt% HS for PTHF1000 soft segments). If so, "hard-segment ordering" in NinjaFlex-like grades on cooling is mainly amorphous demixing, not crystal growth, and could be faster and less nucleation-limited. No source maps Shore hardness to HS content for commercial grades.
- Stretching the thread during viscous-thread printing may speed up ordering, by analogy with the pre-shear effect.

### Gaps
- NinjaFlex chemistry (ester or ether, diisocyanate, HS content), DSC cooling curves and recrystallization temperature are not published. The 216 C peak comes from a single heating scan by the supplier; heating rate and thermal history are not stated.
- No source in this session gives a numerical hard-segment Tg for MDI-BDO domains.
- No data were found on supercooling or re-segregation kinetics at the 10-1000 K/s cooling rates relevant to thin strands. Fast-scanning-calorimetry work on segmented TPUs exists (Balko et al., cited in search results) but was not accessed.
- No data specific to 85A grades for the order-disorder or mixing temperature. The numbers above come from BASF model series (22-75 wt% HS) and commercial grades of unspecified hardness.

## 2. Rheology versus temperature, thermal degradation and urethane-bond dissociation (and whether urethane exchange helps welding)

### Takeaway
TPU melt rheology depends on the state of the hard domains, so it does not follow simple time-temperature superposition. About 10-20 C below the hard-block melting temperature, the melt is structured and its viscosity and elasticity rise with time. With the matched annealing temperatures in one model-TPU study, G' rose by up to about 1000x. Above about 200 C the melt flows easily but is chemically unstable. Urethane groups start to dissociate at 150-160 C, and molar mass falls toward a temperature-dependent equilibrium at 180-220 C. Degradation and crosslinking set in above about 200 C. The true flow activation energy is about 131-144 kJ/mol. Apparent values up to about 328 kJ/mol include degradation. No viscosity curves were found for NinjaFlex or any 85A filament.

### Cited Findings
- Medical-grade TPU (no additives): "At temperatures 10-20 C lower than the melting temperature of the TPU, the morphology of the hard blocks continues to evolve to generate a reversible increase in elasticity and shear viscosity... with increasing time. At temperatures greater than the melting temperature, the TPU undergoes degradation and crosslinking reactions, which give rise to a permanent increase in the elasticity and the shear viscosity." The authors discuss degradation and crosslinking above 200 C and hard-block evolution below 200 C — [Lu, Kalyon, Yilgör & Yilgör, Polym. Eng. Sci. 43:1863 (2003)](https://doi.org/10.1002/pen.10158)
- MDI/1,4-butanediol polyurethane elastomer held at constant temperatures of 180-220 C: molar mass keeps falling until a thermal equilibrium is reached, with rate and extent depending on temperature and time. After removing the molar-mass effect, the true flow activation energy is 131 kJ/mol. Rate constants and activation energies for urethane formation and dissociation were also determined — [Hentschel & Münstedt, Polymer 42:3195 (2001)](https://doi.org/10.1016/S0032-3861(00)00489-4); abstract via [EPA HERO record](https://hero.epa.gov/hero/index.cfm/reference/details/reference_id/6210854)
- The apparent flow activation energy of TPU was "abnormally high", about 328 kJ/mol, attributed to degradation. The estimated true flow activation energy is about 144 kJ/mol, and batch-mixer data gave an apparent 186 kJ/mol — [Lu, Hernández & Macosko, Polymer 44:3309 (2003)](https://doi.org/10.1016/S0032-3861(03)00223-4) (search summary; full text not opened)
- FTIR shows urethane dissociation "started between 150 and 160 C" independent of diisocyanate type and composition. That is below the melting temperature of model hard segments, so dissociation begins in the solid state. The NCO absorption peaks at 180-190 C — [Joel & Hauser, Angew. Makromol. Chem. 217:191 (1994)](https://doi.org/10.1002/apmc.1994.052170116)
- Thermal degradation of MDI/BDO urethanes has been studied directly — [Yang, Macosko & Wellinghoff, Polymer (1986), DOI 10.1016/0032-3861(86)90012-1](https://doi.org/10.1016/0032-3861(86)90012-1) (title only seen)
- In commercial ester and ether TPUs annealed at 170 C, the time evolution of G' tracks the hydrogen bonding measured by FTIR (N-H stretch). The molding temperature used to make the specimen strongly changes this evolution. NMR showed "little evidence... that exchange reactions took place" during isothermal annealing at elevated temperatures. The range studied was 110-190 C — [Yoon & Han, Macromolecules 33:2171 (2000)](https://doi.org/10.1021/ma991741r) (abstract only)
- Rheology of polyurethane melts is rarely studied "because of decomposition at elevated temperatures". Velankar and Cooper found that short-soft-segment TPUs are single-phase and obey frequency-temperature superposition, but more strongly phase-separated TPUs fail it, more for G' than G''. A commercial poly(ether-ester) showed a microphase separation transition at 207-224 C that coincided with its melting range (Veenstra et al., cited) — [J. Polym. Sci. B 43:2557 (2005), DOI 10.1002/polb.20550](https://doi.org/10.1002/polb.20550)
- Coupled rheology/DSC can follow the kinetics of TPU microphase transitions, both isothermal crystallization from the melt and melting on heating ramps. Rheology can be more accurate than DSC for this — [Nichetti & Grizzuti, Polym. Eng. Sci. 44:1514 (2004)](https://doi.org/10.1002/pen.20148)
- "High extrusion temperatures are required to overcome strong hydrogen bonding in TPUs" during FFF — [Polym. Int. 73:5 (2024), DOI 10.1002/pi.6584](https://doi.org/10.1002/pi.6584)
- A literature summary in an FFF study states that TPU "performs optimally around 220-240 C, with minimal cooling and moderate bed heating to enhance interlayer bonding while avoiding thermal degradation" — [J. Appl. Polym. Sci. 143 (2026), DOI 10.1002/app.70504](https://doi.org/10.1002/app.70504)
- An FFF-TPU study measured melt viscosity versus nozzle temperature. Raising nozzle and bed temperature "had a positive influence on the tensile strength... with a reduction of porosity" — [Kasmi et al., Rapid Prototyping J. (2021), DOI 10.1108/RPJ-08-2021-0214](https://doi.org/10.1108/RPJ-08-2021-0214) (abstract only; no numbers)
- Dynamic-bond chemistries are not standard TPUs, but they show what exchange can do. Hindered-urea poly(urea-urethane)s can be remolded at 100 C and 300 kPa in 20 min — [Zhang et al., Adv. Mater. (2016)](https://doi.org/10.1002/adma.201601242). A Diels-Alder-crosslinked PU hot melt partly dissociates at elevated temperature to a complex viscosity of 17.85 Pa·s at 130 C — [Wang et al., Adv. Funct. Mater. (2026), DOI 10.1002/adfm.79688](https://doi.org/10.1002/adfm.79688)

### Inferences
- Above the hard-domain dissolution temperature, chain mobility can be scaled with an Arrhenius law using the true flow activation energy of about 131-144 kJ/mol (Ea/R ≈ 15,800-17,300 K). On that scaling alone, relaxation is about 15-20x slower at 190 C than at 230 C, and about 370-670x slower at 150 C. Hard-domain re-formation would add a further, much steeper rise, up to about 1000x as in the model-TPU time sweeps.
- NinjaFlex is printed at 225-250 C, only about 10-35 K above its 216 C DSC peak. The extruded thread is therefore a low-viscosity liquid only briefly. As it cools below about 200 C, its viscosity should rise steeply and become time-dependent from structuring.
- Urethane dissociation at 150-190 C means free NCO and OH exist at the hot interface. In principle, recombination across the interface could form covalent bridges independent of reptation. However, the only direct test found (Yoon & Han, ≤190 C) saw little exchange, and the dissociation and equilibration in Hentschel & Münstedt took minutes. For strands that cool in under a second to a few seconds, urethane exchange is probably a minor contributor to the weld. Molar-mass loss during melt residence (shorter chains diffuse faster) may matter more, though it reduces bulk strength.

### Gaps
- No zero-shear or complex viscosity curves for NinjaFlex or other 85A-95A filaments at 180-250 C were found. A thesis that measured TPU feedstock viscosity at 215-240 C (core.ac.uk 372924717) returned 403. Kasmi et al. is paywalled. An aggregator figure of 50-200 Pa·s at 100-1000 1/s for TPU at nozzle temperatures was seen but has no primary citation, so it is not used.
- No WLF parameters for TPU melts were found.
- The rate constants for urethane dissociation and recombination (Hentschel & Münstedt) and the Lu/Hernández/Macosko derivation were not accessed.
- No direct evidence was found on whether urethane exchange helps TPU-TPU welding on printing time scales.

## 3. Interdiffusion, welding and self-adhesion of TPU (welding studies, hot-melt adhesives, self-healing): how hard-segment re-ordering arrests interdiffusion, and whether there is an effective welding temperature

### Takeaway
No study was found that measures TPU-to-TPU weld strength against interface temperature and time, by hot-plate, laser, ultrasonic, infrared or printing methods. The indirect evidence points to two regimes:
- **Low-temperature adhesion (about 50-175 C):** contact adhesion or tack that relies on soft-segment mobility. This is exploited by purpose-designed adhesive TPUs: heat activation at 50-100 C for crystalline polyester-soft-segment grades, lamination of hot-melt TPU films at 140-175 C, and room-temperature-tacky low-HS PSAs.
- **True welding:** needs the hard-domain physical network to be dissolved so whole chains can interdiffuse. Semicrystalline-welding theory says interdiffusion is arrested when ordering (here, re-segregation) sets in on cooling, and that a hotter side improves bonding at a given interface temperature.

Self-healing TPUs that heal at 35-60 C rely on special dynamic chemistries and are not representative of NinjaFlex-type MDI/BDO TPUs.

### Cited Findings
**Healing and welding theory (general)**
- When two pieces of the same amorphous polymer touch above Tg, the junction heals until it cannot be told apart from bulk. Reptation theory predicts the number of chain bridges across the interface as a function of time — [Prager & Tirrell, J. Chem. Phys. (1981)](https://doi.org/10.1063/1.441871)
- Weld fracture stress, fracture energy and fatigue crack growth are related to the molecular structure of the interface — [Wool, Yuan & McGarel, Polym. Eng. Sci. (1989)](https://doi.org/10.1002/pen.760291906) (abstract only)
- Healing during layered processing is "strongly influenced by the temperature history", which needs non-isothermal extensions of isothermal healing theory — [Yang & Pitchumani, Macromolecules (2002)](https://doi.org/10.1021/ma010858o)

**Semicrystalline welding**
- In thermal welding of semicrystalline polymers, surfaces are heated above their melting point, chains interdiffuse across the interface, and they (co)crystallize on cooling. Modelling has to couple heat transport, mass transport and crystallization — [Adhikari et al., Macromolecules (2022)](https://doi.org/10.1021/acs.macromol.1c02612)
- Non-isothermal fusion bonding of isotactic PP and PA12: "If one side of the interface is well above the melting point immediately before contact, more rapid effective bonding is obtained for a given estimated interface temperature than under isothermal conditions." The authors' two-parameter model includes the rate at which intimate contact forms — [Plummer et al., J. Appl. Polym. Sci. 87:1267 (2003)](https://doi.org/10.1002/app.11528)
- In hot-plate welding of PP and PMMA, weld strength is strongly affected by plate temperature, heating time and melt flow — [Bucknall, Drinkwater & Smith, Polym. Eng. Sci. (1980)](https://doi.org/10.1002/pen.760200609) (abstract only)
- High-frequency welding of an industrial TPU-coated fabric has been studied — [Hollande, Laurent & Lebey, Polymer (1998)](https://doi.org/10.1016/S0032-3861(97)10281-6) (title only; no data obtained)

**TPU and PU adhesives**
- PU reactive hot melts made from MDI and crystalline polyester polyols are processed at about 120 C. They "develop initial strength in a matter of minutes through recrystallization of the polymer backbone". Open time is set by blending amorphous and crystalline polyesters — [Engels et al., Angew. Chem. Int. Ed. 52:9422 (2013)](https://doi.org/10.1002/anie.201302766)
- In semicrystalline PU hot melts, crystalline domains act as thermoreversible physical crosslinks in service, and their melting lets the adhesive flow. Good bonding needs a low enough viscosity at the processing temperature for wetting and intimate contact — [Wang et al., Adv. Funct. Mater. (2026)](https://doi.org/10.1002/adfm.79688)
- Reactive PU hot melts are usually solid below about 82 C and applied molten at 120-200 C. Their first-stage (physical) strength comes from cooling and crystallization of the polyol soft segments — [Barzouei et al., Adv. Polym. Technol. (2026)](https://doi.org/10.1155/adv/6930345)
- Covestro gives a recommended activation range of 50-100 C for its thermo-activated PU adhesive raw materials (Desmocoll grades differ in crystallization rate). Dried films are tack-free at room temperature and become bondable when heated — [Covestro, thermo-activated adhesives](https://solutions.covestro.com/en/highlights/articles/theme/processing-technology/thermo-activated-adhesives) (search summary; full text not opened)
- Covestro hot-melt TPU adhesive films are listed with processing (bonding) windows of 140-160 C (U2100) and 150-175 C (U2102). The listing is in one of Covestro's TPU film brochures, e.g. [Platilon/Dureflex brochure](https://solutions.covestro.com/-/media/covestro/solution-center/brochures/pdf/dureflex-platilon---multifunctional--tpu-films-brochure--edition-north-america.pdf) or [Platilon hot-melt adhesive films brochure](https://solutions.covestro.com/-/media/covestro/solution-center/brochures/pdf/platilon_bayfol-hot-melt-adhesive-films-brochure.pdf) (search summary; exact brochure not confirmed)
- Low-HS polyether TPUs (MDI with PPG 2000/PTMEG 1000, 13.9-24.4 wt% HS) work as room-temperature pressure-sensitive adhesives, with tack of 33-572 kPa and peel of 0.55-3.3 N/cm (Fuensanta & Martín-Martínez, cited). Grades with 14.0-16.7 wt% HS are general-purpose PSAs and those with 19-22 wt% HS are high-shear PSAs — [Cao et al., J. Appl. Polym. Sci. 142 (2025), DOI 10.1002/app.57008](https://doi.org/10.1002/app.57008)
- A polyester/polyether TPU hot-melt blend for fabric bonding reached a T-peel strength of 12.68 N/mm — [He et al., Polym. Eng. Sci. 66:2978 (2026)](https://doi.org/10.1002/pen.70412)

**Self-healing TPUs (special chemistries)**
- A transparent TPU containing aromatic disulfide heals at room temperature, with tensile strength 6.8 MPa and toughness 26.9 MJ/m3 — [Kim et al., Adv. Mater. (2017)](https://doi.org/10.1002/adma.201705145) (abstract only)
- A carbonate-type TPU heals at 35 C and has tensile strength 43 MPa — [Eom et al., Nat. Commun. (2021)](https://doi.org/10.1038/s41467-021-20931-z) (abstract only)
- A supramolecular polyurethane (π-π stacking plus hydrogen bonding) heals at 45 C in 15 min with >99% efficiency — [Feula et al., Macromolecules (2015)](https://doi.org/10.1021/acs.macromol.5b01162) (abstract only)
- An aliphatic HMDI/BDO TPU with PPCDL and PPG soft segments (25% HS) repairs a cut within 60 min at 60 C — reviewed in [J. Polym. Sci. 64:2149 (2026), DOI 10.1002/pola.70110](https://doi.org/10.1002/pola.70110)
- A self-healing TPU filament printed at about 230 C kept its healing ability after printing — reviewed in [Adv. Intell. Syst. (early view), DOI 10.1002/aisy.70541](https://doi.org/10.1002/aisy.70541)

### Inferences
- **Effective welding temperature, conventional TPU:** for MDI/BDO soft TPUs without dynamic chemistry, the hard domains act as physical cross-links that pin chain ends, so whole-chain interdiffusion should be restricted while they exist. The effective welding temperature for an old surface that has already ordered should then lie in the hard-domain dissolution range: about 170-190 C for ~22-30 wt% HS grades on heating, with NinjaFlex's 216 C DSC peak as an upper reference.
- **Arrest temperature:** an interface formed between two still-disordered melts should keep healing during cooling until re-segregation, about 145 C at 20 K/min for 30 wt% HS and probably lower at strand cooling rates.
- **Two thresholds:** these two temperatures play the role that Tg alone plays for amorphous ABS. TPU therefore has a history-dependent pair of welding temperatures, not a single one.
- **Low-temperature adhesion is mostly not welding:** the 50-100 C activation of adhesive TPUs and the room-temperature tack of PSA TPUs depend on low hard-segment content and/or crystalline polyester soft segments. NinjaFlex-type 85A filaments are not tacky at room temperature. At interface temperatures below about 100 C, expect at most weak contact adhesion, not strength-bearing welds.
- **Temperature asymmetry helps:** Plummer et al. found that a hot side bonds better at the same estimated interface temperature. A 225-235 C new strand on a cooler old strand should bond better than isothermal contact at the mean temperature would suggest, because the hot side can locally reheat and re-melt the old strand's skin and has low viscosity for wetting.

### Gaps
- No measurements were found of TPU-TPU weld strength against interface temperature or time, by hot plate, hot gas, laser, ultrasonic, infrared or high-frequency welding.
- No autohesion data (tack versus contact time and temperature) were found for 85A-95A TPUs.
- No healing-versus-temperature data were found for commercial non-dynamic TPUs (Elastollan, Desmopan, Estane, NinjaFlex).
- No terminal relaxation or reptation times for TPU melts at 180-240 C were found. These are needed to put absolute time scales on healing.
- The Martín-Martínez body of work on TPU adhesives (activation temperature against soft-segment crystallinity, open time) was not accessed directly. Only figures cited secondhand above were obtained.

## 4. Printed TPU: interlayer and inter-road bond strength versus nozzle temperature, bed temperature, speed and layer time; anisotropy and fraction of bulk strength

### Takeaway
Printed soft TPU bonds comparatively well. Printed NinjaFlex loaded in-plane (±45° infill) reaches 19-28 MPa and more than 1100% elongation, matching or beating the datasheet. TPU printed with a negative air gap was nearly isotropic whatever the nozzle temperature. Loading across roads or layers still fails earlier, mainly through lower elongation: 90° rasters reached about 4-8 MPa at about 90-100% strain, against about 9.5 MPa and over 250% at 0°. Within the usual 210-240 C nozzle window, interlayer bonding is more sensitive to bed or envelope temperature, layer time (time gap) and layer height than to nozzle temperature. No NinjaFlex-specific Z-direction or peel data against temperature were found.

### Cited Findings
- **Printed NinjaFlex (Leapfrog Xeed):** 0.35 mm nozzle, 0.286 mm layers, ±45° diagonal infill mirrored each layer, ISO 527-2 1BA bars, 1 mm/s. With one shell line: 19.2 ± 1.98 MPa, 1139 ± 42% elongation, E = 10.7 MPa, work of fracture 88.7 MJ/m3. With four shell lines: 27.8 ± 1.63 MPa, 1200 ± 36%, E = 12.2 MPa, 133.4 MJ/m3. The manufacturer lists 26 MPa, 660% and 12 MPa. Failure always occurred mid-gauge. In four-shell specimens the infill failed while the shells were "still being unimpaired" — [Reppel & Weinberg, Technische Mechanik 38(1):104 (2018)](https://doi.org/10.24352/ub.ovgu-2018-010)
- **TPU extruded into filament and printed (desktop FDM, ASTM D3039 coupons):** raster orientation, nozzle temperature and air gap were varied against compression-molded baselines. Printed samples had lower UTS than molded ones, but "samples with a negative air gap showed nearly isotropic material properties, irrespective of raster orientation and nozzle temperature". With a positive air gap, raster orientation strongly affected UTS. "Nozzle temperature did not have much effect on the UTS." — [Hohimer et al., Proc. SPIE 10165 (2017)](https://doi.org/10.1117/12.2259810) (abstract only)
- **Melt-extrusion-printed TPU (Lin et al. 2022):** the temperature decay of a freshly deposited melt in open air fits a power law. Raising the envelope (heated build) temperature increased transverse UTS and elongation at break, attributed mainly to better interface bonding. Properties were jointly governed by wall-shear-induced chain orientation at the strand surface and by crystallization morphology. Printed TPU with developed crystalline morphology showed higher longitudinal yield stress above a "critical temperature" — [Lin et al., Additive Manufacturing 60:103260 (2022)](https://doi.org/10.1016/j.addma.2022.103260) (search summary of abstract; full text and numbers not obtained)
- **Seven-parameter FFF-TPU study:** higher nozzle and bed temperatures improved tensile strength and reduced porosity. "Increased time gap between layers led to poor interlayer adhesion and decreased the tensile strength." Higher speeds created defects, and layers parallel to the load performed best — [Kasmi et al., Rapid Prototyping J. (2021)](https://doi.org/10.1108/RPJ-08-2021-0214) (abstract only)
- **Raster angle (TPU of unstated grade):** uniaxial 0° raster gave about 9.5 MPa, over 250% elongation and modulus about 22.85 MPa. The 90° raster gave about 4-8 MPa, failed at about 90-100% strain, with modulus about 19.34 MPa, attributed to weak interlayer bonding. Planar tension gave about 20 MPa and 230% at 0°, against about 5 MPa and 50-60% at 90°. Reducing layer height from 0.24 to 0.18 mm improved interlayer bonding but narrowed the bonds between adjacent rasters — [Czekanski & Etiwa, CSME-CFDSC-CSR 2025 Congress](https://espace2.etsmtl.ca/id/eprint/32382/) (abstract page)
- **FFF TPU 95A (ASTM D638 Type IV, 200 mm/min):** ±45° rasters at 100% infill reached UTS 27.10 MPa and Young's modulus 52.06 MPa. For 0°/90°, properties peaked at 75% infill and declined at full density, "reflecting the dominant role of interlayer bonding when the load acts perpendicular to the filament direction" — [J. Eng. Mater. Technol. (Wiley, early view), DOI 10.1002/jema.70008](https://doi.org/10.1002/jema.70008) (abstract only)
- **Interlayer bonding study (Chinese TPU work):** layer spacing and platform temperature significantly affected interlayer bonding, with warmer platforms and smaller layer spacing giving stronger bonds. Printing speed and printing temperature had little influence — ["Influence of 3D printing parameters on the interlayer bonding strength for TPU soft materials" (ResearchGate record)](https://www.researchgate.net/publication/325169631_Influence_of_3D_printing_parameters_on_the_interlayer_bonding_strength_for_TPU_soft_materials). This is a search-result summary only. The same snippet reported an implausible "optimum" (440 C, 51.5 MPa) that looks like a mixed-up record, so treat it with caution.
- **Fibre-reinforced TPU study, citing Duong Le et al. on neat TPU:** elastic modulus decreased as nozzle temperature rose from 210 to 225 C, then increased from 225 to 240 C. In the authors' fibre-TPU composite, print orientation explained 63.49% of the UTS variance and filament extrusion temperature 9.60% — [Polym. Eng. Sci. 65:3432 (2025), DOI 10.1002/pen.27224](https://doi.org/10.1002/pen.27224)
- **TPU-Nylon dual-material work:** high extrusion temperatures and reduced cooling promote strong interfacial adhesion (Slapnik et al., cited). TPU was printed at 230 C with a 70 C bed and 20% fan — [J. Appl. Polym. Sci. 143 (2026), DOI 10.1002/app.70504](https://doi.org/10.1002/app.70504)
- **PLA comparison, not TPU:** an independent-parameter study found "bulk-material bond strength exists in extrusion additive manufacturing for a wide range of temperatures, speeds, and layer times" — [Moetazedian et al., 3D Print. Addit. Manuf. (2021)](https://doi.org/10.1089/3dp.2021.0112) (title and abstract excerpt)
- A conference paper titled "Additive manufacturing soft TPU: thermal properties, printability and adhesion strength" exists but could not be accessed (HTTP 403) — [AIChE Annual Meeting 2019, paper 221g](https://proceedings.aiche.org/conferences/aiche-annual-meeting/2019/proceeding/paper/221g-additive-manufacturing-soft-tpu-thermal-properties-printability-and-adhesion-strength)

### Inferences
- In-plane printed NinjaFlex with ±45° rasters loads the inter-road interfaces partly in shear and tension, yet still reaches datasheet strength and over 1000% elongation. Ordinary FFF inter-road welds in NinjaFlex therefore reach a large fraction of bulk strength under typical conditions: roads about 0.3-0.75 mm wide, deposited seconds apart, beds at 25-50 C.
- Anisotropy in printed TPU shows up mostly in failure strain and strength across interfaces, much less in modulus (about 19 vs 23 MPa). In the one raster-angle study: in uniaxial tension, the 90° raster kept about 40-85% of along-road strength and 40% or less of along-road failure strain; in planar tension, about 25% of strength and about 22-26% of strain.
- Bed or envelope temperature and layer time matter more than nozzle temperature across 210-250 C. That points to the old strand's temperature at the moment of contact as the controlling variable. This fits the history-dependent picture in sections 1 and 3: a warm old strand is still disordered or easily re-melted, while a cold one needs the new strand to heat its skin above the dissolution range.
- FFF differs from viscous-thread printing in ways that help bonding: the nozzle presses the road onto the previous layer (squash, negative air gap), the hot nozzle reheats the previous layer, and contact is broad and flat rather than line contact under small forces. FFF bond quality is therefore likely an upper bound for the coiling and looping case.

### Gaps
- No NinjaFlex (85A) Z-direction tensile, tear or peel data against nozzle temperature, bed temperature or layer time were found. Most quantitative anisotropy data are for 95A or unspecified TPUs.
- The full numbers from Lin et al. (2022) are not available: transverse strength against envelope temperature, the power-law cooling exponent, and the critical temperature.
- No study measured or controlled the old strand's surface temperature at contact. No study looked at strands that touch without compaction (gravity- or coiling-driven line contact), as in viscous-thread printing.
- No bulk-referenced weld efficiency (weld strength over injection-molded strength) was found for any soft TPU in FFF.

## 5. At what interface temperature does TPU bond meaningfully, compared with the temperature at which it flows or deforms easily? Is "attached whenever hot enough to deform" reasonable?

### Takeaway
"Hot enough to deform" is the wrong criterion if it means softening. A NinjaFlex-like TPU is rubbery above about -35 C, its HDT is 44-60 C, and hard-domain hydrogen bonds start to dissociate around 60 C, yet room-temperature or 60 C contact does not weld it.

Two thresholds matter, and both depend on history:
- **Hard-domain dissolution on heating** (about 180-216 C for NinjaFlex-like grades). An old strand that has already re-ordered must be reheated to this range for real interdiffusion.
- **Re-segregation on cooling** (about 145 C at 20 K/min for a ~30 wt% HS TPU, probably lower at strand cooling rates). Interdiffusion between still-disordered strands is arrested below this.

Between these limits, bond strength should build with a time-temperature integral, with an activation energy of about 130-145 kJ/mol. Weak adhesion without load-bearing welds is possible at about 60-140 C. If "deform" means "still flows as a melt on cooling", the criterion is reasonable for two strands that are both still above re-segregation. It overpredicts welding when a hot new strand lands on an old strand that has already re-ordered.

### Cited Findings
- NinjaFlex: DSC melting point 216 C, Tg -35 C, HDT 60 C at 0.07 MPa and 44 C at 0.45 MPa, recommended print temperature 225-250 C — [NinjaFlex TDS](https://ninjatek.com/wp-content/uploads/NinjaFlex-TDS.pdf); [NinjaFlex product page](https://ninjatek.com/products/filaments/ninjaflex)
- ~30 wt% HS MDI/BD/PTHF TPU: hard-domain long-period peak vanishes at 185 C on heating and returns at 145 C on cooling (20 K/min). Hard-domain hydrogen bonds begin dissociating around 60 C (cited) — [Stribeck et al. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf)
- About 10-20 C below the TPU melting temperature, hard-block morphology keeps evolving, so viscosity and elasticity rise with time (reversible). Above the melting temperature, degradation and crosslinking occur, and the authors discuss these effects above 200 C — [Lu, Kalyon et al. 2003](https://doi.org/10.1002/pen.10158)
- Urethane dissociation begins at 150-160 C and peaks at 180-190 C (NCO band) — [Joel & Hauser 1994](https://doi.org/10.1002/apmc.1994.052170116)
- True flow activation energy is 131 kJ/mol ([Hentschel & Münstedt 2001](https://doi.org/10.1016/S0032-3861(00)00489-4)) or about 144 kJ/mol ([Lu, Hernández & Macosko 2003](https://doi.org/10.1016/S0032-3861(03)00223-4); search summary)
- A hot side well above Tm gives faster bonding at a given interface temperature (PP, PA12) — [Plummer et al. 2003](https://doi.org/10.1002/app.11528)
- Adhesive TPU and PU grades bond at 50-100 C (thermo-activated, [Covestro](https://solutions.covestro.com/en/highlights/articles/theme/processing-technology/thermo-activated-adhesives); search summary) or 140-175 C (hot-melt TPU films, [Covestro brochure](https://solutions.covestro.com/-/media/covestro/solution-center/brochures/pdf/dureflex-platilon---multifunctional--tpu-films-brochure--edition-north-america.pdf); search summary). These are purpose-built low-melting or crystalline-soft-segment grades.
- The counterpoint: one FFF study argues that TPU's low Tg (-40 C) "allows for much better interlayer bonding... as TPU is above Tg for the entire printing process" — [Hohimer et al. 2017](https://doi.org/10.1117/12.2259810)
- In FFF TPU, a longer time gap between layers weakens interlayer adhesion ([Kasmi et al. 2021](https://doi.org/10.1108/RPJ-08-2021-0214)), and a higher envelope temperature strengthens transverse properties ([Lin et al. 2022](https://doi.org/10.1016/j.addma.2022.103260); search summary)

### Inferences
These are proposed rules for the simulator. All are unvalidated and need calibration.

**1. Interface temperature at contact**
- For two bodies of the same material in sudden contact, the interface temperature is approximately the mean of the two surface temperatures, T_i ≈ (T_new + T_old)/2. This is the standard semi-infinite-body result for equal thermal effusivity; it is not from the sources above.
- For a new thread at 230 C:

| T_old (C) | T_i (C) | Reached threshold |
|---|---|---|
| 25 | ~128 | Below the ~145 C re-segregation temperature |
| 60 | ~145 | At the re-segregation temperature |
| 100 | ~165 | Between re-segregation and dissolution |
| 140 | ~185 | Bottom of the dissolution range |

- For thin strands the interface temperature then falls with the strand's overall cooling. A cylinder of radius 0.1-0.5 mm loses most of its excess heat in roughly 0.1-1 s or more, depending on convection and contact.

**2. Track a per-strand order state with hysteresis**
- Each strand surface carries a state variable, "ordered" or "disordered".
- It becomes ordered when the surface temperature falls below T_seg and stays there for longer than some ordering time t_ord.
  - T_seg ≈ 145 C at 20 K/min for ~30 wt% HS. Use perhaps 110-150 C at strand cooling rates; this needs calibration.
  - t_ord is unknown, probably sub-second to tens of seconds.
- It becomes disordered again when the surface temperature exceeds T_dis, about 180-216 C for NinjaFlex-like grades.

**3. Weld-onset rules**
- **Both strands disordered:** a weld starts if T_i > T_seg. Two still-disordered melts heal at any temperature above re-segregation.
- **Old strand ordered:** a weld starts only if the interface or old-strand skin reaches T_dis. Plummer's asymmetry result supports giving the hot side extra credit, for example by tracking the old strand's skin temperature through the contact transient rather than using T_i alone.

**4. Strength growth law (Wool / Prager-Tirrell form)**
- σ/σ_bulk = min(1, [∫ dt / τ(T_i(t))]^(1/4)), integrated only while weld conditions hold.
- τ(T) follows Arrhenius with Ea ≈ 130-145 kJ/mol (τ changes about 15-20x between 230 and 190 C).
- τ at a reference temperature is unknown. Fix it so that typical FFF conditions give near-bulk in-plane strength (Reppel & Weinberg) and so that longer layer times or cooler envelopes measurably reduce interlayer strength (Kasmi; Lin).
- If a contact-area term is wanted, Plummer et al.'s model includes the rate of intimate-contact formation. Under the small line-contact forces of viscous-thread printing, contact growth will be limited by the viscosity of the hot new strand.

**5. Low-temperature contact adhesion**
- For T_i below the weld rules but above roughly 60-100 C, allow at most a weak "tack" attachment worth a small fraction of bulk strength. No TPU-specific number was found; a placeholder of at most about 10% of bulk would have to be calibrated.
- Below about 60 C, treat contacts as frictional only for 85A printing grades. Low-HS adhesive TPUs are tacky at room temperature, but NinjaFlex-type filaments are not.

**6. Answer to the design question**
- Treating strands as attached "whenever hot enough to deform" works only if "deform" means "still a disordered melt on its cooling path", i.e. above T_seg, with history tracked.
- If it means "soft" (above Tg or HDT), it will greatly overpredict welding, because TPU is soft at room temperature.
- A simple temperature-only rule with no history, such as T_i > ~150 C, also misses the hysteresis. It overpredicts welding onto already-ordered strands (which need about 185-216 C) and may underpredict welding between strands that are both freshly deposited and supercooled.

**7. Remaining FFF observations to reconcile**
- FFF NinjaFlex parts bond well even though the previous layer has typically cooled close to the bed temperature (25-50 C) before the next pass. This suggests that compaction, reheating by the nozzle and broad contact let the old surface reach the dissolution range locally. Alternatively, a cold soft-TPU strand may not fully re-order within the seconds-long layer times of FFF.
- These effects are weaker or absent in contact-force-free viscous-thread coiling. The simulator should therefore expect weaker bonds onto cold, old strands than FFF data would suggest.

### Gaps
- No measurements were found that directly give TPU weld strength against interface temperature, contact time or the temperatures of the two strands. The rules above are built from transition, rheology and analogous-polymer evidence.
- The re-segregation temperature and ordering time at strand-relevant cooling rates (10-1000 K/s), and the dissolution temperature on fast reheating, are unknown for NinjaFlex. Fast-scanning calorimetry or rheology on NinjaFlex would supply them.
- The TPU terminal relaxation time at a reference temperature is unknown, so absolute healing times cannot be set.
- A direct calibration experiment for the simulator would close these gaps: deposit a hot thread onto strands held at controlled temperatures with controlled delays, then peel or T-peel test the joints. No published equivalent was found.
- How much the contact-temperature asymmetry helps TPU specifically (beyond the PP and PA12 evidence) is unknown.
