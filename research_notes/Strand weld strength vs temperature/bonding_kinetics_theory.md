# Bonding kinetics between touching thermoplastic melts: intimate contact, neck growth, interdiffusion/healing, temperature dependence and arrest

Scope: theory and equations that turn an interface temperature history T_i(t) into a degree of bonding and a bond strength, with parameter values for ABS, PLA, PC and (where found) TPU, aimed at the VTP2 strand-weld model (TPU thread ~225-235 C, strand radius a ~0.1-0.5 mm, line contacts, tiny contact forces, interface times 0.01-10 s).

Flags used below:
- [ISO] = result derived for, or only valid under, isothermal conditions.
- [SNIPPET] = verified only through a search-engine summary or snippet, not from the full text (full text was blocked or paywalled).
- [RECALLED] = standard textbook or literature form taken from my background knowledge and NOT verified against a fetched text in this session. These appear only under "Inferences" and should be checked against the cited primary source (DOIs verified via OpenAlex) before being relied on.
- "My calculation" = arithmetic done in this session (Python) from the cited parameter values.

---

## 1. Stages of healing and welding (Wool and O'Connor): which stages limit welding of melt strands, and on what time scales?

### Takeaway
Crack healing and welding proceed through surface rearrangement, approach, wetting, diffusion and randomization. For smooth extruded melt strands touching under tiny loads, the limiting factors are (a) the macroscopic contact width (neck growth by capillary flow, seconds to tens of seconds) and (b) how long the interface stays hot. Interdiffusion itself is fast (milliseconds) at printing temperatures but turns off within about 1-3 s as the interface cools. In FFF the whole bonding window is roughly 1-3 s, and the equivalent time at the printing temperature is only about 0.1-100 ms.

### Cited Findings
- Wool and O'Connor's crack-healing theory splits healing into five stages: surface rearrangement, surface approach (interfacial contact), wetting, diffusion and randomization. Reviews add that the first stage depends on surface roughness and topography, which depend on time, temperature and pressure. — [Wool & O'Connor 1981, J. Appl. Phys. 52:5953 (DOI)](https://doi.org/10.1063/1.328526); stage list as reproduced in self-healing reviews found by search, e.g. [Nature Reviews Materials 2020 review](https://www.nature.com/articles/s41578-020-0202-4) [SNIPPET]
- An FDM description of the same sequence: first, interfacial molecular contact forms by wetting. Molecules then move toward preferred configurations, diffuse across the interface to form an interfacial zone, and "randomization can be reached only after extensive inter-diffusion of chain segments." The process "can be interpreted either in terms of sintering of adjacent particles or inter-diffusion of molecules at the contact interface." — [Sun, Rizvi, Bellehumeur & Gu, SFF Symp. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- NIST describes weld formation in material extrusion as surface wetting, then chains reptating across the interface to form frictional contacts, which eventually become entanglements. — [Seppala et al. 2017, Soft Matter (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
- Interlayer bonding has been described as a combination of polymer deformation, cooling, surface wetting, chain diffusion at the interface and, finally, chain entanglement. — [Lacambra-Andreu et al. 2022, Rheol. Acta (DOI)](https://doi.org/10.1007/s00397-022-01377-6) (full text read from [author copy](https://www.imechanica.org/sites/default/files/2022%20-%20Lacambra%20et%20al%20-%20Rheological%20investigation%20and%20modelling%20of%20healing%20properties%20during%203D%20direct%20printing%20extrusion%20of%20PLLA_1.pdf))
- A 2025 MD study of welding polymer films prepared at different temperatures identifies three stages: (i) surface approach and initial contact, (ii) surface adjustment, (iii) interdiffusion. — [PMC12461930](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461930/) [SNIPPET]
- Time scales in FFF (ABS):
  - A single ABS P400 filament (extruded at 270 C, envelope 70 C) cooled to Tg in about 3 s. — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
  - In the NIST ABS weld zone, cooling rates were of order 100 C/s and the time above Tg was about 2 s. The first sublayer peaked about 0.2 s after contact; the second sublayer never exceeded Tg. — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
  - The equivalent isothermal weld time at 230 C was only 0.1-100 ms across all printing conditions. — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
  - An infrared study reports that the weld temperature drops quickly, leaving under about 2 s for weld formation. — [Seppala & Migler, IR thermography (PMC5695713)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695713/) [SNIPPET]
- Time scale in FFF (PC model, nozzle 250 C, ambient 95 C): the layer-layer interface reaches Tg = 140 C in about 1 s. — [McIlroy & Olmsted 2017 (arXiv 1703.09295)](https://arxiv.org/abs/1703.09295)
- Time scales in FFF (PLA): healing "mainly occurs at high temperature, thus, during the first seconds after deposition." At 190 C, entanglements fully recover about 0.1 s after deposition. Reheating by later layers does not significantly thicken earlier interphases. — [Lacambra-Andreu et al. 2022](https://doi.org/10.1007/s00397-022-01377-6)
- For ABS, sintering (neck growth) matters only while the filament is above about 200 C. Between 200 C and Tg, bonding is driven by molecular diffusion. — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- Composite welding (PEKK/carbon, 1.5-5 bar) shows three regimes:
  - I: intimate contact and healing are coupled.
  - II: pure healing, with G_IC increasing linearly with the square root of contact time.
  - III: terminal regime with fiber bridging.
  - At low pressure, establishing intimate contact is the limiting step; at high pressure, healing limits. Below about 1 s residence time, no measurable healing occurred.
  — [Avenet, Le Corre, Bailleul & Levy, ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409)

### Inferences
- Applying the five stages to VTP2 strands:
  - Stage 1 (surface rearrangement) is negligible for fresh, smooth extruded melt surfaces.
  - Stage 2 (approach) is set by the thread mechanics (coiling, gravity, tension) that the simulator already resolves.
  - Stage 3 (wetting) has two scales. Microscopic contact is capillary-driven and fast (Section 2). The macroscopic neck width that carries load grows by viscous sintering on the time scale eta*a/Gamma, which is about 1-90 s for the parameters in Section 3.
  - Stage 4 (diffusion) is milliseconds at printing temperatures (Section 8) but slows by about 10x for every 10-45 K of cooling (Section 5).
  - Stage 5 (randomization and entanglement recovery) needs about the terminal time, and longer if extrusion flow disentangled the melt (Section 6).
  - So, for a hot-on-hot contact, the contact width is the main limiter. For a hot-on-cold contact, the interface temperature and its cooling are the limiter.
- The VTP2 interface time window (0.01-10 s) overlaps the FFF bonding window (about 1-3 s above Tg for ABS and PC). FFF conclusions about which stage limits should therefore transfer qualitatively. The difference is the near-zero contact pressure in VTP2, which makes capillarity the only driver of contact growth.

### Gaps
- I could not access the full Wool and O'Connor (1981) text. Their wetting-distribution function and its convolution with the intrinsic healing function (R = integral of R_h(t - tau) d(phi)/d(tau) d(tau)) [RECALLED] are therefore not quoted from source.
- The 2025 MD study of films prepared at different temperatures (PMC12461930) could not be read: PMC and PubMed returned a captcha or cookie wall. It is the most direct study found on old-versus-new temperature asymmetry and should be retrieved manually.

---

## 2. Intimate contact development (Dara and Loos; Lee and Springer; Mantell and Springer): pressure, viscosity and time; relevance when the contact force is tiny and surface tension dominates

### Takeaway
Composite intimate-contact models treat surface asperities as rectangles flattened by the applied pressure through a viscous medium. They predict a contact time t_ic proportional to mu/P, scaled by the asperity geometry. In VTP2 there is essentially no applied pressure: gravity produces only tens of Pa per unit contact, while capillary pressures on micron-scale asperities are kilopascals. Microscopic intimate contact between smooth melt surfaces therefore completes quickly by surface tension. The "degree of intimate contact" that matters is the macroscopic neck width, which is a sintering problem (Section 3).

### Cited Findings
- The most used model is Lee and Springer's. It simplified the Dara and Loos model by treating each adherent surface as a succession of identical rectangles that spread under pressure and temperature. Intimate contact evolution then depends on the applied pressure, the viscosity, the temperature and the rectangle geometry. All such models use a characteristic intimate-contact time t_ic that depends on the temperature-dependent viscosity mu(T) and the closing pressure P. — [Avenet et al., ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409); original: [Lee & Springer 1987, J. Compos. Mater. 21:1017 (DOI)](https://doi.org/10.1177/002199838702101103)
- The degree of intimate contact D_ic equals one at full contact. Experimental t_ic for PEKK/carbon was fitted as proportional to mu_mf/P_app (mu_mf = fibre/matrix blend viscosity). Lowering the contact pressure strongly slows regime I. — [Avenet et al., ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409)
- Mantell and Springer extended the model to non-uniform pressures and temperatures, which suits automated fiber placement or winding. — [Composites Part C open-access comparison paper (Khodaei & Shadmehri 2022)](https://doaj.org/article/de49b1fcd32d4ae8a10d09f10a6f3032) [SNIPPET]; original: [Mantell & Springer 1992, J. Compos. Mater. 26:2348 (DOI)](https://doi.org/10.1177/002199839202601602)
- Yang and Pitchumani described the surface with a fractal Cantor set and a squeeze-flow model. — [Avenet et al., ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409). They coupled this contact model with their non-isothermal healing model. — [Yang & Pitchumani 2003, Polym. Compos. 24:263 (DOI)](https://doi.org/10.1002/pc.10027) [SNIPPET for content]
- For PA-6 tape, both the Lee-Springer and Yang-Pitchumani models overestimate the time to full contact. — [Composites Part C 2022 OA paper](https://doaj.org/article/de49b1fcd32d4ae8a10d09f10a6f3032) [SNIPPET]
- Butler et al. defined a degree of bonding D_b to evaluate bond strength when intimate contact and healing are coupled in fast processes. — [Butler, McCullough, Pitchumani & Gillespie 1998, J. Thermoplast. Compos. Mater. 11:338 (DOI)](https://doi.org/10.1177/089270579801100404) [SNIPPET for content]
- In FFF lap-shear tests with a semi-crystalline 95A TPU (NinjaTek Cheetah), adhesion "was observed to form without any applied pressure or additional heating." The authors assumed TPU wets the other filament. TPU's complex viscosity at its print temperature (218 C) was much lower than ABS or ASA at 240 C. — [Frontiers in Mech. Eng. 2019, TPU-ABS/ASA lap shear](https://frontiersin.org/article/10.3389/fmech.2019.00037/full)

### Inferences
- Lee-Springer form [RECALLED; verify in the 1987 paper]. Asperities are rectangles of height a0, width w0 and spacing b0; P_app is the applied pressure; mu_mf is the viscosity [ISO in geometry, non-isothermal through the integral]:
  `D_ic(t) = [1/(1 + w0/b0)] * [1 + 5 (1 + w0/b0) (a0/b0)^2 * integral_0^t (P_app/mu_mf) dt]^(1/5)`
  Setting D_ic = 1 gives the full-contact time at constant P and mu:
  `t_ic = mu_mf [ (1 + w0/b0)^5 - 1 ] / [ 5 P_app (1 + w0/b0) (a0/b0)^2 ]`
  This is consistent with the t_ic proportional to mu/P scaling confirmed by Avenet et al.
- Temperature enters only through mu(T). It shares the healing shift factor a_T when the melt is thermorheologically simple, so contact formation and healing speed up together with temperature.
- Tiny-force regime (my estimates, assuming rho = 1200 kg/m^3 and Gamma = 0.03 N/m):
  - The weight of a strand gives a line load w = rho g pi a^2: 3.7e-4, 2.3e-3 and 9.2e-3 N/m for a = 0.1, 0.25 and 0.5 mm.
  - Spread over a contact width of about 0.2a, that is a nominal contact pressure of roughly 20-90 Pa.
  - The capillary (Laplace) pressure Gamma/a on the strand scale is 300, 120 and 60 Pa for the same radii (Bond number rho g a^2/Gamma = 0.004-0.1).
  - On micron-scale asperities (r = 1-10 um) the capillary pressure is 3-30 kPa, 100-1000 times larger than the gravity pressure.
  - Surface tension therefore dominates microscopic contact. Replacing P_app by Gamma/r in the Lee-Springer integral gives asperity levelling times of order eta*r/Gamma, about 0.01-0.3 s for eta = 300-1000 Pa s.
  - Thread tension during coiling could add contact pressure; its magnitude is known to the simulator, not to me.
- For VTP2, treat microscopic intimate contact as complete wherever the strands touch while molten. Model the load-bearing contact width explicitly with the neck-growth (sintering) model. This macroscopic analogue of D_ic is what limits bond force.

### Gaps
- No text-searchable copy of the Lee-Springer, Dara-Loos or Mantell-Springer equations was retrieved. The NASA NTRS PDF found (19860012148) is a scanned image without a text layer, and the ESAFORM paper typesets the equation as an image. The equation above is recalled.
- I found no study that measures intimate contact between free melt threads under capillary forces alone. All composite data are at 1.5 bar or more.

---

## 3. Viscous sintering and neck growth (Frenkel, Eshelby, Pokluda, Bellehumeur, Gurrala and Regalla): time scale mu*a/Gamma, surface tensions, non-isothermal growth

### Takeaway
Newtonian sintering models give the neck angle as a function of reduced time t* = Gamma*t/(eta*a0) [ISO]. Reaching a neck ratio y = x/a of 0.1, 0.3 or 0.5 takes t* of about 0.003-0.01, 0.08-0.09 and 0.3-0.36 respectively (cylinders versus spheres). The capillary time eta*a/Gamma is about 18-90 s for ABS at 240 C with a = 0.1-0.5 mm, and about 1-50 s for melts of 300-3000 Pa s. Neck growth is therefore slow compared with the cooling window. Viscosity enters through eta(T_i(t)) and falls about 10x per 41 K for ABS. For ABS P400, neck growth becomes negligible below a "critical sintering temperature" of about 200 C.

### Cited Findings
- Frenkel developed the original Newtonian sintering model for coalescence under surface tension. — [Frenkel 1945, J. Phys. USSR 9:385 (OpenAlex record)](https://openalex.org/W3004719824), as described in [Kapusuzoglu et al. 2026 (arXiv 2608.18431)](https://arxiv.org/abs/2608.18431)
- Pokluda et al. developed a closed-form equation for neck growth between two spheres "based on the work balance of viscous dissipation and surface tension." Bellehumeur et al. applied it to FFF to predict neck growth "as a nonlinear function of time t, temperature-dependent surface tension Gamma, viscosity of the ABS material eta, and an initial radius a0." — [Kapusuzoglu et al. 2026](https://arxiv.org/abs/2608.18431); original: [Pokluda, Bellehumeur & Vlachopoulos 1997, AIChE J. 43:3253 (DOI)](https://doi.org/10.1002/aic.690431213); [Bellehumeur et al. 2004, J. Manuf. Process. 6:170 (DOI)](https://doi.org/10.1016/s1526-6125(04)70071-7)
- Pokluda equation for spheres [ISO, Newtonian], with theta = arcsin(y/a) the neck (bond) angle, x the neck radius, a0 the initial radius, Gamma the surface tension and eta the viscosity. — [Kapusuzoglu et al. 2026, Eq. 8](https://arxiv.org/abs/2608.18431); same equation in [Sun et al. 2003, Eq. 1](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
  `d(theta)/dt = (Gamma/(a0*eta)) * [2^(-5/3) cos(theta) sin(theta) (2 - cos(theta))^(1/3)] / [(1 - cos(theta)) (1 + cos(theta))^(1/3)]`
- Cylinder version (Gurrala and Regalla), used for filament bond lengths [ISO, Newtonian]. — [Kapusuzoglu et al. 2026, Eq. 9](https://arxiv.org/abs/2608.18431); original: [Gurrala & Regalla 2014, Virtual Phys. Prototyp. 9:141 (DOI)](https://doi.org/10.1080/17452759.2014.913400)
  `d(theta)/dt = (Gamma/(3 sqrt(pi) a0 eta)) * [(pi - theta) cos(theta) + sin(theta)] * [pi - theta + sin(theta) cos(theta)]^(1/2) / [(pi - theta)^2 sin^2(theta)]`
- ABS P400 parameters used with these models:
  - Gamma = 0.029 N/m at 240 C (reported by Bellehumeur et al.), with a temperature-dependence parameter gamma = 0.00345, printed as "dGamma/dT = -gamma N/m K". As literally written this would be a 3.45 mN/m drop per kelvin, which is implausibly large; it is more likely a relative coefficient. Check against Bellehumeur 2004.
  - eta = eta_r exp[-beta (T - T_r)], with eta_r = 5100 Pa s at T_r = 240 C and beta = 0.056 1/K (from Sun et al. 2008).
  — [Kapusuzoglu et al. 2026](https://arxiv.org/abs/2608.18431); [Sun et al. 2008, Rapid Prototyp. J. 14:72 (DOI)](https://doi.org/10.1108/13552540810862028)
- "The neck growth becomes negligible at temperatures below 200 C for ABS P400. This temperature is to be referred to as the critical sintering temperature." Measured dimensionless necks in FDM parts were 0.187-0.310 (top versus bottom layers, longitudinal versus lateral builds); the lumped-capacity plus Newtonian sintering prediction was 0.152, "only in general agreement." The authors attribute the mismatch to the circle-versus-ellipse cross-section, neglected gravity and elastic deformation below the critical temperature. — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- Sun et al. (2008) concluded that sintering affected bond strength development only briefly, because filament temperatures fell below the critical sintering temperature after a very short time. — [Kapusuzoglu et al. 2026](https://arxiv.org/abs/2608.18431) summarizing [Sun et al. 2008](https://doi.org/10.1108/13552540810862028)
- Deposited filaments were measured 20-50 C below the nozzle set temperature (40-50 C below at the printer's upper limit). — [Kapusuzoglu et al. 2026](https://arxiv.org/abs/2608.18431)
- A PLA study reports that the Pokluda-type model predicts less neck growth than measured. Bellehumeur's group later added viscoelastic effects. — search summary of FFF sintering literature [SNIPPET]; viscoelastic sintering in the polymer context: [Bellehumeur et al. 2004 (DOI)](https://doi.org/10.1016/s1526-6125(04)70071-7)

### Inferences
- Integrating the printed equations (my calculation), the reduced time t* = Gamma*t/(eta*a0) needed to reach neck ratio y = x/a is [ISO]:

  | y = x/a | Spheres (Pokluda) | Cylinders (Gurrala-Regalla) |
  |---|---|---|
  | 0.1 | 0.010 | 0.0031 |
  | 0.2 | 0.041 | 0.023 |
  | 0.3 | 0.094 | 0.077 |
  | 0.5 | 0.29 | 0.36 |
  | 0.7 | 0.68 | 1.04 |
  | 0.9 | 1.71 | 2.75 |

  At small angles the printed sphere equation gives y = (Gamma t/(eta a0))^(1/2) and the cylinder equation gives theta = (t*/pi)^(1/3).
- Frenkel's result is usually quoted as (x/a)^2 = (3/2) Gamma t/(eta a) [RECALLED]. Eshelby corrected the flow field, and Pokluda added the change of particle radius under volume conservation, a(t) = a0 [4/((1 + cos theta)^2 (2 - cos theta))]^(1/3) [RECALLED].
- Capillary time scale tau_s = eta*a/Gamma (my calculation):
  - ABS at 240 C (5100 Pa s, 0.029 N/m): 17.6 s (a = 0.1 mm), 44 s (0.25 mm), 88 s (0.5 mm).
  - Melts of 300, 1000 and 3000 Pa s with Gamma = 0.03 N/m: 1-5 s, 3.3-17 s and 10-50 s for a = 0.1-0.5 mm.
  - Example: an ABS cylinder pair with a = 0.25 mm held at 240 C needs about 0.077 x 44 = 3.4 s to reach y = 0.3. At 200 C (viscosity x exp(0.056 x 40) = 9.4) it needs about 32 s.
  - So, under capillarity alone, strand necks in VTP2 will usually stay small (y about 0.05-0.3) before arrest, unless the strands stay hot for seconds or thread tension or gravity add squeeze.
- Non-isothermal neck growth: integrate d(theta)/dt with eta(T_i(t)) and Gamma(T_i(t)). Equivalently, use the reduced time t*(t) = integral of Gamma(T)/(eta(T) a0) dt. If eta(T) = eta_ref * a_T(T), then t* = (Gamma/(eta_ref a0)) * t_e. Here t_e = integral of dt/a_T is the same equivalent isothermal time that drives healing (Section 5). Neck growth and healing then share one temperature integral and differ only in prefactor.
- Which temperature to use: right after contact, the neck region sits at the contact temperature T_i (Section 9), not at the hot strand's bulk temperature. If the simulator evaluates eta at the hotter strand's temperature, it will overpredict neck growth on cooler substrates.
- Pokluda and Gurrala assume equal particles, Newtonian flow, no gravity and no external load. With TPU's elasticity and shear thinning, and with gravity and tension loads, measured necks can exceed predictions, as in the ABS and PLA comparisons above.

### Gaps
- No sourced melt surface tensions were retrieved for TPU, PLA or PC, apart from ABS P400 at 0.029 N/m at 240 C. Typical polymer melts are often quoted around 0.02-0.04 N/m with dGamma/dT of about -0.05 to -0.1 mN/m/K [RECALLED, not verified]. NinjaFlex needs a measured value (pendant drop or sessile drop at 220-235 C).
- No NinjaFlex zero-shear viscosity eta_0(T) was found in this search.

---

## 4. Healing by reptation (de Gennes; Prager and Tirrell; Wool and O'Connor; Kim and Wool): 1/4 and 1/2 laws, molecular-weight scaling, full-strength time, alternative scalings and when the 1/4 law fails

### Takeaway
- Reptation-based healing gives, for t below the reptation time [ISO]:
  - strength sigma/sigma_inf = (t/t_rep)^(1/4)
  - fracture energy G/G_inf = (t/t_rep)^(1/2)
  - interpenetration depth chi/R_g = (36 t/tau_d)^(1/4) (McIlroy form)
- t_rep scales as M^3 in pure reptation, and closer to M^3.4 (Z^3.5 for 6 < Z < 50) once contour-length fluctuations are included.
- Different full-strength criteria imply very different times:
  - D_h = 1 at t = t_rep (Wool, Yang-Pitchumani).
  - chi = R_g at t = tau_d/36 (McIlroy).
  - Saturation once interfacial entanglement density reaches the bulk value, which happens well before chains diffuse by R_g (MD, and Schnell et al. experiments).
- The 1/4 law with t_rep is therefore conservative. Strength is better tied to interfacial entanglements. In practice FFF welds reach only about 50-70% of bulk because of flow-induced disentanglement and arrest.

### Cited Findings
- Reptation theory originates with [de Gennes 1971, J. Chem. Phys. 55:572 (DOI)](https://doi.org/10.1063/1.1675789). Healing theories built on it include [Prager & Tirrell 1981, J. Chem. Phys. 75:5194 (DOI)](https://doi.org/10.1063/1.441871), [Wool & O'Connor 1981 (DOI)](https://doi.org/10.1063/1.328526) and [Kim & Wool 1983, Macromolecules 16:1115 (DOI)](https://doi.org/10.1021/ma00241a013). These citations are verified via OpenAlex; their content is characterized below through secondary sources.
- Strength law used in FFF work [ISO]: sigma_weld/sigma_UTS = (t_weld/tau_rep_bar)^(1/4), with t_weld the time of molecular activity at the interface and tau_rep_bar the time-averaged reptation time. "As t_weld approaches tau_rep the weld interface becomes fully healed." — [Bartolai, Simpson & Xie, SFF 2016 (PC)](https://utw10945.utweb.utexas.edu/sites/default/files/2016/077-Bartolai.pdf)
- Degree of healing in terms of interphase thickness: D_h(T, t) = (t_h/tau_w)^(1/4) = (chi(t_h)/R_g)^(1/2). Ultimate strength is reached when t_h is at least tau_w, or equivalently when chi reaches R_g. In lap-shear crack-healing tests on PDLLA, sigma_weld/sigma_bulk increased linearly with t^(1/4). — [Lacambra-Andreu et al. 2022](https://doi.org/10.1007/s00397-022-01377-6)
- Fracture-energy (1/2) law: in PEKK/carbon welding regime II, the interlaminar fracture toughness increases linearly with the square root of contact time, attributed to autohesion. — [Avenet et al., ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409). NIST plots ABS tear energy against t_w^0.5 "to aid in the comparison with the literature." — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
- Interpenetration and full-strength criterion in the non-isothermal FFF model (PC):
  - chi/R_g = (36 * integral_{t_w}^{t_g^W} dt'/tau_d(T(t'), gamma_dot(t')))^(1/4), with R_g = N b^2/sqrt(6).
  - "Bulk strength is expected for nu_W = 1 and chi_W/R_g > 1", where nu_W is the weld entanglement fraction.
  - The polymer "must diffuse its end-to-end distance R_E = sqrt(6) R_g to fully escape its tube."
  — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- Molecular-weight and entanglement scaling of the reptation time (Z = M/M_e; tau_e = Rouse time of one entanglement segment). — [McIlroy & Olmsted 2017, Eqs. 13a, 13b, 16](https://arxiv.org/abs/1703.09295)
  - `tau_R = tau_e Z^2`
  - `tau_d = 3 tau_e Z^3 (1 - 3.38/sqrt(Z) + 4.17/Z - 1.55/Z^(3/2))`
  - `tau_d ≈ (3/11) tau_e Z^(7/2)` for 6 < Z < 50, "rather than Z^3"
  Lacambra et al. use tau_w = 6 tau_R Z_e and cite the "well-known 3.4 power law for the terminal-relaxation-time dependence on the molecular mass." — [Lacambra-Andreu et al. 2022](https://doi.org/10.1007/s00397-022-01377-6)
- "In the case of long macromolecules, ... healing can be completed after a lower time, the welding time t_w", shorter than t_rep. — [Avenet et al., ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409)
- MD of welding (bead-spring, N = 500, N_e = 85 +/- 7) [ISO]:
  - Interfacial shear strength "saturates at the bulk shear strength much before polymers diffuse by their radius of gyration." It reaches bulk at about 1 M tau and is indistinguishable from bulk by about 3 M tau, while the diffusion time is much greater than 10 M tau.
  - Before saturation, strength is "proportional to the number of interfacial entanglements."
  - Strength rises roughly as t_w^(1/4) at intermediate times, but "there is not a single simple scaling exponent."
  - The data fit models with a minimum interpenetration distance better than the Wool-O'Connor or Prager-Tirrell proportionality assumptions. The minimum distance for entanglement (about 1.5 bead diameters) is about a third of the distance needed for saturation.
  - Failure changes from chain pullout (t_w < 0.1 M tau) to scission (t_w > 2 M tau). Scission requires chains long enough to entangle, typically N > 2 N_e.
  — [Ge, Pierce, Perahia, Grest & Robbins 2013, PRL 110:098301 (arXiv)](https://arxiv.org/abs/1211.6796)
- MD of healing:
  - Strength "saturates as the bulk entanglement density is recovered across the interface."
  - "A few entanglements across the interface are sufficient to resist interfacial chain pullout."
  - Many new interfacial entanglements lie near chain ends and contribute less to strength.
  - A damaged film with cut chains saturates below bulk strength.
  — [Ge, Robbins, Perahia & Grest 2014 (arXiv 1407.3198)](https://arxiv.org/abs/1407.3198)
- MD tensile fracture: before saturation, the interfacial fracture energy G_I is proportional to the areal density of interfacial entanglements. — [Ge, Grest & Robbins 2014 (arXiv 1410.1917)](https://arxiv.org/abs/1410.1917) [SNIPPET]. Immiscible interfaces are weak because too few entanglements form across them. — [Ge, Grest & Robbins (arXiv 1310.3882)](https://arxiv.org/pdf/1310.3882) [SNIPPET]
- Experiments (neutron reflectivity plus double-cantilever beam) on PS/PpMS and PS/PS interfaces show a direct correlation between interfacial width and fracture toughness. Most of the toughness gain occurs over a narrow range of widths (about 9-12 nm), followed by a plateau, attributed to entanglement formation. The failure mode moves from chain pullout to crazing. — [Schnell, Stamm & Creton 1998, Macromolecules 31:2284 (PDF)](https://ccreton.spip.espci.fr/sites/ccreton.spip.espci.fr/IMG/pdf/1998_schnell_macromolecules.pdf) [SNIPPET-level detail]; [DOI](https://doi.org/10.1021/ma971020x)
- Experimental welds (Jud et al.; Kline and Wool; Schnell et al.) show the same rise-and-saturation shape as the MD strength curve. — [Ge et al. 2013](https://arxiv.org/abs/1211.6796); [Jud, Kausch & Williams 1981, J. Mater. Sci. 16:204 (DOI)](https://doi.org/10.1007/bf00552073)
- FFF reality check:
  - ABS tear energy rose with weld time, with no plateau at short times, but "does not exceed 70 % of the bulk value." Suggested causes are degradation, shear-induced alignment and stress concentrations. — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
  - In the PC model, the weld reaches chi of about 2 R_g at 250 C, yet "the weld region is approximately 50% less entangled than the equilibrium material." Strength is then limited by the weld's entanglement structure, not by interpenetration depth. — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)

### Inferences
- The full-strength criteria are inconsistent by large factors in time:
  - With D_h = (t/t_rep)^(1/4), D_h = 1 at t_rep. In the McIlroy form, chi reaches R_g at t = tau_d/36, where Wool's formula would give only D_h = 36^(-1/4) = 0.41.
  - MD and Schnell's experiments put saturation at an interpenetration of a few entanglement-mesh sizes (about 10 nm), reached even earlier.
  - A practical parametrization for VTP2: t_full = c * tau_rep(T_ref) in equivalent time, with c of about 0.03-1 (default c = 1 is conservative), then D_h = min(1, (t_e/t_full)^(1/4)).
- When the 1/4 law fails or misleads:
  1. Very short times (t < tau_R): segment motion is Rouse-like or Fickian. Lacambra et al. split the calculation into a Rouse regime and a reptation regime.
  2. t > t_rep: saturation.
  3. Chain-end-rich or cut-chain surfaces: faster entanglement formation, but a weaker plateau (Ge 2014).
  4. Polydisperse melts: the long-chain tail sets t_full.
  5. Flow-disentangled or oriented melts (Section 6).
  6. Immiscible or dissimilar pairs.
  7. Semicrystalline or hard-segment arrest (Section 7).
- Strength versus toughness: since G scales as sigma^2, use sigma proportional to D_h for a spring's failure force and G proportional to D_h^2 for an energy-based failure criterion.

### Gaps
- I did not verify the content of Benkoski, Fredrickson & Kramer 2002 ([DOI](https://doi.org/10.1002/polb.10288)) beyond its title. Ge et al. list "Benkoski et al." among reptation-based t^(1/4) arguments.
- The Kim-Wool molecular-weight scalings of individual healing quantities (number of bridges, crossing monomers, etc.) and Wool's full-strength welding time t_inf relative to M_c were not verified in this session.

---

## 5. Non-isothermal healing (Bastien and Gillespie; Yang and Pitchumani): D_h integral, combined degree of bonding, equivalent isothermal weld time with WLF, WLF and Arrhenius parameters, temperature sensitivity

### Takeaway
The standard non-isothermal healing model is D_h(t) = [integral of dt/t_rep(T(t))]^(1/4). It is equivalent to computing an isothermal weld time t_e = integral of dt/a_T(T(t)) at a reference temperature and applying the isothermal law with t_rep(T_ref). Healing is counted only while T > Tg (amorphous). Near printing temperatures the healing rate rises tenfold for about 25-45 K of heating (ABS, PLA, TPU with E_a of about 144 kJ/mol). Near Tg + 30-80 K, about 7-20 K suffices. This steepness makes the arrest sharp and makes the outcome very sensitive to the interface temperature.

### Cited Findings
- Bastien and Gillespie proposed a non-isothermal healing model for the strength and toughness of fusion-bonded amorphous thermoplastics. — [Bastien & Gillespie 1991, Polym. Eng. Sci. 31:1720 (DOI)](https://doi.org/10.1002/pen.760312406)
- Yang and Pitchumani's model "considers a temperature dependent welding time and describes the bond strength as a function of the temperature history ... developed starting from a fundamental formulation of the reptation of polymer chains":
  `D_h(t) = sigma/sigma_inf = [ integral_0^t dt / t_w(T(t)) ]^(1/4)`
  Integration stops when D_h reaches 1, and "for amorphous materials the healing mechanism is active only as long as the material temperature is above its glass transition point." — [Sun et al. 2003, Eq. 2](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf), citing [Yang & Pitchumani 2002, Macromolecules 35:3213 (DOI)](https://doi.org/10.1021/ma010858o)
- Under some non-isothermal conditions, earlier literature models can produce considerable prediction errors. — [Yang & Pitchumani 2003 (DOI)](https://doi.org/10.1002/pc.10027) [SNIPPET]
- ABS P400 welding time used with this model: t_w = C exp(Q_d/(RT)), Q_d = 388.7 kJ/mol, C = 1.080e-47 s (from Rodríguez). The authors warn it "is only valid in a very narrow temperature range." The extrapolated value at 170 C (0.01 s) "is obviously not correct." — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- Equivalent isothermal weld time in material extrusion. Reduced time is t_r = t/a_T, and
  `t_w = integral_0^{t: T = Tg} dt / a_T(T(t))`
  with `log a_T = -C1 (T - T_ref)/(C2 + T - T_ref)`. For Makerbot ABS, C1 = 4.65, C2 = 200.9 C, T_ref = 230 C, fitted to sweeps every 20 C from 130 to 270 C; the fit matches all but the highest temperature (degradation). — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
  - Example: t_w = 0.115 ms (T_ref 230 C), integrated over 1.7 s.
  - Across conditions t_w = 0.1-100 ms.
  - "The weld time is quite sensitive to extrusion temperature": about two decades across the temperature range studied, and much less sensitive to feed rate.
- PLA (amorphous PDLLA, NatureWorks 4060D, Tg = 56 C): TTS valid between 140 and 210 C. WLF C1 = 6.03, C2 = 156.54 K, T_ref = 190 C; Arrhenius E_a = 84.13 kJ/mol "in the Arrhenius domain." Healing uses D_h = (t_h/tau_w)^(1/4), with the interphase thickness integrated non-isothermally as chi(t) = 2 [integral_0^t D_s(T, gamma_dot) dt]^(1/2). "Small changes of printing temperature can result in significant differences in the predicted value of D_h." — [Lacambra-Andreu et al. 2022](https://doi.org/10.1007/s00397-022-01377-6)
- PC (McIlroy and Olmsted model): tau(T) = tau_0 exp[-C1 (T - T0)/(T + C2 - T0)], with C1 = 3, C2 = 160 and T0 = 260 C. The exponential is natural-base, and Table A.1 lists C2 as dimensionless. — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- PC (Bartolai et al.): WLF C1 = 4.29, C2 = 87.7, T_ref = 200 C, "only valid for this particular PC." Eq. 2 writes log(a_T), but the combined Eq. 4 is written with exp(), so the logarithm base is ambiguous. — [Bartolai et al. 2016](https://utw10945.utweb.utexas.edu/sites/default/files/2016/077-Bartolai.pdf)
- TPU flow activation energy:
  - Apparent E_a = 328 kJ/mol from dynamic shear and capillary rheometry, "much larger than expected." It was attributed to thermal degradation (dissociation of urethane linkages) adding to the flow activation energy. The true flow E_a is about 144 kJ/mol; a batch mixer gave 186 kJ/mol. — [Lu, Hernández-Hernández & Macosko 2003, Polymer 44:3309 (DOI)](https://doi.org/10.1016/s0032-3861(03)00223-4) [SNIPPET for numbers]
  - In polyurethane melts, the apparent terminal-flow activation energy was insensitive to the extent of microphase separation; terminal viscosity scaled as about (block length)^4.5; and time-temperature superposition failed at lower temperatures for long block lengths. — [Velankar & Cooper 1998, Macromolecules 31:9181 (DOI)](https://doi.org/10.1021/ma9811472); archived PDFs: [Pitt 21439](https://www.engineering.pitt.edu/ArchivedDocuments/21439/026dc2b298e14651b1a290aebb1c0ef6), [Pitt 21444](https://www.engineering.pitt.edu/ArchivedDocuments/21444/631d5e64443e445a9bf3513447d0a039) [SNIPPET]
- In PP overmolding, the Bastien-Gillespie model predicted bond strength well when the reptation time was evaluated within the first 0.09 s of the interface temperature history. — [Polymers 2020, PP overmolding (PMC7570169)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7570169/) [SNIPPET]

### Inferences
- Equation set for VTP2 (thermorheologically simple melt):
  - Shift factor: `log10 a_T(T) = -C1 (T - T_ref)/(C2 + T - T_ref)` (WLF), or `ln a_T = (E_a/R)(1/T - 1/T_ref)` (Arrhenius).
  - `tau_rep(T) = tau_rep(T_ref) a_T(T)`
  - `t_e(t) = integral_0^t H(T_i - T_stop) dt'/a_T(T_i(t'))`, with H the Heaviside step and T_stop = Tg or an ordering temperature (Section 7)
  - `D_h(t) = min{1, [t_e(t)/t_full]^(1/4)}`, with t_full = c tau_rep(T_ref) and c <= 1 (Section 4)
  - These are identical to the Yang-Pitchumani integral because integral of dt/tau_rep(T) = t_e/tau_rep(T_ref).
- Combined degree of bonding [RECALLED; verify]:
  - Isothermal: `D_b = D_ic * D_h` (Mantell and Springer).
  - Non-isothermal with growing contact (Yang and Pitchumani 2003 convolution): `D_b(t) = D_ic(0) D_h(t; 0) + integral_0^t D_h(t; tau) (dD_ic/dtau) dtau`. Here D_h(t; tau) is the healing accumulated from the moment tau at which that contact increment formed.
  - VTP2 analogue: let the neck width 2x(t) play the role of D_ic. The bond force capacity per unit length is then `f_max(t) ≈ sigma_bulk * integral D_h(t; tau) d[2x(tau)]`. If healing saturates much faster than the neck grows (Section 6), this reduces to `sigma_bulk * D_h * 2x`.
- Temperature sensitivity: kelvin of heating per tenfold faster healing (my calculation from the cited constants; WLF base 10 unless stated):

  | Polymer and source | At printing temperature | Lower temperatures |
  |---|---|---|
  | ABS, Seppala WLF | 43 K at 230 C | 31 K at 200 C; 24 K at 180 C; 16 K at 150 C; 9 K at 120 C |
  | ABS, sintering viscosity exp(-0.056 dT) | 41 K | — |
  | PLA, Lacambra WLF | 41 K at 230 C; 33 K at 210 C; 26 K at 190 C | 17 K at 160 C; 10 K at 130 C |
  | PLA, Arrhenius 84 kJ/mol | 58 K at 230 C | 49 K at 190 C |
  | TPU, E_a = 144 kJ/mol | 34 K at 230 C | 28.5 K at 190 C; 24 K at 150 C |
  | TPU, apparent E_a = 328 kJ/mol | 15 K at 230 C | 12.5 K at 190 C; 10.5 K at 150 C |

  - ABS shift factors relative to 230 C: 6.5 at 200 C, 35 at 180 C, 1.2e3 at 150 C, 4.2e5 at 120 C.
  - For "universal" WLF constants (C1g = 17.44, C2g = 51.6 K [RECALLED]), the step is 7 K at Tg + 30, 11.5 K at Tg + 50, 25.5 K at Tg + 100 and 45 K at Tg + 150.
  - PC: the two published PC fits disagree depending on the logarithm base (e.g. McIlroy's exp-form gives about 108 K per decade at 250 C, versus 47 K if read as base 10). Typical PC behaviour at Tg + 100 K suggests the base-10 reading is more plausible. Treat PC sensitivity as uncertain.
- A WLF fitted to melt data (130-270 C for ABS) still predicts a finite but enormous tau_rep at Tg. With Seppala's constants, a_T(105 C) is about 5e7 relative to 230 C [my calculation, assuming Tg of about 105 C]. In practice healing is negligible within a few tens of kelvin above Tg on 0.01-10 s time scales, so an explicit T_stop cut-off changes little but is numerically convenient.
- Worked example (PLA, my calculation): an interface held for 0.1 s gives D_h = 1 at 190 C (tau_rep = 23 ms), 0.63 at 160 C (tau_rep = 0.62 s) and 0.17 at 130 C (tau_rep = 129 s).

### Gaps
- No WLF constants or reptation-time data for NinjaFlex or any 85A TPU in the melt were found. The TPU E_a values come from a different TPU (Lu et al.), and TTS may fail for TPU at lower temperatures (Velankar and Cooper).
- The Yang-Pitchumani 2002 and 2003 equations (including the convolution) could not be read in full; the convolution form above is recalled.

---

## 6. Link between flow and healing: Doi-Edwards eta_0 = (pi^2/12) G_N0 tau_d. Does a melt fluid enough to flow on time t also heal within about t? Caveats

### Takeaway
Yes, for a thermorheologically simple, well-entangled melt at a single temperature. Viscous (irreversible) flow requires t ≳ tau_d, which is also the full-healing time. Capillary neck growth is far slower than reptation: tau_s/tau_d = (12/pi^2) G_N0 a/Gamma ≈ 2e3-8e4 for a = 0.1-0.5 mm. Any visible neck therefore implies D_h ≈ 1 if neck and interface share the same temperature history. Caveats:
- The deformation must be judged at the interface temperature and must be viscous, not elastic: TPU bends and stretches as a rubber without flowing.
- Polydispersity and the definition of "reptation time" shift numbers by about 4x.
- Nozzle flow disentangles the melt, and cooling can freeze a weld with about 50% fewer entanglements.
- The melt must stay thermorheologically simple, which ABS (no terminal zone) and TPU (hard-segment ordering) violate.

### Cited Findings
- McIlroy and Olmsted use the same pi^2/12 prefactor for the Rouse modes: their background (solvent) viscosity is mu_s = (pi^2/12)(G_e/Z_eq) tau_R,eq (Eq. A.3). — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- PDLLA at 190 C: eta_0 = 2260 Pa s, G_N0 = 0.45 MPa, tau_n = 5.1 ms, tau_w (taken as tau_rep) = 23 ms, Z_e = 14 (M_e = 9200 g/mol), M_w = 133.8 kg/mol for pellets and 92.3 kg/mol after printing (hydrolytic degradation), R_g = 17.6 nm. — [Lacambra-Andreu et al. 2022, Table 1](https://doi.org/10.1007/s00397-022-01377-6)
- For ABS, G' and G'' overlap from 1 to 100 rad/s, "preventing the extraction of a low frequency characteristic time scale." The complex viscosity shows no terminal regime, so a disengagement time could not be extracted. The reported plateau modulus is G_N0 = 3.98 MPa (from the tan delta minimum). — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
- Flow-induced disentanglement (PC):
  - Nozzle Weissenberg numbers are about 13 (fast print, 0.075 m/s) and 2 (slow print, 0.01 m/s). The bottom of the deposit is more stretched and disentangled.
  - Entanglements recover on tau_d,eq once the tube stops retracting. The final weld is about 50% less entangled than equilibrium.
  - "Thicker and more entangled welds can be formed by increasing the print temperature or using a less entangled printing material."
  — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- Entanglement kinetics (PDLLA, convective constraint release model):
  - `nu(0) = 1/(1 + beta_CCR gamma Wi_w)`
  - `nu(t) = 1 - (1 - nu(t - dt)) exp(-dt/tau_w(T(t)))`
  - `tau_w,eq = tau_w nu^1.2` (disentangled chains reptate faster)
  - Inputs: beta_CCR = 0.3, gamma_dot = 600 1/s, Wi_w = 11.49, Wi_R = 0.15 (U_N = 30 mm/s, T = 190 C, 0.4 mm nozzle, 0.2 mm layer).
  - Entanglement recovery is complete about 0.1 s after deposition at 190 C. Below 160 C the long-time entanglement fraction stays below 1 because mobility drops too fast.
  — [Lacambra-Andreu et al. 2022](https://doi.org/10.1007/s00397-022-01377-6)
- PDLLA was thermorheologically simple, which allowed TTS. — [Lacambra-Andreu et al. 2022](https://doi.org/10.1007/s00397-022-01377-6). TTS fails at lower temperatures in polyurethanes with long blocks. — [Velankar & Cooper (Pitt archive)](https://www.engineering.pitt.edu/ArchivedDocuments/21439/026dc2b298e14651b1a290aebb1c0ef6) [SNIPPET]
- A TPU melt at 190 C (grade not stated) showed a G'/G'' crossover near 100 rad/s and a viscosity-weighted mean relaxation time of about 1.48 s. A shoulder in its spectrum indicates at least two relaxation processes. — [arXiv 2510.09453](https://arxiv.org/abs/2510.09453) [SNIPPET for numbers]

### Inferences
- Derivation [RECALLED; textbook Doi-Edwards]. The reptation relaxation modulus is `G(t) = G_N0 * sum over odd p of (8/(pi^2 p^2)) exp(-p^2 t/tau_d)`, so
  `eta_0 = integral_0^inf G dt = G_N0 tau_d (8/pi^2) * sum over odd p of p^(-4) = G_N0 tau_d (8/pi^2)(pi^4/96) = (pi^2/12) G_N0 tau_d ≈ 0.82 G_N0 tau_d`
- Check against PLA (my calculation): (12/pi^2) eta_0/G_N0 = 6.1 ms, compared with tau_n = 5.1 ms (about eta_0/G_N0) and the reported tau_w = 23 ms. Different "reptation time" definitions (crossover 1/omega_c, eta_0/G_N0, eta_0 J_e0, Doi-Edwards tau_d) differ by about 4x for a polydisperse commercial melt. Use one definition consistently and calibrate c in t_full = c tau_rep.
- Capillary flow versus healing at the same temperature: tau_s = eta_0 a/Gamma = (pi^2/12) tau_d (G_N0 a/Gamma), so `tau_s/tau_d = 0.82 G_N0 a/Gamma`. With Gamma = 0.03 N/m and a = 0.1-0.5 mm (my calculation):
  - PLA (0.45 MPa): 1.8e3-9.1e3
  - PC (2.6 MPa): 1.1e4-5.3e4
  - ABS (Seppala's 3.98 MPa): 1.6e4-8.1e4
- D_h in terms of neck progress, for the same T history and with tau_rep = tau_d: `D_h ≈ [t* (pi^2/12) G_N0 a0/Gamma]^(1/4)`, where t* is the sintering reduced time from Section 3. A barely visible neck (y = 0.1 on cylinders, t* = 0.003) gives (my calculation):
  - D_h ≥ 1.39 for PLA with a = 0.1 mm (G_N0 a0/Gamma = 1500), so healing is saturated.
  - D_h of about 0.95 even for an assumed G_N0 as low as 0.1 MPa.
  - D_h of about 0.67-1 after dividing by the 4^(1/4) polydispersity factor.
  So "it has visibly sintered" implies "it has healed", provided the neck and the interface see the same temperature.
- Caveats that break the equivalence in VTP2:
  1. Location and temperature: thread deformation in coiling (bending, stretching, buckling) occurs in the hot strand interior, whereas healing depends on the interface temperature, which on an older strand can be far lower (Section 9).
  2. Elastic versus viscous deformation: if tau_d(T) > t, deformation is rubbery and recoverable, not flow. TPU is an elastomer even when solid, so large deformation does not prove mobility.
  3. Chain ends and molecular weight: extruded surfaces may be enriched in chain ends (faster early healing, weaker plateau per Ge 2014), and the high-M tail heals last.
  4. Flow-induced disentanglement: the extruded melt reptates faster (tau_w,eq = tau_w nu^1.2), but if cooling freezes the weld before re-entanglement, strength is capped (about 50% entanglement deficit in McIlroy's PC case).
  5. Thermorheological complexity: ABS has no terminal zone, and TPU hard segments order below some temperature. The viscosity that governs thread flow may then not track the mobility that governs interdiffusion.

### Gaps
- McIlroy and Olmsted's welding work deals with nozzle shear. No study was found of disentanglement by the extensional flow of a freely falling, coiling thread. Fall Weissenberg numbers for VTP2 would have to be estimated from the thread stretch rate and tau_rep(T).

---

## 7. Arrest: vitrification, crystallization (simultaneous healing and crystallization, co-crystallization), TPU hard-segment ordering; quantitative criteria and welding windows

### Takeaway
- Amorphous polymers: healing is counted only while T_i > Tg. A WLF fitted to the melt already makes mobility collapse within a few tens of kelvin above Tg. For ABS P400 the neck-growth cut-off is higher, at about 200 C.
- Semicrystalline polymers: interdiffusion runs concurrently with crystallization until the interface reaches maximum crystallinity. The crystallization time scale sets the final interpenetration depth, and coupled reptation and crystallization-kinetics models exist.
- TPU: the arrest is set not by the soft-segment Tg (about -40 to -25 C) but by hard-segment ordering or crystallization on cooling. That depends on hard-segment content and cooling rate, was not found quantified for NinjaFlex, and also makes TPU rheology thermorheologically complex.

### Cited Findings
- Amorphous: "for amorphous materials the healing mechanism is active only as long as the material temperature is above its glass transition point." — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf). The NIST weld time is integrated until the weld temperature reaches Tg. — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/). The PC welding window ends at t_g^W of about 1 s, when the interface reaches Tg = 140 C. — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- ABS P400 critical sintering temperature: 200 C (neck growth negligible below). — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf). Bonds form "when the interface temperature is above the critical sintering temperature." — [Kapusuzoglu et al. 2026](https://arxiv.org/abs/2608.18431)
- Semicrystalline welding model (Kumar group, Macromolecules 2022): heat transport, mass transport and crystallization are coupled and "happen simultaneously until the maximum crystallinity." For PEEK the final interpenetration thickness is primarily controlled by the crystallization time scale; the lower the bulk temperature, the thinner the interface. — [APS March Meeting 2022 abstract B16.10](https://meetings-archive.aps.org/mar/2022/b16/10) [SNIPPET]
- Fusion bonding of semicrystalline composites in extrusion-deposition AM uses a phenomenological model. Interdiffusion follows reptation theory, while crystallinity evolves through phenomenological crystallization kinetics and crystal-melting dynamics; G_IC is measured by double-cantilever beam. — [OSTI 2424798 (DOE PAGES)](https://www.osti.gov/pages/biblio/2424798-interlayer-fusion-bonding-semi-crystalline-polymer-composites-extrusion-deposition-additive-manufacturing)
- In sintered porous semicrystalline polymers, crystallization strongly affects interdiffusion at temperatures below and close to the melting point, and the competition between the two sets the interfacial width. — [record: "Interdiffusion versus crystallization at semicrystalline interfaces of sintered porous materials"](https://bvbvf1.bib-bvb.de/vufind/PrimoRecord/cdi_proquest_journals_2155851082) [SNIPPET]
- MD of polyethylene welds: crystallization of partially interdiffused films strongly amplifies residual melt orientational anomalies, giving higher crystallinity near the weld line. — [Valsecchi et al., PRL](https://journals.aps.org/prl/abstract/10.1103/dbck-v8nm) [SNIPPET]
- For FDM polyamides, weld strength between layers varies markedly even when crystallinity is largely insensitive to printing variables. — [Polymers 2020, FDM of polyamides (PMC7764950)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7764950/) [SNIPPET]
- In composite welding, "adhesion could still develop between the molten state and the glass transition temperature or crystallization." The joint cooled at about 12 C/s. — [Avenet et al., ESAFORM 2021](https://popups.uliege.be/esaform21/pdf.php?id=409)
- TPU hard-segment ordering and rheology:
  - For TPUs with 29-80 wt% hard segment, cooling from the melt first gives a low-temperature exotherm linked to a metastable crystal form. Which polymorph forms depends on cooling rate and hard-segment content. — [Baouch et al., Macromolecules 2025 (PDF)](https://unige.iris.cineca.it/retrieve/871b908c-5d00-4d86-a024-ebaa42a85613/Baouch_TPU_self-nucleation_Macromolecules_2025.pdf) [SNIPPET]
  - In a high-hard-segment TPU, fast cooling suppresses hard-segment crystallization and produces crystallization-induced phase separation instead. — [KU Leuven repository, Polymer 2015 study](https://lirias.kuleuven.be/retrieve/345784) [SNIPPET]
  - Only TPUs with about 35 wt% hard segment or more showed sharp crystalline diffraction peaks after thermal treatment. — [UAB repository, Macromol. Chem. Phys. 2019](https://ddd.uab.cat/pub/artpub/2019/204276/macchephy_a2019v220n11a1900074postp.pdf) [SNIPPET]
  - TTS fails at lower temperatures in polyurethanes with long blocks. — [Velankar & Cooper (Pitt archive)](https://www.engineering.pitt.edu/ArchivedDocuments/21439/026dc2b298e14651b1a290aebb1c0ef6) [SNIPPET]
  - The rheology of TPUs depends on thermal history. — [Yoon & Han 2000, Macromolecules 33:2171 (DOI)](https://doi.org/10.1021/ma991741r) (title-level only)
  - Above about 200 C, TPU flow measurements are inflated by urethane-linkage dissociation, which counts as degradation. — [Lu et al. 2003 (DOI)](https://doi.org/10.1016/s0032-3861(03)00223-4) [SNIPPET]
- The semi-crystalline 95A TPU (NinjaTek Cheetah) DSC table lists -38 and -24 C (Tg-region values) and 217-223 C values, but the extracted table lacks headers. — [Frontiers 2019](https://frontiersin.org/article/10.3389/fmech.2019.00037/full)

### Inferences
- Arrest modelling options, from simplest to most physical:
  1. Hard cut-off: integrate healing and neck growth only while T_i > T_stop. T_stop is Tg for amorphous polymers, or a measured "welding temperature" analogous to ABS's 200 C critical sintering temperature.
  2. Let WLF steepness arrest healing naturally; it needs no cut-off but needs good low-temperature shift data.
  3. Semicrystalline or TPU: scale the mobility by the untransformed fraction. For example, use `d t_e/dt = (1 - X(t)/X_inf)^n / a_T(T)`, with X(t) from non-isothermal crystallization kinetics (Nakamura or Avrami type) at the actual cooling rate. This is my proposal, in the spirit of the coupled reptation-crystallization models above, and is not taken from a specific paper.
- For TPU (NinjaFlex 85A):
  - The relevant T_stop is the onset of hard-segment ordering or crystallization on cooling at VTP2 cooling rates (likely tens to hundreds of K/s). It is probably well below the roughly 216-220 C melting range seen in TPU DSC data, because ordering on fast cooling is kinetically delayed and partly suppressed.
  - This implies the TPU welding window could extend below the DSC crystallization peak measured at 10 K/min. It also means melt-fitted shift factors could underestimate the slowdown once ordering starts.
  - An 85A grade likely has relatively low hard-segment content, so its ordering may be weaker or slower than in high-hard-segment TPUs (inference from the trend that sharp crystalline peaks appear only at about 35 wt% hard segment or more).
- "Welding window" for VTP2: interface temperatures between T_stop and a degradation ceiling. For TPU, Lu et al. show measurable urethane dissociation in the melt at processing temperatures, so prolonged dwell at 230 C or above degrades molecular weight.

### Gaps
- No NinjaFlex-specific DSC (cooling-rate dependent), hard-segment content or ordering kinetics were found. No quantitative TPU welding-temperature criterion was found.
- No quantitative co-crystallization criterion (for example interpenetration depth relative to lamellar thickness) was retrieved.

---

## 8. Typical reptation or terminal relaxation times at printing temperatures (ABS, PLA, PC, TPU) compared with interface times of 0.01-10 s

### Takeaway
At printing temperatures, terminal or reptation times are milliseconds to a few tens of milliseconds for PLA and PC, unextractable for ABS (no terminal zone), and possibly around 0.1-1.5 s for a TPU at 190 C (one unidentified grade). They are therefore short compared with the 0.01-10 s interface time at the printing temperature. However, they grow 10x for every 10-45 K of cooling, reaching seconds to minutes within roughly 50-80 K. Whether a VTP2 weld heals is decided by the interface temperature in the first tenths of a second.

### Cited Findings
- PLA (PDLLA 4060D) at 190 C: tau_w (taken as tau_rep) = 23 ms; tau_n = 5.1 ms; eta_0 = 2260 Pa s; G_N0 = 0.45 MPa; WLF C1 = 6.03, C2 = 156.54 K. — [Lacambra-Andreu et al. 2022](https://doi.org/10.1007/s00397-022-01377-6)
- PC (M_w = 60 kDa, M_e = 1.6 kDa, Z_eq = 37, G_e = 2.6 MPa, tau_e0 = 3.3e-7 s at 260 C): tau_d,eq = 0.033 s and tau_R,eq = 0.00057 s at 250 C. — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- PC (another grade): the low-frequency G'/G'' crossover at 200 C is 10 rad/s, so tau_rep = 0.1 s at 200 C. — [Bartolai et al. 2016](https://utw10945.utweb.utexas.edu/sites/default/files/2016/077-Bartolai.pdf)
- ABS: no terminal regime in SAOS, so tau_rep could not be extracted. — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/). The Arrhenius "welding time" used for ABS P400 (Q_d = 388.7 kJ/mol) is valid only over a narrow range. — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- TPU (unnamed grade) at 190 C: crossover near 100 rad/s (1/omega_c of about 0.01 s) and a viscosity-weighted relaxation time of about 1.48 s, with at least two relaxation processes. — [arXiv 2510.09453](https://arxiv.org/abs/2510.09453) [SNIPPET for numbers]

### Inferences
- Reptation time versus temperature from the cited shift factors (my calculation):

  | Polymer and source | Reptation or terminal time |
  |---|---|
  | PLA, WLF from 23 ms at 190 C | 1.4 ms at 230 C; 4.8 ms at 210 C; 0.62 s at 160 C; 129 s at 130 C; about 3e6 s at 100 C |
  | PC, McIlroy (exp form) | 0.16 s at 200 C; 0.54 s at 180 C |
  | PC, McIlroy (if base 10) | 1.3 s at 200 C; 21 s at 180 C |
  | PC, Bartolai | 0.93 s (exp form) or 17 s (base 10) at 170 C; 21 ms (exp form) or 2.8 ms (base 10) at 250 C |
  | TPU, E_a = 144 kJ/mol | 230 to 190 C slows dynamics by 20x; 230 to 150 C by 670x |
  | TPU, E_a = 328 kJ/mol | 230 to 190 C slows by 870x; 230 to 150 C by 2.7e6x |

- Implication for VTP2 TPU, with tau_rep(230 C) of about 1-75 ms (an assumed range: the 1.48 s and 0.01 s TPU numbers at 190 C shifted by 20x with E_a = 144 kJ/mol):
  - At an interface temperature of 190 C, full healing (D_h = 1 with c = 1) takes about 0.02-1.5 s.
  - At 150 C it takes about 0.7-50 s, if no hard-segment ordering intervenes.
  - The VTP2 interface times (0.01-10 s) straddle these values. The old-strand temperature therefore decides between "fully healed" and "partially healed", rather than being irrelevant.
- The weld equivalent times in FFF ABS (0.1-100 ms at 230 C) are of the same order as these reptation times. That explains why FFF welds are often only partially healed, and why print temperature matters more than speed.

### Gaps
- A search summary mentioned an ABS/HIPS study concluding that "interfacial bond strength of ABS parts was governed by limited interlayer diffusion due to the long relaxation time of ABS". I could not identify which paper said this, so it is unverified.
- No measured reptation or terminal times for NinjaFlex (or any 85A TPU) at 200-235 C were found. A SAOS frequency sweep with TTS (for example 160-240 C under nitrogen, checking TTS validity and degradation) is needed to set tau_rep(T) and a_T(T) for the simulator.

---

## 9. Main question: how does bond strength depend on both strand temperatures, and is "hot enough to meaningfully deform implies attached" justified? (Equation pipeline T_i(t) to D_b and strength)

### Takeaway
- Bond strength depends on both strands through the interface temperature. For two strands of the same material in good contact, the initial contact temperature is the mean of the two surface temperatures. Healing then accumulates through the equivalent-time integral, with a very steep temperature dependence.
- The heuristic "hot enough to meaningfully deform implies attached" is justified at the interface:
  - If the interface region is hot enough for capillary viscous flow (visible neck growth) for the time it is in contact, reptation healing there is essentially complete. Capillary flow is 10^3-10^5 times slower than reptation at the same temperature.
- The heuristic is not justified when:
  - only the new strand is hot (hot strand on an old strand much colder than its welding temperature);
  - the "deformation" is rubbery bending or stretching of TPU rather than flow;
  - one expects bulk strength: practical FFF welds reach about 50-70% of bulk, and a small capillary neck means a small load-bearing area even when fully healed.

### Cited Findings
- Contact temperature of two semi-infinite bodies in perfect contact: T_m = (e1 T1 + e2 T2)/(e1 + e2), with thermal effusivity e = sqrt(lambda rho c_p). It holds for all times for semi-infinite bodies, and only as a first guess of the initial contact temperature for finite bodies. Assumptions: 1D conduction, perfect contact, smooth interface. — [Wikipedia, Thermal effusivity](https://en.wikipedia.org/wiki/Thermal_effusivity)
- In the FFF weld model, the initial condition is a step: new layer at the nozzle temperature T_N, previous layer at T_a. The weld site in the previous layer "instantly heats up," and the site on the new layer "instantly cools by the same degree." This is the equal-effusivity mean-temperature result. PC thermal diffusivity is alpha_0 = 0.16 mm^2/s. — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- Higher extrusion temperature shifts all weld temperature profiles upward and extends the time above Tg. The equivalent weld time changes by about two decades across the extrusion temperatures studied but is much less sensitive to feed rate. A second sublayer that never exceeded Tg did not weld. — [Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)
- ABS FDM parts whose substrate stayed hotter longer were stronger. Individually built specimens reached 2810 kPa flexural strength versus 2277 kPa for specimens cut from longer parts. Bottom layers (longer above Tg) reached 2277 kPa versus 2153 kPa for top layers. Necks were larger in bottom layers (0.310 versus 0.187). — [Sun et al. 2003](https://utw10945.utweb.utexas.edu/Manuscripts/2003/2003-29-Bellehumeur.pdf)
- "Practically, thicker and more entangled welds can be formed by increasing the print temperature." — [McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)
- Practical FFF weld strength stays below bulk: no more than 70% of bulk tear energy for ABS ([Seppala et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5684701/)), and about 50% entanglement deficit in modelled PC welds ([McIlroy & Olmsted 2017](https://arxiv.org/abs/1703.09295)).
- TPU bonds to other filaments without applied pressure. TPU-ABS lap shear reached 4.7 MPa and TPU-ASA 6.4 MPa, versus 14.9 MPa for ABS-ABS and 16.1 MPa for ASA-ASA; TPU disbonded at the upper interface. — [Frontiers 2019](https://frontiersin.org/article/10.3389/fmech.2019.00037/full)

### Inferences
- Recommended equation pipeline for VTP2 (per weld; symbols as above):
  1. Interface temperature. At first contact, `T_i(0) = (e_new T_new + e_old T_old)/(e_new + e_old)`, which is `(T_new + T_old)/2` for the same material. This semi-infinite estimate holds while the thermal penetration depth sqrt(alpha t) is smaller than the strand radius. With alpha of about 0.16 mm^2/s, a^2/alpha ≈ 0.06 s (a = 0.1 mm), 0.4 s (0.25 mm) and 1.6 s (0.5 mm) (my calculation). After that, use the simulator's two skin temperatures and take T_i(t) ≈ their effusivity-weighted mean, or better, resolve the contact conduction.
  2. Mobility shift: a_T(T_i) by WLF or Arrhenius fitted to NinjaFlex SAOS data. Until measured, E_a of about 144 kJ/mol (Lu et al.) gives 10x per about 30 K near 200-230 C, and 328 kJ/mol is the "apparent with degradation" upper bound.
  3. Arrest: H(T_i - T_stop), with T_stop = Tg for amorphous polymers or the hard-segment ordering onset for TPU at the actual cooling rate (to be measured).
  4. Neck growth: the Gurrala-Regalla cylinder equation with eta(T_i) = eta_ref a_T(T_i), Gamma(T_i), and the contact load added if needed. This gives the contact half-width x(t) and the area per unit length 2x.
  5. Healing: `t_e = integral H(T_i - T_stop) dt/a_T(T_i)` and `D_h = min{1, (t_e/(c tau_rep,ref))^(1/4)}`, with c between about 0.03 and 1 (Section 4).
  6. Optional entanglement cap: `nu(t) = 1 - (1 - nu_0) exp(-t_e/tau_rep,ref)`, with nu_0 of about 0.5-1 depending on extrusion and stretching history. Use a strength cap factor phi = nu, or a fixed 0.5-0.7 from FFF data.
  7. Weld spring:
     - force capacity per unit length `f_max ≈ phi * sigma_bulk * D_h * 2x`
     - stiffness proportional to contact width
     - fracture-energy criterion `G_c ≈ phi^2 G_bulk D_h^2` if energy-based
     - for time-varying necks, use the convolution form of Section 5
- Is the heuristic justified? At the same temperature, `D_h ≈ [t* (pi^2/12) G_N0 a/Gamma]^(1/4)` (Section 6) is about 1 as soon as the capillary neck is visible (y of about 0.1 or more). So "the interface region has flowed" implies "attached". The current simulator rule (both skins above a welding temperature, then grow the Pokluda neck) is close to a sufficient condition for full healing of the contact area, with these refinements:
  - (a) The rule should be expressed through T_i. "Both skins above T_weld" implies T_i > T_weld, but it misses hot-on-cooler pairs where T_i > T_weld even though the old skin is below T_weld. For equal materials, a new strand 20 K hotter compensates an old strand 20 K colder at first contact.
  - (b) Neck viscosity should be evaluated at T_i, not at the hotter strand's temperature.
  - (c) Near the threshold, partial healing matters: within the last 10-30 K above T_stop, tau_rep rises from milliseconds to seconds or minutes. A smooth D_h(t_e) is more faithful than a binary weld switch, especially for strands landing on coils laid seconds earlier.
  - (d) Absolute bond strength is limited mainly by the small capillary neck (y of about 0.05-0.3 under near-zero load) and by the FFF-observed 50-70% cap. It is not limited by D_h once the interface has been hot.
- For TPU specifically:
  - (i) Elastic (rubbery) deformation of a partly ordered thread does not demonstrate interfacial mobility.
  - (ii) The effective T_stop is set by hard-segment ordering kinetics and is unknown for NinjaFlex.
  - (iii) Degradation at 230 C and above for long dwell times can lower M and speed healing while reducing bulk strength.

### Gaps
- No experiment was found that measures weld strength as a function of independently controlled old-strand and new-strand temperatures for TPU, or for free threads under capillary-only contact. The MD study of films "prepared at different temperatures" (PMC12461930) is the closest lead but could not be read.
- NinjaFlex parameters needed for the pipeline, none of which were found:
  - tau_rep(T_ref), a_T(T) and the TTS validity range;
  - G_N0;
  - melt Gamma(T);
  - hard-segment ordering onset versus cooling rate (fast-scan DSC);
  - bulk tensile strength and fracture energy for calibrating sigma_bulk, G_bulk and phi.
  A minimal calibration experiment: weld pairs of strands at controlled temperatures (T_new, T_old) and contact times, then peel or tensile-test them, to fit c, T_stop and phi.
