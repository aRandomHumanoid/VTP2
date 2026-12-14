# Coiling videos and quantitative coiling data for checking the VTP simulator

Scope: (1) videos and other media of viscous thread printing (VTP) and of printing by liquid rope coiling, with download links; (2) quantitative data from the fluid-mechanical sewing machine (FMSM) and liquid rope coiling literature that can be scaled onto our printing case. Our case: H = 1.5-4.5 mm, thread diameter d ~ 0.5 mm, eta ~ 1e3-1e4 Pa s, extrusion speed ~ 30 mm/s.

Compiled 2026-12-14.

Source-access tags (same convention as the other research_notes):
- "[full text]": I read the full text (arXiv PDF, OA PDF or full HTML).
- "[figure]": I read a value off a rendered figure. Expect about +-10 % reading error.
- "[abstract]": I saw only the abstract or bibliographic record.
- "[summary]": the value came from a fetch-tool summary of a page I could not download directly. Less certain.
- "[DERIVED]": my own calculation, not a sourced number.

Link checking: every URL below was requested with curl on 2026-12-14. "200" means it resolved. For YouTube both the watch page and the oEmbed endpoint were checked. Lengths and dates come from the YouTube page metadata.

Publisher pages from APS (journals.aps.org), RSC (pubs.rsc.org), Wiley, Cambridge Core and ScienceDirect return 401/403 bot-checks to scripts. On those sites I could confirm that a supplement exists (it is cited in the paper text) but could not list the supplementary file names. They should open in a normal browser.

Notation used throughout:
- V = speed of the belt or nozzle relative to the substrate. In VTP papers this is F, the print-head speed.
- U_c = speed at which the thread arrives at the substrate. In VTP papers C is the extrusion (exit) speed.
- V* = F/C (VTP notation). In the FMSM it is V/U_c.
- R_c, Omega_c = radius and angular frequency of steady coiling on a stationary surface. Kinematics give U_c = R_c * Omega_c.
- H* = H/D_t, with D_t = alpha * D_n the die-swelled thread diameter.
- nu = kinematic viscosity, Q = volumetric flow rate.
- Hhat = H (g/nu^2)^(1/3), the gravity-viscous dimensionless height used in the FMSM papers.

---

## Section 1. Media

### 1A. VTP and printing by coiling (directly relevant to our process)

**M1. InFoam: "Additive Manufacturing of Soft Robotic Actuators with Liquid Rope Coiling (InFoam)", Soft Robotics Lab, University of Twente**
- Watch: https://www.youtube.com/watch?v=1g7hZ9xQxSw (200/200). Length 1:29. Published 2024-08-01.
- Direct file: YouTube only, so it needs a downloader such as yt-dlp. The paper's own ESI has Movies 1-4, with Movie 1 showing InFoam printing. The ESI is on the RSC landing page https://pubs.rsc.org/en/content/articlelanding/2022/sm/d2sm00524g, which is Cloudflare-blocked to scripts, so I could not get the file names.
- What it shows: the thumbnail is four synchronized panels at nozzle heights H = 15, 10, 5 and 2.5 mm. Each shows a printed line of translated coils, with the nozzle tip in view. [figure]
- Material and conditions (from the paper):
  - Material: SEBS thermoplastic elastomer (Kraton G1657, Shore 47A, 900 kg/m3) at 230 C.
  - Nozzle d = 0.4 mm, screw extruder on a modified Creality Ender 5 Plus.
  - Shear-thinning exponent n - 1 = -0.09.
  - H swept over 1-20 mm.
  - Print speed: the extrusion-to-travel ratio is set by an "extrusion multiplier". The paper's Fig. 4 example uses a printhead speed of 300 mm/min. [full text]
- Scale reference: the nozzle (0.4 mm orifice) and the H labels are in frame. No ruler shows in the thumbnail.
- Paper:
  - Willemstein, van der Kooij & Sadeghi, "3D printing of soft fluidic actuators with graded porosity", Soft Matter 18, 7269-7279 (2022), doi:10.1039/D2SM00524G, CC BY 3.0.
  - OA PDF (200): https://ris.utwente.nl/ws/files/287323945/d2sm00524g.pdf
  - arXiv (200): https://arxiv.org/abs/2204.12357
- Why it matters: this is the closest published match to our case. It shows a molten thermoplastic elastomer from a 0.4 mm nozzle at H = 2.5-15 mm, and the paper gives a fitted R_c(H) line (see Q6).

**M2. Lipton lab (Transformative Robotics Lab, Northeastern): "Transformative Robotics Lab VTP Fingers Robosoft 2025"**
- Watch: https://www.youtube.com/watch?v=HhqxFsurxes (200/200). Length 2:02. Published 2025-06-27.
- What it shows: viscous-thread-printed TPU soft robotic fingers and a hand. The thumbnail shows a printed VTP foam hand next to a human hand, which gives a rough size scale. Whether it contains printing footage is not stated. No process conditions are given.
- Use: qualitative look at finished VTP TPU foam texture.

**M3. Northeastern CRI: "Custom 3D Printed Orthotics: The Future of Personalized Mobility"**
- Watch: https://www.youtube.com/watch?v=XDXX2kzpR5o (200/200). Length 3:44. Published 2026-02-23.
- What it shows: J. Miske and B. Emery (Lipton lab) on viscous-thread-printed TPU orthotics (InLoop Orthotics). It is a promotional interview. It may include printer footage, but gives no conditions.

**M4. InLoop Foam pitch: "260729 A Method for Producing Custom, Gradient Microstructure Polymer, Metal, and Ceramic Foam"**
- Watch: https://www.youtube.com/watch?v=KB1ZSas3Z0c (watch page 200; embedding disabled). Length 50:55. Published 2026-08-17.
- What it shows: a pitch session on metal VTP (metal-polymer composite filaments on a COTS FDM printer, then sintered). Low value for us.

**M5. Lipton & Lipson 2016, Sci. Rep. 6, 29996, "3D Printing Variable Stiffness Foams Using Viscous Thread Instability"**
- Article (200): https://www.nature.com/articles/srep29996 ; full text also in PMC (PMC4977543) and DSpace@MIT (https://dspace.mit.edu/handle/1721.1/107665).
- Supplementary movies: **none**. The nature.com article HTML has no Supplementary Information section and no static-content.springer.com ESM links. The text says that "more interesting combinations are listed in the appendix", but no ESM is attached. Guessed ESM URLs (41598_2016_BFsrep29996_MOESM{1-5}_ESM.*) all return S3 AccessDenied.
- Process data (Table 2 of the paper, robocasting, Dow Corning 732 silicone, Fab@Home Model 3 and Seraph Scientist, 22-gauge tapered tip of 0.4064 mm, 70 psi): [full text]

  | pattern | path width (mm) | path speed (mm/s) | offset height H (mm) | strand diameter (mm) | layer ("path") height (mm) | density (kg/m3) | pore size (um) |
  |---|---|---|---|---|---|---|---|
  | 29 | 1.0 | 10 | 3 | 0.40 | 0.85 | 900 | 100-200 |
  | 39 | 0.9 | 20 | 3 | 0.40 | 0.80 | 700 | 300-600 |
  | 60 | 0.5 | 20 | 5 | 0.35 | 1.30 | 500 | 500-1800 |

  - H/d is about 7.5-14. Bulk silicone is 1040 kg/m3.
  - Effective compression modulus is 0.38, 0.077 and 0.0092 MPa for patterns 29, 39 and 60, against 0.608 MPa for bulk.
  - The extrusion speed is not given, so V* cannot be computed.
- The older Cornell paper (Lipton, Boban, Hiller & Lipson, SFF 2010, "Freeform fabrication of stochastic and ordered cellular structures", https://utw10945.utweb.utexas.edu/Manuscripts/2010/2010-63-Lipton.pdf, 200) has photos only and no numbers. [full text]

**M6. 3D food printing by liquid rope coiling (Ghorbani et al. 2025), DIRECT .mp4 FILES**
- Paper:
  - Ghorbani, Giancoli, Ghoreishy, Noort et al., "A novel 3D food printing technique: achieving tunable porosity and fracture properties via liquid rope coiling", Innovative Food Sci. & Emerging Tech. (2025) 104022, doi:10.1016/j.ifset.2025.104022.
  - arXiv (200): https://arxiv.org/abs/2409.01487
- Direct downloads (all 200, video/mp4, checked with HEAD and by downloading; durations from the mp4 header):
  - https://ars.els-cdn.com/content/image/1-s2.0-S1466856425001067-mmc1.mp4 : 35.0 s, 1867x720, 8.1 MB
  - https://ars.els-cdn.com/content/image/1-s2.0-S1466856425001067-mmc2.mp4 : 46.4 s, 1867x720, 11.1 MB
  - https://ars.els-cdn.com/content/image/1-s2.0-S1466856425001067-mmc3.mp4 : 26.8 s, 1867x720, 6.2 MB
  - https://ars.els-cdn.com/content/image/1-s2.0-S1466856425001067-mmc4.mp4 : 26.4 s, 1867x720, 5.9 MB
- What they show: the paper says "supplementary videos 1 and 2 exemplify the process of coiling of cookie and pea samples". mmc3 and mmc4 are not described in the arXiv text. They are probably the cutting/compression tests, but I did not verify this because I could not view the frames.
- Conditions:
  - Syringe extruder (TNO "SUPREME" printer); nozzle d = 1.5 mm (also 1.0 mm).
  - H = 0.5-10 cm; Q = 9.79 mm3/s for the height series; Q from 1.96 to about 147 mm3/s for the flow series at H = 4 cm.
  - Head speed 300 mm/min for the line prints. Circular paths of 6 cm diameter.
  - Inks are yield-stress pastes (pea, carrot, cookie dough), not Newtonian.
  - Filmed with a 30 fps, 1080p phone camera. [full text]
- Scale reference: the printed circle is 6 cm across and the paper's figures carry a 1 cm bar. Whether the videos show a scale is unverified.

**M7. "The Molten Glass Sewing Machine" (APS Gallery of Fluid Motion 2015, V0062)**
- Watch: https://www.youtube.com/watch?v=d1SB3F3EFrY (200/200). Length 3:00. American Physical Society channel, 2015-11-24.
- Gallery page (200): https://gfm.aps.org/meetings/dfd-2015/55f71a2069702d060d4f0500 (DOI 10.1103/APS.DFD.2015.GFM.V0062).
- What it shows: molten glass coiling into loops, alternating loops and meanders from a moving nozzle.
- Conditions (Brun et al., "The molten glass sewing machine", Phil. Trans. R. Soc. A 375, 20160156, 2017, PMC5379039): [summary]
  - Soda-lime glass, crucible at 1050 C, nozzle kiln at 1010 C.
  - Nozzle radius a0 = 5 mm, H ~ 100 mm.
  - U_c ~ 26 mm/s, R_c = 6.8 mm, coiling period 1.62 s. These are consistent with U_c = R_c Omega_c.
  - Nozzle speed V_n = 6-9 mm/s.
  - The paper's figures carry 5 mm scale bars. The paper has no separate supplementary movie.
- Note: glass at these temperatures has a viscosity of order 1e3-1e4 Pa s, similar to our TPU melt, but this case is gravity-stretched (H/a0 ~ 20).

### 1B. Fluid-mechanical sewing machine and liquid rope coiling (material-independent references)

**M8. Stephen Morris, "Viscous thread falling on a moving belt: the fluid mechanical sewing machine"**
- Watch: https://www.youtube.com/watch?v=CMYISqxS3K4 (200/200). Length 1:24. Published 2009-05-19.
- What it shows: a very viscous syrup on a moving belt. As the belt is slowed, the thread goes from a straight catenary to meandering and then to further states.
- Apparatus: the Toronto rig of Morris et al. 2008, with a 16 mm wide toothed timing belt. The belt width and tooth pitch give an implicit scale. The exact fluid for this clip (syrup, not the silicone oil of the 2008 paper) is not stated.

**M9. Stephen Morris / Alex Cabaj, "A selection of states of motion in a fluid mechanical sewing machine"**
- Watch: https://www.youtube.com/watch?v=MFcR8611WTc (200/200). Length 4:51. Published 2017-09-05.
- Conditions (Cabaj MSc thesis, U. Toronto 2017, https://www.physics.utoronto.ca/~nonlin/preprints/ACabaj_MSc_2017.pdf, 200): [full text]
  - Silicone oil, 30,000 cSt (nu = 0.030 m2/s, rho = 971 kg/m3).
  - Nozzle d = 8.00 mm; Q = 1.635 mL/min (0.0270 g/s).
  - Belt 16.0 mm wide; H up to about 10 cm.
- What it shows: labelled states (coiling, meanders, alternating loops, side kicks, double meanders and others), viewed obliquely on the yellow toothed belt. The belt (16 mm) gives the scale. The thesis used a 1 mm grid calibration block.

**M10. APS GFM 2016 V0109, "Steady and transient liquid coiling with high-speed video and digital image processing" (Mier, Bhakta, Castano, Garcia & Hargather, New Mexico Tech)**
- Watch: https://www.youtube.com/watch?v=NVfVT7EYnB0 (200/200). Length 2:25.
- Gallery page (200): https://gfm.aps.org/meetings/dfd-2016/57db2886b8ac311791000b09
- What it shows: honey and silicone oils, Q = 0.2-1.0 mL/s, from an orifice of about 1 mm at various heights. It covers inertial and gravitational coiling, which is not our regime. CC BY-NC 4.0.

**M11. Habibi, Rahmani, Bonn & Ribe 2010, PRL 104, 074301, "Buckling of liquid columns": supplementary movie**
- Supplement: http://link.aps.org/supplemental/10.1103/PhysRevLett.104.074301 (redirects with 200 to the APS abstract page, #supplemental). The file itself needs a browser, because APS returns 401 to scripts.
- What it shows: one continuous sequence of folding with rotation, then coiling, then stagnation flow, at fixed height.
- Conditions: silicone oil 946 cS, Q = 0.19 mL/s, d = 2.6 mm, H = 14 cm.
- Scale reference: yes. "Each frame is 1 cm wide, and the playback rate is 1/20 real time." [full text, OA copy https://pure.uva.nl/ws/files/1005301/87621_332175.pdf, 200]

**M12. Other supplements, not retrieved**
- Brun et al. 2015, PRL 114, 174501 (https://journals.aps.org/prl/supplemental/10.1103/PhysRevLett.114.174501, 401 to scripts). The text cites the Supplemental Information for the curvature fit. Movies are not confirmed.
- Sze et al. 2025, Phys. Rev. Fluids 10, 023901. The experiments were filmed at 4K and 60 fps; a supplement is not confirmed.
- Chiu-Webster & Lister 2006 (JFM 569, 89): the Cambridge Core page lists no supplementary material.
- SmarterEveryDay, "Amazing Honey Coiling High Speed Video!" (https://www.youtube.com/watch?v=zz5lGkDdk78, 5:18, 200) is honey in the inertial regime. Qualitative only.

---

## Section 2. Quantitative coiling data

### Q0. Where our printing case sits [DERIVED]
Inputs:
- d = 0.5 mm, U0 = 30 mm/s, so Q = (pi/4) d^2 U0 = 5.9 mm3/s.
- eta = 1e3-1e4 Pa s and rho ~ 1.1e3 kg/m3, so nu ~ 0.9-9 m2/s.
- gamma ~ 0.03 N/m.

| group | value | meaning |
|---|---|---|
| H/d | 3-9 | "few diameters" |
| Re = U0 d/nu | ~2e-5 or less | inertia negligible |
| Pi = (nu Q/(g d^4))^(1/4) | 10-17 | Pi >> 1 is the viscous (V) mode of Habibi et al. 2010: gravity negligible, thread diameter about d everywhere |
| (nu Q/g)^(1/4) | 5-9 mm | gravitational stretching length. Longer than H, so there is no gravitational thinning |
| rho g H^2/(eta U0) | ~1e-4 to 7e-3 | ratio of weight to viscous axial stress over the fall |
| Hhat = H (g/nu^2)^(1/3) | 0.0007-0.01 | the FMSM experiments sit at Hhat ~ 0.5-1.4 |
| eta U0/gamma (capillary number) | ~1e3 | surface tension negligible |

Consequence: in our case the thread arrives at the substrate unstretched. U_c is the extrusion speed, corrected for die swell: U_c = Q/(pi D_t^2/4). So U_c does not depend on H, while R_c and Omega_c do. The FMSM experiments all sit in the gravitational (G) regime, so their dimensional R_c(H) and U_c(H) cannot be used directly. Their patterns-versus-V/U_c results can.

### Q1. Coiling regimes on a stationary surface (Ribe 2004; Maleki et al. 2004; Habibi et al. 2006; Ribe, Habibi & Bonn 2012)
Force balance in the coil, with a1 the rope radius in the coil, U1 = Q/(pi a1^2) and R the coil radius: F_V ~ rho nu a1^4 U1 R^-4, F_G ~ rho g a1^2, F_I ~ rho a1^2 U1^2 R^-1. (Fry, McGuire & Shah, U. Arizona 2008 report summarising Ribe, https://archive.math.arizona.edu/bfry/2008%20Honey%20Coiling%20Team%20-%20Final%20Draft.pdf.) [full text]
- **Viscous (V):** gravity and inertia negligible everywhere. Omega ~ U1/H and R ~ H; the coil size is set geometrically by the fall height. Ghorbani et al. 2025 [full text] and Nagahiro (arXiv:0802.1575) [full text] both confirm "Omega proportional to H^-1 at low heights", citing Ribe 2004 and Maleki et al. 2004. I could not open Ribe 2004 (Proc. R. Soc. A 460, 3223, doi:10.1098/rspa.2004.1353) or Ribe et al. 2012 (Annu. Rev. Fluid Mech. 44, 249), so the theoretical V-regime prefactors are **not verified here**. See Q6 for measured prefactors.
- **Gravitational (G):** R_G ~ (nu Q/g)^(1/4) and Omega_G ~ (g Q^3/(nu a1^8))^(1/4).
- **Inertio-gravitational (IG):** Omega(H) is multivalued because the tail acts as a pendulum.
- **Inertial (I):** R_I ~ (nu a1^4/Q)^(1/3) and Omega_I ~ (Q^4/(nu a1^10))^(1/3) (Mahadevan, Ryu & Samuel, Nature 1998/2000).
- **Order and boundaries.** As H increases the regimes always run V, G, IG, I (Morris et al. 2008). [full text]
  - For Morris's parameters (nu = 0.0277 m2/s, d = 8 mm, Q = 0.027 cm3/s, so Pi1 = (nu^5/(g Q^3))^(1/5) = 610, Pi2 = (nu Q/(g d^4))^(1/4) = 0.370, Pi3 = gamma d^2/(rho nu Q) = 1.84):
    - G for 2 < H < 5.7 cm, IG for 5.7-8.5 cm, I above 8.5 cm.
    - There is no V regime, because (nu Q/g)^(1/4) ~ 3 mm is smaller than the nozzle.
  - In dimensionless height (Brun et al. 2012, same parameters): G for Hhat < 1.2, IG for 1.2-2.2, I for Hhat > 2.2. [full text]
  - Brun et al. 2012 state that the V regime "is only observed when both H and d are much smaller than in the experiments of CWL and Morris et al." [full text]
- **Coiling cessation heights** (Habibi et al. 2010, PRL 104, 074301, inertia-free, no surface tension), all in [full text]:
  - Coiling ceases when H < F(Pi) d, with Pi = (nu Q/(g d^4))^(1/4).
  - **V mode (Pi much greater than 1): H < 3.49 d (= H_V).** This is the only quantitative low-height, gravity-free criterion found.
  - G mode (Pi below about 0.5): H < 5.4 (nu Q/g)^(1/4).
  - I mode: coiling ceases when nu < 0.665 (g H Q^2)^(1/4).
  - Experimental critical heights (Cruickshank's thesis, silicone oil, gamma/(rho g d^2) = 0.0063 and 0.014) lie roughly midway between the calculated cessation curve and the Tchavdarov et al. (1993) onset curve. So the observed onset sits somewhat above 3.49 d. The Habibi experiments themselves (330-2220 cS, d = 2-4 mm, Q = 0.08-0.3 mL/s, H = 2-1500 mm) saw coiling start at H1 ~ 1.5-2.3 cm. Their frequency data for d = 2 mm, 946 cS and Q = 0.132 mL/s (Fig. 4) run from coiling onset at H1 = 1.6 cm up to H2 = 60 cm.
- Cruickshank & Munson 1981 (JFM 113, 221) measured "buckling heights" for plane and axisymmetric jets at low Re. Surface tension dominated the buckling height in their experiments, and there is an upper Re limit. [abstract]

### Q2. Thread on a moving belt: pattern thresholds versus V/U_c
- **Collapse onto V/U_c.** Brun, Audoly, Ribe, Eaves & Lister 2015, "Liquid ropes: a geometrical model for thin viscous jet instabilities", PRL 114, 174501 (arXiv: https://arxiv.org/abs/1410.5382, 200). [full text]
  - Their inertia-free discrete-viscous-rod simulations (Hhat = 0.5-1.4) show that the steady-coiling speed U_c(H) = R_c Omega_c exactly matches the straight-pattern boundary (V_c = U_c).
  - Replotted against V/U_c, all pattern boundaries become horizontal lines. "The only influence of the height of fall on the patterns is to set the value of the reduced velocity V/U_c(H)."
  - The thread radius profile a(z) is the same for every pattern with V < U_c.
  - Transitions are hysteretic. The W pattern appears only when the belt speed is increasing.
  - Geometrical model (GM): r' = cos(psi - phi) + (V/U_c) cos(phi); r phi' = sin(psi - phi) - (V/U_c) sin(phi); psi' = kappa(r, psi - phi). The fitted curvature is kappa R_c = (r/R_c)[1 + A (r/R_c)] sin(psi - phi), with A = b^2 cos/(1 - b cos) and b = 0.715. Lengths scale with R_c.
- **GM stability ranges** (Sze, Doedel, Karimfazli & Yousefzadeh 2025, Phys. Rev. Fluids 10, 023901; arXiv https://arxiv.org/abs/2410.21503, 200), in V = V/U_c: [full text]

  | pattern | stable range of V/U_c (GM) |
  |---|---|
  | translated coiling | 0 to ~0.325 (lost at a torus bifurcation) |
  | alternating loops | ~0.289 to ~0.555 |
  | W pattern | ~0.554 to ~0.673 (overlaps meanders throughout) |
  | meander | ~0.524 to 1 |
  | straight (catenary) | at least 1 |

  - Sze et al.'s new experiments: silicone oil, 30,000 cSt, rho = 973 kg/m3, gamma = 21.5 mN/m; nozzle 8.05 mm; Q = 0.027 g/s; 16 mm belt.
  - They confirm the translated-coiling, alternating-loop and meander borders follow the GM.
  - The W region in experiments is confined near Hhat ~ 1. The meander frequency is captured poorly by the GM.
  - They suspect that at very low heights "the thread thickness during overlapping may hinder its trajectory". **This is directly relevant to our H/d = 3-9.**
- **The same thresholds used for printing.** Yuk & Zhao 2018, Adv. Mater. 30, 1704028 (doi:10.1002/adma.201704028), and the patent US20200368962A1 (https://patents.google.com/patent/US20200368962A1/en, 200). [summary of patent full text]
  - Setup: direct ink writing of viscoelastic inks (SE 1700 silicone, Dragon Skin, PEO hydrogel); nozzles 50-400 um; H* = H/(alpha D) = 2-6 (some layers 0.7-1.5).
  - Mode boundaries quoted in the patent:

    | mode | range of V* = V/C |
    |---|---|
    | translating coiling | 0 to ~0.33 |
    | alternating coiling | ~0.28 to 0.6 |
    | "stretching coiling" (= W) | ~0.55 to 0.68 |
    | meandering | ~0.53 to 1 |
    | die-swelling | 1 to alpha^2 |
    | equi-dimensional | V* ~ alpha^2 |
    | thinning | alpha^2 to V*_f |
    | discontinuous | at least V*_f (V*_f ~ 3.5 for the silicone, ~30 for the hydrogel) |

  - These are essentially the GM numbers. Two height criteria are specific to printing: **coiling requires H* > 1**, and **accumulation (piling) occurs for V* <= 1/H***.
- **Molten glass check** (Brun et al. 2017): loop spacing is largest at V_n/U_c ~ 0.4. The meander/alternating-loop transition was observed at V_n/U_c ~ 0.7, higher than the GM's 0.52-0.55. Straight lines (V_n = U_c) were not reached. [summary]
- **Dimensional example in the G regime** (Welch, Szeto & Morris 2012, PRE 85, 066209; arXiv https://arxiv.org/abs/1201.0817, 200). [full text]
  - Conditions: same oil and nozzle as Morris 2008, Q = 0.0270 g/s from a syringe pump, H = 5.00 cm.
  - Observed states: meander at U = 2.23 cm/s, one-side looping (W) at 2.19 cm/s, alternating loops at 1.60 cm/s, coiling at 1.00 cm/s.
  - Frequency locking: alternating loops lock at 3:2; meanders show a 2:1 x/y ratio; translated coiling is 1:1.
  - The coiling frequency at U -> 0 returns close to the Hopf (meander-onset) frequency.

### Q3. Morris, Dawes, Ribe & Lister 2008, "The meandering instability of a viscous thread", PRE 77, 066218
Source: arXiv https://arxiv.org/abs/0711.3874 (200). [full text]
- Fluid: Dow Corning 200, 30,000 cSt nominal.
  - Measured: mu = 27.63 Pa s, nu = 2.77e-2 m2/s, rho = 996 kg/m3, gamma = 21.5 mN/m, at 22.2 +- 0.8 C.
  - Temperature coefficient of viscosity -1.6 %/C. Maxwell time < 1.8 ms, so the fluid is Newtonian.
- Geometry and flow: d = 8.00 mm, Q = 0.0270 g/s, belt 16 mm.
- Range: H = 2-8 cm, U up to 10 cm/s. More than 1100 photos went into the state diagram (Fig. 3).
- Meander onset:
  - Forward (non-hysteretic) Hopf bifurcation for H below about 7.0 cm.
  - Example at H = 5.3 cm: U_c = 4.01 cm/s, Landau coefficient mu = 4.62 cm^-2. The amplitude rises to about 0.3 cm at U ~ 2 cm/s (Fig. 4).
  - The critical belt speed U_c(H) agrees with Ribe, Lister & Chiu-Webster 2006 linear stability with no adjustable parameters. Theory overestimates slightly, increasingly with H.
  - The onset (Hopf) frequency is almost identical to the steady-coiling frequency at the same H.
- **Kinematic amplitude law:** |A|^2 = 2(U_c^2 - U^2)/Omega^2, which is about (4 U_c^2/Omega_c^2)(U_c - U)/U_c, so mu = (Omega_c/(2 U_c))^2. This holds "remarkably well, particularly at larger heights": the buckled heel behaves like an inextensible rope played out onto the belt.
- Meander frequency comes from the wavelength, Omega = 2 pi U/lambda. It decreases linearly as U decreases below U_c.
- Coiling threshold height at U = 0 is H0 ~ 2.0 cm. Translated coiling links continuously to pure coiling at U = 0.

### Q4. Chiu-Webster & Lister 2006, "The fall of a viscous thread onto a moving surface: a 'fluid-mechanical sewing machine'", JFM 569, 89-111
Source: [abstract] plus descriptions in Morris 2008 and Brun 2012.
- Fluid: golden syrup (Lyle's), with viscosity varied by adding water. Several combinations of d, Q and nu were used.
- Patterns found: meanders, side kicks, slanted loops, braiding, figures-of-eight (= alternating loops), W, and period-doubled versions.
- High belt speeds give a steady stretching catenary, predicted by viscous-string theory with surface tension and inertia. The experimental steady/unsteady boundary lies at a slightly lower belt speed than the loss of the steady catenary solution.
- The onset of meandering is a buckling of the backward-facing "heel", where the axial stress becomes compressive.
- The state diagram (their Fig. 6) agrees with Morris 2008 Fig. 3 except at large H.
- I had no full-text access, so dimensional values from their tables are not extracted.
- Companion theory: Ribe, Lister & Chiu-Webster 2006, Phys. Fluids 18, 124105 (doi:10.1063/1.2409617). Linear stability of the dragged catenary gives the critical belt speed and frequency. Blount & Lister 2011 (JFM 674, 489) give the asymptotic structure of the dragged thread.

### Q5. Brun, Ribe & Audoly 2012, "A numerical investigation of the fluid mechanical sewing machine", Phys. Fluids 24, 043102
Source: arXiv https://arxiv.org/abs/1201.1378 (200). [full text]
- Method: Discrete Viscous Threads (stretching, bending, twisting, inertia). Inputs Pi1 = 610-670, Pi2 = 0.37, Pi3 = 1.84, matching Morris's experiments.
- Results:
  - Reproduces 9 of 10 experimental patterns and matches Morris's phase diagram boundaries at Hhat up to about 0.8.
  - The FMSM frequencies lock to simple ratios of Omega_c. Alternating loops combine the first five multiples of Omega_c/3; the largest motion is longitudinal at 2 Omega_c/3.
  - Double coiling and other resonant patterns occur only in the IG range (Hhat ~ 1.2-1.5).
  - Slanted loops are missing because the model has no self-contact or coalescence. **Our simulator, which has self-contact, could test this.**
- Sze 2025 adds pattern periods and amplitudes. [full text]
  - Translated coiling: period starts at T_c and amplitude A/R_c ~ 1.
  - Alternating loops: period at least 3 T_c.
  - W: period about 2 T_c (double W about 4 T_c).
  - Meander: period falls about linearly to T_c at V = U_c. Its spectral peaks start near 3 Omega_c/4 and rise linearly to Omega_c.

### Q6. Low-height, high-viscosity data (H of a few thread diameters)
Direct FMSM data at H/d ~ 3-9 without gravity were not found. The usable data are the printing studies and the V-mode cessation criterion:

1. **InFoam (Willemstein et al. 2022): coil radius versus height for a molten thermoplastic elastomer.** [full text, figure]
   - Conditions: SEBS 47A, 230 C, d = 0.4 mm, H ~ 1-20 mm.
   - **Fitted line: R_c = 0.205 H + 0.1519 (mm).** It is linear for H = 2.5-15 mm and stalls between 15 and 20 mm. Data points at H ~ 1, 1.5, 2.5, 5, 7.5, 10, 15 and 20 mm sit at R_c ~ 0.3-0.4, 0.4, 0.7, 1.3, 1.8, 2.5, 3.5 and 3.9 mm.
   - At fixed H, R_c falls weakly with extrusion (screw) speed. They fit R_c = a (V_F)^(n-1) Rbar_c with n - 1 = -0.09 (shear thinning). At H = 2.5 mm, R_c ~ 0.75 mm falls to ~0.7 mm over a 4x speed range. At H = 15 mm, R_c falls from 3.8 to 3.3 mm.
   - Coil width W = 2R_c + d. Coil-density relation N = G W/(2 pi R_c) * alpha, with G = 0.17 mm/mrad.
   - "Lower H do not achieve high N-values... the coiling pattern is replaced with an accumulation of material." This is the accumulation limit at low height.
2. **Ghorbani et al. 2025 (food pastes): viscous regime confirmed experimentally.** [full text, figure]
   - Conditions: d = 1.5 mm (and 1.0 mm), Q = 9.79 mm3/s, H = 0.5-10 cm.
   - R grows linearly with H up to H ~ 3 cm and follows one master curve independent of ink and nozzle diameter. Read off Fig. 3b: R ~ 1.5 mm at H = 0.5 cm, ~3 mm at 1 cm, ~5-6 mm at 2 cm, so **R/H ~ 0.3**.
   - In Omega d/U against d/H (log-log), the data for d/H > 0.03 fall on a slope-1 line, i.e. Omega ∝ U/H (V regime). Read off: Omega d/U ~ 0.4-0.5 at d/H ~ 0.3. Below d/H ~ 0.03 they plateau (G regime, Omega_min = 0.2-0.6 s^-1).
   - Frequency rises linearly with Q at fixed H. Radius barely depends on Q.
   - Translated coiling needs enough Q: Q >= 9.79 mm3/s for d = 1.5 mm and >= 4.35 mm3/s for d = 1.0 mm at H = 4 cm and 300 mm/min.
3. **Habibi et al. 2010: V-mode coiling cessation at H = 3.49 d** (see Q1). [DERIVED] For d = 0.5 mm this is H_V ~ 1.75 mm. Our lowest height of 1.5 mm is below it for free coiling at zero speed, and 4.5 mm is 2.6 H_V.
4. **Yuk & Zhao 2018 (DIW of silicone and hydrogel inks): printing at H* = 2-6.**
   - Coiling requires H* > 1. Accumulation occurs for V* <= 1/H*.
   - Example layer stack: H* ~ 4 with V* ~ 0.8 gives meandering; H* ~ 3 with V* ~ 1.2 gives die-swelling; H* ~ 3 with V* ~ 1.8 gives equi-dimensional; H* ~ 2 with V* ~ 2.5 gives thinning.
   - Thinning raises resolution up to 1.9x (silicone) and 5.4x (hydrogel). [summary]
5. **VTP on desktop FFF (Lipton lab).**
   - Definitions: V* = F/C and H* = H/(alpha D_n). Coil diameter scales with H*, and coil spacing (wavelength) is set to first order by V* (Emery et al. 2024).
   - PLA layer-height experiment: H* = 3, 6 and 9 at V* = 0.3, with line spacing 1.5 mm and Z = 2.2 mm. Measured layer height H_L self-stabilizes to the commanded Z after a few layers in every case. H_L rises with H*, which gives a stabilizing basin of attraction.
   - Materials: NinjaFlex TPU printed at 230 C (bed 50 C); PLA at 215 C on a Prusa MK3S+.
   - Graded TPU foams in Emery et al. SFF 2023 used V* = 0.15 and 0.40.
   - Sources: Emery, Snapp, Revier, Sarkar, Nakura, Brown & Lipton, Adv. Sci. 2024 (doi:10.1002/advs.202408062; arXiv https://arxiv.org/abs/2407.06051, 200), [full text]; SFF 2023 PDF https://utw10945.utweb.utexas.edu/sites/default/files/2023/132%203DPrintedIntelligentlyGradedFunctionalStiffnessFoamforSturdierMultiStiffnessMaterials.pdf (200), [full text].
   - No die-swell value alpha for NinjaFlex is published in these papers. Emery 2024 says the data are "available through the Northeastern University data repository service (DRS)"; I did not locate that dataset.
6. **Lipton & Lipson 2016 (silicone 732)**: H = 3-5 mm at d ~ 0.35-0.40 mm, giving layer heights of 0.8-1.3 mm (table under M5).
7. Not extracted but worth fetching in a browser:
   - Tian, Plott, Wang, Zhu & Shih 2017, "Silicone foam additive manufacturing by liquid rope coiling", Procedia CIRP 65, 196 (OA, doi:10.1016/j.procir.2017.04.050). It has a regime diagram against height, flow rate, nozzle size and travel speed for moisture-cured silicone. ScienceDirect blocked scripted access.
   - Rathaur, Silvi & Ghosh 2022, Exp. Therm. Fluid Sci. 110837, on Newtonian and non-Newtonian rope coiling onto static and moving surfaces.
   - Shuai et al. 2025, Polym. Eng. Sci. (doi:10.1002/pen.70042), "Rope coiling effect of polyolefin elastomer strands": a molten polymer strand, closed access.
   - Ribe 2017, "Liquid rope coiling: a synoptic view", JFM 812, R2 (doi:10.1017/jfm.2016.836): a unified regime map, closed access.
   - Le Merrer, Quere & Clanet 2012, PRL 109, 064502: viscous filaments compressed at constant speed buckle like an Euler column, but only at large capillary number. Our Ca ~ 1e3, so the analogy should hold. [abstract]

### Q7. Worked estimate for our case (to compare with simulator output) [DERIVED]
Assumptions: the InFoam line R_c = 0.205 H + 0.15 mm (d = 0.4 mm SEBS), U_c = 30 mm/s (no die swell), and Omega_c = U_c/R_c (kinematic).

| H (mm) | R_c (mm) | Omega_c (rad/s) | f_c (Hz) | R_c from R ~ 0.3 H (mm) |
|---|---|---|---|---|
| 1.5 | 0.46 | 65 | 10.4 | 0.45 |
| 3.0 | 0.77 | 39 | 6.2 | 0.90 |
| 4.5 | 1.07 | 28 | 4.5 | 1.35 |

- Expected patterns at any H in this range: translated coiling for F/U_c below about 0.3, alternating loops for 0.3-0.55, meander or W for 0.55-1, straight above 1. U_c should be taken as Q/(pi D_t^2/4).
- Expected limits: accumulation for V* <= 1/H* (Yuk & Zhao), and no free coiling for H < 3.5 d.

---

## Section 3. Shortlist

### Three videos to download first
1. **InFoam, H = 2.5/5/10/15 mm side by side**: https://www.youtube.com/watch?v=1g7hZ9xQxSw (1:29; yt-dlp). A molten thermoplastic elastomer from a 0.4 mm nozzle, close to our H/d. Overlay the paper's R_c = 0.205 H + 0.152 mm.
2. **Food-printing coiling movies, direct mp4**: https://ars.els-cdn.com/content/image/1-s2.0-S1466856425001067-mmc1.mp4 (35 s) and https://ars.els-cdn.com/content/image/1-s2.0-S1466856425001067-mmc2.mp4 (46 s). Viscous-regime coiling at known d (1-1.5 mm), Q and H, and the only verified direct-download files.
3. **FMSM state sequence, Morris/Cabaj**: https://www.youtube.com/watch?v=MFcR8611WTc (4:51). The labelled pattern zoo on a 16 mm belt with fully specified fluid (30,000 cSt, d = 8 mm, Q = 0.027 g/s). Use it for the pattern sequence against V/U_c rather than for absolute sizes.
   - Alternative with a calibrated frame width (1 cm, 1/20 real time): the Habibi 2010 PRL supplementary movie (M11), which needs a browser.

No Lipton-lab process video with stated print conditions was found. The Sci. Rep. 2016 paper has no movies, and the lab's YouTube items (M2, M3) show products, not calibrated printing.

### Five numbers or curves to compare against
1. **Pattern thresholds versus V/U_c (V* = F/C)**:

   | pattern | V/U_c range |
   |---|---|
   | translated coiling | below ~0.32 |
   | alternating loops | ~0.29-0.55 |
   | W | ~0.55-0.67 |
   | meander | ~0.52-1.0 |
   | straight | at least 1.0 |

   The ranges overlap and are hysteretic; W appears only when the speed is increasing (Brun et al. 2015 GM; Sze et al. 2025; the same ranges used for printing by Yuk & Zhao 2018). Molten glass put the meander/alternating-loop transition at ~0.7.
2. **Coil radius versus height in the low-height regime**: R_c = 0.205 H + 0.152 mm (SEBS, d = 0.4 mm, linear for H = 2.5-15 mm, stalls at 15-20 mm). For pastes, R ~ 0.3 H for H < 3 cm, independent of d and rheology.
3. **Coiling frequency**: Omega_c = U_c/R_c, with Omega ∝ U/H in the viscous regime (slope 1 in Omega d/U against d/H; V-to-G crossover at d/H ~ 0.03 for the pastes). For us this means about 4-10 Hz at 30 mm/s (Q7).
4. **Minimum height for coiling and the accumulation limit**:
   - H_V = 3.49 d, the gravity- and inertia-free coiling cessation height (Habibi et al. 2010). Observed onset is somewhat higher.
   - For printing: coiling needs H* > 1, and material piles up for V* <= 1/H* (Yuk & Zhao 2018).
   - Layer height H_L self-stabilizes to the commanded Z (Emery et al. 2024).
5. **Meander onset and amplitude**:
   - Straight-to-meander transition at V = U_c, with onset frequency equal to Omega_c.
   - Saturated amplitude |A| = (2U_c/Omega_c) sqrt((U_c - V)/U_c), i.e. about 2R_c sqrt(1 - V/U_c), equivalently mu = (Omega_c/(2U_c))^2 (Morris et al. 2008). Data: H = 5.3 cm, U_c = 4.01 cm/s, mu = 4.62 cm^-2.
   - Frequency structure: alternating loops at n Omega_c/3; W at n Omega_c/2; meander from ~3 Omega_c/4 rising linearly to Omega_c. Periods are at least 3 T_c for alternating loops and ~2 T_c for W (Brun et al. 2012; Welch et al. 2012; Sze et al. 2025).

### Caveats for the comparison
- All belt experiments with full phase diagrams are in the gravitational regime (Hhat ~ 0.5-1.4, nozzle 8 mm). Only the V/U_c-scaled results carry over to our gravity-free case.
- In VTP, U_c is the die-swelled extrusion speed and does not depend on H. So the pattern boundaries should sit at fixed F/C for all H, while R_c scales with H.
- At H/d = 3-9 the thread is thick compared with the coil. Sze et al. 2025 saw deviations from the GM at their lowest heights, attributed to thread overlap; Welch et al. 2012 note "very thick thread and slow dynamics" at the low-H end of the alternating-loop window. The simulator's self-contact matters here.
- In printing, the effective H is nozzle height minus the deposited pile or previous layer (Yuk & Zhao define H* against the substrate or printed-layer height). Compare against the local gap, not the commanded Z.
- TPU melt is viscoelastic and cools in flight. The GM appears to work for viscoelastic, yield-stress and even elastic threads (Sze et al. 2025, citing Brun 2015 and Habibi et al. 2011 on the elastic sewing machine), but the absolute R_c(H) prefactor for TPU still needs its own calibration.
