# Debonding mode criteria: interfacial detachment versus cohesive flow of a viscoelastic melt pulled off a rigid surface

Scope: what decides whether a soft viscoelastic material or polymer melt in contact with a rigid substrate separates by an interfacial crack (clean detachment) or by bulk deformation (cavitation, fingering, fibrillation, necking or stringing, cohesive rupture), and how to turn that into a per-tie rule for the VTP2 discrete-rod simulator. TPU-specific rheology and hot-melt data are covered elsewhere and are not included. "Derived" marks values I computed from cited formulas; they are not measured data.

Access note: the Creton and Ciccotti 2016 review (ESPCI and HAL copies) and several primary papers (Deplace 2009, Crosby 2000, Gent and Petrich 1969, Zosel) could not be fetched in this session. Their thresholds are cited through the primary papers I could read (Nase, Lindner and Creton 2008; Teisseire et al.; Poivet et al.) and through secondary papers that quote them. These cases are flagged in the text.

## 1. Probe-tack debonding mechanism maps: Deborah number, G0/E, tan delta and G', confinement, and the thresholds where the mode switches

### Takeaway
Every mechanism map in this literature reduces to one comparison: the energy needed to drive an interfacial crack, Gc(v), against the elastic energy the bulk can store over the contact scale, E·a (or E·h for a thin layer). The interface fails when Gc/(E a) is well below about 1. The bulk deforms (cavitation, fingering, fibrils) when it is about 1 or larger. For viscoelastic materials the working form of this comparison uses the linear rheology at the debonding frequency: Nase et al. use (G0 tan δ)/(G' h), and Deplace et al. use an empirical threshold of tan δ/G' ≈ 0.5×10⁻⁵ Pa⁻¹, with fibrillation above it and interfacial cracking below it. The switch between modes is sharp, with no intermediate regime.

### Cited Findings
- **Model system that runs from liquid to solid.** Nase, Lindner and Creton (PRL 101, 074503, 2008) debonded PDMS (Sylgard 184) layers with 1.1 to 6 % curing agent. That range takes the material continuously from a Newtonian oil, through the gel point, to an elastic solid. Conditions: flat polished steel probe of radius R = 3 mm, layer thickness b = 50–500 µm, debonding speed v = 1–200 µm/s, G' between about 1 kPa and 0.5 MPa. — [Nase, Lindner, Creton, arXiv:0804.3873 / PRL 2008](https://arxiv.org/abs/0804.3873v2)
- **Two distinct regimes.** In the "elastic" regime, air enters by interfacial crack propagation. In the "viscoelastic" regime, air enters through the bulk, followed by strong deformation and thin "bridges" (fibrils). — [Nase et al. 2008](https://arxiv.org/abs/0804.3873v2)
- **How to tell the regimes apart.** In the bulk regime the finger wavelength follows Saffman–Taylor, λ = πb/√Ca, with Ca = Uη/σ and U = Rv/(2b). Viscoelastic samples fit this law when |η*| = G*/ω is evaluated at ω = 2πU/b. In the interfacial regime the wavelength is independent of speed over three decades and depends only on thickness: measured λ = 2.3 b, against λ_c ≈ 3.4 b from Adda-Bedia and Mahadevan's theory. The authors state: "The dependence on the debonding speed is a quantitative criterion to decide which regime an experiment belongs to." — [Nase et al. 2008](https://arxiv.org/abs/0804.3873v2)
- **The transition parameter.** "The appropriate parameter to describe the transition between interfacial and bulk mechanisms in the case of an elastic rubber has been proposed to be Gc/Eb", citing Webber, Shull, Roos and Creton (PRE 68, 021805, 2003). For viscoelastic layers they approximate Gc ~ G0 tan δ (after Maugis and Barquins 1978), which gives the reduced parameter (G0 tan δ)/(G' b). Bulk mechanisms are expected when the energy cost of crack propagation is high, and interfacial cracks when deforming the layer elastically costs more. A map with axes G0 tan δ [J/m²] (0.001–1) and G' b [Pa·m] (0.01–100) separates the two sets of data points. — [Nase et al. 2008](https://arxiv.org/abs/0804.3873v2)
- **The transition is abrupt.** "our experiments always fall into the elastic or viscoelastic regime without experiencing a transition regime"; "The transition we observe is very sharp without experiencing an intermediate regime." — [Nase et al. 2008](https://arxiv.org/abs/0804.3873v2)
- **Raising G0 switches the mode.** Replacing the steel probe (G0 ≈ 0.1 J/m², measured by a slow tack test on fully cured PDMS) with plasma-treated glass (G0 ≈ 15 J/m²) changed a 2 % crosslinker sample from interfacial to bulk debonding. Its fingers then followed the Saffman–Taylor law. — [Nase et al. 2008](https://arxiv.org/abs/0804.3873v2)
- **Deplace / Creton empirical threshold.** "Creton and coworkers showed that in the case of the ratio of tan δ/G' more than 0.5×10⁻⁵ Pa⁻¹ at low frequencies, the failure mechanism was cavitation and fibrillation, instead of interfacial crack propagation." Above the threshold, a higher tan δ/G' lets fibrils reach larger strain before detaching, which increases adhesion. — [Ahmadi-Dehnoei & Ghasemirad, J. Appl. Polym. Sci. 2022 (secondary, quoting Creton's group)](https://onlinelibrary.wiley.com/ai/10.1002/app.52429)
- **Same constant, second source.** Callies et al. compare tan δ(ω_c)/G'(ω_c) against "the constant C = 5 MPa⁻¹ measured by Deplace et al. for conventional acrylic PSA on a steel surface". 5 MPa⁻¹ equals 0.5×10⁻⁵ Pa⁻¹. — [Callies et al., Soft Matter 12, 7174 (2016), arXiv:1609.04971](https://arxiv.org/pdf/1609.04971) (via search excerpt). The original is Deplace et al., J. Adhesion 85 (2009), which I could not access.
- **The constant in current use.** The same tan δ/G' (×10⁵ Pa⁻¹, evaluated at 0.1 Hz) is still tabulated as the design parameter for waterborne acrylic PSAs by Creton, Ciccotti and coworkers in 2025. — [Bratasanu et al., Macromol. Chem. Phys. 2025](https://onlinelibrary.wiley.com/ai/10.1002/macp.202400475)
- **Crosby et al. deformation map for confined elastic layers.** From the degree of confinement (a/h) and the layer's material properties, Crosby et al. predict three small-strain modes: edge crack propagation, internal crack propagation and cavitation. The map is built from fracture mechanics and bulk instability criteria. At large strain, fibrillation and yielding dominate failure. — [Crosby, Shull, Lakrout, Creton, J. Appl. Phys. 88, 2956 (2000), DOI 10.1063/1.1288017, abstract via search](https://zendy.io/pdf-viewer/10.1063/1.1288017)
- **Effect of confinement.** Webber, Shull, Roos and Creton (2003) varied a/h at fixed adhesion energy using a cylindrical glass indenter on elastic gels. A later summary says that as confinement rises, lateral strains are harder to absorb, so hydrostatic tension rises and bulk instabilities (fingering or cavitation) become more likely. — [Webber et al., PRE 68, 021805 (2003), record](https://ouci.dntb.gov.ua/works/4NE8Bp87); [later summary, Soft Matter author version](https://pubs.rsc.org/en/content/getauthorversionpdf/D2SM00808D)
- **Crack versus cavitation with prefactors dropped (Teisseire, Nallet, Fabre, Gay).**
  - Interfacial (Griffith) threshold: σ_crack ≃ √(G·W/b). Here G is the shear modulus, W the interfacial separation energy and b the initial crack size. For soft materials it becomes σ_surf ≃ p_atm + √(W G/b).
  - Bulk cavitation threshold: σ_cav ≃ p_atm + G + γ/R0, roughly the largest of the three terms.
  - Observed stress: σ ≃ min[max(p_atm, G); max(p_atm, √(G W/b))].
  - Regimes: for very soft materials (G ~ p_atm) both thresholds sit near p_atm and local disorder decides. In moderately soft and moderately hard materials, cavitation comes first. In "hard" materials (G above a crossover set by b·p_atm/W) interfacial cracks come first.
  - [Teisseire et al., "Understanding cracking versus cavitation in pressure-sensitive adhesives: the role of kinetics", arXiv:cond-mat/0609420](https://ar5iv.labs.arxiv.org/html/cond-mat/0609420)
- **The time dimension: a Deborah-type number.** For a Maxwell liquid in a probe-tack test, Teisseire et al. define 𝒯 = Vτ/h0 (V the probe speed, τ the Maxwell time, h0 the initial thickness) and a compliance number C_el = (3π/2) G a0⁴/(K h0³), with K the machine stiffness. Large elastic deformation is reached before flow when 𝒯 > (h0/a0)(1 + C_el). Example: C_el ≈ 74 for a0 = 4.75 mm, h0 = 200 µm. For a viscoelastic silicone fluid (η ≈ 20,770 Pa·s, G0 ≈ 3,100 Pa, τ ≈ 6.7 s), interfacial cracks appeared at about 1 mm/s even though the material is a liquid. — [Teisseire et al., arXiv:cond-mat/0609420](https://ar5iv.labs.arxiv.org/html/cond-mat/0609420)
- **Cavitation and fibrillation seen directly.** Lakrout, Sergot and Creton (J. Adhesion 69, 307, 1999) observed cavitation and fibrillation in probe tack on model acrylic PSAs. — [Lakrout et al. 1999 (ESPCI PDF, not opened)](https://ccreton.simm.espci.fr/sites/ccreton.simm.espci.fr/IMG/pdf/1999_lakrout_j_adhesion.pdf)
- **Creton and Ciccotti review.** The review (Rep. Prog. Phys. 79, 046601, 2016, DOI 10.1088/0034-4885/79/4/046601) introduces the elasto-adhesive length Γ/E as the key scale for soft fracture and adhesion. — [HAL record](https://hal.archives-ouvertes.fr/hal-01436885). The full text could not be fetched (server timeout, then a bot block).

### Inferences
- **Derived: one parameter covers all three published forms.** Write Π = Γ(v)/(G'(ω)·ℓ), with ℓ the relevant contact length: the layer thickness h in thin confined layers, or the contact half-width a or edge flaw size b in an unconfined contact.
  - Interfacial failure needs Π ≲ Π_c with Π_c = O(1). Bulk deformation follows when Π ≳ Π_c.
  - Teisseire's Griffith-versus-modulus comparison, √(GW/b) < G, is exactly W/(G b) < 1.
  - Nase's (G0 tan δ)/(G' b) is Π with Γ ≈ G0 tan δ.
  - Deplace's tan δ/G' threshold is Π at fixed G0 and fixed film thickness.
- **Derived: what the Deplace constant implies.** Setting (G0 tan δ)/(G' h) = 1 at tan δ/G' = 5×10⁻⁶ Pa⁻¹ would require G0/h = 2×10⁵ Pa, i.e. G0 ≈ 20 J/m² for h = 100 µm. That is far above any thermodynamic work of adhesion (about 0.05–0.1 J/m²). So either the real Γ in PSAs is roughly 10²–10³ × G0 tan δ (dissipation dominates, which is the usual picture), or Π_c is much smaller than 1. **Use the Deplace number only as a PSA-calibrated proxy. Do not transfer it to another geometry without rescaling by ℓ/G0.**
- **Derived: a single-mode Maxwell melt** (modulus G, relaxation time λ, debonding frequency ω ≈ ε̇, Wi = λε̇):
  - G'(ω) = G·Wi²/(1 + Wi²) and tan δ = 1/Wi.
  - Nase parameter: (G0 tan δ)/(G' ℓ) = (G0/(G ℓ))·(1 + Wi²)/Wi³. At Wi = 0.5 it is 10·G0/(Gℓ); at Wi = 1 it is 2·G0/(Gℓ); at Wi = 10 it is about 0.1·G0/(Gℓ).
  - Deplace ratio: tan δ/G' = (1 + Wi²)/(G·Wi³).
  - So the predicted mode depends very strongly on the Weissenberg number at the debonding rate. A melt pulled at Wi ≲ 1 is pushed hard toward bulk, cohesive failure. Only at Wi ≫ 1, where it behaves like a rubber, can it peel cleanly, and then only if G ℓ ≫ Γ.
- **A binary switch is physically justified.** Because the transition is sharp, a two-state choice per tie (interfacial or bulk) is reasonable. But the state should be computed from Π and Wi each step, not set by a user switch.

### Gaps
- I could not read where the boundary line sits in Nase et al.'s Fig. 7: the extracted text has no number, and the figure could not be rendered. The value of Π_c for the (G0 tan δ)/(G' b) form therefore remains unconfirmed. It should be read from the PRL figure or from Nase's later papers (EPJE 2013; Soft Matter 2010).
- The measurement conditions behind Deplace's 0.5×10⁻⁵ Pa⁻¹ (film thickness, probe speed, frequency definition) were not verified from the original J. Adhesion 2009 paper.
- I could not extract the quantitative boundaries of the Crosby et al. 2000 map, such as the Gc/(E a) and a/h values for the edge-crack, internal-crack and cavitation transitions.

## 2. Dahlquist criterion and the elastocapillary and elasto-adhesive length scales

### Takeaway
The Dahlquist criterion (G' ≲ 0.1–0.3 MPa at about 1 Hz) is a bonding criterion: it says whether a material can make molecular contact within about 1 s. It does not predict the debonding mode. A fresh melt satisfies it easily. The two length scales that matter for the mode are the elasto-adhesive length Gc/E and the elastocapillary length γ/E (or Υ/E), each compared with the contact size. When Gc/E ≪ a, the solid peels at the interface. When Gc/E ≳ a, it deforms in bulk before a crack can run. When γ/E ≳ a, surface tension controls the shape.

### Cited Findings
- **Dahlquist value.** "storage modulus at 1 Hz should be G' ≤ 0.1 MPa" for a PSA. Tack deteriorates above about G' = 1 MPa. — [Jensen & Davis, "The Physics of Soft Adhesion", arXiv:2511.22719](https://arxiv.org/html/2511.22719v2)
- **Other forms in use.** 3.3×10⁵ Pa at a bonding frequency of 0.1 Hz ([Ahmadi-Dehnoei & Ghasemirad 2022](https://onlinelibrary.wiley.com/ai/10.1002/app.52429)) and 3×10⁵ Pa at low frequency ([Huang et al., ChemSusChem 2026](https://onlinelibrary.wiley.com/ai/10.1002/cssc.71223)).
- **A mechanical reading of Dahlquist.** It corresponds to G ≃ p_atm ≈ 10⁵ Pa, the crossover between cavitation limited by elasticity ("Gent", σ ≈ G) and cavitation limited by dilation (σ ≈ p_atm). — [Teisseire et al., arXiv:cond-mat/0609420](https://ar5iv.labs.arxiv.org/html/cond-mat/0609420)
- **Length scales from the ratio of surface properties to modulus.** "the ratio between any of these surface material properties and an elastic modulus or rigidity, e.g. W/K, is a length."
  - "Υ/K provides an elastocapillary length scale for the transition from JKR to capillary-dominated adhesion."
  - "𝒢c/K is an elastoadhesive length that determines what scale of roughness can be spontaneously overcome."
  - Here K = (4/3)E/(1−ν²) and Υ is the surface stress.
  - Crossover rigidities: K ~ W/R for adhesion and K ~ Υ/R for the elastocapillary crossover, with R the contact or sphere radius.
  - [Jensen & Davis, arXiv:2511.22719](https://arxiv.org/html/2511.22719v2)
- **Receding contacts.** For a receding (debonding) contact the energy release rate satisfies 𝒢 ≥ W, because 𝒢 "represent[s] a rate-dependent, mechanical rather than thermodynamic balance". The Chasset–Thirion form G*(ω) = μ0(1 + (iωτ_v)ⁿ), with n ≈ 0.5–2/3, is the standard description of soft viscoelastic solids. — [Jensen & Davis, arXiv:2511.22719](https://arxiv.org/html/2511.22719v2)

### Inferences
- **Derived, illustrative only (not TPU data)** for a contact half-width a ≈ 0.25 mm (0.5 mm thread):
  - G0 ≈ 0.1 J/m² (the PDMS/steel value of Nase et al.) gives an elasto-adhesive length G0/E < a whenever E > 400 Pa.
  - A dissipative Γ of 10–100 J/m² moves that crossover to E ≈ 40 kPa–0.4 MPa.
  - With γ ≈ 0.02–0.04 N/m, the elastocapillary length γ/E exceeds a only when E ≲ 100 Pa. That is a very hot melt probed at low frequency.
  - **The crossover moduli fall inside the range a polymer melt covers between 1 and 100 1/s, so the simulator cannot fix the mode in advance. It needs G'(ω, T) of the actual melt.**
- The Dahlquist criterion is better used as an indicator of when a cooling contact loses its liquid-like tack (G' rising through about 10⁵ Pa at roughly 1 Hz) than as a mode criterion.

### Gaps
- The review I read gives no numerical a/h confinement threshold, and I found no source that gives Π_c directly in terms of a for an unconfined bead-on-plate geometry. The O(1) value is my inference from the Griffith-versus-modulus comparison.

## 3. Separation of purely viscous (Newtonian) liquids: Stefan adhesion, cavitation, fingering, bridge thinning; does a Newtonian liquid ever fail interfacially?

### Takeaway
A Newtonian liquid pulled from a wetted rigid surface fails in the bulk. Air enters by viscous (Saffman–Taylor) fingering at low speed and by cavitation at high speed, and the liquid is left on both surfaces. Its force is set by viscous flow (Stefan, or elongational flow of the liquid walls), not by the interface. Clean interfacial cracks appear only once the material has a finite relaxation time and is pulled faster than it relaxes, so that elastic energy is stored. Even Maxwell-type viscoelastic liquids do this (Teisseire et al.). Newtonian silicone oils lie on the viscous-fingering curve in Nase et al.'s data.

### Cited Findings
- **Newtonian oils in the bulk regime.** Newtonian silicone oils represent "the limit of a purely viscous liquid" in Nase et al.'s Saffman–Taylor (bulk) regime. The ST prediction "holds going from the viscous limit up to highly non-Newtonian viscoelastic materials above the gel point." — [Nase et al. 2008](https://arxiv.org/abs/0804.3873v2)
- **Poivet et al. (EPL 62, 244, 2003): force laws for a viscous liquid between separating plates.** Ω is the liquid volume, V the separation speed, h the gap.
  - Elongational flow of the liquid walls: F(t) = 4ηΩV/h². It fits "without any adjustable parameters" over about two decades of velocity.
  - Radial (Stefan-type) Poiseuille flow, valid at low speed and early times: F(t) = (3/(2π))·ηΩ²V/h⁵.
  - [Poivet, Nallet, Gay, Fabre, arXiv:cond-mat/0210064](https://ar5iv.labs.arxiv.org/html/cond-mat/0210064)
- **Fingering-to-cavitation transition.** Silicone oil, η = 10³ Pa·s, h0 = 100 µm, 9 mm squeezed drop, machine stiffness 7.5×10⁵ N/m: fingering below V_c ≈ 15 µm/s, cavitation above. Fingering has the lower threshold force; cavitation wins at high speed because bubbles grow faster. The cavitation force plateau corresponds to a pressure drop of about p_atm − p_sat (about 1 atm; roughly 5 N here). Nucleation is heterogeneous, at dust or at micro-bubbles trapped at the probe interface. — [Poivet et al. 2003](https://ar5iv.labs.arxiv.org/html/cond-mat/0210064)
- **Conditions favouring each.** Fingering is favoured at low traction velocity, low confinement and low viscosity. Bubble nucleation (cavitation) is favoured in the opposite conditions. — [Poivet et al., Eur. Phys. J. E 15, 97 (2004), summary via search](https://link.springer.com/article/10.1140/epje/i2004-10040-2)
- **Bubble growth law.** Ṙ/R = [p_eq(R) − p(t)]/(4η). Cavity growth is viscosity-limited (delayed) when the group Σc√A ≪ 1, and roughly 1 for η = 10³ Pa·s, a0 = 5 mm, V = 1 mm/s. — [Teisseire et al.](https://ar5iv.labs.arxiv.org/html/cond-mat/0609420)
- **Machine compliance matters.** The apparent separation must be corrected for machine elongation, following Francis & Horn. — [Poivet et al. 2003](https://ar5iv.labs.arxiv.org/html/cond-mat/0210064). The same compliance enters Teisseire's criterion through C_el. — [Teisseire et al.](https://ar5iv.labs.arxiv.org/html/cond-mat/0609420)
- **Cohesive failure of liquid-like adhesives.** Derks, Lindner, Creton and Bonn ("Cohesive failure of thin layers of soft model adhesives under tension", J. Appl. Phys. 93, 1557, 2003) studied fingering of liquid-like layers. Cited as ref. [4] in [Nase et al. 2008](https://arxiv.org/abs/0804.3873v2); I did not read the full text.

### Inferences
- **Derived: Poivet's Stefan form matches the classical law.** With Ω = πR²h, F = (3/(2π))ηΩ²V/h⁵ becomes F = (3π/2)ηR⁴V/h³, the classical Stefan law.
- **Derived: the neck behaves like a Trouton drawing flow.** For an unconfined thread on a bed (a/h ~ 1), the elongational-wall law F ≈ 4ηΩV/h² applies. This is consistent with an axial stress of about 3η ε̇ in the neck.
- **Derived: capillary pinch-off is negligible on printing timescales.** A Newtonian melt bridge thins by drawing and eventually by capillary pinch-off, at a speed of order γ/η. For η ~ 10²–10⁴ Pa·s and γ ~ 0.03 N/m that is 3 µm/s–0.3 mm/s, far slower than mechanical pulling at 1–100 1/s on 0.5 mm scales. **So the bridge thins mechanically, and surface tension only finishes the pinch-off.**
- **Answer to the question.** At these rates a Newtonian liquid does not fail at the interface of a wetted, no-slip surface. Interfacial release of a liquid needs either a finite elastic response (Wi ≳ 1) or a receding contact line on a partially wetting, low-adhesion surface. The second is a dewetting problem limited by contact-line speed, and I found no source in this session that quantifies it for melts.

### Gaps
- I did not fetch the classical viscous-thread pinch-off law (Papageorgiou 1995, h_min ≈ 0.0709 γ(t_c − t)/η) or the viscoelastic elastocapillary thinning law (h ∝ exp(−t/3λ); Entov and Hinch 1997, Anna and McKinley 2001) in this session. They are standard results but are unverified here.
- I found no quantitative source on contact-line recession (Cox–Voinov critical capillary number) for polymer melts on partially wetting surfaces.

## 4. Rate and temperature dependence of melt adhesion to substrates: wall slip as interfacial failure, critical wall shear stress, work of adhesion, melt elasticity, melt fracture

### Takeaway
Under shear, an entangled melt in contact with a metal wall fails at the interface (onset of slip) at a critical wall shear stress of about 0.1 MPa for polyethylenes (roughly 0.09–0.34 MPa across studies and stages). This critical stress rises linearly with the work of adhesion W_a up to about 30 mN/m. Above that, failure moves into the melt: cohesive slip by disentanglement of the bulk chains from an adsorbed layer. In extension, a melt flows without rupture below a Weissenberg number of about 0.5 and becomes rubber-like and able to rupture above it. Temperature enters through the shift factor a_T acting on λ, η and G'(ω).

### Cited Findings
- **Slip and melt-fracture stresses for LLDPE in steel capillaries.** The polymer–metal interface fails, and slip starts, at a wall shear stress of about 0.1 MPa. The extrudate turns matte at about 0.18 MPa, and sharkskin appears above 0.25 MPa. A Teflon coating promotes slip and removes sharkskin. — [Hatzikiriakos, Hong, Ho, Stewart, J. Appl. Polym. Sci. 55, 595 (1995)](https://onlinelibrary.wiley.com/ai/10.1002/app.1995.070550406)
- **Typical critical stresses for linear narrow-MWD polymers.**
  - First slip critical stress (sharkskin onset): about 0.09 MPa.
  - Second critical stress (strong slip, flow-curve jump): about 0.3 MPa.
  - Branched polymers: melt fracture at about 0.1–0.14 MPa without sharkskin.
  - Two accepted mechanisms: adsorption–desorption, which is adhesive failure at the wall, and entanglement–disentanglement, which is cohesive failure next to an adsorbed layer.
  - [Ren, Huang, Liu, Polym. Eng. Sci. 56, 328 (2016), introduction](https://onlinelibrary.wiley.com/ai/10.1002/pen.24258)
- **HDPE stick-slip.** Stick-slip transitions at 342 kPa (HDPE-A) and 275 kPa (HDPE-B), 210 °C. — [Inn, Sukhadia, Whitte, Polym. Eng. Sci. 56, 650 (2016)](https://onlinelibrary.wiley.com/ai/10.1002/pen.24291)
- **Wall energy decides the mechanism.** On high-energy walls, slip occurs by disentanglement (coil-to-stretch) of adsorbed chains from the unbound chains. On weakly adsorbing walls, it occurs by stress-induced desorption. The no-slip condition can become unstable because the coil-stretch transition is controlled by interfacial shear stress. — [Wang & Drda, Macromol. Chem. Phys. 198, 673 (1997)](https://onlinelibrary.wiley.com/ai/10.1002/macp.1997.021980302)
- **Work of adhesion sets the slip stress.** Anastasiadis and Hatzikiriakos (J. Rheol. 42, 795, 1998) measured W_a by sessile drops for PE melts on steel and on fluoropolymer-coated walls. They found a linear correlation between the critical shear stress for slip onset and W_a, and attribute slip to stress-induced detachment or desorption of chains. — [McMaster record / search abstract](https://experts.mcmaster.ca/scholarly-works/78118)
- **Limit of the linear law.** Larrazabal, Hrymak and Vlachopoulos (Rheol. Acta 2006) found the linear critical-stress–W_a relation valid for W_a < ~30 mN/m. Above that, "a stronger interaction at the interface may induce a cohesive failure" and extrudate distortion. — [Springer record (abstract via search)](https://link.springer.com/article/10.1007/s00397-005-0028-4)
- **Peel tests predict slip.** Hill, Hasegawa and Denn (J. Rheol. 1990, DOI 10.1122/1.550105): peel tests on LLDPE below the processing temperature predicted the onset of melt surface distortion and the form and magnitude of wall slip. The theory of adhesive failure between elastomers and a nonpolymeric surface "provides a framework for the analysis of melt fracture". — [Zhenzhi record](https://data.zhenzhi.com/details/1/987224600)
- **Slip model.** Hatzikiriakos's slip model (Int. Polym. Process. 1993) ties the critical stress for slip onset to the work of adhesion. — [De Gruyter abstract](https://www.degruyterbrill.com/document/doi/10.3139/217.930135/pdf)
- **Extensional flow-to-rupture criterion.**
  - For constant-rate extension of an upper-convected Maxwell liquid, Malkin and Petrie (1997) give a critical Weissenberg number of Wi_c = 0.5. Wagner and coworkers (J. Rheol. 2018) measured Wi_c ≈ 0.5–0.6 across entangled melts and proposed a separate brittle-fracture criterion tied to C–C bond scission. — [DTU repository PDF (search abstract)](https://backend.orbit.dtu.dk/ws/files/142650490/1.4995497.pdf)
  - Wang's group reports a yield-to-rupture transition (disentanglement giving way to chain scission) at a Rouse Weissenberg number of about 9. — [Akron IdeaExchange record](https://ideaexchange.uakron.edu/polymerscience_ideas/589)
  - Wang (Rheol. Acta 2010) argues that Malkin–Petrie's "glass-like" zone begins in the middle of the rubbery plateau. — [bepress record](https://works.bepress.com/shi-qing_wang/49/)
  - These rupture items come from abstracts only.

### Inferences
- **Derived: tangential cap.** By analogy with wall slip, a melt–substrate tie loaded mostly in shear should slip interfacially once its tangential traction exceeds τ_c ~ 0.1 MPa (polyethylene on metal). τ_c scales with W_a when W_a < ~30 mN/m. On high-energy or strongly bonding substrates (W_a > ~30 mN/m), failure moves to a cohesive layer next to the wall. **TPU values must come from the TPU notes.**
- **Derived: the extensional Wi_c ≈ 0.5 is a natural first gate for the simulator.**
  - Below it, the melt in the neck cannot store enough elastic energy to drive an interfacial crack, so it draws (strings).
  - Above it, the material acts as a rubber over the pull time, and the Π comparison of Section 1 decides between interfacial peel and bulk failure (cavitation or fibrils that later rupture or detach).
  - Use the terminal (reptation) time for λ in Wi = λ ε̇. The Rouse-based Wi ~ 9 marks the separate onset of chain-scission rupture.

### Gaps
- No full texts were available for the work-of-adhesion papers, so the slope of the critical-stress–W_a line is not recorded here.
- I found no data on wall-slip critical stress under the transient, normal-dominant loading of a freshly landed bead, as opposed to steady capillary shear.

## 5. Practical rules used in simulations (hot tack, FFF, PSA models) and a proposed rule for the VTP2 bed tie

### Takeaway
I found no FFF or hot-tack simulation that uses a quantitative interfacial-versus-cohesive switch. Hot-tack practice records failure modes empirically. As seal temperature rises the mode moves from adhesive (peel) to cohesive, then to elongation and break, and strength falls again at too high a temperature. The literature in Sections 1–4 is enough to build a two-gate physical rule from rheology the simulator already has: a Weissenberg gate, Wi = λ(T)·ε̇ against about 0.5, then an elasto-adhesive gate, Π = Γ(v,T)/(G'(ω,T)·a) against about 1. In the bulk branch the tie does not break; its force is capped by the melt's bulk capacity and the excess becomes flow.

### Cited Findings
- **Failure modes in heat sealing.** Mode A is seal-adhesive peel, B material-cohesive, C delamination, D material break, E break/tear, F elongation, G peel with elongation (ASTM F88/F1921-type classification). — [Tai et al., J. Appl. Polym. Sci. 131 (2014)](https://onlinelibrary.wiley.com/ai/10.1002/app.40308)
- **Mode sequence with temperature.** In cold tack, adhesive failure appears first at low temperature. As sealing temperature rises, interdiffusion gives partially cohesive and then cohesive failure. In hot tack, failure moves from cohesive to elongation and then to breakage. For 100 % PCR PE films: adhesive and cohesive failure at 90–95 °C, elongation from 100 °C, breakage at 105–110 °C. — [Ilhan et al., Packag. Technol. Sci. 39 (2026)](https://onlinelibrary.wiley.com/ai/10.1002/pts.70106)
- **Hot-tack window.** Hot tack and seal strength are low below the seal initiation temperature (set by chain diffusion and mobility, i.e. Tg or Tm), high within a narrow window, and lower again at high temperature. — [Bamps, Buntinx, Peeters, Packag. Technol. Sci. 36, 507 (2023)](https://onlinelibrary.wiley.com/ai/10.1002/pts.2732)
- **Non-isothermal sticking.** Studies of adhesion are usually isothermal, so their results are "mostly inapplicable to nonisothermal adhesion"; this motivates studying why hot melts fail to stick to cold surfaces (relevant to a melt landing on a cooler bed). — [Treffer & Khinast, Polym. Eng. Sci. 57, 1083 (2017), introduction only](https://onlinelibrary.wiley.com/ai/10.1002/pen.24483)
- **Rate-dependent effective adhesion energy.** Peeling and tack models usually replace W with a speed-dependent apparent energy, w_app(v) = w[1 + β(a_T v)ⁿ] (Gent–Schultz). — [Gent & Petrich 1969 record](https://www.scilit.net/publications/1c18e44c4e890cc6eba8e94f4e50b819); the form was seen in a search excerpt and not re-verified.

### Inferences (proposed simulator rule; all derived, to be calibrated)

**Inputs per bed tie per step:**
- Local interface or melt temperature T, giving the terminal relaxation time λ(T) and G'(ω,T), G''(ω,T) or η(T) (from the TPU rheology notes, with time–temperature shift a_T).
- Pull strain rate at the tie, ε̇ (from the adjacent rod segment, or V/h with V the vertical separation speed of the tie's thread node and h the local bead height).
- Contact half-width a.
- Thermodynamic adhesion energy G0. Order 0.05–0.1 J/m² for a clean physical interface (0.1 J/m² for PDMS/steel); much larger for chemically bonded interfaces (15 J/m² for PDMS on plasma glass).
- The tie's current interfacial capacity F_int.

**Gate 1, Weissenberg:** compute Wi = λ(T)·ε̇.
- If Wi < Wi_c ≈ 0.5 (Malkin–Petrie, measured 0.5–0.6): **liquid branch, the tie holds and the melt flows.**
  - The force the contact can carry is capped by viscous drawing, F_bulk ≈ 3η(T, ε̇)·ε̇·A_neck, or by Poivet's elongational-wall form F ≈ 4ηΩV/h².
  - If the tie force exceeds F_bulk, convert the excess into extension of the tie's rest length at rate ε̇ = σ/(3η). In effect the tie becomes a Maxwell element: spring in series with a dashpot of viscosity 3η.
  - Separation ends only by cohesive thinning of the neck: string formation, then pinch-off when the neck radius reaches a minimum, leaving material on the bed.

**Gate 2, elasto-adhesive (when Wi ≥ 0.5):** compute Π = Γ_eff/(G'(ω)·a), with ω ≈ ε̇ and Γ_eff = G0·[1 + k·tan δ(ω)] (Nase et al. use Γ ≈ G0 tan δ), or a measured Γ(a_T v).
- If Π < Π_c ≈ 1: **interfacial branch.** The tie breaks cleanly when the tie force exceeds F_int. A Griffith/Kendall-type capacity, σ_int ~ √(E·Γ_eff/a) up to an O(1) prefactor, is consistent with Teisseire's σ ≃ √(GW/b). Apply the 100× overload test here.
- If Π ≥ Π_c: **bulk branch.**
  - The tie holds while the material yields. Cap the normal stress at the cavitation or yield level, σ_cav ≈ p_atm + G' (+ γ/R0) (Teisseire), which is about 0.1 MPa plus G' for a soft melt. Alternatively, at low confinement (a/h ~ 1, as for a bead on a bed) treat the bulk as a drawing fibril.
  - Then re-evaluate Π with the fibril radius as the fibril thins and the melt cools.
  - Interfacial release of the fibril foot happens only if strain hardening or cooling raises G' enough to bring Π below Π_c. Otherwise the failure is cohesive (stringing).

**Optional shear gate:** if the tie's tangential traction exceeds about 0.1 MPa (the PE-on-metal order; scale with W_a below about 30 mN/m), allow interfacial slip of the tie.

**Why the 100× overload matters (derived):** in the liquid branch the melt physically cannot transmit a force of 100 × F_int to the interface unless 3ηε̇·A exceeds it. So a large tie overload in the simulator signals that the rod's elastic stretch is not relaxed by melt flow at the anchor; it should not be read automatically as an interfacial break.

**Sensitivity (derived, generic melt numbers, not TPU):** with a = 0.25 mm and G0 = 0.1 J/m², Π < 1 needs G' > 400 Pa for a non-dissipative interface, or G' > 4–400 kPa if Γ_eff = 10–1000 × G0.
- With a Maxwell melt, Π ≈ (Γ/(G a))·(1 + Wi²)/Wi² (from G'(ω) for Maxwell).
- The Deplace-type ratio, tan δ/G' = (1 + Wi²)/(G Wi³), drops below 5×10⁻⁶ Pa⁻¹ only for G > 4×10⁵ Pa at Wi = 1, or G > 2×10⁴ Pa at Wi = 10.
- So over the simulator's ε̇ = 1–100 1/s the predicted mode can flip within a few degrees of cooling. That is why it should be computed per tie from λ(T) and G'(ω,T), not held fixed.

**Calibration hooks:** Π_c (O(1); read the Nase Fig. 7 boundary), k (dissipation multiplier in Γ_eff), and the choice of ω (Nase uses ω = 2πU/b; Teisseire uses Vτ/h0). The Teisseire condition 𝒯 = Vτ/h0 > (h0/a0)(1 + C_el) is a stricter alternative Gate 1 that includes the compliance of whatever pulls on the contact. Here the thread's own axial stiffness plays the role of the machine stiffness K.

### Gaps
- No FFF, hot-tack or PSA simulation papers using a quantitative interfacial-versus-cohesive switch were found in this session. Candidates not read: the Yamaguchi–Creton–Doi "simple model on debonding of soft adhesives" (Soft Matter 2018); the "Nonlinear viscoelastic modeling of adhesive failure for polyacrylate PSAs" preprint ([arXiv:1807.11312](https://arxiv.org/pdf/1807.11312), seen in search only); and Glassmaker–Hui–Yamaguchi–Creton on fibril detachment (EPJE 2008).
- I could not access Gent and Petrich (1969) or Zosel (1985, 1989) to confirm the classical result that uncrosslinked elastomers fail cohesively at low rate or high temperature and interfacially at high rate or low temperature. The transition rates and temperatures are therefore not given here.
- The hot-tack sources classify modes empirically and give no rheological criterion for the transitions.
