"""Welds between touching strands: formation at the interface temperature, attachment, neck growth,
healing and strength.

The model follows reports/Strand weld strength vs temperature.md:

* Formation. Two strands of one material meet at the mean of their skin temperatures (equal thermal
  effusivities), so a weld forms when two contact-eligible vertices of different thread segments are within
  contact range and 0.5 (T_i + T_j) >= T_weld. A very hot new strand therefore welds to a cooler old one as
  long as the interface is hot enough; below T_weld the contact stays frictional.
* Attachment. A hot line contact resists sliding and separation from first contact (wetting, adhesion and
  viscous drag exceed deposition loads by orders of magnitude), so a weld holds from birth with stiffness
  k_attach, without waiting for its neck to grow. It is a tie on the full relative position,
  1/2 k |(x_i - x_j) - r_ij|^2 with r_ij the offset at formation, which resists sliding to first order
  (a distance spring would resist it only to second order).
* Neck. The neck radius y = a sin(theta) grows by the Pokluda model (the corrected Frenkel model that
  Bellehumeur applied to FFF filaments) with the viscosity at the interface temperature:

      d theta / dt = Gamma / (a mu) * 2^(-5/3) cos(theta) sin(theta) (2 - cos theta)^(1/3)
                     / ((1 - cos theta) (1 + cos theta)^(1/3)),

  with a the thread radius and Gamma the surface tension; for small theta, theta^2 = Gamma t / (a mu).
  Once the neck is load-bearing its stiffness, from the neck area and the current solid modulus, takes over
  from k_attach. The neck area is also the heat-conduction area between the strands.
* Healing. Interdiffusion is tracked by an equivalent healing time at the shift factor's reference
  temperature, t_e = integral of dt / a_T(T_interface), accumulated by the driver while the interface is
  above T_weld (Yang-Pitchumani). The degree of healing is D_h = min(1, (t_e / t_full)^(1/4)).
* Strength. Each weld carries a capacity f_max = strength * D_h * neck area, where strength is the bulk
  tensile strength times the fraction FFF welds reach (40-85%). A weld whose interface has cooled below
  T_weld is permanent (failure of set welds is for the virtual peel test, not built yet).
* Pulled apart while hot (enable with set_failure), a weld gives way like a molten bed contact
  (reports/TPU melt relaxation and green strength.md): it peels along its interface or the melt yields and
  draws a string, whichever needs the smaller stress. Both sides are the same melt, so the interface is weak
  only until it heals: its fracture energy rises from the work of cohesion 2 gamma toward the debonding energy
  of a healed molten neck as D_h^2 (Wool: strength ~ D_h, energy ~ D_h^2),

      G_int = W_coh + (G_heal - W_coh) D_h^2,   Gamma = G_int (1 + k_phi tan delta),
      s_int = sqrt(3 G' Gamma / a_c),   s_coh = |G*|,

  with the melt's moduli at the interface temperature and at k_omega times the faster stretch rate of the two
  vertices, and a_c the contact radius (the neck radius, never below a floor set by the instant contact).
  PEEL: lagged bilinear damage on the separating opening with strength s_int and energy Gamma. DRAW: the tie
  force along the contact normal is capped at s_coh times the contact area by lengthening the rest offset (the
  string), released once ln(1 + S / a_c) reaches eps_s. A hot strand on a hot strand heals in milliseconds
  and draws; a hot strand landing on a cooler one forms a barely healed interface that can peel.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree


def pokluda_rate(theta, gamma, a, mu):
    c, s = np.cos(theta), np.sin(theta)
    num = 2.0 ** (-5.0 / 3.0) * c * s * (2.0 - c) ** (1.0 / 3.0)
    den = (1.0 - c) * (1.0 + c) ** (1.0 / 3.0)
    return gamma / (a * mu) * num / np.maximum(den, 1e-300)


_PER_WELD = ("i", "j", "r", "theta", "a", "k", "te", "D", "kappa", "mode", "S")
UNDECIDED, PEEL, DRAW = 0, 1, 2


class Welds:
    def __init__(self, exclude=16, theta0=1e-3, k_scale=1.0, k_attach=0.0, t_full=1.0, strength=float("nan")):
        self.i = np.zeros(0, dtype=int)
        self.j = np.zeros(0, dtype=int)
        self.r = np.zeros((0, 3))       # x_i - x_j when the weld formed
        self.theta = np.zeros(0)        # neck angle
        self.a = np.zeros(0)            # thread radius at the weld
        self.k = np.zeros(0)            # N/m, tie stiffness
        self.te = np.zeros(0)           # s, equivalent healing time at the shift reference temperature
        self.exclude = int(exclude)     # vertices closer than this along the thread never weld
        self.theta0 = float(theta0)
        self.k_scale = float(k_scale)
        self.k_attach = float(k_attach)  # N/m, stiffness from first contact
        self.t_full = float(t_full)      # s, equivalent time to full healing
        self.strength = float(strength)  # Pa, achievable weld strength (fraction of bulk times bulk)
        self.D = np.zeros(0)            # damage of a peeling weld, frozen within a step
        self.kappa = np.zeros(0)        # m, largest separating opening reached
        self.mode = np.zeros(0, dtype=np.int8)
        self.S = np.zeros(0)            # m, string drawn between the strands
        self.failure = None             # hot-weld failure parameters (set_failure); None: permanent welds
        self.peeled = 0
        self.drawn_off = 0

    def set_failure(self, W_coh, G_heal, k_phi=1.0, k_omega=1.0, eps_s=3.0, band=1.2, a_floor=1.5e-5):
        """Let hot welds give way by peeling or drawing (module docstring). W_coh: fracture energy of a fresh,
        unhealed interface (2 gamma); G_heal: of a healed molten neck at printing rates (J/m^2); a_floor: the
        smallest contact radius (the instant contact, before the neck grows)."""
        self.failure = dict(W_coh=float(W_coh), G_heal=float(G_heal), k_phi=float(k_phi), k_omega=float(k_omega),
                            eps_s=float(eps_s), band=float(band), a_floor=float(a_floor))

    def __len__(self):
        return self.i.size

    @property
    def L0(self):
        return np.linalg.norm(self.r, axis=1)

    @property
    def neck_radius(self):
        return self.a * np.sin(self.theta)

    @property
    def neck_area(self):
        return np.pi * self.neck_radius**2

    @property
    def healing(self):
        """Degree of healing D_h in [0, 1]."""
        return np.minimum(1.0, (np.maximum(self.te, 0.0) / self.t_full) ** 0.25)

    @property
    def capacity(self):
        """Load capacity f_max = strength * D_h * neck area (N), at the bulk strength the card gives."""
        return self.strength * self.healing * self.neck_area

    # ---------------------------------------------------------------- formation, growth, healing

    def detect(self, x, T_skin, T_weld, radius, dhat, eligible=None):
        """Create welds between vertex pairs in contact range whose interface temperature, the mean of the two
        skin temperatures, is at least T_weld. Returns the number created."""
        T = np.asarray(T_skin, dtype=float)
        if T.size < 2:
            return 0
        # a pair can reach the mean only if its colder vertex is at least 2 T_weld - (hottest skin)
        cand = T >= 2.0 * T_weld - float(T.max())
        if eligible is not None:
            cand &= eligible
        idx = np.nonzero(cand)[0]
        if idx.size < 2:
            return 0
        reach = 2.0 * float(np.max(radius[idx])) + 2.0 * dhat
        pairs = cKDTree(x[idx]).query_pairs(reach, output_type="ndarray")
        if pairs.size == 0:
            return 0
        a, b = idx[pairs[:, 0]], idx[pairs[:, 1]]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        d = np.linalg.norm(x[lo] - x[hi], axis=1)
        ok = (hi - lo) > self.exclude
        ok &= d <= radius[lo] + radius[hi] + 2.0 * dhat
        ok &= 0.5 * (T[lo] + T[hi]) >= T_weld
        lo, hi, d = lo[ok], hi[ok], d[ok]
        if lo.size == 0:
            return 0
        existing = set(zip(self.i.tolist(), self.j.tolist()))
        # one weld per touching neighbourhood: skip a pair if a weld already joins vertices within
        # `spacing` of both ends (adjacent vertex pairs of one crossing share a neck)
        spacing = max(1, self.exclude // 4)
        near = {}
        for a_, b_ in existing:
            near.setdefault(a_ // spacing, set()).add(b_ // spacing)
        new = []
        for p, q, _ in sorted(zip(lo, hi, d), key=lambda t: t[2]):
            key_p, key_q = int(p) // spacing, int(q) // spacing
            if (int(p), int(q)) in existing or key_q in near.get(key_p, ()):
                continue
            new.append((int(p), int(q)))
            near.setdefault(key_p, set()).add(key_q)
        if not new:
            return 0
        p, q = (np.array(c, dtype=int) for c in zip(*new))
        m = p.size
        self.i = np.concatenate([self.i, p])
        self.j = np.concatenate([self.j, q])
        self.r = np.concatenate([self.r, x[p] - x[q]])
        self.theta = np.concatenate([self.theta, np.full(m, self.theta0)])
        self.a = np.concatenate([self.a, 0.5 * (radius[p] + radius[q])])
        self.k = np.concatenate([self.k, np.full(m, self.k_attach)])
        self.te = np.concatenate([self.te, np.zeros(m)])
        self.D = np.concatenate([self.D, np.zeros(m)])
        self.kappa = np.concatenate([self.kappa, np.zeros(m)])
        self.mode = np.concatenate([self.mode, np.full(m, UNDECIDED, dtype=np.int8)])
        self.S = np.concatenate([self.S, np.zeros(m)])
        return m

    def grow(self, h, gamma, mu_pair, substeps=10):
        """Advance neck angles with the Pokluda model; mu_pair: viscosity at each weld (Pa s)."""
        if len(self) == 0:
            return
        th = self.theta.copy()
        dt = h / substeps
        for _ in range(substeps):  # RK2 per substep; the rate is singular only at theta = 0
            k1 = pokluda_rate(th, gamma, self.a, mu_pair)
            k2 = pokluda_rate(np.minimum(th + 0.5 * dt * k1, 0.5 * np.pi), gamma, self.a, mu_pair)
            th = np.minimum(th + dt * k2, 0.5 * np.pi)
        self.theta = th

    def heal(self, h, rate):
        """Advance the equivalent healing time: rate = 1 / a_T(T_interface) while the interface can heal,
        0 otherwise (per weld)."""
        if len(self):
            self.te = self.te + h * np.asarray(rate, dtype=float)

    def set_stiffness(self, modulus_pair):
        """Tie stiffness: the bond stiffness E A_neck / L0 from the neck area and the local modulus (Pa), never
        below the attachment stiffness a weld has from first contact."""
        if len(self):
            bond = self.k_scale * modulus_pair * self.neck_area / np.maximum(self.L0, 1e-12)
            self.k = np.maximum(bond, self.k_attach)

    def update_failure(self, x, T_skin, T_weld, rate, moduli):
        """After a converged step, for hot welds (interface at or above T_weld): pick PEEL or DRAW by the stress
        rule, grow damage of peeling welds, let drawing welds yield and lengthen their strings, and remove welds
        that have let go. rate: the thread's stretch rate per vertex (1/s); moduli(T, omega) -> (G', G'').
        Returns the number removed. Does nothing unless set_failure was called."""
        p = self.failure
        if p is None or not len(self):
            return 0
        self._ensure_state()
        T = np.asarray(T_skin, dtype=float)
        Ti = 0.5 * (T[self.i] + T[self.j])
        hot = Ti >= T_weld
        if not np.any(hot):
            return 0
        L = np.maximum(self.L0, 1e-12)
        n = self.r / L[:, None]                                      # contact normal at formation
        d = x[self.i] - x[self.j]
        dn = np.einsum("ij,ij->i", d, n) - L                         # separating opening
        a_c = np.maximum(self.neck_radius, p["a_floor"])
        A = np.pi * a_c**2
        r_w = np.maximum(np.maximum(np.abs(np.asarray(rate))[self.i], np.abs(np.asarray(rate))[self.j]), 0.1)
        Gp, Gpp = moduli(Ti, p["k_omega"] * r_w)
        Gp = np.maximum(Gp, 1e-30)
        G_int = p["W_coh"] + (p["G_heal"] - p["W_coh"]) * self.healing**2
        Gamma = G_int * (1.0 + p["k_phi"] * Gpp / Gp)
        s_int = np.sqrt(3.0 * Gp * Gamma / a_c)
        s_coh = np.hypot(Gp, Gpp)
        ratio = s_int / np.maximum(s_coh, 1e-30)
        pick = np.where(ratio < 1.0, PEEL, DRAW)
        latched = np.where(ratio < 1.0 / p["band"], PEEL, np.where(ratio > p["band"], DRAW, self.mode))
        self.mode = np.where(hot, np.where(self.mode == UNDECIDED, pick, latched), self.mode).astype(np.int8)
        peel = hot & (self.mode == PEEL)
        draw = hot & (self.mode == DRAW)
        stiff = np.maximum((1.0 - self.D) * self.k, 1e-30)
        # drawing: the neck yields at s_coh; the rest offset lengthens by the opening beyond the yield force
        excess = np.where(draw, np.maximum(np.maximum(dn, 0.0) - s_coh * A / stiff, 0.0), 0.0)
        self.r = self.r + excess[:, None] * n
        self.S = self.S + excess
        released = draw & (np.log1p(self.S / a_c) >= p["eps_s"])
        # peeling: isotropic bilinear damage on the separating opening, strength s_int, energy Gamma
        d0 = s_int * A / np.maximum(self.k, 1e-30)
        df = np.maximum(2.0 * Gamma / np.maximum(s_int, 1e-30), d0 * (1.0 + 1e-9))
        self.kappa = np.where(peel, np.maximum(self.kappa, np.maximum(dn, 0.0)), self.kappa)
        kap = self.kappa
        D_new = np.where(kap > d0, df * (kap - d0) / np.maximum(kap * (df - d0), 1e-300), 0.0)
        self.D = np.where(peel, np.maximum(self.D, np.clip(D_new, 0.0, 1.0)), self.D)
        peeled = peel & (kap >= df)
        gone = peeled | released
        m = int(np.count_nonzero(gone))
        if m:
            self.peeled += int(np.count_nonzero(peeled))
            self.drawn_off += int(np.count_nonzero(released))
            self._keep(~gone)
        return m

    # ---------------------------------------------------------------- bond mechanics

    def _ensure_state(self):
        """Give welds assembled by hand (arrays set directly) zero damage and no string."""
        m = len(self)
        if self.D.shape != (m,):
            self.D, self.kappa, self.S = np.zeros(m), np.zeros(m), np.zeros(m)
            self.mode = np.full(m, UNDECIDED, dtype=np.int8)

    def _k_eff(self):
        self._ensure_state()
        return (1.0 - self.D) * self.k

    def energy(self, x):
        if len(self) == 0:
            return 0.0
        e = (x[self.i] - x[self.j]) - self.r
        return 0.5 * float(np.sum(self._k_eff() * np.sum(e * e, axis=1)))

    def gradient_hessian(self, x):
        n = x.shape[0]
        g = np.zeros((n, 3))
        if len(self) == 0:
            return g.ravel(), sp.csr_matrix((3 * n, 3 * n))
        k_eff = self._k_eff()
        f = k_eff[:, None] * ((x[self.i] - x[self.j]) - self.r)
        np.add.at(g, self.i, f)
        np.add.at(g, self.j, -f)
        # constant Hessian: k I3 on the (i, i) and (j, j) blocks, -k I3 on (i, j) and (j, i)
        rows, cols, vals = [], [], []
        for a, b, sgn in ((self.i, self.i, 1.0), (self.j, self.j, 1.0), (self.i, self.j, -1.0), (self.j, self.i, -1.0)):
            rows.append((3 * a[:, None] + np.arange(3)[None, :]).ravel())
            cols.append((3 * b[:, None] + np.arange(3)[None, :]).ravel())
            vals.append(np.repeat(sgn * k_eff, 3))
        H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * n, 3 * n))
        return g.ravel(), H

    # ---------------------------------------------------------------- index maintenance

    def _keep(self, mask):
        self._ensure_state()
        for name in _PER_WELD:
            setattr(self, name, getattr(self, name)[mask])

    def remap_split(self, j_edge):
        """After Rod.split_edge(j): vertex indices > j shift up by one."""
        self.i = np.where(self.i > j_edge, self.i + 1, self.i)
        self.j = np.where(self.j > j_edge, self.j + 1, self.j)

    def remap_merge(self, i, dx=None):
        """After Rod.merge_vertex(i): indices above i shift down by one. dx = x[i - 1] - x[i] taken before the
        merge moves welds on vertex i to vertex i - 1 with their offsets shifted, so each keeps its current
        deformation and force; without dx those welds are dropped."""
        on_i, on_j = self.i == i, self.j == i
        if dx is None:
            self._keep(~(on_i | on_j))
        else:
            dx = np.asarray(dx, dtype=float)
            self.r = self.r + on_i[:, None] * dx[None, :] - on_j[:, None] * dx[None, :]
            self.i = np.where(on_i, i - 1, self.i)
            self.j = np.where(on_j, i - 1, self.j)
        self.i = np.where(self.i > i, self.i - 1, self.i)
        self.j = np.where(self.j > i, self.j - 1, self.j)
        keep = self.i != self.j
        seen, first = set(), np.zeros(len(self), dtype=bool)
        for m, pair in enumerate(zip(self.i.tolist(), self.j.tolist())):
            if keep[m] and pair not in seen:
                seen.add(pair)
                first[m] = True
        self._keep(first)  # a moved weld may now duplicate one already on vertex i - 1

    def remap_insert_before_last(self, n_old):
        """After Rod.insert_before_last on a rod of n_old vertices: the old last vertex moves up by one."""
        last = n_old - 1
        self.i = np.where(self.i == last, last + 1, self.i)
        self.j = np.where(self.j == last, last + 1, self.j)

    def contacts(self):
        """(i, j, neck area) triples for contact heat conduction."""
        return list(zip(self.i.tolist(), self.j.tolist(), self.neck_area.tolist()))
