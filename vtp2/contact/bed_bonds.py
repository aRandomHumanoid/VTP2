"""Bed adhesion: wetting-gated cohesive anchors between thread and the print bed.

The model follows reports/Thread bed adhesion and deformation.md:

* No slip from first contact. A hot thread does not slide or roll on the bed: the melt does not slip on the wall,
  a weight-sized load drags a molten contact at about 0.1-1 um/s, and every validated falling-thread model
  imposes no slip at the contact. So a vertex that enters bed contact (gap below the barrier range) with its
  skin at or above the tack temperature is anchored where it is in the bed plane, with no preload; its normal
  reference is the barrier's outer edge, so the barrier's own repulsion never loads the anchor. The gate is the thread's own
  skin temperature, not a mean with the bed (which never softens); a thread straight from the nozzle always
  passes it, and only thread that cooled in air for more than about a second touches down cold. Cold contacts
  and non-stick beds keep plain friction.
* Anchor energy, damage frozen within a step (lagged damage):

      E_i = (1 - D_i) [ 1/2 k <dn>_+^2 + 1/2 k |dt|^2 ],   d = x_i - p_i,  dn = d . z,  dt = in-plane part,

  normal term in tension only (the barrier carries compression). With D frozen, each anchor is a convex
  quadratic, so Newton never sees softening.
* Cohesive capacity. Each anchor stands for a bonded area A_i = w_i b_i l_i (wetting degree, contact width,
  the vertex's share of thread length). Strengths sigma (peel) and tau (shear) give force capacities sigma A_i
  and tau A_i; fracture energies G_I A_i and G_II A_i. After every converged step damage follows the mixed-mode
  bilinear law of Camanho and Davila (the form Abaqus uses): quadratic onset in the two forces, linear energy
  interaction to final failure, D never decreasing, linear unloading to the origin. An anchor whose opening
  reaches final failure is removed; its vertex may re-anchor only while its skin is still above the tack
  temperature. While the skin is molten (above the freeze temperature) the contact cannot slide whatever its
  wetting, because the melt does not slip on the bed and creeps only f / (2 eta) under shear (about 0.1 um/s
  here), so only a normal pull can make it give way.
* How a molten contact gives way (reports/TPU melt relaxation and green strength.md). Pulled up, it either
  peels at the interface or yields in the melt and draws a string, whichever needs the smaller stress; the
  adhesion literature finds exactly these two regimes, switched by adhesion energy over stored elastic energy.
  After each step, for each molten anchor, with the melt's moduli from the card's Prony modes at the skin
  temperature and at frequency k_omega times the thread's stretch rate there:

      Gamma = G0 (1 + k_phi tan delta),   s_int = sqrt(3 G' Gamma / a),   s_coh = |G*|,   a = half the strip

  s_int < s_coh: PEEL, bilinear damage with strength s_int and energy Gamma. Otherwise DRAW: no damage; the
  normal force is capped at s_coh times the area by raising the anchor's rest height (the string lengthens by
  the excess), and the anchor lets go once the string's Hencky strain ln(1 + S / a) reaches eps_s. The mode is
  latched and switches only when the ratio crosses 1 by more than a 20% band. Hot contacts pulled slowly draw;
  cooled ones pulled fast peel. molten="peel" and "hold" keep the earlier brackets (damage at every temperature
  with W and sigma; no failure until the skin freezes).
* Wetting and maturation. While the contact is compressive and the skin above the freeze temperature, the
  wetted fraction grows as w <- 1 - (1 - w) exp(-h / tau_w) with the roughness-filling time
  tau_w = eta(T) lambda / Gamma (lambda about 0.3 um for smooth PEI or glass, 20 um for textured PEI). The peel
  energy rises from the work of adhesion W at the freeze temperature to the mature value at the bed
  temperature, linearly in skin temperature (the simplest monotone ramp; no measured basis).
* Contact width. Constant by default (30 um). Optionally each anchor carries a contact half-width a growing by
  Hopper's viscous-cylinder coalescence law plus a viscous Hertz term for the normal line load f:

      da/dt = Gamma / (pi eta) ln(7.1 R / a) (1 - a^2 / a_eq^2) + f R / (2 pi eta a),

  frozen once the viscosity has risen 100-fold, then floored at the rubber's JKR half-width
  (32 W R^2 / (pi E*))^(1/3). The cross-section stays round: the centreline drops only 0.25 a^2 / R, about a
  micron, below the barrier range, so geometry and heat transfer are left unchanged.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp

_PER_BOND = ("a", "p", "k", "w", "half_width", "kappa", "D", "mode", "S")
UNDECIDED, PEEL, DRAW = 0, 1, 2


def hopper_rate(a, R, gamma, eta, a_eq=None, f_n=0.0):
    """Contact half-width growth rate (m/s) of a viscous cylinder of radius R on a flat bed: Hopper's coalescence
    law (fit within 3% for 0.05 <= a/R <= 1) plus the viscous Hertz term for a normal line load f_n (N/m)."""
    a = np.maximum(np.asarray(a, dtype=float), 1e-12)
    a_eq = math.sqrt(2.0) * R if a_eq is None else a_eq
    cap = gamma / (np.pi * eta) * np.log(np.maximum(7.1 * R / a, 1.0)) * np.clip(1.0 - (a / a_eq) ** 2, 0.0, None)
    load = np.maximum(f_n, 0.0) * R / (2.0 * np.pi * eta * a)
    return cap + load


def jkr_half_width(W, R, E_star):
    """Zero-load JKR contact half-width of a cylinder of radius R on a rigid flat (Chaudhury et al. 1996)."""
    return (32.0 * W * R**2 / (np.pi * E_star)) ** (1.0 / 3.0)


def mixed_mode_bilinear(dn, dt, k, Fn_cap, Ft_cap, GI, GII):
    """Mixed opening, onset opening and final opening of the Camanho-Davila bilinear law for one or many ties.

    dn: normal opening (only tension counts), dt: tangential opening magnitude, k: tie stiffness, Fn_cap / Ft_cap:
    force capacities, GI / GII: energies to break (J). Returns (dm, d0, df)."""
    dn = np.maximum(np.asarray(dn, dtype=float), 0.0)
    dt = np.abs(np.asarray(dt, dtype=float))
    k = np.asarray(k, dtype=float)
    tiny = 1e-300
    dm = np.sqrt(dn**2 + dt**2)
    d0n = np.maximum(Fn_cap / k, tiny)
    d0t = np.maximum(Ft_cap / k, tiny)
    open_ = dn > 0.0
    beta = np.where(open_, dt / np.maximum(dn, tiny), 0.0)
    # onset: (Fn / Fn_cap)^2 + (Ft / Ft_cap)^2 = 1 along the current mode ratio
    d0_open = d0n * d0t * np.sqrt((1.0 + beta**2) / (d0t**2 + (beta * d0n) ** 2))
    d0 = np.where(open_, d0_open, d0t)
    # final failure: G_I / G_Ic + G_II / G_IIc = 1 (linear energy interaction)
    GI = np.maximum(GI, tiny)
    GII = np.maximum(GII, tiny)
    df_open = 2.0 * (1.0 + beta**2) / (k * d0) / (1.0 / GI + beta**2 / GII)
    df_shear = 2.0 * GII / (k * d0t)
    df = np.where(open_, df_open, df_shear)
    return dm, d0, np.maximum(df, d0 * (1.0 + 1e-9))


class BedBonds:
    """Cohesive anchors to a horizontal bed at z = z0 (an extra potential for the stepper)."""

    def __init__(self, z0=0.0, sigma=1e5, tau=None, W=0.08, G_mature=10.0, roughness=3e-7, width=3e-5,
                 grow_width=False, molten="mode", k_phi=1.0, k_omega=1.0, eps_s=3.0, band=1.2):
        self.z0 = float(z0)
        self.sigma = float(sigma)                       # Pa, normal (peel) strength of the wetted area
        self.tau = float(sigma if tau is None else tau)  # Pa, shear strength
        self.W = float(W)                               # J/m^2, fresh peel energy at full wetting (G0)
        self.G_mature = float(G_mature)                 # J/m^2, peel energy once cooled to the bed temperature
        self.roughness = float(roughness)               # m, bed roughness the melt must fill (wetting time scale)
        self.width = float(width)                       # m, contact width when it is not grown
        self.grow_width = bool(grow_width)
        if molten not in ("mode", "peel", "hold"):
            raise ValueError("molten must be 'mode', 'peel' or 'hold'")
        self.molten = molten                            # how a molten contact gives way (module docstring)
        self.k_phi = float(k_phi)                       # dissipation multiplier in Gamma = G0 (1 + k_phi tan d)
        self.k_omega = float(k_omega)                   # contact frequency / thread stretch rate
        self.eps_s = float(eps_s)                       # Hencky strain of a drawn string at release
        self.band = float(band)                         # mode latch band on s_int / s_coh
        self.mode = np.zeros(0, dtype=np.int8)          # UNDECIDED, PEEL or DRAW
        self.S = np.zeros(0)                            # m, string drawn from the anchor
        self.a = np.zeros(0, dtype=int)                 # anchored vertex
        self.p = np.zeros((0, 3))                       # anchor point
        self.k = np.zeros(0)                            # N/m, tie stiffness
        self.w = np.zeros(0)                            # wetted fraction of the contact
        self.half_width = np.zeros(0)                   # m, contact half-width (grown mode)
        self.kappa = np.zeros(0)                        # m, largest mixed opening reached
        self.D = np.zeros(0)                            # damage, frozen within a step
        self.formed = 0
        self.broken = 0
        self.broken_molten = 0                          # of those, peeled while the skin was still molten
        self.drawn_off = 0                              # of those, let go after drawing a string (molten, DRAW)
        self.peak_peel_use = 0.0                        # largest normal force / capacity, undamaged anchors w >= 0.5
        self.peak_shear_use = 0.0                       # largest shear force / capacity, same anchors once frozen

    def __len__(self):
        return self.a.size

    # ---------------------------------------------------------------- state

    def contact_width(self):
        return 2.0 * self.half_width if self.grow_width else np.full(self.a.size, self.width)

    def area(self, ell):
        """Bonded area per anchor, w b l (m^2)."""
        return self.w * self.contact_width() * ell[self.a]

    def gaps(self, x, radius):
        return x[:, 2] - self.z0 - radius

    # ---------------------------------------------------------------- formation and evolution

    def detect(self, x, radius, T_skin, T_tack, dhat, k_new, eligible=None, a0=5e-7):
        """Anchor vertices in bed contact (gap < dhat) whose skin is at least T_tack. k_new: tie stiffness per
        vertex (array or scalar). Returns the number of new anchors."""
        touch = (self.gaps(x, radius) < dhat) & (np.asarray(T_skin) >= T_tack)
        if eligible is not None:
            touch &= eligible
        touch[self.a] = False
        idx = np.nonzero(touch)[0]
        if idx.size == 0:
            return 0
        k_new = np.broadcast_to(np.asarray(k_new, dtype=float), (x.shape[0],))[idx]
        m = idx.size
        # anchored where it is in the bed plane; normally at the barrier's outer edge, not at the landing height:
        # inside its range the barrier pushes the vertex up, and an anchor at the landing height would hold
        # against that push, loaded in tension by the barrier itself (to capacity once a load has pressed the
        # vertex deep into the range and then eased). Adhesion engages only once the thread lifts off.
        p = x[idx].copy()
        p[:, 2] = self.z0 + np.asarray(radius, dtype=float)[idx] + dhat
        self.a = np.concatenate([self.a, idx])
        self.p = np.concatenate([self.p, p])
        self.k = np.concatenate([self.k, k_new])
        self.w = np.concatenate([self.w, np.zeros(m)])
        self.half_width = np.concatenate([self.half_width, np.full(m, a0)])
        self.kappa = np.concatenate([self.kappa, np.zeros(m)])
        self.D = np.concatenate([self.D, np.zeros(m)])
        self.mode = np.concatenate([self.mode, np.full(m, UNDECIDED, dtype=np.int8)])
        self.S = np.concatenate([self.S, np.zeros(m)])
        self.formed += m
        return m

    def wet(self, h, x, radius, dhat, T_skin, eta, gamma, T_freeze):
        """Advance the wetted fraction over a step: contacts in compression with a skin above T_freeze fill the
        bed's roughness on the time scale eta lambda / Gamma. eta: viscosity per vertex (Pa s)."""
        if not len(self):
            return
        on = (self.gaps(x, radius)[self.a] < dhat) & (np.asarray(T_skin)[self.a] >= T_freeze)
        tau_w = np.asarray(eta)[self.a] * self.roughness / gamma
        grow = 1.0 - np.exp(-h / np.maximum(tau_w, 1e-300))
        self.w = np.where(on, 1.0 - (1.0 - self.w) * (1.0 - grow), self.w)

    def spread(self, h, R, gamma, eta, f_n, T_skin, eta_freeze, a_floor, substeps=4):
        """Grow the contact half-widths (grown mode only): Hopper plus the load term while the local viscosity is
        below eta_freeze; afterwards the width only rises to the rubber's JKR floor a_floor."""
        if not (self.grow_width and len(self)):
            return
        e = np.asarray(eta)[self.a]
        f = np.asarray(f_n)[self.a]
        live = e < eta_freeze
        a = self.half_width.copy()
        a_eq = math.sqrt(2.0) * R  # equilibrium half-width at a 90 degree contact angle, Hopper's own limit
        dt = h / substeps
        for _ in range(substeps):
            k1 = hopper_rate(a, R, gamma, e, f_n=f)
            k2 = hopper_rate(a + 0.5 * dt * k1, R, gamma, e, f_n=f)
            # the load term holds for a << R only; under the tens of millinewtons a compressed viscous thread
            # presses into the bed it would run past the thread's own width, so the strip is capped at a_eq
            a = np.where(live, np.minimum(a + dt * k2, a_eq), a)
        self.half_width = np.where(live, a, np.maximum(a, a_floor))

    def peel_energy(self, T_skin, T_freeze, T_bed):
        """Peel energy (J/m^2) per anchor: W at and above T_freeze, rising linearly to G_mature at T_bed."""
        Ts = np.asarray(T_skin)[self.a]
        s = np.clip((T_freeze - Ts) / max(T_freeze - T_bed, 1e-9), 0.0, 1.0)
        return self.W + (self.G_mature - self.W) * s

    def openings(self, x):
        d = x[self.a] - self.p
        dn = d[:, 2]
        dt = np.linalg.norm(d[:, :2], axis=1)
        return dn, dt

    def mode_stresses(self, T_skin, rate, moduli):
        """Interfacial crack stress s_int and melt yield stress s_coh (Pa) and the toughness Gamma (J/m^2) of each
        anchor: moduli(T, omega) -> (G', G'') of the melt at the anchor's skin temperature and at k_omega times the
        thread's stretch rate there (floored at 0.1 1/s)."""
        Ts = np.asarray(T_skin)[self.a]
        r = np.maximum(np.abs(np.asarray(rate)[self.a]), 0.1)
        Gp, Gpp = moduli(Ts, self.k_omega * r)
        Gp = np.maximum(Gp, 1e-30)
        Gamma = self.W * (1.0 + self.k_phi * Gpp / Gp)
        a_half = 0.5 * self.contact_width()
        return np.sqrt(3.0 * Gp * Gamma / a_half), np.hypot(Gp, Gpp), Gamma

    def update_damage(self, x, ell, T_skin, T_freeze, T_bed, rate=None, moduli=None):
        """After a converged step: grow damage from the openings reached, never letting it fall; under the mode
        rule, let drawing anchors yield and lengthen their strings; remove anchors that have let go. rate: the
        thread's stretch rate per vertex (1/s) and moduli(T, omega) -> (G', G''), both needed for molten="mode".
        Returns the number removed."""
        if not len(self):
            return 0
        A = np.maximum(self.area(ell), 1e-30)
        G = self.peel_energy(T_skin, T_freeze, T_bed)
        dn, dt = self.openings(x)
        # a molten contact does not slide: the melt does not slip on the bed and creeps only f / (2 eta) under
        # shear, so while the skin is above T_freeze only a normal pull can make it give way; once frozen, both
        # modes count against the wetted area
        molten = np.asarray(T_skin)[self.a] >= T_freeze
        dt = np.where(molten, 0.0, dt)
        sigma = np.full(len(self), self.sigma)
        live = np.ones(len(self), dtype=bool)
        released = np.zeros(len(self), dtype=bool)
        if self.molten == "hold":
            live = ~molten
        elif self.molten == "mode":
            self.mode = np.where(molten, self.mode, PEEL).astype(np.int8)  # frozen contacts peel (maturing)
            if np.any(molten):
                s_int, s_coh, Gamma = self.mode_stresses(T_skin, rate, moduli)
                ratio = s_int / np.maximum(s_coh, 1e-30)
                pick = np.where(ratio < 1.0, PEEL, DRAW)
                latched = np.where(ratio < 1.0 / self.band, PEEL, np.where(ratio > self.band, DRAW, self.mode))
                self.mode = np.where(molten, np.where(self.mode == UNDECIDED, pick, latched), self.mode).astype(np.int8)
                peel = molten & (self.mode == PEEL)
                draw = molten & (self.mode == DRAW)
                sigma = np.where(peel, s_int, sigma)
                G = np.where(peel, Gamma, G)
                # drawing: the foot yields at s_coh; the rest height rises by the opening beyond the yield force
                stiff = np.maximum((1.0 - self.D) * self.k, 1e-30)
                yield_open = s_coh * A / stiff
                excess = np.where(draw, np.maximum(np.maximum(dn, 0.0) - yield_open, 0.0), 0.0)
                self.p[:, 2] += excess
                self.S = self.S + excess
                dn = dn - excess
                released = draw & (np.log1p(self.S / (0.5 * self.contact_width())) >= self.eps_s)
                live = ~draw
        # how close undamaged, mostly wetted anchors come to their capacity (elastic force over force at onset)
        fresh = (self.D == 0.0) & (self.w >= 0.5) & live
        if np.any(fresh):
            self.peak_peel_use = max(self.peak_peel_use, float(np.max(
                self.k[fresh] * np.maximum(dn[fresh], 0.0) / (sigma[fresh] * A[fresh]))))
            self.peak_shear_use = max(self.peak_shear_use, float(np.max(
                self.k[fresh] * dt[fresh] / (self.tau * A[fresh]))))
        dm, d0, df = mixed_mode_bilinear(dn, dt, self.k, sigma * A, self.tau * A, G * A, G * A)
        self.kappa = np.where(live, np.maximum(self.kappa, dm), self.kappa)
        kap = self.kappa
        D_new = np.where(kap > d0, df * (kap - d0) / np.maximum(kap * (df - d0), 1e-300), 0.0)
        self.D = np.where(live, np.maximum(self.D, np.clip(D_new, 0.0, 1.0)), self.D)
        peeled = live & (kap >= df)
        gone = peeled | released
        n = int(np.count_nonzero(gone))
        if n:
            self.broken_molten += int(np.count_nonzero(peeled & molten))
            self.drawn_off += int(np.count_nonzero(released))
            self._keep(~gone)
            self.broken += n
        return n

    def forces(self, x):
        """Normal (tension) and tangential force magnitudes each anchor carries at x."""
        dn, dt = self.openings(x)
        s = (1.0 - self.D) * self.k
        return s * np.maximum(dn, 0.0), s * dt

    # ---------------------------------------------------------------- mechanics (damage frozen)

    def energy(self, x):
        if not len(self):
            return 0.0
        dn, dt = self.openings(x)
        s = (1.0 - self.D) * self.k
        return 0.5 * float(np.sum(s * (np.maximum(dn, 0.0) ** 2 + dt**2)))

    def gradient_hessian(self, x):
        n = x.shape[0]
        g = np.zeros((n, 3))
        if not len(self):
            return g.ravel(), sp.csr_matrix((3 * n, 3 * n))
        d = x[self.a] - self.p
        s = (1.0 - self.D) * self.k
        tension = d[:, 2] > 0.0
        f = s[:, None] * d
        f[:, 2] = np.where(tension, f[:, 2], 0.0)
        np.add.at(g, self.a, f)
        diag = np.stack([s, s, np.where(tension, s, 0.0)], axis=1)
        idx = (3 * self.a[:, None] + np.arange(3)[None, :]).ravel()
        H = sp.csr_matrix((diag.ravel(), (idx, idx)), shape=(3 * n, 3 * n))
        return g.ravel(), H

    # ---------------------------------------------------------------- index maintenance

    def _keep(self, mask):
        for name in _PER_BOND:
            setattr(self, name, getattr(self, name)[mask])

    def remap_split(self, j_edge):
        """After Rod.split_edge(j): vertex indices > j shift up by one (the new vertex is not anchored)."""
        self.a = np.where(self.a > j_edge, self.a + 1, self.a)

    def remap_merge(self, i):
        """After Rod.merge_vertex(i): the anchor on vertex i is dropped (its neighbours' lengths, and so their
        bonded areas, grow to cover it); indices above i shift down by one."""
        self._keep(self.a != i)
        self.a = np.where(self.a > i, self.a - 1, self.a)

    def remap_insert_before_last(self, n_old):
        """After Rod.insert_before_last on a rod of n_old vertices: the old last vertex moves up by one."""
        last = n_old - 1
        self.a = np.where(self.a == last, last + 1, self.a)
