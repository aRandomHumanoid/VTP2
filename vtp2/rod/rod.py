"""A discrete rod: state, viscoelastic material modes, and assembly of energy, gradient and Hessian.

Degrees of freedom q = (x_0 .. x_{n-1} flattened, theta_0 .. theta_{n-2}): 3n vertex coordinates
followed by n-1 edge twist angles, 4n - 1 values in all.

Material: M Maxwell modes per strain (stretch, two curvatures, twist). Mode k has modulus E_k (shear
G_k for twist), relaxation time lambda_k (inf for a purely elastic mode) and a relaxed reference strain
s_bar_k per element that creeps toward the current strain:

    sigma = sum_k E_k (s - s_bar_k),    d s_bar_k / dt = (s - s_bar_k) / lambda_k.

Within a step the strain is taken to vary linearly, which integrates the creep exactly
(recursive convolution). Each mode then acts during the step as a spring of stiffness a_k E_k with an
effective rest strain s*_k, with a_k = (lambda/h)(1 - exp(-h/lambda)), so the step stays a minimization.
One fast mode (lambda << h, E lambda = mu) is the Newtonian viscous thread of Discrete Viscous Threads.
A mode's modulus can also change over time (mod_s, mod_b multipliers); set_mode_modulus grows a solidifying mode
stress-free in the current shape.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from . import energies as en
from .frames import advance_frames, init_reference_frames


def _relax_factors(h, lam):
    """a = (lam/h)(1 - exp(-h/lam)) and decay = exp(-h/lam), with lam = inf giving (1, 1)."""
    lam = np.asarray(lam, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        r = np.where(np.isinf(lam), 0.0, h / lam)
        decay = np.exp(-r)
        a = np.where(r > 1e-8, (1.0 - decay) / np.where(r > 0, r, 1.0), 1.0 - 0.5 * r)
    return a, decay


class Rod:
    def __init__(self, x, radius, density, E, G, relax=None, natural="straight", conserve_volume=False):
        x = np.asarray(x, dtype=float)
        n = x.shape[0]
        if n < 3:
            raise ValueError("a rod needs at least 3 vertices")
        self.x = x.copy()
        self.v = np.zeros_like(x)
        self.theta = np.zeros(n - 1)
        self.a1, self.tan = init_reference_frames(x)
        self.ref_twist = np.zeros(n - 2)
        self.ebar = np.linalg.norm(np.diff(x, axis=0), axis=1)
        self.radius = np.broadcast_to(np.asarray(radius, dtype=float), (n - 1,)).copy()
        self.volume = np.pi * self.radius**2 * self.ebar
        self.conserve_volume = conserve_volume
        self.radius_cap = 3.0
        # contact geometry (bed distance) uses this per-vertex radius when set; self-contact uses a fixed
        # thickness. Stiffness and mass always follow the current, volume-conserving radius.
        self.contact_radius = None
        self.density = float(density)
        self.E = np.atleast_1d(np.asarray(E, dtype=float))
        self.G = np.atleast_1d(np.asarray(G, dtype=float))
        if self.E.shape != self.G.shape:
            raise ValueError("E and G need one value per mode")
        M = self.E.size
        lam = np.full(M, np.inf) if relax is None else np.atleast_1d(np.asarray(relax, dtype=float))
        if lam.shape != (M,):
            raise ValueError("relax needs one value per mode")
        # per-element, per-mode relaxation times and modulus multipliers (temperature and solid fraction act here)
        self.relax_s = np.tile(lam, (n - 1, 1))
        self.relax_b = np.tile(lam, (n - 2, 1))
        self.mod_s = np.ones((n - 1, M))
        self.mod_b = np.ones((n - 2, M))
        # relaxed reference strains s_bar per mode
        self.epsbar = np.zeros((n - 1, M))
        self.kbar = np.zeros((n - 2, M, 2))
        self.mbar = np.zeros((n - 2, M))
        self._build_topology()
        self.prepare_step(None)
        if natural == "initial":
            _, k1, k2, m, _ = self.strains(self.q())
            self.kbar[:] = np.stack([k1, k2], axis=1)[:, None, :]
            self.mbar[:] = m[:, None]
            self.prepare_step(None)
        elif natural != "straight":
            raise ValueError("natural must be 'straight' or 'initial'")

    # ------------------------------------------------------------------ construction

    @classmethod
    def straight(cls, start, direction, length, n_edges, **kw):
        d = np.asarray(direction, dtype=float)
        d = d / np.linalg.norm(d)
        s = np.linspace(0.0, length, n_edges + 1)
        x = np.asarray(start, dtype=float)[None, :] + s[:, None] * d[None, :]
        return cls(x, **kw)

    def _build_topology(self):
        n = self.n
        j = np.arange(n - 1)
        self.s_dofs = np.stack([3 * j + k for k in range(6)], axis=1)
        i = np.arange(1, n - 1)
        xs = np.stack([3 * (i - 1) + k for k in range(9)], axis=1)
        ts = np.stack([3 * n + i - 1, 3 * n + i], axis=1)
        self.b_dofs = np.concatenate([xs, ts], axis=1)
        self._s_rows = np.repeat(self.s_dofs, 6, axis=1).ravel()
        self._s_cols = np.tile(self.s_dofs, (1, 6)).ravel()
        self._b_rows = np.repeat(self.b_dofs, 11, axis=1).ravel()
        self._b_cols = np.tile(self.b_dofs, (1, 11)).ravel()

    # ------------------------------------------------------------------ sizes and derived quantities

    @property
    def n(self):
        return self.x.shape[0]

    @property
    def ndof(self):
        return 4 * self.n - 1

    @property
    def M(self):
        return self.E.size

    @property
    def area(self):
        return np.pi * self.radius**2

    @property
    def ell(self):
        return 0.5 * (self.ebar[:-1] + self.ebar[1:])

    @property
    def mass(self):
        me = self.density * self.volume
        m = np.zeros(self.n)
        m[:-1] += 0.5 * me
        m[1:] += 0.5 * me
        return m

    def vertex_radius(self):
        r = np.empty(self.n)
        r[0], r[-1] = self.radius[0], self.radius[-1]
        r[1:-1] = 0.5 * (self.radius[:-1] + self.radius[1:])
        return r

    def _interior_radius(self):
        return 0.5 * (self.radius[:-1] + self.radius[1:])

    def stiffness(self):
        """Full (unrelaxed) per-mode stiffnesses: ks (n-1, M), EI (n-2, M), GJ (n-2, M)."""
        r = self._interior_radius()
        ks = self.area[:, None] * self.E[None, :] * self.mod_s
        EI = (np.pi * r**4 / 4.0)[:, None] * self.E[None, :] * self.mod_b
        GJ = (np.pi * r**4 / 2.0)[:, None] * self.G[None, :] * self.mod_b
        return ks, EI, GJ

    # ------------------------------------------------------------------ DOF packing

    def q(self):
        return np.concatenate([self.x.ravel(), self.theta])

    def split(self, q):
        n = self.n
        return q[: 3 * n].reshape(n, 3), q[3 * n:]

    def position_dofs(self, vertices):
        v = np.asarray(vertices, dtype=int)
        return (3 * v[:, None] + np.arange(3)[None, :]).ravel()

    def twist_dofs(self, edges):
        return 3 * self.n + np.asarray(edges, dtype=int)

    def _local(self, q):
        x, th = self.split(q)
        ys = np.concatenate([x[:-1], x[1:]], axis=1)
        yb = np.concatenate([x[:-2], x[1:-1], x[2:], th[:-1, None], th[1:, None]], axis=1)
        return ys, yb

    def _bend_frame_args(self):
        a1o = np.stack([self.a1[:-1], self.a1[1:]], axis=1)
        to = np.stack([self.tan[:-1], self.tan[1:]], axis=1)
        return a1o, to

    # ------------------------------------------------------------------ step preparation (Maxwell modes)

    def prepare_step(self, h):
        """Set the effective per-step stiffness and rest strains of every mode.

        Must be called once at the start of each time step (and after any topology change).
        h=None means purely elastic evaluation (no relaxation).
        """
        if self.conserve_volume:
            lengths = np.linalg.norm(np.diff(self.x, axis=0), axis=1)
            r_free = np.sqrt(self.volume / (np.pi * lengths))
            r_nominal = np.sqrt(self.volume / (np.pi * self.ebar))
            # beyond a few times the nominal radius a crushed edge is no longer a rod; cap the thickening
            self.radius = np.minimum(r_free, self.radius_cap * r_nominal)
        ks, EI, GJ = self.stiffness()
        if h is None:
            self._eff = (ks, self.epsbar, EI, self.kbar, GJ, self.mbar)
            self._relax = None
            return
        eps_n, k1_n, k2_n, m_n, _ = self.strains(self.q(), use_eff=False)
        a_s, d_s = _relax_factors(h, self.relax_s)
        a_b, d_b = _relax_factors(h, self.relax_b)
        # effective rest s* = s_n - decay (s_n - s_bar_n) / a
        eps_star = eps_n[:, None] - d_s * (eps_n[:, None] - self.epsbar) / a_s
        kn = np.stack([k1_n, k2_n], axis=1)[:, None, :]
        k_star = kn - d_b[:, :, None] * (kn - self.kbar) / a_b[:, :, None]
        m_star = m_n[:, None] - d_b * (m_n[:, None] - self.mbar) / a_b
        self._eff = (ks * a_s, eps_star, EI * a_b, k_star, GJ * a_b, m_star)
        self._relax = (a_s, a_b)

    def set_mode_modulus(self, k, mod_s, mod_b, stress_free_growth=True):
        """Set mode k's modulus multipliers on the stretch elements (per edge) and the bend-twist elements (per
        interior vertex).

        With stress_free_growth (a solidifying mode), modulus the mode gains is born stress-free in the current shape
        (Bazant & Prasannan 1989): where a multiplier grows from m_old to m_new, the mode's rest strains move toward
        the current strains s by (m_new - m_old) / m_new, which leaves its stress m (s - s_bar) unchanged at that
        moment; where it falls, the stress falls with it. A mode that grows from zero starts with s_bar = s, so new
        material, extruded straight or bent, carries no memory of the shape it had before it solidified. Without it,
        the mode's stress is m times all the strain since its rest state (a secant law)."""
        mod_s = np.asarray(mod_s, dtype=float)
        mod_b = np.asarray(mod_b, dtype=float)
        if stress_free_growth:
            old_s, old_b = self.mod_s[:, k], self.mod_b[:, k]
            gs = np.where(mod_s > old_s, (mod_s - old_s) / np.where(mod_s > 0, mod_s, 1.0), 0.0)
            gb = np.where(mod_b > old_b, (mod_b - old_b) / np.where(mod_b > 0, mod_b, 1.0), 0.0)
            if np.any(gs > 0) or np.any(gb > 0):
                eps, k1, k2, m, _ = self.strains(self.q())
                self.epsbar[:, k] += gs * (eps - self.epsbar[:, k])
                kk = np.stack([k1, k2], axis=1)
                self.kbar[:, k, :] += gb[:, None] * (kk - self.kbar[:, k, :])
                self.mbar[:, k] += gb * (m - self.mbar[:, k])
        self.mod_s[:, k] = mod_s
        self.mod_b[:, k] = mod_b

    # ------------------------------------------------------------------ energy

    def elastic(self, q, value_only=False, psd=True):
        """Elastic (incremental) energy; with value_only=False also the gradient and sparse Hessian."""
        ys, yb = self._local(q)
        a1o, to = self._bend_frame_args()
        ks, epsr, EI, kr, GJ, mr = self._eff
        if value_only:
            es = en.stretch_vgh(ys, self.ebar, ks, epsr, value_only=True)
            eb = en.bend_vgh(yb, a1o, to, self.ref_twist, self.ell, EI, kr, GJ, mr, value_only=True)
            return es + eb
        es, gs, hs = en.stretch_vgh(ys, self.ebar, ks, epsr)
        eb, gb, hb = en.bend_vgh(yb, a1o, to, self.ref_twist, self.ell, EI, kr, GJ, mr)
        if psd:
            hs = en.project_psd(hs)
            hb = en.project_psd(hb)
        nd = self.ndof
        g = np.bincount(self.s_dofs.ravel(), gs.ravel(), minlength=nd)
        g += np.bincount(self.b_dofs.ravel(), gb.ravel(), minlength=nd)
        rows = np.concatenate([self._s_rows, self._b_rows])
        cols = np.concatenate([self._s_cols, self._b_cols])
        vals = np.concatenate([hs.ravel(), hb.ravel()])
        H = sp.csr_matrix((vals, (rows, cols)), shape=(nd, nd))
        return es + eb, g, H

    def strains(self, q, use_eff=True):
        """Axial strain per edge, and (k1, k2, m, reference twist) per interior vertex."""
        ys, yb = self._local(q)
        a1o, to = self._bend_frame_args()
        eps = en.stretch_strains(ys, self.ebar)
        k1, k2, m, ref = en.bend_strains(yb, a1o, to, self.ref_twist)
        return eps, k1, k2, m, ref

    def stresses(self, q=None):
        """Per-mode generalized stresses at q (default: current state), with the full moduli."""
        q = self.q() if q is None else q
        eps, k1, k2, m, _ = self.strains(q)
        ks, EI, GJ = self.stiffness()
        s_ax = ks * (eps[:, None] - self.epsbar)
        kk = np.stack([k1, k2], axis=1)[:, None, :]
        s_b = EI[:, :, None] * (kk - self.kbar) / self.ell[:, None, None]
        s_t = GJ * (m[:, None] - self.mbar) / self.ell[:, None]
        return s_ax, s_b, s_t

    # ------------------------------------------------------------------ time stepping

    def commit(self, q_new, h):
        """Accept a converged step: internal variables, velocities, reference frames, reference twist."""
        x_new, th_new = self.split(q_new)
        eps, k1, k2, m, ref = self.strains(q_new)
        if self._relax is not None:
            a_s, a_b = self._relax
            _, eps_star, _, k_star, _, m_star = self._eff
            # s_bar_{n+1} = s_{n+1} - a (s_{n+1} - s*)
            self.epsbar = eps[:, None] - a_s * (eps[:, None] - eps_star)
            kk = np.stack([k1, k2], axis=1)[:, None, :]
            self.kbar = kk - a_b[:, :, None] * (kk - k_star)
            self.mbar = m[:, None] - a_b * (m[:, None] - m_star)
        self.v = (x_new - self.x) / h
        self.a1, self.tan = advance_frames(self.a1, self.tan, x_new)
        self.ref_twist = ref
        self.x = x_new.copy()
        self.theta = th_new.copy()

    # ------------------------------------------------------------------ topology changes

    def split_edge(self, j):
        """Refine: split edge j at its midpoint. The new interior vertex starts stress-free and untwisted.

        Mass, volume and the edge's internal variables are conserved (each half inherits them).
        Vertex and edge indices after j shift by one.
        """
        n = self.n
        xm = 0.5 * (self.x[j] + self.x[j + 1])
        vm = 0.5 * (self.v[j] + self.v[j + 1])
        self.x = np.insert(self.x, j + 1, xm, axis=0)
        self.v = np.insert(self.v, j + 1, vm, axis=0)
        self.theta = np.insert(self.theta, j, self.theta[j])
        self.a1 = np.insert(self.a1, j, self.a1[j], axis=0)
        self.tan = np.insert(self.tan, j, self.tan[j], axis=0)
        half = 0.5 * self.ebar[j]
        self.ebar = np.concatenate([self.ebar[:j], [half, half], self.ebar[j + 1:]])
        self.volume = np.concatenate([self.volume[:j], [0.5 * self.volume[j]] * 2, self.volume[j + 1:]])
        self.radius = np.insert(self.radius, j, self.radius[j])
        for name in ("epsbar", "relax_s", "mod_s"):
            arr = getattr(self, name)
            setattr(self, name, np.insert(arr, j, arr[j], axis=0))
        # new vertex j+1 is interior; its bend element index is j. Straight split: zero curvature and twist.
        jb = j
        nb = n - 2
        M = self.M
        src = min(max(jb - 1, 0), nb - 1) if nb > 0 else None
        self.ref_twist = np.insert(self.ref_twist, jb, 0.0)
        self.kbar = np.insert(self.kbar, jb, np.zeros((M, 2)), axis=0)
        self.mbar = np.insert(self.mbar, jb, np.zeros(M), axis=0)
        self.relax_b = np.insert(self.relax_b, jb, self.relax_b[src] if src is not None else self.relax_s[j], axis=0)
        self.mod_b = np.insert(self.mod_b, jb, self.mod_b[src] if src is not None else self.mod_s[j], axis=0)
        self._build_topology()

    def merge_vertex(self, i):
        """Coarsen: remove interior vertex i, joining edges i-1 and i into one edge.

        Mass, volume, momentum and rest length are conserved; per-edge internal variables are
        volume-averaged. The merged edge keeps edge i-1's reference frame, transported to its new tangent,
        and the reference twists are recomputed so the material frames stay continuous.
        Vertex and edge indices after i shift down by one.
        """
        if not (0 < i < self.n - 1):
            raise ValueError("only interior vertices can be merged")
        je = i - 1
        m = self.mass
        wa, wb = self.volume[je], self.volume[je + 1]
        w = np.array([wa, wb]) / (wa + wb)
        # lumped masses come from edge volumes: after the merge vertex i-1 gains half of edge i's volume
        # and vertex i+1 half of edge i-1's, which together carry vertex i's mass and momentum
        for k, gain in ((i - 1, 0.5 * self.density * wb), (i + 1, 0.5 * self.density * wa)):
            self.v[k] = (m[k] * self.v[k] + gain * self.v[i]) / (m[k] + gain)
        self.x = np.delete(self.x, i, axis=0)
        self.v = np.delete(self.v, i, axis=0)
        self.ebar = np.concatenate([self.ebar[:je], [self.ebar[je] + self.ebar[je + 1]], self.ebar[je + 2:]])
        self.volume = np.concatenate([self.volume[:je], [wa + wb], self.volume[je + 2:]])
        self.radius = np.concatenate([self.radius[:je], [w @ self.radius[je:je + 2]], self.radius[je + 2:]])
        for name in ("epsbar", "relax_s", "mod_s"):
            arr = getattr(self, name)
            merged = np.tensordot(w, arr[je:je + 2], axes=1) if name != "relax_s" else arr[je]
            setattr(self, name, np.concatenate([arr[:je], merged[None], arr[je + 2:]], axis=0))
        self.theta = np.delete(self.theta, je + 1)
        t_new = self.x[je + 1] - self.x[je]
        t_new = t_new / np.linalg.norm(t_new)
        a1 = self.a1[je] - np.dot(self.a1[je], t_new) * t_new
        self.a1 = np.delete(self.a1, je + 1, axis=0)
        self.tan = np.delete(self.tan, je + 1, axis=0)
        self.a1[je] = a1 / np.linalg.norm(a1)
        self.tan[je] = t_new
        jb = i - 1  # bend element of vertex i
        for name in ("ref_twist", "kbar", "mbar", "relax_b", "mod_b"):
            setattr(self, name, np.delete(getattr(self, name), jb, axis=0))
        self._build_topology()
        # make reference frames consistent with the current geometry, then reference twists with them
        from .frames import advance_frames
        self.a1, self.tan = advance_frames(self.a1, self.tan, self.x)
        *_, ref = self.strains(self.q())
        self.ref_twist = ref

    def coarsen(self, min_edge, keep_last=2, blocked=None, on_merge=None):
        """Merge vertices bounding edges shorter than min_edge (never the nozzle end or the free tip).

        blocked: per-vertex mask of vertices that must not be merged (near a contact: replacing two edges
        by one chord cuts the corner and could push the thread inside another strand's thickness).
        on_merge: optional callable (i) run after each merge_vertex(i), to remap per-vertex data.
        """
        count = 0
        i = 1
        blocked = None if blocked is None else list(np.asarray(blocked, dtype=bool))
        while i < self.n - 1 - keep_last:
            la = np.linalg.norm(self.x[i] - self.x[i - 1])
            lb = np.linalg.norm(self.x[i + 1] - self.x[i])
            if blocked is not None and blocked[i]:
                i += 1
                continue
            if min(la, lb) < min_edge:
                if blocked is not None:
                    del blocked[i]
                self.merge_vertex(i)
                if on_merge is not None:
                    on_merge(i)
                count += 1
            else:
                i += 1
        return count

    def refine(self, max_edge, keep_last=2, can_split=None, on_split=None):
        """Split every edge longer than max_edge (except the last `keep_last` edges at the nozzle).

        can_split: optional callable (x, j) -> bool, e.g. TubeContact.can_split, that vetoes a split whose new
        vertex would start inside another strand's contact range. on_split: optional callable (j) run after
        each split_edge(j), to remap per-vertex data."""
        count = 0
        j = 0
        while j < self.n - 1 - keep_last:
            if np.linalg.norm(self.x[j + 1] - self.x[j]) > max_edge and (can_split is None or can_split(self.x, j)):
                self.split_edge(j)
                if on_split is not None:
                    on_split(j)
                count += 1
            else:
                j += 1
        return count

    def insert_before_last(self, x_new, v_new, ebar_outer, ebar_inner):
        """Split the last edge by a new vertex placed just before the last vertex.

        Indices of all existing vertices except the last stay the same, so the free part of the rod
        keeps its numbering as material is added at the nozzle end.
        """
        n = self.n
        je = n - 2  # the edge being split
        self.x = np.insert(self.x, n - 1, x_new, axis=0)
        self.v = np.insert(self.v, n - 1, v_new, axis=0)
        self.theta = np.insert(self.theta, je, self.theta[je])
        self.a1 = np.insert(self.a1, je, self.a1[je], axis=0)
        self.tan = np.insert(self.tan, je, self.tan[je], axis=0)
        self.ebar = np.concatenate([self.ebar[:je], [ebar_outer, ebar_inner]])
        r = self.radius[je]
        self.radius = np.insert(self.radius, je, r)
        V = self.volume[je]
        f = ebar_outer / (ebar_outer + ebar_inner)
        self.volume = np.concatenate([self.volume[:je], [V * f, V * (1 - f)]])
        for name in ("epsbar", "relax_s", "mod_s"):
            arr = getattr(self, name)
            setattr(self, name, np.insert(arr, je, arr[je], axis=0))
        # new interior vertex (index n-1 after insertion) gets a straight, unstressed bend element
        jb = n - 2
        M = self.M
        self.ref_twist = np.insert(self.ref_twist, jb, 0.0)
        self.kbar = np.insert(self.kbar, jb, np.zeros((M, 2)), axis=0)
        self.mbar = np.insert(self.mbar, jb, np.zeros(M), axis=0)
        last_b = min(jb, self.relax_b.shape[0] - 1) if self.relax_b.shape[0] else 0
        self.relax_b = np.insert(self.relax_b, jb, self.relax_b[last_b] if self.relax_b.shape[0] else
                                 self.relax_s[je], axis=0)
        self.mod_b = np.insert(self.mod_b, jb, self.mod_b[last_b] if self.mod_b.shape[0] else self.mod_s[je],
                               axis=0)
        self._build_topology()
