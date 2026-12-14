"""Thermal model of the thread: temperature per vertex in S radial shells, moving with the material.

Heat leaves the outer shell by convection and radiation; it moves along the thread by conduction,
between touching strands through a contact conductance, and between shells by radial conduction.
Latent heat of solidification enters through the solid fraction chi (Nakamura kinetics in integral
form, chi = 1 - exp(-theta^n), theta = integral of K(T) dt, which is exact for any T history).

Each vertex may carry its own air and radiant temperatures and the fraction of its perimeter that exchanges
heat with them (step's T_air, T_rad and exposed). Over a heated bed these follow reports/Thread bed cooling on
PEI steel.md (PrinterBed, bed_line_conductance, strand_line_conductance, strand_contacts, neighbour_halo): thread
lying on the bed conducts to the bed surface through the air wedge beside the contact, the air within a centimetre
of the bed is nearly bed-hot, the bed fills half of a free thread's radiant view, touching threads conduct to
each other and hide part of their perimeter, and nearby thread takes over part of the air and radiant exchange.

Each step is backward Euler in T with convection and radiation coefficients evaluated at the start of
the step, so it is unconditionally stable.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import ClassVar

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

SIGMA_SB = 5.670374419e-8  # W/m^2/K^4


# ---------------------------------------------------------------- air properties (approximate fits, 250-600 K)

def air_conductivity(T):
    """W/m/K; within ~2% of tabulated dry air at 1 atm for 250-600 K."""
    return 2.646e-3 * T**1.5 / (T + 245.4 * 10 ** (-12.0 / T))


def air_kinematic_viscosity(T):
    """m^2/s from Sutherland's law and the ideal-gas density at 1 atm."""
    mu = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
    rho = 101325.0 / (287.05 * T)
    return mu / rho


PR_AIR = 0.71


def nusselt_forced(Re, Pr=PR_AIR):
    """Churchill-Bernstein correlation for a cylinder in crossflow."""
    Re = np.maximum(Re, 0.0)
    return 0.3 + 0.62 * np.sqrt(Re) * Pr ** (1 / 3) / (1 + (0.4 / Pr) ** (2 / 3)) ** 0.25 * (
        1 + (Re / 282000.0) ** 0.625) ** 0.8


def nusselt_natural(Ra, Pr=PR_AIR):
    """Churchill-Chu correlation for a horizontal cylinder."""
    Ra = np.maximum(Ra, 0.0)
    return (0.60 + 0.387 * Ra ** (1 / 6) / (1 + (0.559 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2


def heat_transfer_coefficient(T_surf, T_air, diameter, rel_speed, g=9.81):
    """Mixed convection h (W/m^2/K), blending forced and natural Nusselt numbers as (Nf^3 + Nn^3)^(1/3)."""
    Tf = 0.5 * (T_surf + T_air)
    k = air_conductivity(Tf)
    nu = air_kinematic_viscosity(Tf)
    alpha = nu / PR_AIR
    Re = rel_speed * diameter / nu
    Ra = g * (1.0 / Tf) * np.abs(T_surf - T_air) * diameter**3 / (nu * alpha)
    Nu = (nusselt_forced(Re) ** 3 + nusselt_natural(Ra) ** 3) ** (1 / 3)
    return Nu * k / diameter


# ---------------------------------------------------------------- solidification


@dataclass
class Nakamura:
    """Non-isothermal Nakamura kinetics with a Gaussian rate constant (Ziabicki form).

    K(T) = K_max exp(-4 ln2 (T - T_max)^2 / D^2), chi = 1 - exp(-theta^n), d theta/dt = K(T).
    D is a full width at half maximum: the rate halves D / 2 from T_max. D_above, when given, replaces D above
    T_max, so the window can fall off faster on the hot side than on the cold side.
    """
    n: float = 2.0
    K_max: float = 1.0      # 1/s
    T_max: float = 400.0    # K
    D: float = 30.0         # K, full width at half maximum (below T_max, and above it unless D_above is set)
    latent_heat: float = 0.0  # J/kg released at full transformation
    D_above: float | None = None  # K, full width at half maximum above T_max; None: D

    def rate(self, T):
        T = np.asarray(T, dtype=float)
        D = self.D if self.D_above is None else np.where(T > self.T_max, self.D_above, self.D)
        return self.K_max * np.exp(-4 * math.log(2) * (T - self.T_max) ** 2 / D**2)

    def chi(self, theta):
        return 1.0 - np.exp(-np.maximum(theta, 0.0) ** self.n)


# ---------------------------------------------------------------- the thermal state


@dataclass
class ThermalProps:
    density: float = 1200.0
    cp: float = 1800.0
    k: float = 0.2
    emissivity: float = 0.9
    T_air: float = 298.15
    T_room: float = 298.15  # radiation surroundings
    h_override: float | None = None  # constant convection coefficient (verification cases)
    contact_conductance: float = 0.0  # W/K per vertex pair in contact
    nakamura: Nakamura | None = None


@dataclass
class ThermalState:
    T: np.ndarray            # (n, S) shell temperatures, shell 0 innermost
    theta: np.ndarray        # (n,) Nakamura integral per vertex
    props: ThermalProps = field(default_factory=ThermalProps)

    @property
    def shells(self):
        return self.T.shape[1]

    @property
    def T_surface(self):
        return self.T[:, -1]

    @property
    def T_mean(self):
        return self.T.mean(axis=1)  # shells have equal area

    @property
    def chi(self):
        nk = self.props.nakamura
        return np.zeros_like(self.theta) if nk is None else nk.chi(self.theta)

    @classmethod
    def uniform(cls, n, T0, shells=1, props=None):
        return cls(T=np.full((n, shells), float(T0)), theta=np.zeros(n), props=props or ThermalProps())

    # topology changes mirror the rod's
    def insert_before_last(self, T_new):
        n = self.T.shape[0]
        self.T = np.insert(self.T, n - 1, T_new, axis=0)
        self.theta = np.insert(self.theta, n - 1, 0.0)

    def merge_vertex(self, i):
        """Remove vertex i; its heat content is shared equally by its neighbours."""
        for k in (i - 1, i + 1):
            self.T[k] = 0.5 * (self.T[k] + 0.5 * (self.T[k] + self.T[i]))
        self.T = np.delete(self.T, i, axis=0)
        self.theta = np.delete(self.theta, i)

    def split_edge(self, j):
        self.T = np.insert(self.T, j + 1, 0.5 * (self.T[j] + self.T[j + 1]), axis=0)
        self.theta = np.insert(self.theta, j + 1, 0.5 * (self.theta[j] + self.theta[j + 1]))


def shell_geometry(radius, shells):
    """Equal-area shells: outer radii (..., S) for vertex radii radius (n,)."""
    k = np.arange(1, shells + 1) / shells
    return radius[:, None] * np.sqrt(k)[None, :]


def step(th: ThermalState, x, radius, ell_v, h, rel_speed=None, contacts=None, fixed=None,
         pair_conductance=None, bed_conductance=None, exposed=None, T_air=None, T_rad=None, h_scale=1.0):
    """Advance the temperature field by h.

    x: (n, 3) positions; radius: (n,) vertex radii; ell_v: (n,) vertex Voronoi lengths;
    rel_speed: (n,) air speed relative to the thread; contacts: list of (i, j) vertex pairs in contact
    (strands or bed: j = -1 means the bed at props.T_room unless overridden by a 3rd element);
    fixed: indices of vertices held at their current temperature (e.g. inside the nozzle).
    pair_conductance: (i, j, G) arrays, W/K between outer shells of vertex pairs (welds, contacts);
    bed_conductance: (i, G, T_bed) arrays, W/K from outer shells to a bed at T_bed.
    exposed: (n,) fraction of each vertex's perimeter that convects and radiates (default 1);
    T_air, T_rad: (n,) air and radiant-surroundings temperatures per vertex (default props.T_air, props.T_room);
    h_scale: factor on the convection coefficient (not on h_override).
    """
    P = th.props
    n, S = th.T.shape
    rho, cp, k = P.density, P.cp, P.k
    rs = shell_geometry(radius, S)                     # outer radius of each shell
    r_in = np.concatenate([np.zeros((n, 1)), rs[:, :-1]], axis=1)
    vol = math.pi * (rs**2 - r_in**2) * ell_v[:, None]  # shell volumes
    C = rho * cp * vol                                 # heat capacity per shell (latent heat added below)
    Ts = th.T[:, -1]
    D = 2.0 * radius
    T_a = np.full(n, P.T_air) if T_air is None else np.asarray(T_air, dtype=float)
    T_r = np.full(n, P.T_room) if T_rad is None else np.asarray(T_rad, dtype=float)
    if P.h_override is not None:
        hc = np.full(n, P.h_override)
    else:
        u = np.zeros(n) if rel_speed is None else rel_speed
        hc = h_scale * heat_transfer_coefficient(Ts, T_a, D, u)
    A_s = 2 * math.pi * radius * ell_v
    if exposed is not None:
        A_s = A_s * np.clip(np.asarray(exposed, dtype=float), 0.0, 1.0)
    # linearized radiation about Ts: eps sigma (T^4 - Tr^4) ~ h_r (T - Tr), h_r = eps sigma (T^2+Tr^2)(T+Tr)
    h_r = P.emissivity * SIGMA_SB * (Ts**2 + T_r**2) * (Ts + T_r)

    idx = np.arange(n * S).reshape(n, S)
    rows, cols, vals = [], [], []
    rhs = (C * th.T).ravel().copy()
    diag = C.ravel().copy()

    def couple(a, b, G):
        """Conductance G between unknowns a and b (implicit)."""
        nonlocal diag
        np.add.at(diag, a, h * G)
        np.add.at(diag, b, h * G)
        rows.extend([a, b])
        cols.extend([b, a])
        vals.extend([-h * G, -h * G])

    # radial conduction between shells: G = 2 pi k ell / ln(r_{k+1, mid} / r_{k, mid})
    if S > 1:
        rm = 0.5 * (r_in + rs)
        for s in range(S - 1):
            G = 2 * math.pi * k * ell_v / np.log(rm[:, s + 1] / rm[:, s])
            couple(idx[:, s], idx[:, s + 1], G)
    # axial conduction along the thread (shell by shell)
    e_len = np.linalg.norm(np.diff(x, axis=0), axis=1)
    for s in range(S):
        A_shell = math.pi * (rs[:, s] ** 2 - r_in[:, s] ** 2)
        A_edge = 0.5 * (A_shell[:-1] + A_shell[1:])
        couple(idx[:-1, s], idx[1:, s], k * A_edge / e_len)
    # convection and radiation from the outer shell
    out = idx[:, -1]
    diag[out] += h * (hc + h_r) * A_s
    rhs[out] += h * A_s * (hc * T_a + h_r * T_r)
    # contact conduction (outer shells)
    if contacts is not None and P.contact_conductance > 0:
        for c in contacts:
            i, j = int(c[0]), int(c[1])
            if j >= 0:
                couple(np.array([out[i]]), np.array([out[j]]), np.array([P.contact_conductance]))
            else:
                T_bed = c[2] if len(c) > 2 else P.T_room
                diag[out[i]] += h * P.contact_conductance
                rhs[out[i]] += h * P.contact_conductance * T_bed
    if pair_conductance is not None and len(pair_conductance[0]):
        pi_, pj_, pg_ = (np.asarray(a) for a in pair_conductance)
        couple(out[pi_.astype(int)], out[pj_.astype(int)], pg_.astype(float))
    if bed_conductance is not None and len(bed_conductance[0]):
        bi_, bg_, bt_ = (np.asarray(a, dtype=float) for a in bed_conductance)
        bi_ = bi_.astype(int)
        np.add.at(diag, out[bi_], h * bg_)
        np.add.at(rhs, out[bi_], h * bg_ * bt_)
    # latent heat: backward-Euler release with the rate at the start of the step (shell-averaged)
    nk = P.nakamura
    if nk is not None and nk.latent_heat > 0:
        theta1 = th.theta + h * nk.rate(th.T_mean)
        dchi = nk.chi(theta1) - nk.chi(th.theta)
        q = rho * nk.latent_heat * dchi[:, None] * vol  # J per shell
        rhs += q.ravel()
    A = sp.csr_matrix((np.concatenate([diag] + [np.atleast_1d(v) for v in vals]),
                       (np.concatenate([np.arange(n * S)] + [np.atleast_1d(r) for r in rows]),
                        np.concatenate([np.arange(n * S)] + [np.atleast_1d(c) for c in cols]))),
                      shape=(n * S, n * S))
    if fixed is not None and len(fixed):
        A = A.tolil()
        for v in np.atleast_1d(fixed):
            for s in range(S):
                r_ = idx[v, s]
                A.rows[r_] = [r_]
                A.data[r_] = [1.0]
                rhs[r_] = th.T[v, s]
        A = A.tocsr()
    T_new = spla.spsolve(A.tocsc(), rhs).reshape(n, S)
    if nk is not None:
        th.theta = th.theta + h * nk.rate(0.5 * (th.T_mean + T_new.mean(axis=1)))
    th.T = T_new
    return th


# ---------------------------------------------------------------- thread over a heated, coated steel bed
# reports/Thread bed cooling on PEI steel.md


def constriction_half_width(R, k_thread, k_air):
    """a_e = 1.1 R sqrt(k_air / k_thread) (m): the effective half-width of the conduction path where a round thread of
    radius R touches a flat surface or another thread. Most of the heat crosses the thin air wedge beside the contact
    rather than the wetted strip, so a_e (about 110 um for a 0.5 mm TPU thread) does not depend on the strip's
    width: the result holds for any contact narrower than a_e."""
    return 1.1 * np.asarray(R, dtype=float) * np.sqrt(np.asarray(k_air, dtype=float) / k_thread)


def bed_line_conductance(R, k_thread, k_air, coat_thickness=1.5e-4, k_coat=0.22):
    """Conductance per metre (W/m/K) from a round thread lying on a polymer-coated steel bed to the steel:

        G'_bed = 1 / [ln(2.1 R / a_e) / (pi k_thread) + ln(1 + d / (1.3 a_e)) / (pi k_coat)],

    a_e from constriction_half_width with k_air the air conductivity at the mean of the thread and bed temperatures.
    It fits a 2-D conduction calculation within about 5% and counts the air below the thread's centre height, so the
    thread's upper half alone should convect and radiate. About 0.28 W/m/K for a 0.5 mm TPU thread on 0.15 mm PEI
    film, 0.32 on a 75 um powder coat and 0.40 on bare steel (coat_thickness 0); the steel is isothermal."""
    a_e = constriction_half_width(R, k_thread, k_air)
    r_thread = np.log(2.1 * np.asarray(R, dtype=float) / a_e) / (math.pi * k_thread)
    r_coat = np.log1p(coat_thickness / (1.3 * a_e)) / (math.pi * k_coat) if coat_thickness > 0 else 0.0
    return 1.0 / (r_thread + r_coat)


def strand_line_conductance(R, k_thread, k_air):
    """Conductance per metre (W/m/K) between two side-by-side threads in line contact: two constrictions in series,
    pi k_thread / (2 ln(2.1 R / a_e)), about 0.2 W/m/K, so a hot pair evens out within about a second."""
    a_e = constriction_half_width(R, k_thread, k_air)
    return math.pi * k_thread / (2.0 * np.log(2.1 * np.asarray(R, dtype=float) / a_e))


@dataclass
class PrinterBed:
    """What thread printed over a heated, polymer-coated steel bed exchanges heat with.

    * Bed surface, the sink of thread lying on it: T_bs = T_set - surface_drop (T_set - T_room) (38, 55, 72, 97 C at
      40, 60, 80, 110 C set points; infrared, probe and air readings on several printers).
    * Air at axis height z above the bed: T_a = T_room + air_fraction (T_set - T_room) exp(-z / l_c), with
      l_c = 9.4 mm ((T_set - T_room) / 41 K)^(-1/4) unless decay_height is given (12, 10, 9, 8 mm at those set
      points; fitted at a 60 C bed only, Zhang et al. 2021).
    * Radiant surroundings, for a thread that sees the bed (emissivity eps_bed) over a view factor F and the room
      over the rest: T_rad^4 = F eps_bed T_bs^4 + (1 - F eps_bed) T_room^4, with F = 0.5 for free thread (exact for a
      wide bed at any height) and 0.18 for the exposed upper half of thread lying on the bed.
    """
    T_set: float = 333.15            # K, bed set point
    T_room: float = 298.15           # K, room air and walls
    surface_drop: float = 0.15       # fraction of (T_set - T_room) lost between the heater set point and the surface
    air_fraction: float = 0.85       # air at the bed surface: T_room + air_fraction (T_set - T_room)
    decay_height: float | None = None  # m, decay height of the warm air; None: the bed-temperature scaling
    emissivity: float = 0.9          # bed surface
    coat_thickness: float = 1.5e-4   # m, polymer above the steel: 0.15 mm PEI film; 7.5e-5 powder coat; 0 bare steel
    coat_conductivity: float = 0.22  # W/m/K, PEI
    z0: float = 0.0                  # m, height of the bed plane

    VIEW_FREE: ClassVar[float] = 0.5
    VIEW_LYING: ClassVar[float] = 0.18

    @property
    def T_surface(self):
        """K, bed surface temperature."""
        return self.T_set - self.surface_drop * (self.T_set - self.T_room)

    @property
    def air_decay_height(self):
        """m, l_c."""
        if self.decay_height is not None:
            return float(self.decay_height)
        return 9.4e-3 * (max(abs(self.T_set - self.T_room), 1e-3) / 41.0) ** -0.25

    def air_temperature(self, z):
        """K, air at axis height z (absolute, the bed plane at z0)."""
        dz = np.maximum(np.asarray(z, dtype=float) - self.z0, 0.0)
        return self.T_room + self.air_fraction * (self.T_set - self.T_room) * np.exp(-dz / self.air_decay_height)

    def radiant_temperature(self, view_bed):
        """K, radiant surroundings for a view factor view_bed to the bed."""
        Fe = np.asarray(view_bed, dtype=float) * self.emissivity
        return (Fe * self.T_surface**4 + (1.0 - Fe) * self.T_room**4) ** 0.25


def strand_contacts(x, reach, exclude):
    """Thread-thread contacts for heat exchange: vertex pairs closer than `reach` and more than `exclude` vertices apart
    along the thread. Each vertex's partners are grouped into passages (runs of nearby indices; a thread lying across
    or beside it). Returns (i, j, count): for each vertex and each passage it touches, the nearest partner j as a
    directed pair i -> j, and per vertex the number of passages it touches."""
    x = np.asarray(x, dtype=float)
    n = x.shape[0]
    count = np.zeros(n, dtype=int)
    none = (np.zeros(0, dtype=int), np.zeros(0, dtype=int), count)
    if n < 2:
        return none
    pairs = cKDTree(x).query_pairs(reach, output_type="ndarray")
    if pairs.size == 0:
        return none
    a, b = pairs[:, 0], pairs[:, 1]
    keep = np.abs(a - b) > exclude
    a, b = a[keep], b[keep]
    if a.size == 0:
        return none
    d = np.linalg.norm(x[a] - x[b], axis=1)
    I, J, dd = np.concatenate([a, b]), np.concatenate([b, a]), np.concatenate([d, d])
    o = np.lexsort((J, I))
    I, J, dd = I[o], J[o], dd[o]
    start = np.ones(I.size, dtype=bool)
    start[1:] = (I[1:] != I[:-1]) | (J[1:] - J[:-1] > exclude)
    run = np.cumsum(start) - 1
    count = np.bincount(I[start], minlength=n)
    o2 = np.lexsort((dd, run))
    first = np.ones(o2.size, dtype=bool)
    first[1:] = run[o2][1:] != run[o2][:-1]
    sel = o2[first]
    return I[sel], J[sel], count


def _tangents(x):
    t = np.empty_like(x)
    t[1:-1] = x[2:] - x[:-2]
    t[0] = x[1] - x[0]
    t[-1] = x[-1] - x[-2]
    return t / np.maximum(np.linalg.norm(t, axis=1), 1e-300)[:, None]


def neighbour_halo(x, radius, ell, T, reach, exclude, min_distance):
    """How much of each vertex's surroundings is other thread, and how hot it is.

    A 0.5 mm thread in still air convects as if by conduction through an air film about 3 mm in radius
    (Churchill-Chu Nu ~ 0.8 at Ra ~ 0.5), so thread within that halo takes over part of its air-side exchange, and
    it fills part of its radiant view. For each vertex i, the far-field view factor to each vertex j within `reach`
    (not within `exclude` vertices along the thread, nor closer than `min_distance`, which counts as contact) is

        F_ij = 2 r_j l_j sin(psi_i) sin(psi_j) / (pi^2 d^2),

    psi the angle between a thread's tangent and the line joining the two vertices: summed along a parallel thread at
    axis distance d it gives r / (pi d), within 2% of the exact view factor between parallel cylinders at d = 1-2 mm
    and 12% low when touching, and it is zero along a thread's own axis. Returns (S, T_nb): S = sum_j F_ij and
    T_nb, the F-weighted mean of the neighbours' surface temperatures (T itself where S = 0). Overlapping thread
    shadows: the fraction of the view it fills is 1 - exp(-S)."""
    x = np.asarray(x, dtype=float)
    T = np.asarray(T, dtype=float)
    n = x.shape[0]
    S = np.zeros(n)
    if n < 2:
        return S, T.copy()
    pairs = cKDTree(x).query_pairs(reach, output_type="ndarray")
    if pairs.size == 0:
        return S, T.copy()
    a, b = pairs[:, 0], pairs[:, 1]
    keep = np.abs(a - b) > exclude
    a, b = a[keep], b[keep]
    u = x[b] - x[a]
    d = np.linalg.norm(u, axis=1)
    keep = d >= min_distance
    a, b, u, d = a[keep], b[keep], u[keep], d[keep]
    if a.size == 0:
        return S, T.copy()
    u /= d[:, None]
    t = _tangents(x)
    si = np.linalg.norm(np.cross(t[a], u), axis=1)
    sj = np.linalg.norm(np.cross(t[b], u), axis=1)
    base = 2.0 * si * sj / (math.pi**2 * d * d)
    rl = np.asarray(radius, dtype=float) * np.asarray(ell, dtype=float)
    w_ab, w_ba = base * rl[b], base * rl[a]   # a sees b; b sees a
    S = np.bincount(a, w_ab, minlength=n) + np.bincount(b, w_ba, minlength=n)
    num = np.bincount(a, w_ab * T[b], minlength=n) + np.bincount(b, w_ba * T[a], minlength=n)
    T_nb = np.where(S > 0, num / np.where(S > 0, S, 1.0), T)
    return S, T_nb


# ---------------------------------------------------------------- coupling to the rod's material modes

def wlf_shift(T, C1, C2, T_ref):
    """a_T from the WLF equation: log10 a_T = -C1 (T - T_ref) / (C2 + T - T_ref)."""
    d = T - T_ref
    return 10.0 ** (-C1 * d / np.maximum(C2 + d, 1e-6))


def arrhenius_shift(T, Ea, T_ref):
    return np.exp(Ea / 8.314462618 * (1.0 / T - 1.0 / T_ref))
