"""Extruder dynamics: commanded filament feed -> flow out of the nozzle.

Four parts in series (design document, Process inputs):
  1. drive gear: follows the commanded feed e(t) until the filament force reaches the slip force;
  2. filament column: a spring of stiffness k_f (soft for TPU, softer with a Bowden tube);
  3. melt chamber: compressible volume V with bulk modulus K, pressure P;
  4. nozzle: flow Q_out = Q(P) from a calibrated flow relation (power law, n = 1 is Newtonian).

With a massless filament the force balance k_f (e_gear - e_melt) = P A_f eliminates e_melt and leaves
one ODE: dP/dt = (A_f de_gear/dt - Q_out(P)) / (V/K + A_f^2/k_f). For a Newtonian nozzle this is a
first-order lag with time constant tau = R (V/K + A_f^2/k_f).

Units: mm, s, N, MPa (= N/mm^2).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares


@dataclass
class ExtruderModel:
    filament_diameter: float = 1.75   # mm
    k_filament: float = 5.0           # N/mm, filament column stiffness
    melt_volume: float = 30.0         # mm^3
    bulk_modulus: float = 1000.0      # MPa
    nozzle_coeff: float = 0.05        # MPa per (mm^3/s)^n: P = c Q^n
    nozzle_exponent: float = 1.0
    slip_force: float = math.inf      # N

    @property
    def area(self):
        return math.pi * self.filament_diameter**2 / 4.0

    @property
    def compliance(self):
        """mm^3 per MPa: melt compressibility plus filament spring, seen at the melt."""
        return self.melt_volume / self.bulk_modulus + self.area**2 / self.k_filament

    def q_out(self, P):
        P = np.maximum(P, 0.0)
        return (P / self.nozzle_coeff) ** (1.0 / self.nozzle_exponent)

    def time_constant(self, Q=None):
        """Small-signal time constant at flow Q (exact for a Newtonian nozzle)."""
        if self.nozzle_exponent == 1.0 or Q is None:
            return self.nozzle_coeff * self.compliance
        dPdQ = self.nozzle_coeff * self.nozzle_exponent * Q ** (self.nozzle_exponent - 1)
        return dPdQ * self.compliance

    def simulate(self, t, e_cmd, P0=0.0, substeps=20):
        """Flow out of the nozzle (mm^3/s) at times t for commanded filament position e_cmd(t) (mm)."""
        t = np.asarray(t, dtype=float)
        e = np.asarray(e_cmd, dtype=float)
        Q = np.zeros_like(t)
        P = P0
        P_max = self.slip_force / self.area
        Q[0] = float(self.q_out(P))
        Cc = self.compliance
        for i in range(1, len(t)):
            dt = (t[i] - t[i - 1]) / substeps
            rate = (e[i] - e[i - 1]) / (t[i] - t[i - 1]) * self.area  # commanded volumetric feed
            for _ in range(substeps):
                # backward Euler on P with Newton (power-law outflow)
                Pn = P
                for _ in range(20):
                    f = Pn - P - dt * (rate - float(self.q_out(Pn))) / Cc
                    dq = (1.0 / self.nozzle_exponent) * float(self.q_out(max(Pn, 1e-12))) / max(Pn, 1e-12)
                    df = 1.0 + dt * dq / Cc
                    step = f / df
                    Pn -= step
                    if abs(step) < 1e-14 * max(1.0, abs(Pn)):
                        break
                P = min(max(Pn, 0.0), P_max)  # the gear slips instead of raising P past the slip force
            Q[i] = float(self.q_out(P))
        return Q


def fit_first_order(t, Q, t_step=0.0):
    """Fit Q(t) = Q0 + (Q1 - Q0)(1 - exp(-(t - t_step)/tau)) for t >= t_step. Returns (Q0, Q1, tau)."""
    t = np.asarray(t, float)
    Q = np.asarray(Q, float)
    m = t >= t_step

    def resid(p):
        Q0, Q1, tau = p
        return Q0 + (Q1 - Q0) * (1 - np.exp(-(t[m] - t_step) / abs(tau))) - Q[m]

    p0 = [Q[m][0], Q[m][-1], max((t[m][-1] - t_step) / 5, 1e-6)]
    sol = least_squares(resid, p0)
    return sol.x[0], sol.x[1], abs(sol.x[2])
