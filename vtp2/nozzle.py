"""Material entering at the nozzle, and nozzle trajectories.

The rod is ordered from its free tip (vertex 0) to the nozzle (last vertex). The last vertex is the
anchor at the nozzle exit; the vertex before it sits on the nozzle axis at distance s from the anchor
and moves out with the material. Both are prescribed, so the first edge is clamped. When s would pass
2*h0, a vertex is inserted on the axis at distance s - h0, releasing the old one: the scheme Discrete
Viscous Threads used to avoid oscillations at the nozzle. The last edge's rest length tracks s, so
material enters unstretched.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .rod import Rod


@dataclass
class AnalyticNozzle:
    """Nozzle moving at constant velocity, extruding along a fixed axis at constant exit speed."""
    position0: tuple
    velocity: tuple = (0.0, 0.0, 0.0)
    axis: tuple = (0.0, 0.0, -1.0)
    speed: float = 0.01

    def position(self, t):
        return np.asarray(self.position0, float) + t * np.asarray(self.velocity, float)

    def nozzle_velocity(self, t):
        return np.asarray(self.velocity, float)

    def direction(self, t):
        d = np.asarray(self.axis, float)
        return d / np.linalg.norm(d)

    def exit_speed(self, t):
        return float(self.speed)


@dataclass
class PausingNozzle:
    """Nozzle that travels in stop-and-go cycles while extruding continuously: in each `period` it moves at
    `velocity` for the first (1 - pause_fraction) of the period and stands still for the rest. Extrusion along the
    axis never stops. With velocity = V_avg / (1 - pause_fraction) the average travel matches a steady nozzle at
    V_avg."""
    position0: tuple
    velocity: tuple = (0.0, 0.0, 0.0)
    axis: tuple = (0.0, 0.0, -1.0)
    speed: float = 0.01
    period: float = 0.3
    pause_fraction: float = 0.5

    def _moving_time(self, t):
        T, m = float(self.period), (1.0 - float(self.pause_fraction)) * float(self.period)
        n = np.floor(t / T)
        return n * m + min(t - n * T, m)

    def position(self, t):
        return np.asarray(self.position0, float) + self._moving_time(t) * np.asarray(self.velocity, float)

    def nozzle_velocity(self, t):
        T, m = float(self.period), (1.0 - float(self.pause_fraction)) * float(self.period)
        moving = (t - np.floor(t / T) * T) < m
        return np.asarray(self.velocity, float) * (1.0 if moving else 0.0)

    def direction(self, t):
        d = np.asarray(self.axis, float)
        return d / np.linalg.norm(d)

    def exit_speed(self, t):
        return float(self.speed)


class NozzleFeeder:
    def __init__(self, rod: Rod, nozzle, h0, t0=0.0):
        self.rod = rod
        self.nozzle = nozzle
        self.h0 = float(h0)
        self.t = float(t0)
        self.s = float(np.linalg.norm(rod.x[-2] - rod.x[-1]))
        self.r0 = float(rod.radius[-1])

    @staticmethod
    def initial_rod(nozzle, h0, n_edges, t0=0.0, **rod_kw):
        """A short straight thread hanging from the nozzle along its axis (tip first, anchor last)."""
        p = nozzle.position(t0)
        d = nozzle.direction(t0)
        s = np.arange(n_edges, -1, -1) * h0
        x = p[None, :] + s[:, None] * d[None, :]
        rod = Rod(x, **rod_kw)
        rod.v[:] = nozzle.nozzle_velocity(t0)[None, :] + nozzle.exit_speed(t0) * d[None, :]
        rod.v[-1] = nozzle.nozzle_velocity(t0)
        return rod

    def before_step(self, h):
        """Insert a vertex if needed, then return (prescribed dofs, values, inserted) for time t + h."""
        rod, nz = self.rod, self.nozzle
        t, t1 = self.t, self.t + h
        C = nz.exit_speed(t + 0.5 * h)
        inserted = False
        while self.s + C * h > 2.0 * self.h0 and self.s > self.h0:  # fast flow can need several per step
            d = nz.direction(t)
            x_new = nz.position(t) + (self.s - self.h0) * d
            v_new = nz.nozzle_velocity(t) + nz.exit_speed(t) * d
            rod.insert_before_last(x_new, v_new, ebar_outer=self.h0, ebar_inner=self.s - self.h0)
            # the released outer edge carries its material volume at the nozzle radius
            rod.volume[-2] = np.pi * self.r0**2 * self.h0
            self.s -= self.h0
            inserted = True
        s1 = self.s + C * h
        rod.ebar[-1] = s1
        rod.volume[-1] = np.pi * self.r0**2 * s1
        rod.radius[-1] = self.r0
        d1 = nz.direction(t1)
        anchor = nz.position(t1)
        moving = anchor + s1 * d1
        n = rod.n
        dofs = np.concatenate([rod.position_dofs([n - 2, n - 1]), rod.twist_dofs([n - 2])])
        vals = np.concatenate([moving, anchor, [rod.theta[-1]]])
        return dofs, vals, inserted

    def after_step(self, h):
        self.s += self.nozzle.exit_speed(self.t + 0.5 * h) * h
        self.t += h
