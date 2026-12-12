"""Constant-speed feeding of a rod through a straight clamped guide.

The rod starts inside the guide. Vertices inside move along the guide axis at the feed speed and are
prescribed; once a vertex passes the guide exit it is free. The lowest guided edge stays on the axis,
so bending at the exit is resisted as at a clamp.
"""
from __future__ import annotations

import numpy as np

from .rod import Rod


class GuideFeeder:
    def __init__(self, rod: Rod, exit_point, direction, speed):
        self.rod = rod
        self.exit = np.asarray(exit_point, dtype=float)
        d = np.asarray(direction, dtype=float)
        self.d = d / np.linalg.norm(d)
        self.speed = float(speed)
        self.s0 = (rod.x - self.exit[None, :]) @ self.d  # signed position along the axis; <= 0 inside
        rod.v[:] = self.speed * self.d[None, :]

    def guided(self, t):
        return np.nonzero(self.s0 + self.speed * t <= 1e-12)[0]

    def prescribed(self, t):
        """DOF indices and values at time t: guided vertex positions, and twists of fully guided edges."""
        rod = self.rod
        gv = self.guided(t)
        pos = self.exit[None, :] + (self.s0[gv] + self.speed * t)[:, None] * self.d[None, :]
        dofs = [rod.position_dofs(gv)]
        vals = [pos.ravel()]
        mask = np.zeros(rod.n, dtype=bool)
        mask[gv] = True
        ge = np.nonzero(mask[:-1] & mask[1:])[0]
        dofs.append(rod.twist_dofs(ge))
        vals.append(rod.theta[ge])
        return np.concatenate(dofs), np.concatenate(vals)

    @staticmethod
    def rod_in_guide(exit_point, direction, length, edge, hang=0.0, **rod_kw):
        """A straight rod lying inside the guide, sticking out of the exit by `hang`."""
        d = np.asarray(direction, dtype=float)
        d = d / np.linalg.norm(d)
        n_in = int(round(length / edge))
        n_out = int(round(hang / edge))
        start = np.asarray(exit_point) - d * n_in * edge
        return Rod.straight(start, d, (n_in + n_out) * edge, n_in + n_out, **rod_kw)
