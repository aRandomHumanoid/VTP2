"""Material cards: a measured, temperature-dependent multi-mode Maxwell model with solidification.

A card is a YAML file. Every parameter carries a value and a source (instrument, sample, date, fit),
so each number in a simulation traces to a measurement. Cards marked status: placeholder hold
order-of-magnitude values only and must not be used for validation.

Rod modes built from a card: one Maxwell mode per Prony term (E_k = 3 G_k for stretch and bending,
G_k for twist, lambda_k(T) = a_T(T) lambda_k) plus one solid mode (lambda = inf) whose modulus is
G_solid f(T) chi: it grows with the solid fraction chi and fades as the temperature factor f(T) falls toward the
hard domains' dissolution, and what it gains is born stress-free in the current shape (Rod.set_mode_modulus).
Solid fraction also multiplies the relaxation times by exp(beta * chi), so solid thread stops flowing.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml

from .thermal import Nakamura, ThermalProps, arrhenius_shift, wlf_shift


def _v(entry):
    return entry["value"] if isinstance(entry, dict) else entry


@dataclass
class MaterialCard:
    name: str
    status: str
    density: float
    cp: float
    k: float
    emissivity: float
    surface_tension: float
    prony_G: np.ndarray        # (K,) Pa
    prony_lambda: np.ndarray   # (K,) s at T_ref
    shift: dict
    G_solid: float             # Pa, solid shear modulus reached at chi = 1
    chi_relax_beta: float
    nakamura: Nakamura | None
    tack_temperature: float
    weld_temperature: float    # K, interface temperature (mean of the two skins) at and above which strands weld
    friction: float
    raw: dict
    tensile_strength: float = float("nan")  # Pa, bulk
    heal_time_fraction: float = 1.0         # full healing at this fraction of the longest relaxation time
    weld_strength_fraction: float = 0.6     # fraction of bulk strength a fully healed weld reaches
    # bed adhesion (reports/Thread bed adhesion and deformation.md); interface properties of this material on a
    # smooth PEI or glass bed. A thread anchors to the bed when its skin is at least tack_temperature.
    bed_freeze_temperature: float = 423.15  # K, skin temperature below which wetting stops and the bond matures
    bed_work_of_adhesion: float = 0.08      # J/m^2, peel energy of a freshly wetted contact
    bed_peel_energy: float = 10.0           # J/m^2, peel energy once cooled to the bed temperature
    bed_strength: float = 1e5               # Pa, peel and shear strength of the wetted contact area
    bed_contact_width: float = 3e-5         # m, width of the strip a landed round thread touches
    bed_fresh_adhesion_energy: float = 1.0  # J/m^2, G0 of a fresh wetted bed contact, which picks peel or string
    weld_healed_energy: float = 20.0        # J/m^2, debonding energy of a healed molten weld neck at printing rates
    # f(T), the solid modulus's temperature factor: piecewise linear through these points, constant beyond them;
    # None: f = 1 at every temperature
    solid_factor_T: np.ndarray | None = None  # K
    solid_factor: np.ndarray | None = None

    @classmethod
    def load(cls, path):
        d = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
        prony = d["viscoelastic"]["prony"]
        nk = d.get("solidification", {}).get("nakamura")
        sf = d.get("solidification", {}).get("G_solid_temperature_factor")
        if nk is not None:
            # D: full width at half maximum on both sides; D_below / D_above: separate widths below and above T_max
            D_below = float(_v(nk["D_below"] if "D_below" in nk else nk["D"]))
            D_above = float(_v(nk["D_above"])) if "D_above" in nk else None
        return cls(
            name=d["name"], status=d.get("status", "measured"),
            density=float(_v(d["density"])), cp=float(_v(d["heat_capacity"])),
            k=float(_v(d["thermal_conductivity"])), emissivity=float(_v(d["emissivity"])),
            surface_tension=float(_v(d["surface_tension"])),
            prony_G=np.array([float(_v(m["G"])) for m in prony]),
            prony_lambda=np.array([float(_v(m["lambda"])) for m in prony]),
            shift={k_: (_v(v) if k_ != "type" else v) for k_, v in d["viscoelastic"]["shift"].items()},
            G_solid=float(_v(d["solidification"]["G_solid"])),
            chi_relax_beta=float(_v(d["solidification"].get("chi_relax_beta", 10.0))),
            nakamura=None if nk is None else Nakamura(
                n=float(_v(nk["n"])), K_max=float(_v(nk["K_max"])), T_max=float(_v(nk["T_max"])),
                D=D_below, D_above=D_above, latent_heat=float(_v(d["solidification"]["latent_heat"]))),
            tack_temperature=float(_v(d["contact"]["tack_temperature"])),
            weld_temperature=float(_v(d["contact"]["weld_temperature"])),
            friction=float(_v(d["contact"]["friction"])),
            raw=d,
            tensile_strength=float(_v(d.get("tensile_strength", float("nan")))),
            heal_time_fraction=float(_v(d["contact"].get("heal_time_fraction", 1.0))),
            weld_strength_fraction=float(_v(d["contact"].get("weld_strength_fraction", 0.6))),
            **{name: float(_v(d["contact"][key])) for name, key in (
                ("bed_freeze_temperature", "bed_freeze_temperature"), ("bed_work_of_adhesion", "bed_work_of_adhesion"),
                ("bed_peel_energy", "bed_peel_energy"), ("bed_strength", "bed_strength"),
                ("bed_contact_width", "bed_contact_width"), ("bed_fresh_adhesion_energy", "bed_fresh_adhesion_energy"),
                ("weld_healed_energy", "weld_healed_energy")) if key in d["contact"]},
            solid_factor_T=None if sf is None else np.array([float(t) for t in _v(sf["T"])]),
            solid_factor=None if sf is None else np.array([float(f) for f in _v(sf["factor"])]),
        )

    def viscosity(self, T, chi=0.0):
        """Zero-shear viscosity (Pa s) at temperature T and solid fraction chi, as the rod's relaxation uses it."""
        return self.zero_shear_viscosity * self.shift_factor(T) * np.exp(self.chi_relax_beta * np.asarray(chi))

    def melt_moduli(self, T, omega):
        """Storage and loss moduli G', G'' (Pa) of the melt from the Prony modes alone (no solid fraction) at
        temperature T and angular frequency omega (arrays of one shape)."""
        T = np.atleast_1d(np.asarray(T, dtype=float))
        w = np.broadcast_to(np.asarray(omega, dtype=float), T.shape)
        lam = self.shift_factor(T)[:, None] * self.prony_lambda[None, :]
        xk = w[:, None] * lam
        d = 1.0 + xk * xk
        return (np.sum(self.prony_G * xk * xk / d, axis=1), np.sum(self.prony_G * xk / d, axis=1))

    def solid_temperature_factor(self, T):
        """f(T), the factor on G_solid at temperature T (K): 1 when the card gives no table."""
        T = np.asarray(T, dtype=float)
        if self.solid_factor_T is None:
            return np.ones_like(T)
        return np.interp(T, self.solid_factor_T, self.solid_factor)

    @property
    def plane_strain_modulus(self):
        """E* = E / (1 - nu^2) of the solidified rubber (E = 3 G_solid, nu = 1/2)."""
        return 3.0 * self.G_solid / 0.75

    @property
    def zero_shear_viscosity(self):
        return float(np.sum(self.prony_G * self.prony_lambda))

    @property
    def weld_full_heal_time(self):
        """Equivalent time at T_ref for a weld to heal fully: heal_time_fraction * longest relaxation time."""
        return self.heal_time_fraction * float(np.max(self.prony_lambda))

    @property
    def weld_strength(self):
        """Strength (Pa) of a fully healed weld: weld_strength_fraction * bulk tensile strength."""
        return self.weld_strength_fraction * self.tensile_strength

    def shift_factor(self, T):
        s = self.shift
        if s["type"].upper() == "WLF":
            return wlf_shift(T, float(s["C1"]), float(s["C2"]), float(s["T_ref"]))
        if s["type"].lower() == "arrhenius":
            return arrhenius_shift(T, float(s["Ea"]), float(s["T_ref"]))
        raise ValueError(f"unknown shift type {s['type']}")

    # ---------------------------------------------------------------- rod construction and coupling

    def rod_moduli(self):
        """Per-mode (E, G, lambda_ref): Prony modes then the solid mode."""
        G = np.concatenate([self.prony_G, [self.G_solid]])
        lam = np.concatenate([self.prony_lambda, [np.inf]])
        return 3.0 * G, G, lam

    def thermal_props(self, **kw):
        return ThermalProps(density=self.density, cp=self.cp, k=self.k, emissivity=self.emissivity,
                            nakamura=self.nakamura, **kw)

    def apply(self, rod, T_vertex, chi_vertex):
        """Set the rod's per-element relaxation times and solid-mode modulus from T and chi at vertices. The solid
        mode's multiplier is chi f(T); what it gains is born stress-free in the rod's current shape."""
        K = self.prony_lambda.size
        Te = 0.5 * (T_vertex[:-1] + T_vertex[1:])
        ce = 0.5 * (chi_vertex[:-1] + chi_vertex[1:])
        Tb = T_vertex[1:-1]
        cb = chi_vertex[1:-1]
        for T_, c_, relax in ((Te, ce, rod.relax_s), (Tb, cb, rod.relax_b)):
            a = self.shift_factor(T_) * np.exp(self.chi_relax_beta * c_)
            relax[:, :K] = a[:, None] * self.prony_lambda[None, :]
            relax[:, K] = np.inf
        rod.set_mode_modulus(K, ce * self.solid_temperature_factor(Te), cb * self.solid_temperature_factor(Tb))
