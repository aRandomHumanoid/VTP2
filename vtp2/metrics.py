"""Pattern, tangling and arch metrics computed from the deposited thread and each vertex's deposition time.

Because contact never lets strands cross, the over/under order of every crossing is an exact record:
* inverted crossings: crossings in the vertical projection where the later strand lies below the earlier
  one; zero means the structure can be lifted off layer by layer (no interlock);
* Gauss linking between two groups of thread (exact solid-angle formula per segment pair);
* the arch catalog: runs of thread with nothing beneath them over more than one thread diameter;
* pattern descriptors for single lines: coil radius, coiling frequency, pitch and regime.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree


# ---------------------------------------------------------------- geometry helpers

def _seg_intersect_2d(p1, p2, q1, q2):
    """Parameters (s, t) of the intersection of segments p1p2 and q1q2 in 2D, or None."""
    r = p2 - p1
    s_ = q2 - q1
    den = r[0] * s_[1] - r[1] * s_[0]
    if abs(den) < 1e-18:
        return None
    qp = q1 - p1
    s = (qp[0] * s_[1] - qp[1] * s_[0]) / den
    t = (qp[0] * r[1] - qp[1] * r[0]) / den
    if 0.0 <= s < 1.0 and 0.0 <= t < 1.0:  # half-open: a crossing at a shared vertex counts once
        return s, t
    return None


def segment_pairs_near(x, reach):
    """Candidate pairs of segments (i, j), i < j - 1, whose midpoints are within reach in the xy plane."""
    mid = 0.5 * (x[:-1, :2] + x[1:, :2])
    tree = cKDTree(mid)
    pairs = tree.query_pairs(reach, output_type="ndarray")
    if pairs.size == 0:
        return np.zeros((0, 2), dtype=int)
    pairs = np.sort(pairs, axis=1)
    return pairs[pairs[:, 1] - pairs[:, 0] > 1]


# ---------------------------------------------------------------- tangling

def crossings(x, birth, max_edge=None):
    """All crossings of the thread with itself in the vertical projection.

    Returns a list of dicts with the crossing point, the two segment indices, the height of each strand
    there, and whether the crossing is inverted (later strand below earlier strand).
    """
    seg_len = np.linalg.norm(np.diff(x[:, :2], axis=0), axis=1)
    reach = float(seg_len.max()) if max_edge is None else max_edge
    out = []
    for i, j in segment_pairs_near(x, reach):
        hit = _seg_intersect_2d(x[i, :2], x[i + 1, :2], x[j, :2], x[j + 1, :2])
        if hit is None:
            continue
        s, t = hit
        zi = x[i, 2] + s * (x[i + 1, 2] - x[i, 2])
        zj = x[j, 2] + t * (x[j + 1, 2] - x[j, 2])
        bi = birth[i] + s * (birth[i + 1] - birth[i])
        bj = birth[j] + t * (birth[j + 1] - birth[j])
        later_below = (bj > bi and zj < zi) or (bi > bj and zi < zj)
        out.append(dict(i=int(i), j=int(j), point=x[i, :2] + s * (x[i + 1, :2] - x[i, :2]),
                        z_i=float(zi), z_j=float(zj), inverted=bool(later_below)))
    return out


def inverted_crossing_density(x, birth, volume):
    cr = crossings(x, birth)
    n_inv = sum(c["inverted"] for c in cr)
    return dict(crossings=len(cr), inverted=n_inv, inverted_per_mm3=n_inv / (volume * 1e9) if volume else math.nan)


def _gauss_pair(a0, a1, b0, b1):
    """Exact Gauss linking contribution of two straight segments (Klenin and Langowski 2000)."""
    r13, r14, r23, r24 = b0 - a0, b1 - a0, b0 - a1, b1 - a1
    def unit(v):
        n = np.linalg.norm(v)
        return v / n if n > 0 else v
    n1 = unit(np.cross(r13, r14))
    n2 = unit(np.cross(r14, r24))
    n3 = unit(np.cross(r24, r23))
    n4 = unit(np.cross(r23, r13))
    omega = (math.asin(np.clip(np.dot(n1, n2), -1, 1)) + math.asin(np.clip(np.dot(n2, n3), -1, 1))
             + math.asin(np.clip(np.dot(n3, n4), -1, 1)) + math.asin(np.clip(np.dot(n4, n1), -1, 1)))
    sign = np.sign(np.dot(np.cross(b1 - b0, a1 - a0), r13))
    return omega * sign / (4 * math.pi)


def gauss_linking(curve_a, curve_b):
    """Gauss linking integral between two polylines (integer for two closed curves)."""
    total = 0.0
    for i in range(len(curve_a) - 1):
        for j in range(len(curve_b) - 1):
            total += _gauss_pair(curve_a[i], curve_a[i + 1], curve_b[j], curve_b[j + 1])
    return total


# ---------------------------------------------------------------- arches

def supported(x, radius, bed_z=0.0, tol=None):
    """A vertex is supported if it rests on the bed or on another strand directly beneath it."""
    tol = 0.05 * radius if tol is None else tol
    on_bed = x[:, 2] - radius - bed_z < tol
    tree = cKDTree(x)
    sup = on_bed.copy()
    for i in np.nonzero(~on_bed)[0]:
        for j in tree.query_ball_point(x[i], 2 * radius + tol):
            if abs(j - i) > 3 and x[j, 2] < x[i, 2] - 0.5 * radius:
                sup[i] = True
                break
    return sup


def arch_catalog(x, birth, radius, bed_z=0.0, min_span=None):
    """Runs of unsupported thread longer than min_span (default one diameter) between supported vertices."""
    min_span = 2 * radius if min_span is None else min_span
    sup = supported(x, radius, bed_z)
    arches = []
    i = 0
    n = len(x)
    while i < n:
        if sup[i]:
            i += 1
            continue
        j = i
        while j < n and not sup[j]:
            j += 1
        a, b = max(i - 1, 0), min(j, n - 1)
        span = float(np.linalg.norm(x[b, :2] - x[a, :2]))
        if span >= min_span and sup[a] and sup[b]:
            chord_z = np.linspace(x[a, 2], x[b, 2], b - a + 1)
            sag = float(np.max(chord_z - x[a:b + 1, 2]))
            arches.append(dict(start=int(a), end=int(b), span=span, sag=sag,
                               height=float(np.max(x[a:b + 1, 2]) - bed_z), born=float(birth[a])))
        i = j
    return arches


# ---------------------------------------------------------------- single-line pattern

def pattern_descriptors(x, birth, radius, nozzle_velocity=(0.0, 0.0, 0.0), bed_z=0.0):
    """Coil radius, coiling frequency, pitch and regime of a single printed line.

    Each laid vertex is expressed relative to where the nozzle was when that vertex left it, so the
    coiling angle versus deposition time gives the frequency directly.
    """
    on = x[:, 2] - radius - bed_z < 0.5 * radius
    idx = np.nonzero(on)[0]
    if idx.size < 20:
        return dict(regime="none", laid_vertices=int(idx.size))
    V = np.asarray(nozzle_velocity, float)
    rel = x[idx, :2] - birth[idx, None] * V[None, :2]
    keep = slice(idx.size // 5, None)  # skip the start-up transient
    rel, tb = rel[keep], birth[idx][keep]
    c = rel.mean(axis=0)
    ang = np.unwrap(np.arctan2(rel[:, 1] - c[1], rel[:, 0] - c[0]))
    freq = abs(np.polyfit(tb, ang, 1)[0]) / (2 * math.pi) if np.ptp(tb) > 0 else math.nan
    amp = 0.5 * float(np.ptp(x[idx][keep][:, 1]))
    laid = x[idx][keep]
    n_cross = sum(1 for _ in crossings(laid, birth[idx][keep]))
    speed = float(np.linalg.norm(V))
    pitch = speed / freq if freq and freq > 0 else math.nan
    if n_cross >= 2:
        regime = "coiling"
    elif amp > 0.5 * radius:
        regime = "meandering"
    else:
        regime = "straight"
    return dict(regime=regime, coil_radius=amp, frequency_hz=freq, pitch=pitch, crossings=n_cross,
                laid_vertices=int(idx.size))
