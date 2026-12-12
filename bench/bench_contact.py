"""Contact and linear-solve cost benchmark for VTP2 sizing on this workstation.

Builds deposited-thread geometries (translating coils, stacked so crossing
threads rest on each other), then times the per-Newton-iteration contact work
with IPC Toolkit (broad phase, collision set, barrier value/gradient/Hessian,
continuous collision detection) and a sparse factorization of the step matrix.
Units: mm. Thread radius 0.25 mm, vertex spacing 0.05 mm.
"""
import json
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import ipctk

R_T = 0.25            # thread radius (mm)
H = 0.05              # vertex spacing along the thread (mm)
THICK = 2 * R_T       # centerline separation at contact (mm)
DHAT = 0.02 * R_T     # barrier activation distance, 2% of radius (mm)
GAP = 0.5 * DHAT      # resting gap at a crossing (mm)
K_EXCL = 16           # same-thread exclusion: 16 edges = 0.8 mm, about pi * r
D_STACK = THICK + GAP
SKIP_TI = False


def resample(path, h=H):
    seg = np.linalg.norm(np.diff(path, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    t = np.arange(0.0, s[-1], h)
    return np.column_stack([np.interp(t, s, path[:, k]) for k in range(path.shape[1])])


def coil_track(start, direction, length, radius, vstar, fine=0.005):
    direction = np.asarray(direction, float)
    perp = np.array([-direction[1], direction[0]])
    thread_len = length / vstar if vstar > 0 else length
    s = np.arange(0.0, thread_len, fine)
    adv = vstar * s if vstar > 0 else np.zeros_like(s)
    c = np.asarray(start, float)[None, :] + np.outer(adv, direction)
    ang = s / radius
    return c + radius * (np.outer(np.cos(ang), direction) + np.outer(np.sin(ang), perp))


def structure(kind):
    """Return xy points of one continuous thread in deposition order."""
    R = 0.6
    if kind == "column":          # stationary nozzle: loops pile into a column
        return resample(coil_track((0, 0), (1, 0), 75.0, R, 0.0))
    if kind == "line_v03":        # single line, V* = 0.3
        return resample(coil_track((0, 0), (1, 0), 45.0, R, 0.3))
    if kind == "line_v01":        # single line, V* = 0.1 (dense)
        return resample(coil_track((0, 0), (1, 0), 15.0, R, 0.1))
    if kind.startswith("block"):  # continuous coiling along a snake path, layers alternate x / y
        side, layers = (5.0, 4) if kind == "block5" else (10.0, 4)
        hatch, vstar = 1.25, 0.3
        ntr = int(side / hatch)
        way = []
        for L in range(layers):
            for j in range(ntr):
                a = j * hatch
                ends = [(0.0, a), (side, a)] if j % 2 == 0 else [(side, a), (0.0, a)]
                if L % 2 == 1:
                    ends = [(p[1], p[0]) for p in ends]
                way.extend(ends)
        way = np.array(way)
        seg = np.linalg.norm(np.diff(way, axis=0), axis=1)
        u_w = np.concatenate([[0.0], np.cumsum(seg)])
        s = np.arange(0.0, u_w[-1] / vstar, 0.005)       # thread arc length
        u = vstar * s                                       # nozzle (coil center) arc length
        cx = np.interp(u, u_w, way[:, 0]); cy = np.interp(u, u_w, way[:, 1])
        pts = np.column_stack([cx + R * np.cos(s / R), cy + R * np.sin(s / R)])
        return resample(pts)
    raise ValueError(kind)


def stack_heights(xy, floor=None):
    """Causal stacking: each vertex rests on earlier thread (not its own last 0.8 mm)."""
    n = len(xy)
    floor = np.zeros(n) if floor is None else floor
    z = np.zeros(n)
    cell = D_STACK
    grid = {}
    keys = np.floor(xy / cell).astype(np.int64)
    placed = 0

    def req(k):
        kx, ky = keys[k]
        idx = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                lst = grid.get((kx + dx, ky + dy))
                if lst:
                    idx.extend(lst)
        if not idx:
            return R_T
        idx = np.fromiter(idx, dtype=np.int64, count=len(idx))
        d2 = np.sum((xy[idx] - xy[k]) ** 2, axis=1)
        m = d2 < D_STACK ** 2
        if not m.any():
            return R_T
        return max(R_T, float(np.max(z[idx[m]] + np.sqrt(D_STACK ** 2 - d2[m]))))

    for i in range(n):
        while placed < i - K_EXCL:
            grid.setdefault(tuple(keys[placed]), []).append(placed)
            placed += 1
        z[i] = max(floor[i], max(req(k) for k in range(max(0, i - 2), min(n, i + 3))))
    return z


def stack_heights_smooth(xy, slope=1.0, max_pass=40):
    """Stacking plus a slope limit (rise <= slope * horizontal step), iterated
    to a fixed point so no edge is steep enough to cut through a pile."""
    ds = np.r_[np.linalg.norm(np.diff(xy, axis=0), axis=1), 0.0]
    floor = np.zeros(len(xy))
    for _ in range(max_pass):
        z = stack_heights(xy, floor)
        zr = z.copy()
        for i in range(len(zr) - 2, -1, -1):          # rise ahead -> lift earlier
            zr[i] = max(zr[i], zr[i + 1] - slope * ds[i])
        for i in range(1, len(zr)):                    # drop behind -> lift later
            zr[i] = max(zr[i], zr[i - 1] - slope * ds[i - 1])
        if np.max(zr - z) < 1e-9:
            return z
        floor = zr
    return z


def build_mesh(xyz, n_dyn):
    """Reverse to newest-first so dynamic vertices are indices [0, n_dyn)."""
    V = np.asfortranarray(xyz[::-1].copy())
    n = len(V)
    E = np.asfortranarray(np.column_stack([np.arange(n - 1), np.arange(1, n)]).astype(np.int32))
    mesh = ipctk.CollisionMesh(V, E)
    excl = {(i, j): False for i in range(n) for j in range(i + 1, min(n, i + K_EXCL + 1))}
    filt = ipctk.make_sparse_filter(excl, True)
    if n_dyn < n:
        filt = filt & ipctk.make_static_obstacle_filter(n_dyn)
    mesh.can_collide = filt
    return mesh, V


def best_of(f, reps=3):
    best, out = float("inf"), None
    for _ in range(reps):
        t = time.perf_counter()
        out = f()
        best = min(best, time.perf_counter() - t)
    return best, out


def step_matrix(n_dyn, Hb):
    """Rod-like banded SPD block (stretch + bend stencil) plus the barrier Hessian."""
    n = n_dyn
    D1 = sp.diags([-np.ones(n - 1), np.ones(n - 1)], [0, 1], shape=(n - 1, n))
    D2 = sp.diags([np.ones(n - 2), -2 * np.ones(n - 2), np.ones(n - 2)], [0, 1, 2], shape=(n - 2, n))
    Krod = 1e3 * sp.eye(n) + 1e2 * (D1.T @ D1) + 1e1 * (D2.T @ D2)
    A = sp.kron(Krod, sp.eye(3)).tocsc()
    m = 3 * n
    Hd = Hb[:m, :m] if Hb.shape[0] >= m else sp.csc_matrix((m, m))
    return (A + Hd).tocsc()


def run_case(name, kind, dyn_frac=None, n_dyn_abs=None, threads=None, xyz_cache={}):
    if kind not in xyz_cache:
        xy = structure(kind)
        t0 = time.perf_counter()
        z = stack_heights_smooth(xy)
        xyz_cache[kind] = (np.column_stack([xy, z]), time.perf_counter() - t0)
    xyz, t_stack = xyz_cache[kind]
    n = len(xyz)
    n_dyn = n if dyn_frac is None and n_dyn_abs is None else (n_dyn_abs or int(dyn_frac * n))
    n_dyn = min(n_dyn, n)
    if threads:
        ipctk.set_num_threads(threads)
    mesh, V0 = build_mesh(xyz, n_dyn)

    # validity of the start state: minimum separation among filtered pairs
    probe = ipctk.NormalCollisions()
    probe.build(mesh, V0, 0.6, 0.0)
    # IPC Toolkit returns the squared distance here
    dmin_meas = float(np.sqrt(probe.compute_minimum_distance(mesh, V0))) if len(probe) else float("nan")
    dmin = min(THICK, 0.999 * dmin_meas)

    # Trial step: warm thread sags/slides as a smooth field (10 um amplitude,
    # 10 mm wavelength, so touching strands move nearly together), and the
    # newest 200 vertices (thread in flight) drop 25 um toward the pile.
    ph = np.array([0.3, 1.1, 2.0])
    kx = 2 * np.pi / 10.0
    field = 0.010 * np.column_stack([np.sin(kx * V0[:, 0] + ph[0]),
                                     np.sin(kx * V0[:, 1] + ph[1]),
                                     -np.abs(np.sin(kx * V0[:, 2] + ph[2]))])
    V1 = V0.copy()
    V1[:n_dyn] += field[:n_dyn]
    V1[:min(200, n_dyn), 2] -= 0.025
    V1 = np.asfortranarray(V1)

    out = {"case": name, "kind": kind, "n_vertices": n, "n_dynamic": n_dyn,
           "threads": ipctk.get_num_threads(), "min_sep_mm": round(dmin_meas, 5),
           "thickness_used_mm": round(dmin, 5), "stack_s": round(t_stack, 2)}

    def dcd_cands():
        c = ipctk.Candidates(); c.build(mesh, V0, 0.5 * (dmin + DHAT)); return c
    t, cdcd = best_of(dcd_cands); out["broad_dcd_ms"] = 1e3 * t
    out["dcd_candidates"] = len(cdcd)

    def coll_from():
        c = ipctk.NormalCollisions(); c.build(cdcd, mesh, V0, DHAT, dmin); return c
    t, coll = best_of(coll_from); out["collision_set_ms"] = 1e3 * t
    out["active_pairs"] = len(coll)

    B = ipctk.BarrierPotential(DHAT, 1.0)
    t, _ = best_of(lambda: B(coll, mesh, V0)); out["barrier_value_ms"] = 1e3 * t
    t, _ = best_of(lambda: B.gradient(coll, mesh, V0)); out["barrier_grad_ms"] = 1e3 * t
    t, Hb = best_of(lambda: B.hessian(coll, mesh, V0, ipctk.PSDProjectionMethod.CLAMP))
    out["barrier_hess_psd_ms"] = 1e3 * t

    def ccd_cands():
        c = ipctk.Candidates(); c.build(mesh, V0, V1, 0.5 * dmin); return c
    t, cccd = best_of(ccd_cands); out["broad_ccd_ms"] = 1e3 * t
    out["ccd_candidates"] = len(cccd)
    t, alpha = best_of(lambda: cccd.compute_collision_free_stepsize(mesh, V0, V1, dmin), reps=1) if not SKIP_TI else (float("nan"), float("nan"))
    out["ccd_narrow_ms"] = 1e3 * t
    out["ccd_alpha"] = round(alpha, 4)
    accd = ipctk.AdditiveCCD()
    t, alpha2 = best_of(lambda: cccd.compute_collision_free_stepsize(mesh, V0, V1, dmin, accd), reps=2)
    out["ccd_narrow_additive_ms"] = 1e3 * t
    out["ccd_alpha_additive"] = round(alpha2, 4)

    A = step_matrix(n_dyn, Hb)
    rhs = np.ones(A.shape[0])

    def factor():
        return spla.splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                         options={"SymmetricMode": True})
    t, lu = best_of(factor); out["factor_ms_superlu_1thread"] = 1e3 * t
    t, _ = best_of(lambda: lu.solve(rhs)); out["solve_ms"] = 1e3 * t
    out["dofs"] = A.shape[0]
    out["nnz_L_plus_U"] = int(lu.L.nnz + lu.U.nnz)

    # one Newton iteration: CCD pass + ~2 line-search energy evaluations + grad + Hessian + solve
    out["iter_contact_ms"] = (out["broad_ccd_ms"] + out["ccd_narrow_additive_ms"]
                              + 2 * (out["broad_dcd_ms"] + out["collision_set_ms"] + out["barrier_value_ms"])
                              + out["barrier_grad_ms"] + out["barrier_hess_psd_ms"])
    out["iter_total_ms"] = out["iter_contact_ms"] + out["factor_ms_superlu_1thread"] + out["solve_ms"]
    for k, v in list(out.items()):
        if isinstance(v, float) and k.endswith("_ms"):
            out[k] = round(v, 2)
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("block", "scaling"):
        SKIP_TI = True
    if which in ("all", "small"):
        run_case("M1 stationary coil column", "column")
        run_case("M4 single line V*=0.3", "line_v03")
        run_case("M4 single line V*=0.1", "line_v01")
    if which in ("all", "block"):
        run_case("M5 patch 5x5 mm, half dynamic", "block5", dyn_frac=0.5)
        run_case("M5 cube 10 mm, 5k dynamic", "block10", n_dyn_abs=5000)
        run_case("M5 cube 10 mm, 10k dynamic", "block10", n_dyn_abs=10000)
    if which in ("all", "scaling"):
        for th in (1, 2, 4, 8, 16):
            run_case(f"scaling cube 5k dynamic, {th} threads", "block10", n_dyn_abs=5000, threads=th)
