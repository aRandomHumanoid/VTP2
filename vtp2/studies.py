"""Studies (M6): ensembles, sensitivity analysis through a Gaussian-process surrogate, blind predictions.

* Ensembles run several simulations at once with a fixed thread count each (measured in M0: one run gains
  only about 2.5x from 16 threads, so throughput comes from running 4 at a time).
* Sobol indices (Saltelli sampling, Jansen estimators). Lay-downs are chaotic, so direct Sobol over
  ~10 parameters would need thousands of runs; instead a Gaussian process with a noise term is fitted to
  a few hundred runs and the indices are computed on its mean, checked against held-out runs.
* Blind predictions are written as JSON with a SHA-256 content hash, ready for a third-party timestamp
  (GitHub release, OSF or Zenodo record) before the print.
"""
from __future__ import annotations

import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.stats import qmc


# ---------------------------------------------------------------- ensembles

def _init_worker(threads):
    os.environ["XLA_FLAGS"] = f"--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads={threads}"
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[var] = str(threads)
    try:
        import ipctk
        ipctk.set_num_threads(threads)
    except ImportError:
        pass


def run_ensemble(fn, configs, workers=4, threads_per_worker=4):
    """Run fn(config) for every config, `workers` at a time. fn must be importable (module-level)."""
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(threads_per_worker,)) as ex:
        return list(ex.map(fn, configs))


def perturbed(base: dict, uncertainty: dict, n, seed=0):
    """n parameter sets: each key in `uncertainty` drawn as base * (1 + sd * N(0, 1))."""
    rng = np.random.default_rng(seed)
    out = []
    for k in range(n):
        p = dict(base)
        for key, sd in uncertainty.items():
            p[key] = base[key] * (1.0 + sd * rng.standard_normal())
        p["seed"] = int(seed * 100003 + k)
        out.append(p)
    return out


# ---------------------------------------------------------------- Sobol indices

def saltelli_matrices(n, bounds, seed=0):
    """Two independent scrambled-Sobol sample matrices A, B (n x d) scaled to bounds [(lo, hi), ...]."""
    d = len(bounds)
    s = qmc.Sobol(2 * d, scramble=True, seed=seed).random(n)
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    A = lo + s[:, :d] * (hi - lo)
    B = lo + s[:, d:] * (hi - lo)
    return A, B


def sobol_indices(f, n, bounds, seed=0):
    """First-order S_i and total S_Ti with Saltelli (2010) / Jansen estimators; f maps (m, d) -> (m,)."""
    A, B = saltelli_matrices(n, bounds, seed)
    d = A.shape[1]
    fA, fB = f(A), f(B)
    var = np.var(np.concatenate([fA, fB]))
    S1, ST = np.zeros(d), np.zeros(d)
    for i in range(d):
        ABi = A.copy()
        ABi[:, i] = B[:, i]
        fABi = f(ABi)
        S1[i] = np.mean(fB * (fABi - fA)) / var
        ST[i] = 0.5 * np.mean((fA - fABi) ** 2) / var
    return S1, ST


# ---------------------------------------------------------------- Gaussian-process surrogate

class GaussianProcess:
    """Zero-mean GP on standardized outputs: ARD squared-exponential kernel plus a noise term.

    Hyperparameters maximize the log marginal likelihood with analytic gradients.
    """

    JITTER = 1e-6

    def fit(self, X, y, restarts=2, seed=0):
        X = np.asarray(X, float)
        y = np.asarray(y, float)
        self.lo, self.hi = X.min(axis=0), X.max(axis=0)
        self.X = (X - self.lo) / np.where(self.hi > self.lo, self.hi - self.lo, 1.0)
        self.mu, self.sd = y.mean(), y.std() or 1.0
        self.y = (y - self.mu) / self.sd
        d = X.shape[1]
        rng = np.random.default_rng(seed)
        best = None
        for r in range(restarts):
            x0 = np.concatenate([np.log(rng.uniform(0.15, 0.8, d)), [0.0], [np.log(0.1)]])
            res = minimize(self._nll_grad, x0, jac=True, method="L-BFGS-B",
                           bounds=[(np.log(0.02), np.log(20.0))] * d + [(-3, 3), (np.log(1e-4), 0)])
            if best is None or res.fun < best.fun:
                best = res
        self.theta = best.x
        self._factor()
        return self

    def _kernel(self, A, B, theta):
        d = A.shape[1]
        ls = np.exp(theta[:d])
        sf2 = np.exp(2 * theta[d])
        D = ((A[:, None, :] - B[None, :, :]) / ls) ** 2
        return sf2 * np.exp(-0.5 * D.sum(axis=2))

    def _nll_grad(self, theta):
        X, y = self.X, self.y
        n, d = X.shape
        ls = np.exp(theta[:d])
        Kf = self._kernel(X, X, theta)
        sn2 = np.exp(2 * theta[-1])
        K = Kf + (sn2 + self.JITTER) * np.eye(n)
        try:
            cf = cho_factor(K, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return 1e10, np.zeros_like(theta)
        a = cho_solve(cf, y, check_finite=False)
        nll = 0.5 * y @ a + np.log(np.diag(cf[0])).sum() + 0.5 * n * np.log(2 * np.pi)
        Kinv = cho_solve(cf, np.eye(n), check_finite=False)
        W = Kinv - np.outer(a, a)  # dNLL/dtheta = 0.5 tr(W dK/dtheta)
        g = np.empty_like(theta)
        for i in range(d):
            dK = Kf * ((X[:, None, i] - X[None, :, i]) ** 2) / ls[i] ** 2
            g[i] = 0.5 * np.sum(W * dK)
        g[d] = 0.5 * np.sum(W * 2 * Kf)
        g[d + 1] = 0.5 * np.trace(W) * 2 * sn2
        return nll, g

    def _factor(self):
        n = self.X.shape[0]
        K = self._kernel(self.X, self.X, self.theta) + (np.exp(2 * self.theta[-1]) + self.JITTER) * np.eye(n)
        self.L = np.linalg.cholesky(K)
        self.alpha = np.linalg.solve(self.L.T, np.linalg.solve(self.L, self.y))

    def predict(self, Xq, return_std=False):
        Z = (np.asarray(Xq, float) - self.lo) / np.where(self.hi > self.lo, self.hi - self.lo, 1.0)
        Ks = self._kernel(Z, self.X, self.theta)
        mean = Ks @ self.alpha * self.sd + self.mu
        if not return_std:
            return mean
        v = np.linalg.solve(self.L, Ks.T)
        d = self.X.shape[1]
        var = np.exp(2 * self.theta[d]) - np.sum(v * v, axis=0)
        return mean, np.sqrt(np.maximum(var, 0.0)) * self.sd

    @property
    def noise_sd(self):
        return float(np.exp(self.theta[-1]) * self.sd)


def surrogate_sobol(X, y, bounds, n=4096, seed=0, holdout=0.2):
    """Fit a GP to (X, y), report held-out error, and compute Sobol indices on the GP mean."""
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(y))
    n_test = int(holdout * len(y))
    test, train = idx[:n_test], idx[n_test:]
    gp = GaussianProcess().fit(X[train], y[train], seed=seed)
    rmse = float(np.sqrt(np.mean((gp.predict(X[test]) - y[test]) ** 2))) if n_test else float("nan")
    S1, ST = sobol_indices(gp.predict, n, bounds, seed)
    return dict(S1=S1, ST=ST, holdout_rmse=rmse, noise_sd=gp.noise_sd, y_sd=float(np.std(y)))


# ---------------------------------------------------------------- blind predictions

def record_prediction(path, manifest: dict, prediction: dict):
    """Write a blind prediction with a SHA-256 content hash. Deposit the file with a third-party
    timestamp (GitHub release, OSF or Zenodo) before printing; git commit dates alone are self-set."""
    body = dict(manifest=manifest, prediction=prediction,
                written_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"))
    text = json.dumps(body, sort_keys=True, indent=1, default=float)
    digest = hashlib.sha256(text.encode()).hexdigest()
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(dict(sha256=digest, record=body), indent=1, default=float))
    return digest
