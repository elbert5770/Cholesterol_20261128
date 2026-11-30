"""Profile likelihood and Fisher information of the Fig. 1 fit with S_A free: the profile picks up the unidentifiable S_A.

    python Model_run.py --optimize Fig1_SA --diagnostics _PROFILE_ONLY     # the engine's own run (stops at its screen)
    python Profile_SA_demo.py                                              # this script

Why a separate script: PyAntiGen's slice screen proves S_A unbounded in about a second and then HALTS before it starts any
profile point ("there is deliberately no flag to skip this check"), which is the engine doing its job. To still SEE the
profile curve, this script computes the profile directly on the same RoadRunner model and data:

  * the model is simulated for real for every point (S_A enters through Update/sync_steady_state exactly as in a fit, so
    the flatness is a property of the ODE model, not an assumption of this script);
  * dNLL uses the engine's convention, the NLL with the noise sigma concentrated out:
    dNLL = (n / 2) ln(RSS / RSS_min), RSS = sum of squared residuals in log10 specific activity (like
    Fig1_loss_config). Checked against the engine's stored profile points of the 4-parameter fit: they agree to
    4 digits (a frozen-sigma 0.5 dRSS / sigma^2 would not: it is 25 % higher 3 sigma out);
  * for each parameter the other fitted parameters are re-optimized at every grid point (that is what makes it a
    PROFILE and not a slice);
  * as a check, the same code profiles the four identifiable parameters, and its 95 % CIs are compared with the
    engine's profile of the 4-parameter Fig1 fit (results/.../*_Fig1_Fig1_profile_summary_*.txt);
  * the FIM is J^T J / sigma^2 from finite differences of the model, with log10-parameters, and its eigen-decomposition
    is printed (the engine's Wald step reports the same singularity).

Outputs: results/<MODEL_NAME>/<MODEL_NAME>_Fig1_SA_identifiability.png and ..._Fig1_SA_profiles.csv
"""
import glob
import json
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tellurium as te
from scipy.optimize import least_squares

import AntiGen_paths
from Modules.Nestel1969 import load_fig1_digitized
from Modules.Update_parameters import sync_steady_state
from Plot_Structure import load_profile_cis
from pyantigen.generate.antimony_utils import load_antimony_files

THRESH = 1.9207          # chi2(1, 0.95) / 2, the engine's profile threshold
NAMES = ["k_AA", "k_BB", "M_A", "PR", "S_A"]
FITTED4 = NAMES[:4]


class Model:
    """The RoadRunner two-pool model, evaluated at the Fig. 1 sampling times."""

    def __init__(self):
        self.r = te.loada(load_antimony_files(AntiGen_paths.MODEL_NAME, AntiGen_paths.REPO_ROOT))
        self.r.integrator.absolute_tolerance = 1e-12
        self.r.integrator.relative_tolerance = 1e-10
        data = load_fig1_digitized()
        self.t, self.y = data["time"].values, data["logSA"].values
        self.n_eval = 0

    def log_sa(self, theta):
        """log10 specific activity at the data times for theta = dict of linear parameter values."""
        r = self.r
        r.resetAll()
        for k, v in theta.items():
            r[k] = float(v)
        sync_steady_state(r)
        res = r.simulate(0, 84, 841, ["time", "SA_PoolA"])
        self.n_eval += 1
        return np.log10(np.interp(self.t, res[:, 0], res[:, 1]))

    def rss(self, theta):
        return float(np.sum((self.log_sa(theta) - self.y) ** 2))


def as_theta(x_log, names):
    return {n: 10.0 ** v for n, v in zip(names, x_log)}


def profile(model, base, name, grid, nuis_names, rss_min, n):
    """dNLL along `grid` (linear values of `name`), re-optimizing `nuis_names` (log10 scale) at each point."""
    rows = []
    x_prev = np.log10([base[n] for n in nuis_names])
    # walk outwards from the optimum in both directions, warm-starting from the neighbour
    order = np.argsort(np.abs(np.log10(grid) - np.log10(base[name])))
    start = {}
    for idx in order:
        value = grid[idx]
        # warm start: nearest already-solved point on the same side, else the optimum
        side = np.sign(np.log10(value) - np.log10(base[name]))
        cands = [(abs(np.log10(v) - np.log10(value)), x) for (v, s), x in start.items() if s == side]
        x0 = min(cands, key=lambda c: c[0])[1] if cands else x_prev
        fixed = {name: value, **{n: base[n] for n in NAMES if n not in nuis_names and n != name}}

        def f(x):
            return model.rss({**fixed, **as_theta(x, nuis_names)})

        if nuis_names:
            def resid(x):
                return model.log_sa({**fixed, **as_theta(x, nuis_names)}) - model.y

            sol = least_squares(resid, x0, method="lm", xtol=1e-14, ftol=1e-14, gtol=1e-14)
            x_best, rss = sol.x, 2.0 * sol.cost
        else:
            x_best, rss = np.array([]), model.rss(fixed)
        start[(value, side)] = x_best
        rows.append({"parameter": name, "value": value, "dNLL": 0.5 * n * np.log(rss / rss_min)})
    return pd.DataFrame(rows).sort_values("value").reset_index(drop=True)


def crossings(df):
    """95 % CI bounds from the first threshold crossing each side of the minimum (linear interpolation), or None."""
    v, d = np.log10(df["value"].values), df["dNLL"].values
    i0 = int(np.argmin(d))

    def cross(rng):
        for a, b in rng:
            if (d[a] - THRESH) * (d[b] - THRESH) < 0:
                return 10 ** (v[a] + (THRESH - d[a]) * (v[b] - v[a]) / (d[b] - d[a]))
        return None

    lo = cross([(i, i - 1) for i in range(i0, 0, -1)])
    hi = cross([(i, i + 1) for i in range(i0, len(d) - 1)])
    return lo, hi


def fim(model, base, sigma2, step=1e-3):
    """FIM = J^T J / sigma^2 for the 5 parameters on a log10 scale; J by central differences of the residuals."""
    x0 = np.log10([base[n] for n in NAMES])
    J = np.zeros((len(model.t), len(NAMES)))
    for j in range(len(NAMES)):
        up, dn = x0.copy(), x0.copy()
        up[j] += step
        dn[j] -= step
        J[:, j] = (model.log_sa(as_theta(up, NAMES)) - model.log_sa(as_theta(dn, NAMES))) / (2 * step)
    return J, J.T @ J / sigma2


def main():
    repo, name = AntiGen_paths.REPO_ROOT, AntiGen_paths.MODEL_NAME
    results = os.path.join(repo, "results", name)
    model = Model()

    # optimum of the 5-parameter fit (the engine's result); S_A is wherever the optimizer happened to stop
    fit5 = json.load(open(max(glob.glob(os.path.join(results, "fits", "Fig1SA_*.json")), key=os.path.getmtime)))
    base = dict(fit5["complete"]["parameters"])
    n = len(model.t)
    rss_min = model.rss(base)
    sigma2 = rss_min / n
    print(f"Optimum of the 5-parameter fit: {base}")
    print(f"RSS_min = {rss_min:.6g} (log10 units^2), sigma_MLE = {np.sqrt(sigma2):.5f}, n = {n}")

    # ---- FIM ---------------------------------------------------------------------------------------------------
    J, F = fim(model, base, sigma2)
    w, V = np.linalg.eigh(F)
    print("\nFisher information (log10 parameters), eigenvalues:", np.array2string(w, precision=4))
    k = int(np.argmin(np.abs(w)))
    print("eigenvector of the smallest eigenvalue:", dict(zip(NAMES, np.round(V[:, k], 6))))
    print("column norm of J per parameter:", dict(zip(NAMES, np.array([np.linalg.norm(J[:, j]) for j in range(5)]).round(10))))
    F4 = F[:4, :4]
    cov4 = np.linalg.inv(F4)
    se_log = np.sqrt(np.diag(cov4))
    print("4-parameter FIM (S_A dropped): condition number %.1f; Wald SE of log10 params:" % np.linalg.cond(F4),
          dict(zip(FITTED4, se_log.round(5))))

    # ---- profiles ----------------------------------------------------------------------------------------------
    frames, cis = {}, {}
    for nm in FITTED4:
        grid = base[nm] * 10 ** np.linspace(-0.2, 0.2, 31)
        nuis = [m for m in FITTED4 if m != nm]
        frames[nm] = profile(model, base, nm, grid, nuis, rss_min, n)
        cis[nm] = crossings(frames[nm])
        print(f"profile {nm:5s} 95% CI = {cis[nm]}   (min dNLL on grid {frames[nm]['dNLL'].min():.3g})")
    grid = np.logspace(-3, 2.5, 45)                       # 5.5 decades; the physical range is 0..PR
    frames["S_A"] = profile(model, base, "S_A", grid, FITTED4, rss_min, n)
    cis["S_A"] = crossings(frames["S_A"])
    d = frames["S_A"]["dNLL"]
    print(f"profile S_A   95% CI = {cis['S_A']}   dNLL over {grid[0]:g} .. {grid[-1]:g} g/day: "
          f"min {d.min():.3g}, max {d.max():.3g}")
    pd.concat(frames.values()).to_csv(os.path.join(results, f"{name}_Fig1_SA_profiles.csv"), index=False)

    # check against the engine's profile of the 4-parameter fit
    eng = load_profile_cis(results)
    print("\n   this script            engine (Fig1, 4 params)")
    for nm in FITTED4:
        lo, hi = cis[nm]
        e = eng.get(nm)
        print(f"{nm:5s} [{lo:.4f}, {hi:.4f}]    " + (f"[{e[0]:.4f}, {e[1]:.4f}]" if e else "n/a"))
    print(f"model evaluations: {model.n_eval}")

    # ---- figure ----------------------------------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.6))
    for ax, nm in zip(axes.ravel()[:4], FITTED4):
        df = frames[nm]
        ax.plot(df["value"], df["dNLL"], "o-", color="#1f77b4", ms=4)
        ax.axhline(THRESH, color="#d62728", ls="--", lw=1.2)
        lo, hi = cis[nm]
        for b in (lo, hi):
            if b:
                ax.axvline(b, color="0.5", lw=0.8)
        e = eng.get(nm)
        if e:
            for b in e:
                ax.axvline(b, color="#2ca02c", lw=1.2, ls=":")
        ax.axvline(base[nm], color="k", lw=0.6)
        ax.set_ylim(-0.2, 5)
        ax.set_xlabel(nm)
        ax.set_ylabel("ΔNLL")
        ax.set_title(f"{nm}: 95% CI [{lo:.4g}, {hi:.4g}]", fontsize=10)
    ax = axes[1, 1]
    df = frames["S_A"]
    ax.semilogx(df["value"], df["dNLL"], "o-", color="#d62728", ms=4)
    ax.axhline(THRESH, color="#d62728", ls="--", lw=1.2)
    ax.axvspan(0.2, base["PR"], color="#f2c94c", alpha=0.35, label="physical range for pool B\n(0.2 ≤ S_A ≤ PR, paper)")
    ax.set_ylim(-0.2, 5)
    ax.set_xlabel("S_A (g/day), log scale")
    ax.set_ylabel("ΔNLL")
    ax.set_title(f"S_A: ΔNLL ≤ {df['dNLL'].max():.1e} over 5.5 decades — never crosses: CI is open", fontsize=10,
                 color="#d62728")
    ax.legend(loc="upper left", fontsize=8)
    ax = axes[1, 2]
    floor = 1e-12 * max(abs(w).max(), 1)
    ax.bar(range(5), np.maximum(np.abs(w), floor), color=["#d62728" if i == k else "#1f77b4" for i in range(5)])
    ax.set_yscale("log")
    ax.set_xticks(range(5))
    ax.set_xticklabels([f"λ{i + 1}" for i in range(5)])
    ax.set_ylabel("eigenvalue of the FIM (log10 parameters)")
    ax.set_title(f"FIM eigenvalues; smallest = {w[k]:.1e}\nits eigenvector is S_A alone "
                 f"(|component| = {abs(V[4, k]):.6f})", fontsize=10)
    fig.suptitle("Fig. 1 fit with S_A also fitted: the profile likelihood and the FIM both flag S_A "
                 "(grey = this script's CI, green dotted = engine's CI of the 4-parameter fit)", fontsize=12)
    fig.tight_layout()
    out = os.path.join(results, f"{name}_Fig1_SA_identifiability.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"Figure saved to: {out}")


if __name__ == "__main__":
    main()
