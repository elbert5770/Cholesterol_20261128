"""Figures for the two-pool cholesterol model (Nestel, Whyte & Goodman 1969, doi:10.1172/JCI106079).

Each plot function is called as plot(paths, results_dict) by the PyAntiGen engine. results_dict maps a
replicate label to {"results": simulation table, "replicate": ..., "data": ...}.
"""
import os

import matplotlib.pyplot as plt
import numpy as np

from .Nestel1969 import tracer_constants


def _save(fig, paths, name):
    tag = paths.get("plot_tag")
    plot_name = os.path.join(paths["plot_path"], paths["MODEL_NAME"] + (f"_{tag}" if tag else "") + f"_{name}.png")
    fig.savefig(plot_name, bbox_inches="tight", dpi=150)
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)


def _at0(results, name):
    """Value of a model variable at t = 0 (the steady state): pool sizes and fluxes are constant."""
    return float(np.asarray(results[name])[0])


def plot_subjects(paths, results_dict):
    """Table I subjects: specific-activity curves (paper Fig. 1) and the regressions on excess body weight
    (paper Figs. 3-5) from the model's own pool sizes and production rates."""
    fig, axes = plt.subplots(2, 2, figsize=(13, 10))
    ax_sa, ax_comp, ax_pr, ax_mb = axes.ravel()

    excess, pr, mb, labels = [], [], [], []
    cmap = plt.get_cmap("viridis")
    for label, item in results_dict.items():
        res, rep = item["results"], item["replicate"]
        s = rep["subject"]
        ex = float(s["Excess_weight_kg"])
        color = cmap(np.clip((ex + 5) / 37.0, 0, 1))
        ax_sa.semilogy(res["time"], res["SA_PoolA"], color=color, lw=1.2)
        excess.append(ex); labels.append(label)
        pr.append(_at0(res, "PR")); mb.append(_at0(res, "M_B"))
    ax_sa.set_xlabel("Days after injection")
    ax_sa.set_ylabel("Plasma cholesterol specific activity (cpm/mg)")
    ax_sa.set_title("22 subjects: SA(t) of pool A = plasma (colour: excess weight)")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-5, 32))
    fig.colorbar(sm, ax=ax_sa, label="Excess body weight (kg)")

    # Fig. 1: one subject's curve resolved into its two exponentials
    first = next(iter(results_dict.values()))
    s = first["replicate"]["subject"]
    res = first["results"]
    c = tracer_constants(float(s["kAA_per_day"]), float(s["kBB_per_day"]), float(s["M_A_g"]),
                         float(s["PR_g_day"]), _at0(res, "Dose_cpm"))
    t = np.asarray(res["time"])
    ax_comp.semilogy(t, res["SA_PoolA"], "k-", lw=2, label=f"model, subject {s['Subject']}")
    ax_comp.semilogy(t, c["A"] * np.exp(-c["alpha"] * t), "r--", label=f"A e^-αt: A={c['A']:.0f}, α={c['alpha']:.3f}/day")
    ax_comp.semilogy(t, c["B"] * np.exp(-c["beta"] * t), "b--", label=f"B e^-βt: B={c['B']:.0f}, β={c['beta']:.4f}/day")
    ax_comp.set_ylim(50, 4000)
    ax_comp.set_xlabel("Days after injection"); ax_comp.set_ylabel("cpm/mg")
    ax_comp.set_title("Resolution into two exponentials (paper Fig. 1)")
    ax_comp.legend(fontsize=8)

    excess, pr, mb = map(np.asarray, (excess, pr, mb))
    xs = np.linspace(min(excess.min(), 0), excess.max(), 50)
    ax_pr.scatter(excess, pr, c="tab:blue")
    ax_pr.plot(xs, 1.1025 + 0.0220 * xs, "k-", label="paper, n=22: 1.10 + 0.0220 x")
    b1, a1 = np.polyfit(excess, pr, 1)
    ax_pr.plot(xs, a1 + b1 * xs, "tab:blue", ls="--", label=f"model values: {a1:.2f} + {b1:.4f} x")
    ax_pr.set_xlabel("Excess body weight (kg)"); ax_pr.set_ylabel("Production rate PR (g/day)")
    ax_pr.set_title("Production rate vs excess weight (paper Figs. 3-4)")
    ax_pr.legend(fontsize=8)

    ax_mb.scatter(excess, mb, c="tab:red")
    ax_mb.plot(xs, 42.43 + 0.90 * xs, "k-", label="paper, n=22: 42.4 + 0.90 x")
    b2, a2 = np.polyfit(excess, mb, 1)
    ax_mb.plot(xs, a2 + b2 * xs, "tab:red", ls="--", label=f"model values: {a2:.1f} + {b2:.2f} x")
    ax_mb.set_xlabel("Excess body weight (kg)"); ax_mb.set_ylabel("Pool B size, mean estimate (g)")
    ax_mb.set_title("Size of pool B vs excess weight (paper Fig. 5)")
    ax_mb.legend(fontsize=8)

    fig.suptitle(f"Two-pool cholesterol model — {paths['MODEL_NAME']}", y=1.0)
    fig.tight_layout()
    _save(fig, paths, "Subjects")


def plot_pool_B_bounds(paths, results_dict):
    """One subject under the paper's lower, mean and upper estimates of pool B: the tracer cannot tell them apart."""
    fig, (ax_sa, ax_mb) = plt.subplots(1, 2, figsize=(12, 5))
    colors = {"lower": "tab:green", "mean": "tab:orange", "upper": "tab:purple"}
    widths = {"lower": 5, "mean": 3, "upper": 1.2}
    names, mbs, sbs = [], [], []
    for label, item in results_dict.items():
        bound = item["replicate"]["pool_B"]
        res = item["results"]
        ax_sa.semilogy(res["time"], res["SA_PoolA"], color=colors[bound], lw=widths[bound], alpha=0.8,
                       label=f"{bound}: M_B={_at0(res, 'M_B'):.1f} g, S_B={_at0(res, 'S_B'):.2f} g/day")
        names.append(bound); mbs.append(_at0(res, "M_B")); sbs.append(_at0(res, "S_B"))
    ax_sa.set_xlabel("Days after injection"); ax_sa.set_ylabel("Plasma specific activity (cpm/mg)")
    ax_sa.set_title("Identical SA(t): the tracer does not determine pool B")
    ax_sa.legend(fontsize=8)
    ax_mb.bar(names, mbs, color=[colors[n] for n in names])
    ax_mb.set_ylabel("Size of pool B, M_B (g)")
    ax_mb.set_title("...but the size of pool B differs 2-fold (Table I: M_B1 .. M_B2)")
    fig.tight_layout()
    _save(fig, paths, "PoolB_bounds")


def plot_fig8(paths, results_dict):
    """Fig. 8: pool sizes, fluxes and clearance of the three hypothetical models, from the simulated model."""
    n = len(results_dict)
    fig, axes = plt.subplots(1, n, figsize=(5 * n, 4.6), squeeze=False)
    for ax, (label, item) in zip(axes[0], results_dict.items()):
        res = item["results"]
        AP, AX, B = (_at0(res, k) for k in ("M_AP", "M_AX", "M_B"))
        ax.bar(["plasma\n(A_P)", "rest of A\n(A_X)", "pool B"], [AP, AX, B],
               color=["tab:red", "tab:orange", "tab:blue"])
        for i, v in enumerate((AP, AX, B)):
            ax.text(i, v, f"{v:.1f} g", ha="center", va="bottom")
        ax.set_ylim(0, 100)
        ax.set_ylabel("Cholesterol (g)")
        text = (f"r_AB {_at0(res, 'r_AB'):.2f}, r_BA {_at0(res, 'r_BA'):.2f} g/day\n"
                f"S_A {_at0(res, 'S_A'):.2f}, S_B {_at0(res, 'S_B'):.2f} g/day\n"
                f"excretion = PR = {_at0(res, 'PR'):.2f} g/day\n"
                f"MCR {_at0(res, 'MCR_ml_day'):.0f} ml/day, MCF {100 * _at0(res, 'MCF'):.0f} %/day")
        ax.text(0.97, 0.97, text, transform=ax.transAxes, ha="right", va="top", fontsize=8,
                bbox=dict(boxstyle="round", fc="white", ec="0.6"))
        ax.set_title(label.replace("_", ", "))
    fig.suptitle("Hypothetical models of cholesterol turnover (paper Fig. 8)")
    fig.tight_layout()
    _save(fig, paths, "Fig8")


def plot_fig1_fit(paths, results_dict):
    """Fitted specific-activity curve against the digitized points of paper Fig. 1."""
    fig, ax = plt.subplots(figsize=(8, 6))
    for label, item in results_dict.items():
        res, data = item["results"], item["data"].get(label)
        ax.semilogy(res["time"], res["SA_PoolA"], "k-", lw=2, label="model")
        k = {n: _at0(res, n) for n in ("k_AA", "k_BB", "M_A", "PR", "Dose_cpm")}
        c = tracer_constants(k["k_AA"], k["k_BB"], k["M_A"], k["PR"], k["Dose_cpm"])
        t = np.asarray(res["time"])
        ax.semilogy(t, c["A"] * np.exp(-c["alpha"] * t), "r--", lw=1, label=f"A={c['A']:.0f}, α={c['alpha']:.3f}/day")
        ax.semilogy(t, c["B"] * np.exp(-c["beta"] * t), "b--", lw=1, label=f"B={c['B']:.0f}, β={c['beta']:.4f}/day")
        if data is not None:
            ax.scatter(data["time"], data["SA_cpm_mg"], c="k", s=25, zorder=5, label="paper Fig. 1 (digitized)")
        ax.set_title(f"k_AA={k['k_AA']:.3f}, k_BB={k['k_BB']:.4f}/day, M_A={k['M_A']:.1f} g, PR={k['PR']:.2f} g/day",
                     fontsize=10)
    ax.set_ylim(100, 3000)
    ax.set_xlabel("Days after injection"); ax.set_ylabel("Plasma cholesterol specific activity (cpm/mg)")
    ax.legend()
    _save(fig, paths, "Fig1")
