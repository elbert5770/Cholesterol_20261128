"""Draw the structure of the two-pool cholesterol model, with the optimized parameters in red.

    python Plot_Structure.py            # writes results/<MODEL_NAME>/<MODEL_NAME>_Structure.png

The red values are read from the latest cached fit (results/<MODEL_NAME>/fits/*.json, made by
`python Model_run.py --optimize Fig1`) and the 95 % profile CIs from the latest profile summary, if there is one.
Everything else is fixed or derived from the four fitted parameters by the model's rules
(antimony_modules/Cholesterol/two_pool.py).
"""
import glob
import json
import os
import re

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import AntiGen_paths
from Modules.Nestel1969 import S_A_for_pool_B_estimate

RED, BLACK, GREY = "#d62728", "#1a1a1a", "#6b6b6b"
POOL_A_FC, POOL_B_FC = "#fde9d9", "#dce9f7"


def load_fit(results_dir):
    path = max(glob.glob(os.path.join(results_dir, "fits", "*.json")), key=os.path.getmtime)
    with open(path, encoding="utf-8") as f:
        return json.load(f)["complete"]["parameters"], path


def load_profile_cis(results_dir):
    """{parameter: (low, high)} from the newest *_profile_summary_*.txt, or {}."""
    files = glob.glob(os.path.join(results_dir, "*_profile_summary_*.txt"))
    if not files:
        return {}
    text = open(max(files, key=os.path.getmtime), encoding="utf-8").read()
    cis = {}
    for name, lo, hi in re.findall(r"^(\w+)\n\s+optimum.*\n\s+profile 95% CI\s+\[([^,\]]+),\s*([^\]]+)\]", text, re.M):
        cis[name] = (float(lo), float(hi))
    return cis


def rich(ax, x, y, parts, size=11, ha="center", weight="normal"):
    """Text made of coloured pieces, [(string, colour), ...], laid out left to right around/from (x, y).

    A piece's width is measured as '|piece|' minus '||', because matplotlib's extent drops leading and trailing spaces.
    """
    renderer = ax.figure.canvas.get_renderer()
    inv = ax.transData.inverted()

    def width(string):
        t = ax.text(0, 0, string, fontsize=size, weight=weight)
        bb = t.get_window_extent(renderer)
        t.remove()
        return inv.transform((bb.x1, 0))[0] - inv.transform((bb.x0, 0))[0]

    bar = width("||")
    pieces = [(s, c, width(f"|{s}|") - bar) for s, c in parts]
    total = sum(w for _, _, w in pieces)
    x0 = x - total / 2 if ha == "center" else x
    for s, c, w in pieces:
        ax.text(x0, y, s, color=c, fontsize=size, ha="left", va="center", weight=weight, zorder=5)
        x0 += w


def arrow(ax, p0, p1, color=BLACK, lw=2.4, ls="-"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=22, lw=lw, color=color,
                                 linestyle=ls, zorder=3, shrinkA=0, shrinkB=0))


def main():
    repo = AntiGen_paths.REPO_ROOT
    model = AntiGen_paths.MODEL_NAME
    results_dir = os.path.join(repo, "results", model)
    p, fit_path = load_fit(results_dir)
    cis = load_profile_cis(results_dir)

    k_AA, k_BB, M_A, PR = (p[n] for n in ("k_AA", "k_BB", "M_A", "PR"))
    S_A = S_A_for_pool_B_estimate(PR, "mean")
    k_A = PR / M_A
    k_AB = k_AA - k_A
    r_AB = k_AB * M_A
    S_B = PR - S_A
    r_BA = r_AB + S_B
    M_B = r_BA / k_BB

    fig, ax = plt.subplots(figsize=(15, 10.4))
    ax.set_xlim(0, 16)
    ax.set_ylim(-1.6, 9.6)
    ax.axis("off")
    kAA, kBB, kA, kAB, kBA = r"$k_{AA}$", r"$k_{BB}$", r"$k_{A}$", r"$k_{AB}$", r"$k_{BA}$"
    MA, MB, SA, SB, PRs = r"$M_{A}$", r"$M_{B}$", r"$S_{A}$", r"$S_{B}$", "PR"
    minus = "−"

    # ---- pools ---------------------------------------------------------------------------------------------
    A0, A1, B0, B1, Y0, Y1 = 2.2, 6.0, 10.0, 13.8, 3.1, 6.4
    ax.add_patch(FancyBboxPatch((A0, Y0), A1 - A0, Y1 - Y0, boxstyle="round,pad=0.05,rounding_size=0.35",
                                fc=POOL_A_FC, ec=BLACK, lw=2.2, zorder=2))
    ax.add_patch(FancyBboxPatch((B0, Y0), B1 - B0, Y1 - Y0, boxstyle="round,pad=0.05,rounding_size=0.35",
                                fc=POOL_B_FC, ec=BLACK, lw=2.2, zorder=2))
    xa, xb = (A0 + A1) / 2, (B0 + B1) / 2
    ax.text(xa, Y1 - 0.45, "Pool A", fontsize=17, weight="bold", ha="center", va="center", zorder=4)
    ax.text(xa, Y1 - 0.98, "rapidly turning over:\nliver, plasma, red cells,\npart of the viscera", fontsize=10.5,
            ha="center", va="top", color=GREY, zorder=4)
    rich(ax, xa, Y0 + 0.55, [(MA, RED), (f" = {M_A:.1f} g", RED)], size=16, weight="bold")
    ax.text(xb, Y1 - 0.45, "Pool B", fontsize=17, weight="bold", ha="center", va="center", zorder=4)
    ax.text(xb, Y1 - 0.98, "slowly turning over:\nmuscle, skin, adipose tissue", fontsize=10.5,
            ha="center", va="top", color=GREY, zorder=4)
    rich(ax, xb, Y0 + 0.55, [(MB, BLACK), (f" = {M_B:.1f} g  (derived)", BLACK)], size=14.5, weight="bold")

    # ---- exchange between the pools ------------------------------------------------------------------------
    yt, yb = 5.35, 4.15
    arrow(ax, (A1 + 0.1, yt), (B0 - 0.1, yt), BLACK)
    arrow(ax, (B0 - 0.1, yb), (A1 + 0.1, yb), RED, lw=3.4)
    xm = (A1 + B0) / 2
    rich(ax, xm, yt + 0.62, [(kAB, BLACK), (" = ", BLACK), (kAA, RED), (f" {minus} ", BLACK), (kA, BLACK)], size=13)
    ax.text(xm, yt + 0.22, f"{k_AB:.4f} /day   (flux {r_AB:.2f} g/day)", fontsize=10.5, ha="center", color=GREY)
    rich(ax, xm, yb - 0.38, [(kBA, BLACK), (" = ", BLACK), (kBB, RED), (f" = {k_BB:.4f} /day", RED)],
         size=13, weight="bold")
    ax.text(xm, yb - 0.80, f"(flux {r_BA:.2f} g/day)", fontsize=10.5, ha="center", color=GREY)

    # ---- excretion (pool A only: k_B = 0) ------------------------------------------------------------------
    arrow(ax, (xa, Y0 - 0.05), (xa, Y0 - 1.0), RED, lw=3.4)
    rich(ax, xa, Y0 - 1.35, [("excretion: ", RED), (PRs, RED), (f" = {PR:.3f} g/day", RED)], size=13.5, weight="bold")
    rich(ax, xa, Y0 - 1.8, [(kA, BLACK), (" = ", BLACK), (PRs, RED), (" / ", BLACK), (MA, RED),
                            (f" = {k_A:.4f} /day", BLACK)], size=12)
    ax.text(xb, Y0 - 0.25, "no net loss from pool B\n(k_B = 0, the paper's assumption)", fontsize=10.5,
            ha="center", va="top", color=GREY, style="italic")

    # ---- synthesis -------------------------------------------------------------------------------------------
    arrow(ax, (xa + 0.5, Y1 + 1.35), (xa + 0.5, Y1 + 0.05), BLACK)
    rich(ax, xa + 0.8, Y1 + 0.75, [(SA, BLACK), (f" = {S_A:.2f} g/day", BLACK)], size=12.5, ha="left")
    ax.text(xa + 0.8, Y1 + 0.38, "not identifiable; set to (PR + 0.2) / 2", fontsize=9.5, ha="left", va="center",
            color=GREY)
    ax.text(xa + 0.5, Y1 + 1.55, "synthesis + dietary absorption", fontsize=10.5, ha="center", color=GREY)
    arrow(ax, (xb, Y1 + 1.35), (xb, Y1 + 0.05), BLACK)
    rich(ax, xb + 0.3, Y1 + 0.75, [(SB, BLACK), (f" = PR{minus}", BLACK), (SA, BLACK)], size=12.5, ha="left")
    ax.text(xb + 0.3, Y1 + 0.38, f"= {S_B:.2f} g/day  (derived)", fontsize=9.5, ha="left", va="center", color=GREY)
    ax.text(xb, Y1 + 1.55, "synthesis", fontsize=10.5, ha="center", color=GREY)

    # ---- tracer ------------------------------------------------------------------------------------------------
    ymid = (Y0 + Y1) / 2
    arrow(ax, (0.35, ymid), (A0 - 0.1, ymid), GREY, lw=2.4, ls="--")
    ax.text(0.2, ymid + 0.95, "¹⁴C-cholesterol\nIV dose at t = 0", fontsize=10.5, ha="left", va="center",
            color=GREY)
    ax.text(0.2, ymid - 0.55, "6×10⁷ cpm (fixed)", fontsize=9.5, ha="left", va="center", color=GREY)

    # ---- k_AA (total fractional removal from pool A) ------------------------------------------------------------
    rich(ax, 0.3, -0.35, [(kAA, RED), (" = ", BLACK), (kA, BLACK), (" + ", BLACK), (kAB, BLACK), (" = ", BLACK),
                          (f"{k_AA:.4f} /day", RED)], size=12.5, ha="left", weight="bold")
    ax.text(0.3, -0.7, "total fractional removal from pool A\n(excretion + transfer to pool B)", fontsize=10,
            ha="left", va="top", color=GREY)

    # ---- title ------------------------------------------------------------------------------------------------
    ax.text(8.0, 9.25, "Two-pool model of cholesterol distribution and turnover", fontsize=19, weight="bold",
            ha="center", va="center")
    ax.text(8.0, 8.8, "Nestel, Whyte & Goodman, J Clin Invest 1969;48:982  (doi:10.1172/JCI106079)  —  "
            "fitted to the plasma specific-activity curve of Fig. 1", fontsize=10.5, ha="center", color=GREY)

    # ---- fitted-parameter table ---------------------------------------------------------------------------------
    tx, top, bot = 8.0, 1.55, -1.15
    ax.add_patch(FancyBboxPatch((tx - 0.3, bot), 8.1, top - bot, boxstyle="round,pad=0.02,rounding_size=0.2",
                                fc="white", ec=RED, lw=1.6, zorder=1))
    ax.text(tx, top - 0.3, "Optimized parameters (red) with profile-likelihood 95 % CI", fontsize=11.5,
            weight="bold", color=RED, va="center")
    rows = [(kAA, k_AA, "1/day", ".4f", "k_AA"), (kBB, k_BB, "1/day", ".4f", "k_BB"),
            (MA, M_A, "g", ".1f", "M_A"), (PRs, PR, "g/day", ".3f", "PR")]
    for i, (label, v, u, fmt, key) in enumerate(rows):
        y = top - 0.8 - 0.5 * i
        ax.text(tx, y, label, color=RED, fontsize=13, weight="bold", va="center")
        ax.text(tx + 1.0, y, f"{v:{fmt}} {u}", color=RED, fontsize=12, va="center")
        if key in cis:
            lo, hi = cis[key]
            ax.text(tx + 3.9, y, f"[{lo:{fmt}},  {hi:{fmt}}]", color=GREY, fontsize=11.5, va="center")
    ax.text(tx + 6.2, top - 0.8 - 0.5 * 1.5, "black:\nfixed or\nderived", fontsize=10.5, ha="left", va="center",
            color=BLACK)

    fig.tight_layout()
    out = os.path.join(results_dir, f"{model}_Structure.png")
    fig.savefig(out, dpi=170, bbox_inches="tight", facecolor="white")
    print(f"Fit read from: {fit_path}")
    print(f"Figure saved to: {out}")


if __name__ == "__main__":
    main()
