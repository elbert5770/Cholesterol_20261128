"""
Published quantities and closed-form kinetics of the two-pool model.

Nestel PJ, Whyte HM, Goodman DS. Distribution and turnover of cholesterol in
humans. J Clin Invest 1969;48(6):982-991. doi:10.1172/JCI106079

Everything in here is reference material for setting up and checking the
PyAntiGen model: nothing in this file is used to integrate the ODEs.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd

# <repo>/Projects/<MODEL_NAME>/Modules/Nestel1969.py -> <repo>/data
DATA_DIR = Path(__file__).resolve().parents[3] / "data"

# Paper: "the plasma volume [was assumed] to be 40 ml/kg body weight".
PLASMA_ML_PER_KG = 40.0
# Paper: "a reasonable value for daily absorption of cholesterol is 200 mg/day in man":
# the upper bound on pool B assumes S_A = 0.2 g/day, the lower bound assumes S_B = 0.
S_A_UPPER_BOUND_ON_MB = 0.2


# ---------------------------------------------------------------------------
# Table I: the 22 subjects
# ---------------------------------------------------------------------------
def load_table_I(data_dir=None):
    """Table I of the paper as a DataFrame indexed by subject initials (e.g. 'C.A.')."""
    path = Path(data_dir or DATA_DIR) / "Nestel_1969_TableI.csv"
    return pd.read_csv(path).set_index("Subject", drop=False)


def subject_label(initials):
    """'C.A.' -> 'CA' (a replicate label without punctuation)."""
    return initials.replace(".", "")


def S_A_for_pool_B_estimate(PR, bound="mean"):
    """Synthesis into pool A (g/day) for the paper's estimates of the size of pool B.

    'lower': M_B1, no synthesis in pool B (S_B = 0, S_A = PR)
    'upper': M_B2, S_A = 0.2 g/day (the dietary absorption), the rest of PR is made in B
    'mean' : M_BM, the mean of the two, which the paper uses for its regressions
    """
    if bound == "lower":
        return PR
    if bound == "upper":
        return S_A_UPPER_BOUND_ON_MB
    if bound == "mean":
        return 0.5 * (PR + S_A_UPPER_BOUND_ON_MB)
    raise ValueError(f"bound must be 'lower', 'upper' or 'mean', not {bound!r}")


# ---------------------------------------------------------------------------
# Fig. 8: hypothetical models built from the regressions of Table II
# ---------------------------------------------------------------------------
# Values are those printed in the figure (g, g/day). 'MCR' is ml plasma / day, 'MCF' a fraction of the
# plasma volume per day. Weight = 60 kg ("ideal") or 60 + 20 kg of excess weight.
FIG8_SCENARIOS = {
    "IdealWt_Chol200": dict(
        weight_kg=60.0, C_plasma=200.0,
        M_AP=4.8, M_AX=17.9, M_B=42.4, r_AB=1.47, r_BA=1.99,
        S_A=0.58, S_B=0.52, PR=1.10, MCR=551.0, MCF=0.23),
    "ExcessWt20kg_Chol200": dict(
        weight_kg=80.0, C_plasma=200.0,
        M_AP=6.4, M_AX=17.9, M_B=60.5, r_AB=1.47, r_BA=2.16,
        S_A=0.85, S_B=0.69, PR=1.54, MCR=771.0, MCF=0.24),
    "IdealWt_Chol400": dict(
        weight_kg=60.0, C_plasma=400.0,
        M_AP=9.6, M_AX=17.9, M_B=42.4, r_AB=1.47, r_BA=1.99,
        S_A=0.58, S_B=0.52, PR=1.10, MCR=276.0, MCF=0.12),
}


def measured_parameters_from_fluxes(M_A, M_B, r_AB, S_A, S_B):
    """The model's measured parameters (k_AA, k_BB, M_A, PR, S_A) from pool sizes and fluxes.

    Steady state: PR = S_A + S_B = excretion; r_BA = r_AB + S_B; k_AA = (r_AB + PR) / M_A;
    k_BB = r_BA / M_B.
    """
    PR = S_A + S_B
    r_BA = r_AB + S_B
    return dict(k_AA=(r_AB + PR) / M_A, k_BB=r_BA / M_B, M_A=M_A, PR=PR, S_A=S_A)


# ---------------------------------------------------------------------------
# Closed-form tracer kinetics (paper Fig. 1: SA(t) = A exp(-alpha t) + B exp(-beta t))
# ---------------------------------------------------------------------------
def tracer_constants(k_AA, k_BB, M_A, PR, dose_cpm):
    """Biexponential description of the plasma specific activity after an IV tracer dose into pool A.

    Returns a dict: alpha > beta (1/day), A and B (cpm/mg; SA(t) = A e^-alpha t + B e^-beta t)
    and SA0 = A + B = dose / (1000 M_A).

    The tracer obeys d[a, b]/dt = [[-k_AA, k_BB], [k_AB, -k_BB]] [a, b] with k_AB = k_AA - PR/M_A,
    a(0) = dose, b(0) = 0: it does not depend on the size of pool B or on how PR is split between S_A and S_B.
    """
    k_A = PR / M_A
    k_AB = k_AA - k_A
    K = np.array([[-k_AA, k_BB], [k_AB, -k_BB]])
    lam, vec = np.linalg.eig(K)
    lam, vec = lam.real, vec.real      # real, distinct eigenvalues for a two-pool system with exchange
    order = np.argsort(lam)             # most negative first: -alpha, -beta
    lam, vec = lam[order], vec[:, order]
    coef = np.linalg.solve(vec, np.array([dose_cpm, 0.0]))
    amp = coef * vec[0, :] / (1000.0 * M_A)  # SA of pool A in cpm/mg per mode
    return dict(alpha=-lam[0], beta=-lam[1], A=amp[0], B=amp[1], SA0=dose_cpm / (1000.0 * M_A))


def tracer_curve(t, k_AA, k_BB, M_A, PR, dose_cpm):
    c = tracer_constants(k_AA, k_BB, M_A, PR, dose_cpm)
    t = np.asarray(t, dtype=float)
    return c["A"] * np.exp(-c["alpha"] * t) + c["B"] * np.exp(-c["beta"] * t)


def area_under_curve(k_AA, k_BB, M_A, PR, dose_cpm):
    """Integral of SA(t) from 0 to infinity (cpm/mg * day). Equals dose / (1000 PR): the Stewart-Hamilton relation."""
    c = tracer_constants(k_AA, k_BB, M_A, PR, dose_cpm)
    return c["A"] / c["alpha"] + c["B"] / c["beta"]


# ---------------------------------------------------------------------------
# Fig. 1: digitized typical plasma specific-activity curve
# ---------------------------------------------------------------------------
def load_fig1_digitized(data_dir=None):
    """Points read off paper Fig. 1 (about +-3 %); columns time (day), SA (cpm/mg), logSA (log10)."""
    path = Path(data_dir or DATA_DIR) / "Nestel_1969_Fig1_digitized.csv"
    return pd.read_csv(path)
