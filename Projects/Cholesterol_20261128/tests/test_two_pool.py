"""The PyAntiGen two-pool model against the paper (Nestel, Whyte & Goodman 1969) and against closed-form kinetics.

Run from Projects/<MODEL_NAME>/:  ../../.venv/Scripts/python -m pytest tests
"""
import numpy as np
import pytest
import tellurium as te

import AntiGen_paths
from Model_generate import update_antimony_model
from Modules.Experiment import (EXPERIMENT_Subjects, EXPERIMENT_PoolB_bounds, EXPERIMENT_Fig8)
from Modules.Nestel1969 import (FIG8_SCENARIOS, area_under_curve, load_table_I, tracer_curve)
from pyantigen.engine.Simulate import simulate
from pyantigen.generate.antimony_utils import load_antimony_files


@pytest.fixture(scope="module")
def model_text():
    update_antimony_model()
    return load_antimony_files(AntiGen_paths.MODEL_NAME, AntiGen_paths.REPO_ROOT)


def run(model_text, replicate):
    """One replicate, set up and simulated the way Model_simulate.run_simulation does."""
    r = te.loada(model_text)
    replicate["Update_parameters"](r, replicate)
    results = simulate(r, replicate["Solver_settings"](replicate), replicate["Observed_species"](r))
    return r, {name: np.asarray(results[name]) for name in results.colnames}


def test_table_I_is_consistent_with_the_model(model_text):
    """r_AB, M_B1 (S_B = 0) and M_B2 (S_A = 0.2) of Table I follow from k_AA, k_BB, M_A and PR."""
    table = load_table_I()
    for initials, row in table.iterrows():
        lower = EXPERIMENT_Subjects.replicates[initials.replace(".", "")]
        r = te.loada(model_text)
        for bound, column in (("lower", "M_B1_g"), ("upper", "M_B2_g")):
            rep = dict(lower, pool_B=bound)
            rep["Update_parameters"](r, rep)
            assert r["M_B"] == pytest.approx(row[column], rel=0.02), (initials, bound)
        assert r["r_AB"] == pytest.approx(row["r_AB_g_day"], rel=0.02), initials
        assert r["M_AP"] == pytest.approx(row["M_AP_g"], rel=0.015), initials


def test_pools_are_at_steady_state(model_text):
    """Unlabeled cholesterol must not drift: every flux balances."""
    for label in ("CA", "CS", "LP"):
        _, res = run(model_text, EXPERIMENT_Subjects.replicates[label])
        for pool in ("Chol_PoolA", "Chol_PoolB"):
            assert np.ptp(res[pool]) / res[pool][0] < 1e-9, (label, pool)


def test_tracer_follows_closed_form_biexponential(model_text):
    """SA(t) = A exp(-alpha t) + B exp(-beta t), SA(0) = dose / (1000 M_A)."""
    for label, rep in EXPERIMENT_Subjects.replicates.items():
        r, res = run(model_text, rep)
        s = rep["subject"]
        k = dict(k_AA=s["kAA_per_day"], k_BB=s["kBB_per_day"], M_A=s["M_A_g"], PR=s["PR_g_day"], dose_cpm=r["Dose_cpm"])
        expected = tracer_curve(res["time"], **k)
        np.testing.assert_allclose(res["SA_PoolA"], expected, rtol=1e-5, err_msg=label)
        assert res["SA_PoolA"][0] == pytest.approx(r["Dose_cpm"] / (1000 * s["M_A_g"]), rel=1e-9)


def test_area_under_curve_gives_the_production_rate():
    """PR = dose / integral of SA dt (Stewart-Hamilton), the relation the paper's PR rests on."""
    for _, s in load_table_I().iterrows():
        dose = 6e7
        auc = area_under_curve(s["kAA_per_day"], s["kBB_per_day"], s["M_A_g"], s["PR_g_day"], dose)
        assert dose / (1000 * auc) == pytest.approx(s["PR_g_day"], rel=1e-9)


def test_tracer_cannot_see_pool_B(model_text):
    """Lower, mean and upper estimates of pool B give different M_B and S_B but the same SA(t)."""
    out = {}
    for label, rep in EXPERIMENT_PoolB_bounds.replicates.items():
        r, res = run(model_text, rep)
        out[rep["pool_B"]] = (res["SA_PoolA"], r["M_B"], r["S_B"])
    np.testing.assert_allclose(out["lower"][0], out["upper"][0], rtol=1e-8)
    np.testing.assert_allclose(out["lower"][0], out["mean"][0], rtol=1e-8)
    assert out["upper"][1] > 1.9 * out["lower"][1]
    assert out["lower"][2] == pytest.approx(0.0, abs=1e-12)


def test_tracer_is_conserved_or_excreted(model_text):
    """Tracer in the pools falls only by excretion from pool A: d(total)/dt = -k_A * tracer_A."""
    r, res = run(model_text, EXPERIMENT_Subjects.replicates["CA"])
    total = res["Chol_14C_PoolA"] + res["Chol_14C_PoolB"]
    excreted = r["k_A"] * np.trapezoid(res["Chol_14C_PoolA"], res["time"])
    assert total[0] - total[-1] == pytest.approx(excreted, rel=2e-4)


def test_fig8_reproduces_the_printed_values(model_text):
    for key, rep in EXPERIMENT_Fig8.replicates.items():
        r, _ = run(model_text, rep)
        sc = FIG8_SCENARIOS[key]
        assert r["M_B"] == pytest.approx(sc["M_B"], rel=1e-6)
        assert r["M_AP"] == pytest.approx(sc["M_AP"], rel=0.01)
        assert r["r_BA"] == pytest.approx(sc["r_BA"], rel=0.01)
        assert r["PR"] == pytest.approx(sc["PR"], rel=1e-9)
        assert r["MCR_ml_day"] == pytest.approx(sc["MCR"], rel=0.01)
        assert r["MCF"] == pytest.approx(sc["MCF"], abs=0.01)
