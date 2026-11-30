# Update_parameters.py is called once per replicate, after the RoadRunner model is built and before it is
# simulated (see the notes in the PyAntiGen template). It sets the measured parameters of the two-pool model
# for the person or scenario a replicate stands for.
#
# The pools start at their steady-state sizes, Chol_PoolA = M_A and Chol_PoolB = M_B (initial assignments of the
# model). RoadRunner only re-evaluates those at reset(), and neither a simulation nor an optimization resets after
# the parameters are set, so every function that changes a measured parameter ends with sync_steady_state(r).
from .Nestel1969 import S_A_for_pool_B_estimate, measured_parameters_from_fluxes


def sync_steady_state(r):
    """Put pools A and B at the steady state of the current parameters (M_A and M_B = r_BA / k_BB).

    The tracer species are not touched: the dose is a parameter-free initial condition.
    """
    r["Chol_PoolA"] = r["M_A"]
    r["Chol_PoolB"] = r["M_B"]


def update_no_parameters(r, replicate):
    return


def update_subject(r, replicate):
    """One of the 22 subjects of paper Table I (replicate['subject'] is its row, replicate['pool_B'] the bound)."""
    s = replicate["subject"]
    r["k_AA"] = float(s["kAA_per_day"])
    r["k_BB"] = float(s["kBB_per_day"])
    r["M_A"] = float(s["M_A_g"])
    r["PR"] = float(s["PR_g_day"])
    r["Weight_kg"] = float(s["Weight_kg"])
    r["C_plasma"] = float(s["Serum_chol_mg_100ml"])
    r["S_A"] = S_A_for_pool_B_estimate(float(s["PR_g_day"]), replicate.get("pool_B", "mean"))
    sync_steady_state(r)


def update_fig8_scenario(r, replicate):
    """One of the three hypothetical models of paper Fig. 8 (replicate['scenario'] holds the printed values)."""
    sc = replicate["scenario"]
    p = measured_parameters_from_fluxes(M_A=sc["M_AP"] + sc["M_AX"], M_B=sc["M_B"],
                                        r_AB=sc["r_AB"], S_A=sc["S_A"], S_B=sc["S_B"])
    for name, value in p.items():
        r[name] = value
    r["Weight_kg"] = sc["weight_kg"]
    r["C_plasma"] = sc["C_plasma"]
    sync_steady_state(r)
