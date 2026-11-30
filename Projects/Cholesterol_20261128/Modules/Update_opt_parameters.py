#  Unlike Update_parameters.py, this function is called at each iteration of an optimization. It
#  modifies non-optimized parameters that depend on an optimized one, in the RoadRunner instance (r).
from .Nestel1969 import S_A_for_pool_B_estimate
from .Update_parameters import sync_steady_state


def update_opt_no_parameters(r, experiment, parameters):
    return


def update_opt_sync_only(r, experiment, parameters):
    """Put both pools at the steady state of the current parameters and leave S_A to the optimizer.

    Used by the variant that FITS S_A (Fig1_SA): there S_A is a fitted parameter, so it must not be overwritten.
    """
    sync_steady_state(r)


def update_opt_S_A_mean(r, experiment, parameters):
    """Keep S_A at the paper's mean estimate, (PR + 0.2) / 2, as PR is fitted.

    The tracer curve does not depend on how PR is split between S_A and S_B, so S_A cannot be fitted;
    it only sets the (unobserved) size of pool B. Without this, a fitted PR below S_A would make S_B negative.
    Also puts both pools at the steady state of the fitted parameters (see Update_parameters.sync_steady_state).
    """
    PR = parameters["PR"] if "PR" in parameters else r["PR"]
    r["S_A"] = S_A_for_pool_B_estimate(PR, "mean")
    # M_A and M_B change with the fitted parameters, and nothing resets after they are set
    sync_steady_state(r)
