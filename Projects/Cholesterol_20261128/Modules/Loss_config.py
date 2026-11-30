# Noise in a loss_config entry (all optional; by default each observable estimates its own sigma):
#   "sigma_method"/"sigma_value"  a declared sigma ("fixed"), or a heuristic for the fit
#   "sigma_pool": "<name>"        observables with the same name share ONE estimated sigma
#   "noise_column": "<column>"    a known sigma on every datapoint, read from that column of the data
# See Projects/Example/Modules/Loss_config.py in the PyAntiGen template for the full list.

def no_optimization(replicate):
    return {}


def Fig1_known_sigma_loss_config(replicate):
    """Fig1_loss_config with the noise sigma DECLARED instead of estimated.

    The AMICI stages (FIM, profile, multistart) score the residual form f = const + 0.5 r.r, which needs every
    sigma known. 0.0142 log10 units is the sigma the Fig1 fit estimates by maximum likelihood (about 3 %, the
    digitizing error of the points read off paper Fig. 1); declaring it leaves the optimum unchanged.
    """
    config = Fig1_loss_config(replicate)
    for obs in config["observables"]:
        obs["sigma_method"] = "fixed"
        obs["sigma_value"] = 0.0142
    return config


def Fig1_loss_config(replicate):
    """Plasma specific activity on a log10 scale: it falls about 8-fold over the 82 days of the curve,
    so a log scale weights the slow phase (pool B) as much as the fast one."""
    return {"observables": [{
        "observed_variable": "np.log10(np.maximum(predicted_SA, 1e-12))",
        "data_column":       "logSA",
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    }]}
