from dataclasses import dataclass, field
from .Loss_config import *

@dataclass
class Optimization:
    param_names: list
    x0: list
    bounds: list = None
    method: str = "Nelder-Mead"
    optimizer_kwargs: dict = field(default_factory=dict)
    group_normalization: str = "mean_over_groups"  # "mean_over_groups" | "sum_over_groups"
    groups: dict = field(default_factory=dict)       # nested group/loss configuration
    passive_simulations: list = field(default_factory=list) # passive simulations to run for plotting
    # Names this problem's figures, result files and checkpoint directories. Unset, they take the group names; set it when
    # two problems fit the same groups, so their outputs do not share a name.
    tag: str = None
    # Per-parameter optimizer scale: None/"lin" keeps the parameter linear,
    # "log10" fits log10(p) instead. Accepts a single string for all parameters,
    # a {name: scale} dict, or a list aligned with param_names. x0 and bounds
    # stay in linear units; so does everything reported back.
    parameter_scale: object = None
    # Multi-start. n_starts=1 is a single local fit. Above 1, start 1 is always
    # x0 and the rest are drawn within search_decades (log10 units) of it, with
    # start_seed making the draw reproducible. start_sampler is "lhs" (Latin
    # hypercube, default) or "sobol"; for Sobol use n_starts - 1 = 2, 4, 8, ...
    # See docs/MULTISTART.md.
    n_starts: int = 1
    start_seed: int = None
    search_decades: float = None
    start_sampler: str = "lhs"


def _build_fig1_fit(loss_config=None):
    """Fit the four measured parameters of the two-pool model to the digitized curve of paper Fig. 1.

    The plasma specific-activity curve is a sum of two exponentials, so it carries four numbers
    (A, alpha, B, beta). With the dose fixed they map one-to-one onto k_AA, k_BB, M_A and PR
    (M_A = dose / (A + B); PR = dose / the area under the curve; k_AA and k_BB from alpha and beta), so
    the four parameters are identifiable. S_A is NOT fitted: the tracer does not see it (it only sets the
    size of pool B), and Update_opt_parameters keeps it at the paper's mean estimate.
    """
    return Optimization(
        param_names=["k_AA", "k_BB", "M_A", "PR"],
        x0=[0.10, 0.04, 25.0, 1.2],
        bounds=[(0.01, 1.0), (0.001, 0.5), (5.0, 100.0), (0.1, 10.0)],
        method="Nelder-Mead",
        optimizer_kwargs={"options": {"maxiter": 2000, "xatol": 1e-4, "fatol": 1e-6}},
        group_normalization="mean_over_groups",
        parameter_scale="log10",
        groups={
            "Fig1": {
                "group_weight": 1.0,
                "loss_elements": [
                    {"simulation": "Fig1", "loss_config": loss_config or Fig1_loss_config, "weight": 1.0},
                ],
            }
        },
        passive_simulations=[],
    )


OPTIMIZATION_Fig1 = _build_fig1_fit()
# Same fit with the noise sigma declared (Loss_config.Fig1_known_sigma_loss_config): what the AMICI stages
# (FIM, profile, multistart) need. Same optimum as Fig1.
OPTIMIZATION_Fig1_FIM = _build_fig1_fit(Fig1_known_sigma_loss_config)


def _build_fig1_SA_fit():
    """NEGATIVE EXAMPLE: Fig1 with S_A fitted as well.

    S_A (synthesis into pool A) only sets how PR is split between the pools, and so the size of pool B
    (M_B = (r_AB + PR - S_A) / k_BB). The tracer species obey d[a, b]/dt = [[-k_AA, k_BB], [k_AB, -k_BB]] [a, b]
    with no S_A and no M_B in it, and the observable is the specific activity of pool A, tracer / M_A. So
    predicted_SA does not depend on S_A at all: the likelihood is exactly flat along S_A (structural
    unidentifiability, not a lack of data). The other four parameters are as identifiable as in Fig1.

    Bounds are wide on purpose (0.01-5 g/day, the physical range is 0-PR) so the flat profile is not
    cut short by a bound. Run it with --diagnostics _PROFILE_ONLY (Wald/Hessian + profile likelihood).
    """
    return Optimization(
        param_names=["k_AA", "k_BB", "M_A", "PR", "S_A"],
        x0=[0.10, 0.04, 25.0, 1.2, 0.5],
        bounds=[(0.01, 1.0), (0.001, 0.5), (5.0, 100.0), (0.1, 10.0), (0.01, 5.0)],
        method="Nelder-Mead",
        optimizer_kwargs={"options": {"maxiter": 2000, "xatol": 1e-4, "fatol": 1e-6}},
        group_normalization="mean_over_groups",
        parameter_scale="log10",
        groups={
            "Fig1SA": {
                "group_weight": 1.0,
                "loss_elements": [
                    {"simulation": "Fig1SA", "loss_config": Fig1_known_sigma_loss_config, "weight": 1.0},
                ],
            }
        },
        passive_simulations=[],
    )


OPTIMIZATION_Fig1_SA = _build_fig1_SA_fit()


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
