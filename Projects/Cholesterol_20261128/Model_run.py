import os
import sys

from pyantigen.engine.Model_simulate import setup_simulation
from pyantigen.engine.Model_optimize import (
    setup_optimization_from_groups,
    _FULL_DIAGNOSTICS,
    _SLICE_ONLY,
    _PROFILE_ONLY,
    _SOBOL_ONLY,
    _FAST_PROFILE_ONLY,
    _NO_DIAGNOSTICS,
    DIAGNOSTICS_PRESETS,
)
from Modules.Plots import *
from Modules.Experiment import get_EXPERIMENT
from Modules.Optimizer_settings import get_OPTIMIZATION
from AntiGen_paths import MODEL_NAME, REPO_ROOT
from Model_generate import update_antimony_model

EXPERIMENT_dict = {
    # The 22 subjects of Table I: specific-activity curves, pool sizes, regressions on excess weight.
    "Subjects": {'EXPERIMENT': get_EXPERIMENT('EXPERIMENT_Subjects'), 'plot': plot_subjects},
    # One subject, three estimates of the size of pool B: the tracer curve is the same.
    "PoolB_bounds": {'EXPERIMENT': get_EXPERIMENT('EXPERIMENT_PoolB_bounds'), 'plot': plot_pool_B_bounds},
    # Fig. 8: body weight and hypercholesterolemia in the two-pool model.
    "Fig8": {'EXPERIMENT': get_EXPERIMENT('EXPERIMENT_Fig8'), 'plot': plot_fig8},
    # Fig. 1: the typical curve (digitized); simulated with the default (mean Table I) parameters, fitted with --optimize Fig1.
    "Fig1": {'EXPERIMENT': get_EXPERIMENT('EXPERIMENT_Fig1'), 'plot': plot_fig1_fit, 'opt_settings_key': 'Fig1'},
    # Same data with S_A also fitted: the unidentifiable variant (--optimize Fig1_SA).
    "Fig1_FIM": {'EXPERIMENT': get_EXPERIMENT('EXPERIMENT_Fig1'), 'plot': plot_fig1_fit, 'opt_settings_key': 'Fig1_FIM'},
    "Fig1_SA": {'EXPERIMENT': get_EXPERIMENT('EXPERIMENT_Fig1_SA'), 'plot': plot_fig1_fit, 'opt_settings_key': 'Fig1_SA'},
}

diagnostics = _NO_DIAGNOSTICS

OPTIMIZATION_REGISTRY = {
    "Fig1_FIM": {
        'opt_key': ['OPTIMIZATION_Fig1_FIM'],
        'experiment': 'EXPERIMENT_Fig1',
        'title': "Fig1 with a declared noise sigma, for the AMICI stages (FIM, profile)",
        'description': """The same four-parameter fit as Fig1 with the noise sigma declared (0.0142 log10 units) instead of estimated,
which the AMICI stages need. Run in the AMICI WSL distro:
  PYANTIGEN_PROFILE_MODE=fim PYANTIGEN_SIGMA_FLOOR=fixed bash ../../setup/amici-py -u Model_run.py \
      --optimize Fig1_FIM --backend amici --diagnostics _PROFILE_ONLY""",
        'interpretation': """Expect the same optimum as Fig1, rank 4 of 4, and a well-conditioned Fisher information.""",
    },
    "Fig1_SA": {
        'opt_key': ['OPTIMIZATION_Fig1_SA'],
        'experiment': 'EXPERIMENT_Fig1_SA',
        'title': "NEGATIVE EXAMPLE: Fig1 with S_A fitted too (structurally unidentifiable)",
        'description': """\
Same data and model as Fig1, but S_A (synthesis into pool A) is a fitted parameter. S_A only decides how the
production rate PR is split between the pools, i.e. the size of pool B; the tracer curve (specific activity of
pool A) does not contain it, so the likelihood is exactly flat along S_A. The other four parameters stay
identifiable. Run it with --diagnostics _PROFILE_ONLY to see what each diagnostic says about S_A.""",
        'interpretation': """\
Signature of a structurally unidentifiable parameter:
  * Profile likelihood: S_A's profile is flat at dNLL ~ 0 over its whole range, never reaches the 95% threshold
    (1.92), so its confidence interval is open on both sides (it spans the bounds). The other four
    parameters keep the closed intervals they have in Fig1.
  * Wald/Hessian: the information matrix is singular along S_A, so its standard error is undefined or absurdly
    large and its correlations are meaningless. The reported S_A is wherever the optimizer happened to stop.
  * Contrast: Fig1 (S_A fixed at its mean estimate) reports M_B = 44.9 g as if it were known; the
    flat profile shows M_B depends entirely on that assumption (--simulate PoolB_bounds: 38-52 g, same curve).""",
    },
    # One CLI selection can run multiple independent Optimization specs in sequence; opt_key may be a single
    # name or a list of names. Optional "diagnostics" dict is merged into run_settings (Wald, slice,
    # profile-likelihood, Sobol flags). 'title' / 'description' are printed before the run and
    # 'interpretation' after it.
    "Fig1": {
        'opt_key': ['OPTIMIZATION_Fig1'],
        'experiment': 'EXPERIMENT_Fig1',
        'title': "Two-pool model fitted to the typical specific-activity curve of paper Fig. 1",
        'description': """k_AA, k_BB, M_A and PR (the paper's -k_AA, -k_BB, pool A size and production rate) are fitted, on a log10
scale, to the 14 points digitized from Fig. 1 (about +-3 %). The curve is a sum of two exponentials, so its
four numbers (A, alpha, B, beta) determine the four parameters. S_A is not fitted: the tracer cannot see how
the production rate is split between pool A and pool B (see: --simulate PoolB_bounds).""",
        'interpretation': """Expect success=True and a curve through the points (results/<MODEL_NAME>/*_Fig1_Fig1_Fig1.png), with an
estimated sigma of ~0.014 log10 units (~3 %, the digitizing error). Typical values: M_A ~ 29 g, PR ~ 0.8 g/day
(the low end of Table I, 0.73-1.70), k_AA ~ 0.09/day, k_BB ~ 0.046/day, which give alpha ~ 0.12/day and
beta ~ 0.010/day. The figure's own A ~ 1400 and B ~ 650 cpm/mg sum to SA(0) ~ 2000 cpm/mg.
Add --diagnostics _FULL_DIAGNOSTICS for Wald, slice, profile-likelihood and Sobol analyses.""",
    },
}


def _print_block(header, body):
    """Print a framed explanation block so it stands out in the run log."""
    bar = "=" * 78
    print(f"\n{bar}\n{header}\n{bar}")
    print(body)
    print(bar + "\n")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Tellurium/RoadRunner Simulation and Optimization Runner")
    parser.add_argument("--optimize", type=str, choices=list(OPTIMIZATION_REGISTRY.keys()),
                        help="Optimization mode")
    parser.add_argument("--simulate", type=str, choices=list(EXPERIMENT_dict.keys()),
                        help="Simulation mode")
    parser.add_argument("--diagnostics", type=str, default="_NO_DIAGNOSTICS",
                        choices=list(DIAGNOSTICS_PRESETS.keys()),
                        help="Diagnostics settings preset to run (default: _NO_DIAGNOSTICS)")
    parser.add_argument("--backend", type=str, default=None, choices=["auto", "roadrunner", "amici"],
                        help="Solver for the optimization (or, with --simulate, amici or roadrunner): roadrunner, "
                             "amici (needs `pip install pyantigen[amici]`, not on native Windows), or auto. Overrides "
                             "Solver_settings.BACKEND and the PYANTIGEN_BACKEND environment variable. "
                             "Run `pyantigen-setup` to see whether AMICI can run here.")
    parser.add_argument("--compare", action="store_true", dest="compare",
                        help="With --simulate --backend amici: also run RoadRunner and print the largest "
                             "difference between the two trajectories, column by column.")
    parser.add_argument("--no-fit", action="store_true", dest="no_fit",
                        help="Skip the optimizer and evaluate the spec's x0 instead, "
                             "then run the requested diagnostics against it.")

    from pyantigen.engine import Prediction
    Prediction.add_arguments(parser)

    args = parser.parse_args()

    if len(sys.argv) == 1:
        parser.error("No arguments provided.")

    if args.compare and not (args.simulate and args.backend == "amici"):
        parser.error("--compare needs --simulate with --backend amici")

    Prediction.check_arguments(args, parser)
    if args.predict == "ensemble" and args.predict_stage not in ("run", "plot"):
        # these stages read and write files only: no model is generated or simulated
        Prediction.run_predict(args, EXPERIMENT_dict, {"MODEL_NAME": MODEL_NAME, "REPO_ROOT": REPO_ROOT})
        sys.exit(0)

    update_antimony_model()


# ---  Optimization ------------------------------------
    if args.optimize:
        opt_info = OPTIMIZATION_REGISTRY[args.optimize]
        model_name_to_use = MODEL_NAME

        run_settings = {
            "run_steady_state_first": False,
            "Verbose": True,
            "save_SBML?": False,
            "MODEL_NAME": model_name_to_use,
            "REPO_ROOT": REPO_ROOT,
            "slice_analysis": False,
            "fit_mode": "evaluate_x0" if args.no_fit else "optimize",
            # Prefixes every figure/CSV name with the example name so runs
            # of different examples never overwrite each other's output.
            "run_label": args.optimize,
        }
        selected_diagnostics = DIAGNOSTICS_PRESETS.get(args.diagnostics, _NO_DIAGNOSTICS)
        run_settings.update(selected_diagnostics)
        if "diagnostics" in opt_info:
            run_settings.update(opt_info["diagnostics"])


        # Retrieve experiment object & optimization spec(s)
        exp_obj = get_EXPERIMENT(opt_info["experiment"])
        opt_keys = opt_info["opt_key"]
        if isinstance(opt_keys, str):
            opt_keys = [opt_keys]

        # Plot the fitted curves after each optimization with the experiment's
        # plot function (figures are tagged with the example/group names, e.g.
        # Example_Example1_ADpos.png).
        exp_short = opt_info["experiment"].replace("EXPERIMENT_", "")
        experiment_arg = {
            "EXPERIMENT": exp_obj,
            "plot": EXPERIMENT_dict.get(exp_short, {}).get("plot"),
        }

        if opt_info.get("title"):
            _print_block(f"{args.optimize}: {opt_info['title']}",
                         opt_info.get("description", ""))

        for opt_key in opt_keys:
            opt_spec = get_OPTIMIZATION(opt_key)
            from Modules import Solver_settings as _solver_settings
            from pyantigen.engine.Backend import BackendUnavailable, configure_spec
            try:
                opt_spec = configure_spec(opt_spec, args.backend, _solver_settings, stage="fit")
            except BackendUnavailable as exc:
                print(f"\n*** STOPPED: {exc}", flush=True)
                sys.exit(2)
            print(f"Starting domain optimization for: {args.optimize} [{opt_key}]")
            setup_optimization_from_groups(run_settings, opt_spec, experiment_arg)

        if opt_info.get("interpretation"):
            _print_block(f"{args.optimize}: what to look for in the results",
                         opt_info["interpretation"])

# --- Simulation ---------------------------------------------
    elif args.simulate:
        run_name = args.simulate
        fig_config = EXPERIMENT_dict[run_name]
        model_name_to_use = MODEL_NAME


        run_settings = {
            "run_steady_state_first": False,
            "Verbose": True,
            "save_SBML?": False,
            "MODEL_NAME": model_name_to_use,
            "REPO_ROOT": REPO_ROOT,
            # --simulate is RoadRunner unless --backend amici is given (not "auto": nothing is fitted here)
            "backend": args.backend if args.backend == "amici" else "roadrunner",
            "compare_backends": args.compare,
        }
        if args.backend == "amici":
            from Modules import Solver_settings as _solver_settings
            run_settings["amici_cache_dir"] = getattr(_solver_settings, "AMICI_CACHE_DIR", None)
            run_settings["amici_seed"] = getattr(_solver_settings, "AMICI_SEED", None)

        if args.predict == "ensemble":
            # the profile ensemble: simulate KEY once per member (run) or once with the bands drawn (plot), on RoadRunner
            Prediction.run_predict(args, EXPERIMENT_dict, run_settings)
        else:
            setup_simulation(run_settings, fig_config)


