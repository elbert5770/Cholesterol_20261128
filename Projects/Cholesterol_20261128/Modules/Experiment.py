"""Experiment registry: one 'replicate' entry per simulation.

Which simulations are fitted together, and how their losses are weighted, is a property of the
optimization (Optimization.groups in Optimizer_settings.py), not of the experiment.
"""
from .Data import *
from .Events import *
from .Loss_config import *
from .Observed_species import *
from .Solver_settings import *
from .Update_parameters import *
from .Update_opt_parameters import *

from dataclasses import dataclass, field

@dataclass
class Experiment:
    replicates: dict = field(default_factory=dict)


def make_replicate(config, **meta):
    """
    Build a single replicate entry dict from an explicit config dict.

    config keys (all required unless noted):
      "Label"            : str
      "Events"           : callable(replicate, df_dict) -> str
      "Data"             : callable(replicate, data_path) -> Dict of DataFrame or None
      "Observed_species" : callable(RoadRunner_instance or None) -> list[str]
      "Solver_settings"  : callable(replicate) -> dict
      "Update_parameters": callable(RoadRunner_instance, replicate, mode) -> dict
      "Loss_config"      : callable(replicate) -> dict
      
    'callable' functions are contained in separate files with the same name as the key. 
    For example, "Events" is contained in the file "Events.py", "Data" is contained in
    the file "Data.py", etc. 
    
    'replicate' is the output of make_replicate. It contains the dictionary above plus
    any optional keyword arguments. 

    Any arguments required by the 'callable' functions should be passed as keyword arguments.
    
    Keyword arguments are stored in 'replicate' as additional keys.  Example arguments:
      Age = 70, Status = True, Population = "Amyloid_negative", Drug = "Lecanemab", 
      dose_nmol = 10, Schedule = "default", Type = "default", …  

    Example::

        make_replicate(
            {
                "Label":            "Example_1",
                "Events":           generate_no_events,
                "Data":             load_data_Example,
                "Observed_species": observed_Example,
                "Solver_settings":  solver_settings_Example,
                "Update_parameters": update_no_parameters,
                "Loss_config": Example_loss_config,
            },
        )
    """
    entry = dict(config)
    return {**entry, **meta}

# ***************************************************************************
# USER DEFINED EXPERIMENTS
# ***************************************************************************
# Nestel, Whyte & Goodman (1969), doi:10.1172/JCI106079. Time is in days.
#
#   Subjects     the 22 subjects of Table I: plasma specific-activity curve and pool sizes
#   PoolB_bounds one subject under the paper's three estimates of the size of pool B
#   Fig8         the three hypothetical models of Fig. 8 (body weight, hypercholesterolemia)
#   Fig1         the typical specific-activity curve of Fig. 1 (digitized), the data of the fit

from .Nestel1969 import FIG8_SCENARIOS, load_table_I, subject_label


def _replicate(label, update_parameters, data=load_no_data, **meta):
    return make_replicate(
        {
            "Label":                 label,
            "Events":                generate_no_events,
            "Data":                  data,
            "Observed_species":      all_species,
            "Solver_settings":       solver_settings_Cholesterol,
            "Update_opt_parameters": update_opt_no_parameters,
            "Update_parameters":     update_parameters,
        },
        **meta,
    )


def _build_subjects_experiment():
    exp = Experiment()
    for initials, row in load_table_I().iterrows():
        key = subject_label(initials)
        exp.replicates[key] = _replicate(key, update_subject, subject=row.to_dict(), pool_B="mean")
    return exp

EXPERIMENT_Subjects = _build_subjects_experiment()


def _build_pool_B_bounds_experiment(initials="C.A."):
    """The tracer cannot tell the paper's estimates of pool B apart: same SA(t), different M_B and S_B."""
    exp = Experiment()
    row = load_table_I().loc[initials].to_dict()
    for bound in ("lower", "mean", "upper"):
        key = f"{subject_label(initials)}_{bound}"
        exp.replicates[key] = _replicate(key, update_subject, subject=row, pool_B=bound)
    return exp

EXPERIMENT_PoolB_bounds = _build_pool_B_bounds_experiment()


def _build_fig8_experiment():
    exp = Experiment()
    for key, scenario in FIG8_SCENARIOS.items():
        exp.replicates[key] = _replicate(key, update_fig8_scenario, scenario=scenario)
    return exp

EXPERIMENT_Fig8 = _build_fig8_experiment()


def _build_fig1_experiment():
    """Single replicate; k_AA, k_BB, PR and M_A are fitted (Optimizer_settings.py), S_A follows PR."""
    exp = Experiment()
    exp.replicates["Fig1"] = make_replicate(
        {
            "Label":                 "Fig1",
            "Events":                generate_no_events,
            "Data":                  load_fig1_data,
            "Observed_species":      all_species,
            "Solver_settings":       solver_settings_Cholesterol,
            "Update_opt_parameters": update_opt_S_A_mean,
            "Update_parameters":     update_no_parameters,
        },
        # Nothing is clock-driven: the tracer dose is an initial condition. The AMICI stages (FIM, profile, multistart)
        # need this statement to accept a replicate without events.
        no_inputs=True,
    )
    return exp

EXPERIMENT_Fig1 = _build_fig1_experiment()


def _build_fig1_SA_experiment():
    """Variant of Fig1 in which S_A is fitted too (Optimizer_settings.OPTIMIZATION_Fig1_SA).

    Same data, same model; the only difference is that nothing ties S_A to PR. S_A does not enter the tracer
    equations, so the data cannot determine it: a deliberately unidentifiable fit (see Model_run.py, Fig1_SA).
    """
    exp = Experiment()
    exp.replicates["Fig1SA"] = make_replicate(
        {
            "Label":                 "Fig1SA",
            "Events":                generate_no_events,
            "Data":                  load_fig1_data,
            "Observed_species":      all_species,
            "Solver_settings":       solver_settings_Cholesterol,
            "Update_opt_parameters": update_opt_sync_only,
            "Update_parameters":     update_no_parameters,
        },
        no_inputs=True,
    )
    return exp

EXPERIMENT_Fig1_SA = _build_fig1_SA_experiment()

# ***************************************************************************
# END USER DEFINED EXPERIMENTS
# ***************************************************************************

# ---------------------------------------------------------------------------
# Registry accessors
# ---------------------------------------------------------------------------

def get_EXPERIMENTS():
    """Returns a dict mapping experiment name -> Experiment."""
    return {k: v for k, v in globals().items() if k.startswith('EXPERIMENT_')}

def get_EXPERIMENT(name):
    """Returns a single Experiment by name."""
    return globals().get(name)
