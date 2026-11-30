"""
Two-pool model of cholesterol distribution and turnover in humans.

Nestel PJ, Whyte HM, Goodman DS. Distribution and turnover of cholesterol in
humans. J Clin Invest 1969;48(6):982-991. doi:10.1172/JCI106079
(the two-pool model of Goodman & Noble, J Clin Invest 1968;47:231, and Gurpide,
Mann & Sandberg, Biochemistry 1964;3:1250).

Structure (paper Fig. 2)
------------------------
  Pool A  : rapidly turning over cholesterol (liver, plasma, erythrocytes, part
            of the viscera). Plasma cholesterol is mixed with the rest of pool A,
            so the plasma specific activity IS the pool A specific activity.
  Pool B  : slowly turning over cholesterol (the remainder: muscle, skin, fat).

  S_A -> [A] <-- r_AB = k_AB*A ------> [B] <- S_B
          |   ----- r_BA = k_BA*B <---   |
          v k_A*A                         (k_B = 0: no net loss from pool B, an
        excretion                          assumption of the paper)

Steady state, so every flux balances and the pool sizes are constant.

Species
-------
  Chol_PoolA, Chol_PoolB          unlabeled cholesterol, grams
  Chol_14C_PoolA, Chol_14C_PoolB  the injected cholesterol-4-14C tracer, in cpm
                                  (the isotope '14C' of PyAntiGen)

The tracer has the same first-order exchange and loss as the unlabeled
cholesterol, but is NOT synthesised: synthesis (S_A) only feeds the unlabeled
species. The tracer mass is negligible, so the specific activity of a pool is
(tracer cpm) / (unlabeled mass).

Parameters (symbols only, values live in antimony_models/<MODEL>/*_parameters.csv)
-----------------------------------------------------------------------------
Measured from the plasma specific-activity curve (the paper's "-k_AA", "-k_BB",
M_A, PR):
  k_AA  total fractional removal rate from pool A (excretion + transfer to B), /day
  k_BB  fractional removal rate from pool B (= transfer to A, since k_B = 0), /day
  M_A   size of pool A, g
  PR    production rate = total turnover = excretion rate, g/day
Not identifiable from tracer data (the paper brackets it, see Table I, M_B1/M_B2):
  S_A   synthesis + absorption into pool A, g/day (S_B = PR - S_A goes into pool B)

Derived (rules, the paper's section on the model):
  k_A  = PR / M_A                   excretion rate constant of pool A
  k_AB = k_AA - k_A                 transfer A -> B
  r_AB = k_AB * M_A                 flux A -> B, g/day
  S_B  = PR - S_A                   synthesis in pool B
  r_BA = r_AB + S_B                 flux B -> A (pool B steady state), g/day
  k_BA = k_BB
  M_B  = r_BA / k_BB                size of pool B, g

Pool "volumes" V_PoolA / V_PoolB are nominal (1): the amounts are masses, and
every rate law is first order or zero order in mass, so the volume cancels.
"""

from pyantigen.generate.module_base import PyAntiGenModule


class Cholesterol_TwoPoolModule(PyAntiGenModule):
    """Exchange, excretion and synthesis of cholesterol between pools A and B."""

    def build(self):
        Species = self.config.get('Species', 'Chol')
        No_Isotope_SpeciesList = self.config.get('No_Isotope_SpeciesList', [])
        Isotopes = [''] if Species in No_Isotope_SpeciesList else self.model.isotopes

        for Isotope in Isotopes:
            Isotope_str = f"_{Isotope}_" if Isotope else "_"
            A = f"{Species}{Isotope_str}PoolA"
            B = f"{Species}{Isotope_str}PoolB"

            # transfer between the pools (first order in the donor pool)
            self.add_reaction(f"Exchange_{Species}{Isotope_str}PoolA_PoolB",
                              f"[{A}]", f"[{B}]", "MA", "k_AB")
            self.add_reaction(f"Exchange_{Species}{Isotope_str}PoolB_PoolA",
                              f"[{B}]", f"[{A}]", "MA", "k_BA")

            # removal from the body, from pool A only (k_B = 0 in the paper)
            self.add_reaction(f"Excretion_{Species}{Isotope_str}PoolA",
                              f"[{A}]", "[0]", "MA", "k_A")

            # synthesis (and dietary absorption): unlabeled cholesterol only, zero order
            if not Isotope:
                self.add_reaction(f"Synthesis_{Species}_PoolA",
                                  "[0]", f"[{A}]", "custom_amt_per_time", "S_A")
                self.add_reaction(f"Synthesis_{Species}_PoolB",
                                  "[0]", f"[{B}]", "custom_amt_per_time", "S_B")

        # Closure of the steady state: pool sizes and fluxes follow from the
        # measured quantities. Assignment rules, so any of the measured
        # parameters can be changed (or fitted) and the rest stays consistent.
        for rule in (
            "k_A := PR / M_A",
            "k_AB := k_AA - k_A",
            "r_AB := k_AB * M_A",
            "S_B := PR - S_A",
            "r_BA := r_AB + S_B",
            "k_BA := k_BB",
            "M_B := r_BA / k_BB",
        ):
            self.add_rule(rule)
