# Cholesterol_20261128: two-pool model of cholesterol distribution and turnover

A [PyAntiGen](../PyAntiGen) model of

> Nestel PJ, Whyte HM, Goodman DS. **Distribution and turnover of cholesterol in humans.**
> *J Clin Invest* 1969;48(6):982-991. doi:[10.1172/JCI106079](https://doi.org/10.1172/JCI106079)

The project was scaffolded with `pyantigen-create Cholesterol_20261128` (so `Projects/Example/` is the
untouched PyAntiGen example) and the `.venv` was built the way `Elbert_Esguerra_20261031` builds it.

## The model

Cholesterol-4-¹⁴C is injected intravenously; the plasma specific activity (SA) follows a sum of two
exponentials, which the paper reads as a two-pool system at steady state (its Fig. 2):

```
 S_A ->[ pool A ]-- r_AB = k_AB·A -->[ pool B ]<- S_B
       [liver, plasma, RBC,<-- r_BA = k_BA·B --[ muscle, skin, fat ]
       [ part of the viscera ]
            | k_A·A  (excretion; no loss from pool B: k_B = 0)
```

PyAntiGen species (`antimony_modules/Cholesterol/two_pool.py`): `Chol_PoolA`, `Chol_PoolB` (unlabeled, g)
and `Chol_14C_PoolA`, `Chol_14C_PoolB` (tracer, cpm; the PyAntiGen isotope `14C`). The tracer is
exchanged and excreted exactly like the unlabeled cholesterol but is not synthesised.

| Measured from the SA curve (parameters) | | Derived (assignment rules) | |
|---|---|---|---|
| `k_AA` total fractional removal from A, 1/day | paper's −k_AA | `k_A = PR/M_A`, `k_AB = k_AA − k_A` | |
| `k_BB` fractional removal from B, 1/day | paper's −k_BB | `r_AB = k_AB·M_A`, `S_B = PR − S_A` | g/day |
| `M_A` pool A, g | | `r_BA = r_AB + S_B`, `k_BA = k_BB` | |
| `PR` production rate = excretion, g/day | | `M_B = r_BA/k_BB` | pool B, g |
| `S_A` synthesis into A, g/day | **not identifiable** | `M_AP`, `M_AX`, `MCR_ml_day`, `MCF` | (`_manual.txt`) |

`S_A` cannot be obtained from tracer data, which is why the paper brackets the size of pool B
(Table I: M_B1 with S_B = 0, M_B2 with S_A = 0.2 g/day). The model keeps `S_A` as an explicit parameter
and `--simulate PoolB_bounds` shows the three estimates give the *same* SA(t) and a 2-fold range of M_B.

## Run it

```powershell
powershell -ExecutionPolicy Bypass -File setup\install_windows.ps1   # once: .venv + editable ../PyAntiGen
cd Projects\Cholesterol_20261128
..\..\.venv\Scripts\python Model_run.py --simulate Subjects      # 22 subjects of Table I (Figs 1, 3-5)
..\..\.venv\Scripts\python Model_run.py --simulate PoolB_bounds  # pool B is invisible to the tracer
..\..\.venv\Scripts\python Model_run.py --simulate Fig8          # weight / hypercholesterolemia scenarios
..\..\.venv\Scripts\python Model_run.py --optimize Fig1          # fit k_AA, k_BB, M_A, PR to Fig. 1
..\..\.venv\Scripts\python -m pytest tests
```

Figures go to `results/Cholesterol_20261128/`. Time is in days.

## What was checked

* **Table I** (`data/Nestel_1969_TableI.csv`, transcribed from the PDF): for all 22 subjects the model's `r_AB`,
  `M_B1`, `M_B2`, `M_AP` and MCF reproduce the printed columns within rounding (≤ 2 %); this also validates the
  transcription.
* Regressions on excess weight from the model's own values for the 22 subjects: PR = 1.10 + 0.0220·x (paper
  1.10 + 0.0220·x), M_B = 42.4 + 0.91·x (paper 42.4 + 0.90·x).
* Fig. 8 scenarios: MCR 550 / 770 / 275 ml/day (paper 551 / 771 / 276).
* The ODE solution equals the closed-form biexponential (rtol 1e-5), SA(0) = dose/(1000·M_A), and
  PR = dose / ∫SA dt; the pools stay at steady state (`tests/test_two_pool.py`).
* Fig. 1 fit (digitized, σ ≈ 0.014 log10 units): A = 1402, B = 644 cpm/mg, α = 0.123, β = 0.0104/day
  (the figure shows A ≈ 1400, B ≈ 650).

## Identifiability of S_A (what is fitted and what is not)

The tracer equations contain only `k_AA`, `k_BB`, `M_A` and `PR`; `S_A` (how `PR` is split between synthesis in pool A
and in pool B) only sets the size of pool B, `M_B = (r_AB + PR - S_A)/k_BB`, which the tracer never sees. So:

* `--optimize Fig1` fits four parameters and holds `S_A` at the paper's mean estimate `(PR + 0.2)/2`
  (`Update_opt_parameters.update_opt_S_A_mean`). `M_B = 44.9 g` is therefore an *assumption-dependent* number: the paper's
  own bounds (`S_A = PR` .. `S_A = 0.2`) give 38-52 g with the identical curve (`--simulate PoolB_bounds`).
* `--optimize Fig1_SA --diagnostics _PROFILE_ONLY` is the deliberately unidentifiable variant with `S_A` also fitted.
  PyAntiGen's slice screen proves `S_A` unbounded (slice dNLL = 0 three decades out each way), reports the Hessian as
  rank-deficient and halts before profiling ("there is deliberately no flag to skip this check").
* PyAntiGen's own FIM stage (AMICI backend, so in the WSL distro; `setup/amici-py` is the launcher):
  `PYANTIGEN_PROFILE_MODE=fim PYANTIGEN_SIGMA_FLOOR=fixed bash ../../setup/amici-py -u Model_run.py --optimize Fig1_SA --backend amici --diagnostics _PROFILE_ONLY`
  (run from `Projects/<MODEL_NAME>/` inside `wsl -d ubuntu-amici-20261031`, with `PYANTIGEN_SRC` set). The AMICI stages need
  `no_inputs=True` on the replicate (the tracer dose is an initial condition, not an event) and a declared noise sigma
  (`Fig1_known_sigma_loss_config`, 0.0142 log10 units). It reports rank 4 of 5, smallest eigenvalue 5e-32, weakest direction
  = `S_A` alone; its eigenvalues and Wald SEs agree with the finite-difference FIM of `Profile_SA_demo.py` to 3-4 digits.
* `python Profile_SA_demo.py` computes the profile and the FIM directly on the same model and data to show it:
  `results/<MODEL_NAME>/<MODEL_NAME>_Fig1_SA_identifiability.png`. `S_A`'s profile is exactly flat over 5.5 decades,
  the FIM has an exact zero eigenvalue whose eigenvector is `S_A` alone, and the same script reproduces the engine's profile
  CIs of the four identifiable parameters (the engine's dNLL is `(n/2) ln(RSS/RSS_min)`).

## Assumptions and caveats

* **Tracer dose** (`Dose_cpm = 6e7`) is not in the paper; it only sets the scale of SA (about 2300 cpm/mg for the
  mean subject, as in Fig. 1).
* **Fig. 1 data** are read off the figure image (about ±3 %); the paper publishes no raw time courses.
* **Fig. 8** quantities are the numbers printed in the figure.
* Table II regression equations are not implemented (Fig. 8 uses the figure's values; the model's own Table I
  values reproduce the regressions in the plots).
* Pool "volumes" `V_PoolA` / `V_PoolB` are nominal (1); amounts are masses and every rate law is first or zero order.
* Because RoadRunner only re-evaluates initial assignments at `reset()`, Update_parameters / Update_opt_parameters
  call `sync_steady_state` so the pools start at the steady state of whichever parameters are set or fitted.

## Layout

```
antimony_modules/Cholesterol/two_pool.py   the PyAntiGen module (reactions + steady-state rules)
antimony_models/Cholesterol_20261128/      parameters, initial conditions, observables (hand-edited); reactions/rules (generated)
data/                                      Nestel_1969_TableI.csv, Nestel_1969_Fig1_digitized.csv
Projects/Cholesterol_20261128/             Model_generate.py, Model_run.py, Modules/, tests/
Projects/Example/                          PyAntiGen's example, as scaffolded
```
