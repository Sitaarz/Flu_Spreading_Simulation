# Flu Spreading Simulation — Agent-Based Model (Mesa 3.x)

An agent-based model of seasonal influenza transmission built on top of
[Mesa 3.x](https://mesa.readthedocs.io/). Every person (`PersonAgent`) is
embedded in a realistic mixing structure — household, school or workplace,
and a neighbourhood-level community zone — and progresses through an
extended SEIR state machine that captures both pre-symptomatic and
asymptomatic transmission of influenza.

```
SUSCEPTIBLE -> EXPOSED -> PRESYMPTOMATIC -> SYMPTOMATIC ---+--> RECOVERED
                                       \                  /
                                        +-> ASYMPTOMATIC -+
```

## Features

- **Realistic synthetic population**: households of mixed ages, schools for
  children, workplaces for working-age adults and community zones for
  diffuse mixing.
- **Setting-specific transmission**: each environment has its own `beta`,
  with household > school > workplace > community by default, in line with
  the influenza literature.
- **Three interventions, individually togglable**:
  - pre-season vaccination (multiplicative susceptibility reduction),
  - voluntary isolation of symptomatic agents,
  - reactive school closures with a configurable trigger threshold.
- **Reproducible**: all randomness goes through Mesa's seeded RNG via
  `Params.rng_seed`.
- **Reusable parameters**: every numerical knob lives in `flu_abm.config.Params`
  so calibration scripts can sweep them without editing model code.

## Project layout

```
flu_abm/
├── flu_abm/                  # python package
│   ├── __init__.py
│   ├── config.py             # Params dataclass
│   ├── enums.py              # DiseaseState, AgeGroup, SettingType
│   ├── agent.py              # PersonAgent
│   ├── settings.py           # Household, School, Workplace, Community
│   ├── population.py         # synthetic population builder
│   ├── transmission.py       # local force-of-infection engine
│   ├── interventions.py      # vaccination, isolation, school closure
│   └── model.py              # FluModel (orchestrator)
├── scripts/
│   ├── run_single.py         # one run + diagnostic plots
│   ├── run_monte_carlo.py    # many runs + uncertainty envelopes
│   └── calibrate.py          # grid / Nelder-Mead fit to historical data
├── data/                     # historical data for calibration / validation
├── results/                  # output CSVs and plots
├── tests/                    # unit + integration tests
├── requirements.txt
├── pyproject.toml
└── README.md
```

## Installation

```bash
python -m venv .venv
.venv\Scripts\activate          # Windows PowerShell
pip install -r requirements.txt
```

## Quick start

```bash
# 1. One run with default parameters, plots written to results/
python scripts/run_single.py --n-agents 10000 --days 180 --seed 42

# 2. 30 Monte-Carlo replications with uncertainty bands
python scripts/run_monte_carlo.py --runs 30 --n-agents 5000 --days 180

# 3. Calibrate betas to a historical incidence CSV
python scripts/calibrate.py --target data/flu_incidence_sample.csv \
    --method grid --n-agents 5000 --days 120
```

A sample target curve (`data/flu_incidence_sample.csv`) is included to let
you exercise the calibration pipeline immediately.

## Calibrating against real surveillance data (Delphi Epidata / CDC FluView)

`scripts/fetch_delphi.py` pulls CDC ILINet influenza-like-illness counts
for a given US region and flu season from the [Delphi Epidata API]
(https://cmu-delphi.github.io/delphi-epidata/) and writes a daily
`day,new_infections` CSV in the shape the calibrator expects. Weekly
counts (MMWR epidemiological weeks) are spread uniformly across the 7
days of each epiweek, and an optional centred rolling mean smooths the
resulting step function.

```bash
# Pull the 2017-2018 US national season, smoothed over 7 days
python scripts/fetch_delphi.py --season 2017-2018 --region nat \
    --smooth 7 --out data/flu_delphi_2017_2018.csv

# Calibrate against it (grid search; the target spans 33 epiweeks = 231 days)
python scripts/calibrate.py --target data/flu_delphi_2017_2018.csv \
    --method grid --n-agents 5000 --days 231 \
    --out-dir results/calibration_delphi_2017_2018_grid
```

The calibrator now also writes `calibration_fit.png` — an overlay of the
observed curve (rescaled to the simulated population, peak anchored at
20% attack) and the best-fit simulated daily incidence — so you can
inspect the fit visually in addition to the numerical loss.

Useful region codes for `--region`: `nat` (national), `hhs1`..`hhs10`
(HHS health regions), `cen1`..`cen9` (Census divisions), or a two-letter
US state code (e.g. `ca`, `ny`).

## Running the tests

```bash
pip install pytest
pytest -q
```

The tests cover:
- conservation of agents across compartments,
- reproducibility under a fixed seed,
- zero transmission when all `beta_*` are zero,
- the deferred-exposure mechanism that prevents within-day cascades,
- intervention effects (vaccination, isolation, school closure trigger).

## Day-cycle inside `FluModel.step`

A single `step()` represents one day, processed in four phases:

1. **Night (household)** — `compute_exposures(self, SettingType.HOUSEHOLD)`.
2. **Day (school + workplace)** — schools mix unless closed,
   workplaces always.
3. **Community** — neighbourhood-level mixing.
4. **Progression + interventions** —
   `self.agents.shuffle_do("advance_disease")` advances every agent, then
   `update_isolation()` and `check_school_closure()` adjust behaviour for
   the next day.

Newly-infected agents are flagged with `pending_exposure=True` during the
exposure phases and only become `EXPOSED` in phase 4, eliminating spurious
same-day infection cascades.

## Parameters worth tuning

| Parameter                       | Description                                  | Default |
| ------------------------------- | -------------------------------------------- | ------- |
| `n_agents`                      | population size                              | 10 000  |
| `beta_household`                | per-day household transmission intensity     | 0.18    |
| `beta_school`                   | per-day school transmission intensity        | 0.08    |
| `beta_workplace`                | per-day workplace transmission intensity     | 0.05    |
| `beta_community`                | per-day community transmission intensity     | 0.015   |
| `latent_period`                 | days in EXPOSED                              | 1.5     |
| `presymp_period`                | days in PRESYMPTOMATIC                       | 1.0     |
| `infectious_period`             | days infectious after symptoms (or asymp.)   | 4.0     |
| `p_asymptomatic`                | share of infections that stay asymptomatic   | 0.33    |
| `vaccine_efficacy`              | multiplicative susceptibility reduction      | 0.55    |
| `vaccination_coverage`          | share of population vaccinated pre-season    | 0.30    |
| `p_stay_home_if_symptomatic`    | probability symptomatic agent self-isolates  | 0.6     |
| `school_closure_threshold`      | symptomatic children share triggering closure| 0.01    |
| `school_closure_duration`       | days schools stay shut                       | 14      |
| `initial_infected`              | initial PRESYMPTOMATIC seeds                 | 10      |
| `rng_seed`                      | RNG seed (None for entropy-based)            | 42      |

See `flu_abm/config.py` for the full list and unit tests for usage examples.
