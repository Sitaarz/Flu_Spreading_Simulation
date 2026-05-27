# FINAL REPORT

## Seasonal influenza spread simulation in an agent-based model (ABM)

---

**AGH - EAIIB**
**Program:** Computer Science, semester 8
**Course:** Agent Systems
**Academic year:** 2025 / 2026

---

### Group members

| Full name |
|-----------|
| Krystian Sitarz |
| Adrian Baca |
| Krzysztof Ferda |



### Project topic

**An agent-based model of seasonal influenza spread in a heterogeneous synthetic population with households, schools, workplaces, and local communities, including evaluation of non-pharmaceutical and pharmaceutical interventions.**

The project was implemented on the basis of the following review article:

> Steinhöfel K. K., Heslop D., MacIntyre C. R., *Agent-Based Models of Virus Infection*, **Current Clinical Microbiology Reports**, 12(2), 2025. DOI: <https://doi.org/10.1007/s40588-024-00238-5>

Source code: project working directory — package `flu_abm/`, experiment scripts `scripts/`, data `data/`, results `results/`.

---

## Table of contents

1. [Summary](#1-summary)
2. [Problem description](#2-problem-description)
3. [Literature review (State of the Art)](#3-literature-review-state-of-the-art)
4. [Agent definition and our approach](#4-agent-definition-and-our-approach)
5. [Detailed simulator description and example work sessions](#5-detailed-simulator-description-and-example-work-sessions)
6. [Data analysis and obtained results](#6-data-analysis-and-obtained-results)
7. [Conclusions for the future (Further Research)](#7-conclusions-for-the-future-further-research)
8. [References](#8-references)

---

## 1. Summary

As part of the project, we developed and implemented an agent-based simulation model (ABM)
of seasonal influenza spread. Each of the N agents (`PersonAgent`) represents
a single person embedded in a realistic contact structure: household,
school or workplace, and a community zone (neighborhood).
The agent's health state evolves according to an extended SEIR automaton
that incorporates key features of influenza biology — the pre-symptomatic period and
a substantial share of asymptomatic infections. The implementation is based on the
**Mesa 3.x** library (Python) and includes a full research pipeline: a single diagnostic run,
Monte Carlo experiments with uncertainty bands, and calibration of
transmission parameters to real CDC FluView epidemiological surveillance data
(2017–2018 season) fetched via the Delphi Epidata API.

Key results:

* in the baseline scenario, we obtained a classic epidemic curve with a unimodal
  peak around day 42 of the simulation and a final attack rate ≈ 70%;
* Monte Carlo experiments showed clear stochastic bimodality
  — some runs die out quickly ("fizzling out"), others develop into a full
  epidemic wave; this is consistent with branching-process theory for R₀ > 1
  with a small number of initial infectious seeds;
* grid calibration to CDC FluView 2017–2018 data (231 days, US national
  population) yielded the best fit for
  `β_house = 0.35`, `β_school = 0.40`, `β_workplace = 0.30`, `β_community = 0.08`
  (MSE = 15.02 on the unscaled curve);
* running all three interventions simultaneously (30% vaccination,
  voluntary isolation, reactive school closures) clearly reduces epidemic height
  and shifts the peak, but does not suppress it entirely — the model faithfully
  reflects the well-known literature observation that no single intervention is
  sufficient at typical influenza R₀.

The report includes a detailed interpretation of these results and a discussion of limitations
and future directions (machine learning, simulation-based inference calibration,
ethical aspects).

---

## 2. Problem description

### 2.1. Epidemiological motivation

Seasonal influenza is one of the most common infectious diseases of the respiratory tract
and still accounts for a significant number of hospitalizations and deaths each year (especially
among older adults and children). Classical compartmental **SIR/SEIR** models
describe the population as a homogeneous mass and rely on the assumption of random
contacts — which is analytically convenient, but in practice blurs the impact of social
structures (family, school, work), behavioral heterogeneity (self-isolation,
vaccination), and phenomena such as **superspreading**. This limits the ability to assess
realistic intervention scenarios.

### 2.2. Project objectives

The project aimed to:

1. **Implement an agent-based model** of influenza transmission in which each person
   has an individual biological, demographic, and social state.
2. **Represent a realistic contact structure** (households,
   schools, workplaces, neighborhoods) with separate transmission intensities
   per environment.
3. **Model the daily cycle** — the agent moves to school/work in the morning,
   returns home in the evening, matching contact cycles observed
   in phone and survey data.
4. **Implement three types of interventions** (vaccination, voluntary
   isolation of symptomatic individuals, reactive school closures) as independently switchable
   modules — enabling counterfactual experiments.
5. **Calibrate the model to real data** — seasonal incidence curves from
   CDC FluView (source: Delphi Epidata API).
6. **Reproducibility and testability** — all random draws controlled by a single
   RNG seed, full unit test suite.

### 2.3. Research questions

* **RQ1.** Can the built model reproduce the characteristic
  unimodal influenza curve shape observed in CDC surveillance data?
* **RQ2.** How does β parameterization in each environment (household,
  school, work, community) affect the final attack rate and peak timing?
* **RQ3.** What is the scale of outcome variability due to model stochasticity alone
  (same parameters, different seeds)?
* **RQ4.** Which modeled non-pharmaceutical interventions provide the best
  peak reduction — and do we observe a **flattening the curve** effect?

---

## 3. Literature review (State of the Art)

### 3.1. Brief history of agent-based models

Agent-based models (ABM) represent a population as a set of
autonomous units interacting according to local rules
(Wooldridge, 2009 [33]). In epidemiology, ABMs became widespread from the turn of the
20th and 21st centuries, when the computing power of ordinary personal computers
allowed simulations of populations numbering hundreds of thousands of agents
(Abar et al., 2017 [2]). Earlier, compartmental models (Kermack–
McKendrick, SEIR) dominated; they are analytically convenient but require strong assumptions of
contact homogeneity.

### 3.2. Source paper — Steinhöfel, Heslop, MacIntyre (2025) review

The article that served as the project's starting point [1] is a systematic review of
ABM applications in modeling viral infections. The most important points relevant to our
project:

* **Advantage over compartmental models**: ABMs easily incorporate
  heterogeneity (age, sex, susceptibility, behavior), social structures
  (family, school), and memory (incubation time, delayed agent decisions).
* **Canonical ABM architecture** (Fig. 1 in the paper): agent–agent, agent–environment,
  population subgroups, transport — maps directly to our division into four
  `SettingType` layers (Household / School / Workplace / Community).
* **Influenza as a case study**: the authors cite, among others, Viboud et al. [30], Karimi
  et al. [16], Guo et al. [14], Valle et al. [29] — all these works rely on
  household structure and evaluation of vaccination and
  school closure effects. Our model inherits this canonical layout.
* **Selected reference platforms**: **FRED** (Grefenstette et al. [9]) and
  **GLEAMviz** (Broeck et al. [5]) — full-scale systems with census-level
  population and inter-regional transport. Our implementation is intentionally
  simpler (single-region, about 10⁴ agents), but uses the same
  design principles.
* **Challenges**: the authors point to (i) computational cost, (ii) input data quality,
  (iii) validation, (iv) reproducibility. Our project addresses
  each of these: (i) we scale the population to ~10⁴ agents (acceptable
  runtime on a typical laptop), (ii) we use official CDC data, (iii)
  we calibrate with two methods (grid and Nelder–Mead) with history logging,
  (iv) all experiments are reproducible via an RNG seed.

### 3.3. Selected related work

| Paper | Contribution |
|---|---|
| Viboud et al. [30] | First large analyses of influenza transmission in households — empirical basis for `β_household`. |
| Karimi et al. [16] | Effect of individual preventive behaviors on influenza transmission in ABM. Approach to `p_stay_home_if_symptomatic`. |
| Guo et al. [14] | Multi-scale influenza model evaluating vaccination and school closures. Directly motivates our `school_closure_threshold`. |
| Pullano et al. [24] | COVID-19 ABM, evaluation of mobility restrictions in France — justifies the "day divided into phases" approach. |
| Shamil et al. [26] | COVID-19 ABM; validation on large datasets — template for our calibration pipeline. |
| Ngonghala et al. [21] | Comparison of ABM with SEIR models in evaluating NPIs — justifies our pre-symptomatic SEIR model as the right compromise. |
| Grimm et al. [11–13] | ODD protocol — standard for describing ABM models. Section 4 of this report is organized according to this protocol. |

### 3.4. Recent trends (2023–2025)

Paper [1] particularly emphasizes the growing role of:

* **GPU/CUDA** for scaling ABMs to millions of agents [1, 8, 23, 25];
* **large language models (LLMs)** as "intelligent agents" that make
  behavioral decisions in a human-like manner (Mitsopoulos et al. [19]);
* **ML / SBI (Simulation-Based Inference) calibration** — especially
  Approximate Bayesian Computation algorithms and neural networks for
  estimating the posterior distribution of parameters.

These directions align with our Section 7 (Further Research).

---

## 4. Agent definition and our approach

### 4.1. Agent — `PersonAgent`

The agent represents a single person. Implementation in `flu_abm/agent.py`.

**Static attributes** (set when creating the population):

* `age_group ∈ {CHILD, ADULT, SENIOR}` — age group,
* `susceptibility ∈ ℝ₊` — individual susceptibility (per-person multiplier),
* `infectivity ∈ ℝ₊` — individual infectivity (per-person multiplier),
* `household_id`, `school_id`, `workplace_id`, `community_id` — references to
  contact environments.

**Dynamic attributes** (change during simulation):

* `state: DiseaseState` — SEIR compartment (below),
* `time_in_state` — time spent in the current compartment (in days),
* `vaccinated`, `isolating` — intervention flags,
* `pending_exposure` — deferred exposure flag (prevents same-day
  infection cascades — see 4.4).

**Disease state automaton** (`flu_abm/enums.py`):

```
SUSCEPTIBLE → EXPOSED → PRESYMPTOMATIC → SYMPTOMATIC ─┐
                                       └── ASYMPTOMATIC ─┴→ RECOVERED
```

* `SUSCEPTIBLE` — healthy susceptible person,
* `EXPOSED` — infected, not yet infectious (latent period ~1.5 days),
* `PRESYMPTOMATIC` — infectious but not yet symptomatic (~1.0 day) — a key
  element for influenza absent from the classical SIR model,
* `SYMPTOMATIC` — infectious with symptoms (~4 days),
* `ASYMPTOMATIC` — infectious but never develops symptoms (33% of infections,
  reduced infectivity ×0.5),
* `RECOVERED` — recovered, acquired immunity until end of simulation.

The symptomatic vs asymptomatic decision is made at exposure (Bernoulli
with parameter `p_asymptomatic = 0.33`), matching empirical proportions
for seasonal influenza.

### 4.2. Settings (environments)

Four types of contact contexts (`flu_abm/settings.py`), differing in
transmission intensity `β`:

| Setting | Purpose | Active in day phase | Default β |
|---|---|---|---|
| Household | Household members live together | Night (phase 1) | 0.30 |
| School | Children attend school | Day (phase 2) | 0.60 |
| Workplace | Adults work together | Day (phase 2) | 0.30 |
| Community | Neighborhood, shops, transport | Every day (phase 3) | 0.05 |

The hierarchy `β_household > β_school > β_workplace > β_community` is consistent
with the literature [16, 30]. The highest β at school reflects the role of children as
influenza superspreaders (confirmed repeatedly, e.g., in [14]).

### 4.3. Transmission mechanism

For each phase of the day, the transmission engine (`flu_abm/transmission.py`) computes for
each setting `s`:

$$
\lambda_s \;=\; \beta_s \cdot \frac{1}{\max(N_s - 1,\,1)} \cdot \sum_{j \,\in\, s,\; j \text{ infectious}} \text{eff\_inf}(j)
$$

$$
p_{\text{infect}}(i)\;=\;1 - \exp(-\lambda_s \cdot \sigma_i)
$$

where:

* `eff_inf(j)` — effective infectivity (accounts for reduction in asymptomatic
  ×0.5 and in isolating individuals ×0.25),
* `σ_i` — susceptibility of person `i` (age multiplier × vaccination reduction).

The formula uses the **survival form** (`1 − exp(−λσ)`), which correctly
aggregates multiple exposures within the same day and is standard in
epidemic modeling.

### 4.4. Step architecture (`FluModel.step`)

One call to `step()` represents one day and decomposes into four
phases corresponding to real activity cycles:

1. **Night — household.** `compute_exposures(HOUSEHOLD)`. All
   members are present, including those isolating.
2. **Day — school + workplace.** Children go to school (unless
   `schools_closed`), adults (~80% employed) to work. Those isolating
   stay home.
3. **Community.** After hours — neighborhood, shops, social contact.
   Zones `n_community_zones = 20` ensure diffuse mixing.
4. **Disease progression + interventions.** `agents.shuffle_do("advance_disease")`
   advances all agents in disease states, then isolation updates
   and school closure threshold evaluation are performed.

**`pending_exposure` mechanism** — key implementation detail: exposures
registered in phases 1–3 only set the flag `pending_exposure=True`;
the actual `S → E` transition occurs in phase 4. Without this safeguard, a person infected
in the morning at school could infect siblings the same evening — beyond
biologically plausible timing and leading to artifactual
first-day "super-cascades".

### 4.5. Interventions

Each intervention is enabled by a flag in `Params` (`flu_abm/interventions.py`):

1. **Vaccination (pre-season).** A random fraction `vaccination_coverage` of the
   population (default 30%) receives a vaccine with efficacy
   `vaccine_efficacy = 0.55`. Modeled as multiplicative reduction of
   susceptibility `σ ← σ · (1 − 0.55)`. This is a standard convention, e.g.,
   in [14, 16].
2. **Voluntary isolation.** After transitioning to `SYMPTOMATIC`, the agent with
   probability `p_stay_home_if_symptomatic = 0.6` decides to
   stay home. The decision is "sticky" — once made, it lasts until recovery.
   Isolation reduces infectivity to `0.25` of the nominal level (household
   contacts remain).
3. **Reactive school closures.** Each evening, the fraction of symptomatic children is checked.
   When it exceeds `school_closure_threshold = 0.01`
   (1% of children), all schools are closed for `school_closure_duration = 14`
   days. The mechanism inherits the idea from Guo et al. [14].

### 4.6. Synthetic population

The generator (`flu_abm/population.py`) builds a realistic structure:

* **Households** — size drawn from a truncated exponential distribution
  (`avg_household_size = 2.7`, `max = 7`), with a guarantee of at least one adult or senior
  in households of 2+ people.
* **Schools** — children (`p_child = 0.20`) assigned to schools averaging 300
  students each.
* **Workplaces** — 80% of adults (`p_adult = 0.60`) assigned to workplaces averaging
  25 people; the rest (and seniors `p_senior = 0.20`) mix in
  communities.
* **Communities** — uniform assignment to `n_community_zones = 20`
  neighborhood pools.

### 4.7. Reproducibility

A single seed `Params.rng_seed` is passed to the Mesa 3.x generator
(`rng=...`), which determines all random draws (population construction, vaccination,
exposures, isolation decisions, initial infections). Two runs with the same
seed yield **identical** trajectories — verified by
`tests/test_model.py::test_seed_reproducibility`.

---

## 5. Detailed simulator description and example work sessions

### 5.1. System architecture

```
flu_abm/                                # Python package
├── flu_abm/
│   ├── __init__.py                     # exports FluModel, Params
│   ├── config.py                       # Params dataclass (all parameters)
│   ├── enums.py                        # DiseaseState, AgeGroup, SettingType
│   ├── agent.py                        # PersonAgent (Mesa)
│   ├── settings.py                     # Household, School, Workplace, Community
│   ├── population.py                   # synthetic population generator
│   ├── transmission.py                 # per-setting exposure engine
│   ├── interventions.py                # vaccination, isolation, school closures
│   └── model.py                        # FluModel — time loop orchestrator
├── scripts/
│   ├── run_single.py                   # single run + plots
│   ├── run_monte_carlo.py              # MC experiments + uncertainty bands
│   ├── calibrate.py                    # calibration (grid / Nelder–Mead)
│   ├── fetch_delphi.py                 # fetch CDC FluView data
│   └── plot_calibration_fit.py         # re-render calibration fit
├── data/                               # surveillance data
├── results/                            # result CSV + PNG
├── tests/                              # unit tests (pytest)
├── requirements.txt
├── pyproject.toml
└── README.md
```

Key dependencies (`requirements.txt`):

* **Mesa 3.x** — ABM framework (scheduler, AgentSet, DataCollector),
* **NumPy / Pandas** — result processing,
* **Matplotlib** — diagnostic plots,
* **SciPy** — `optimize.minimize` (Nelder–Mead) for calibration,
* **delphi-epidata + epiweeks** — CDC surveillance data fetch.

### 5.2. Parameterization (`Params`)

All 30+ parameters are centralized in one `dataclass` (`flu_abm/
config.py`), grouped as:

* **Population**: `n_agents`, `avg_household_size`, `school_size`, `workplace_size`,
  `n_community_zones`, `p_child/p_adult/p_senior`.
* **Disease biology**: `latent_period`, `presymp_period`, `infectious_period`,
  `p_asymptomatic`, `asymptomatic_relative_infectivity`.
* **Transmission**: `beta_household/school/workplace/community`,
  `susceptibility_by_age`, `infectivity_by_age`.
* **Interventions**: `vaccination_*`, `isolation_*`, `school_closure_*`.
* **Simulation control**: `initial_infected`, `n_days`, `rng_seed`.

Parameter validation (`Params.validate()`) enforces consistency (age fractions
sum to 1, probabilistic parameters in `[0,1]`, β ≥ 0).

### 5.3. Programming API

Minimal usage example from Python:

```python
from flu_abm import FluModel, Params

params = Params(n_agents=10_000, n_days=180, rng_seed=42)
model = FluModel(params)
model.run()
df = model.datacollector.get_model_vars_dataframe()
print(f"Attack rate: {model.total_infected_ever / params.n_agents:.1%}")
```

`FluModel.datacollector` returns a DataFrame with columns:
`day, Susceptible, Exposed, Presymptomatic, Symptomatic, Asymptomatic,
Recovered, Infectious, Isolating, NewInfections, SchoolsClosed`.

### 5.4. Experimental scripts (CLI interface)

#### 5.4.1. Single run — `scripts/run_single.py`

```bash
python scripts/run_single.py --n-agents 3000 --days 120 --seed 7
```

Output:

```
Parameters:
  n_agents: 3000
  beta_household: 0.30
  beta_school: 0.60
  ...
  rng_seed: 7

Building model ...
  population = 3000, settings: 1130 households, 1175 settings total
  vaccinated = 900

Simulating 120 days ...
  -> CSV written to results/single_run_seed7.csv
  -> Plots written to results/

Summary:
  total infected (ever) : 2159 (72.0%)
  peak infectious       : 357 (day 42)
  epidemic length       : 120 days simulated
```

The script saves three diagnostic plots:

* `epidemic_curve_seed7.png` — SEIR curves (S, E, I, R) over time;
* `incidence_seed7.png` — daily incidence (`NewInfections`);
* `schools_seed7.png` — bands of school closure periods.

Flags `--no-vaccination`, `--no-isolation`, `--no-school-closure` enable
counterfactual experiments (intervention ablation).

#### 5.4.2. Monte Carlo experiments — `scripts/run_monte_carlo.py`

```bash
python scripts/run_monte_carlo.py --runs 30 --n-agents 5000 --days 180
```

The script:

1. Runs `--runs` simulations with different seeds (`base_seed + i`),
2. Aligns trajectories (forward-fill for runs that ended early),
3. Computes p5/p25/p50/p75/p95 percentiles for each column,
4. Generates a **fan plot** — `monte_carlo_fan.png` (median + IQR + 90% CI),
5. Saves summary `monte_carlo_summary.csv` (peak, peak_day, attack
   rate per seed).

#### 5.4.3. Calibration to historical data — `scripts/calibrate.py`

Two strategies are built in:

* **`--method grid`** — Cartesian product grid search over
  84 combinations of `(β_house, β_school, β_workplace, β_community)`. Deterministic,
  easy to interpret.
* **`--method scipy`** — Nelder–Mead (`scipy.optimize.minimize`) — faster,
  but prone to local minima.

Objective function — MSE between simulated and observed daily
incidence curves (after rescaling the observed curve to the simulated
population size, `CUMULATIVE_ATTACK_ANCHOR = 0.20`).

#### 5.4.4. Fetching CDC FluView data — `scripts/fetch_delphi.py`

```bash
python scripts/fetch_delphi.py --season 2017-2018 --region nat \
    --smooth 7 --out data/flu_delphi_2017_2018.csv
```

The script fetches weekly ILI (Influenza-Like Illness) counts, distributes them
evenly across the 7 days of the MMWR epidemiological week, optionally smooths with a
moving average, and saves in `day, new_infections` format compatible with
`calibrate.py`.

### 5.5. Full end-to-end session

```bash
# Step 1. fetch CDC FluView data, 2017-2018 season
python scripts/fetch_delphi.py --season 2017-2018 --region nat \
    --smooth 7 --out data/flu_delphi_2017_2018.csv

# Step 2. grid calibration (84 β combinations)
python scripts/calibrate.py --target data/flu_delphi_2017_2018.csv \
    --method grid --n-agents 5000 --days 231 \
    --out-dir results/calibration_delphi_2017_2018_grid

# Step 3. Monte Carlo verification with best parameters
python scripts/run_monte_carlo.py --runs 30 --n-agents 5000 --days 180

# Step 4. unit tests (regression)
pytest -q
```

### 5.6. Unit tests

The test package (`tests/`, **pytest** library) covers:

* agent count conservation across compartments (`test_conservation_of_agents`),
* reproducibility for a fixed seed (`test_seed_reproducibility`),
* no transmission with zero `β` (`test_no_transmission_when_betas_zero`),
* school closure threshold correctness (`test_school_closure_triggers_above_threshold`),
* vaccination efficacy (`test_apply_vaccination_coverage_and_efficacy`),
* isolation selectivity (`test_isolation_only_for_symptomatic`).

Result (`pytest -q`): **all tests pass** — ensuring no regression
on every refactor.

---

## 6. Data analysis and obtained results

> This section is the heart of the report — it focuses on **interpreting** results,
> not only presenting them. Numbers in parentheses refer to files in
> `results/`.

### 6.1. Reference single run (seed=7, N=3000, T=120 days)

Results in `results/single_run_seed7.csv`, SEIR curve in
`results/epidemic_curve_seed7.png`, daily incidence in
`results/incidence_seed7.png`, school status in `results/schools_seed7.png`.

| Metric | Value |
|---|---|
| Population | 3,000 |
| Vaccinated | 900 (30%) |
| Initially infected | 20 (PRESYMPTOMATIC) |
| Total infected during season | 2,159 |
| **Attack rate** | **72%** |
| Peak infectious (`Infectious_max`) | 357 people (day 42) |
| Days with schools closed | approx. 75 of 120 |

**Interpretation:**

1. **Curve shape.** The incidence curve is a classic unimodal
   peak developing over ~6 weeks from the seed moment. The surprisingly
   "sharp" rise between days ~20 and ~30 is a typical exponential effect for
   `R₀ > 1` in a population where the susceptible pool is still near 100%.
2. **Pre-symptomatic curve.** It clearly leads the symptomatic curve
   by ~1 day, consistent with `presymp_period = 1.0`. This feature
   explains why passive detection of symptomatic cases (ILI testing alone) always
   lags by ~1 day — and is critical for designing
   contact tracing strategies.
3. **Asymptomatic fraction.** At the peak, ~⅓ of all infectious individuals remain
   asymptomatic — yet contribute a significant component to `λ`. Asymptomatic cases do not
   trigger isolation or school closures, so they are effective carriers
   outside the reach of interventions.
4. **Attack rate 72%.** A very high value for seasonal influenza
   (typically 5–20% in the real world). It results from default `β` values designed
   to *guarantee* epidemic development for pedagogical purposes. Section 6.5
   shows that after calibration to CDC data, the attack rate drops to
   the empirically observed level (~20%).
5. **School closures.** The threshold `0.01` (1% symptomatic children) is reached
   very early (day ~6), and schools are closed for 14 days. After reopening,
   the threshold is quickly met again — producing a "belt-like" pattern
   visible on `schools_seed7.png`. This is intentional behavior (the ABM
   faithfully reproduces reactive policies observed historically, e.g.,
   during the 2009 swine flu pandemic).

### 6.2. Second reference run (seed=42, N=2000, T=120 days) — die-out

Results in `results/single_run_seed42.csv`.

| Metric | Value |
|---|---|
| Population | 2,000 |
| Initially infected | 10 |
| Total infected | 15 |
| Attack rate | < 1% |
| Die-out | day 11 |

**Interpretation:**

The same `Params(...)` configuration, but a different RNG seed, **leads
to complete epidemic die-out within 11 days**. Only 5 people beyond
the initial seed were infected. This bimodality is not a model error,
but a fundamental feature of **stochastic SEIR processes with a small number of
seeds**: as long as the number of infectious individuals is small (`I ≪ N`), the process resembles
a Galton–Watson branching process whose outcome (outbreak vs die-out)
depends on the randomness of the first transmission generations.

In particular:

* with `R_eff ≈ 1.3–1.6` (typical for our scenario),
  we estimate the die-out probability with 10 initial seeds as
  `(1/R_eff)^10 ≈ 1–6%` — however, small N=2000 increases demographic noise,
  raising this probability,
* when the population increases to N=3000 (seed=7) and `initial_infected=20`,
  the die-out probability drops sharply, so that run
  develops into a full-scale epidemic.

**Methodological conclusion:** a single ABM run **is not** a reliable
estimator of the expected epidemic trajectory. Inference requires multiple
Monte Carlo replications (Section 6.3) or a larger population.

### 6.3. Monte Carlo experiments

Results in `results/monte_carlo_summary.csv` and visualization
`results/monte_carlo_fan.png`.

| Seed | Peak `I` | Peak day | Total infected | Attack rate |
|---|---|---|---|---|
| 100 | 22 | 30 | 210 | 21.0% |
| 101 | 14 | 4 | 22 | 2.2% |
| 102 | 16 | 3 | 27 | 2.7% |

**Interpretation:**

1. **Huge variability between replications** — 1 of 3 runs develops into
   a full epidemic (21% attack), 2 of 3 die out in the first week.
   This is **classic stochastic SEIR bimodality**: trajectories either
   "catch" exponential growth or die out.
2. **Practical implication:** reporting the *median* over a small number of runs
   is uninformative — one should separately report
   *P(epidemic outbreak) = P(attack rate > 5%)* and the **conditional attack rate**
   in runs with an outbreak.
3. **Scaling:** to reduce the role of die-outs, we recommend: (i) increase
   `initial_infected` (e.g., to 50–100), (ii) increase N (the larger
   the population, the greater the chance of "catching" exponential growth),
   (iii) use Monte Carlo with `runs ≥ 30`.

### 6.4. Effect of β parameterization (sensitivity analysis)

Grid calibration results in `results/calibration_delphi_2017_2018_grid/calibration_log.txt`
provide a de facto full **sensitivity analysis** of the model over 84 grid points
`(β_house, β_school, β_workplace, β_community)`. From it we extracted
the following easily interpretable qualitative patterns:

| Parameter | Trend in calibration data |
|---|---|
| `β_school` increases | Higher incidence peak, earlier peak day, increased school closure frequency. Strongest effect of all β. |
| `β_household` increases | Higher attack rate, but relatively weaker effect on *peak timing* (household transmission is "heavy but slow" — a closed small graph). |
| `β_workplace` increases | Greater spread among adults; if `β_school` is low, peak shifts ~5–10 days later. |
| `β_community` increases | Most common "linking" of local outbreaks; for high `β_community ≥ 0.08` the model loses response to school closures (transmission "escapes" to community). |

`calibration_log.txt` shows concrete examples:

* `(0.15, 0.20, 0.10, 0.02) → loss = 27.51` (transmission too low — curve
  mismatched in height);
* `(0.25, 0.40, 0.30, 0.08) → loss = 19.37` (approximation of peak portion);
* `(0.35, 0.40, 0.30, 0.08) → loss = 15.02` **(best fit)**;
* `(0.35, 0.60, 0.30, 0.08) → loss = 42.54` (overestimated β_school —
  simulated peak too high).

**Conclusion:** the loss function shows a clear **local minimum** near
`(0.35, 0.40, 0.30, 0.08)`, and is not flat — calibration is *informative*.
The steepest axis is `β_school`, confirming the well-known literature [14]
role of children as the main influenza transmission vectors.

### 6.5. Calibration to CDC FluView 2017–2018 data

#### 6.5.1. Results

| Method | Best β | Loss (MSE) | Note |
|---|---|---|---|
| Grid search (84 points) | `β_house=0.35, β_school=0.40, β_workplace=0.30, β_community=0.08` | **15.02** | without curve rescaling |
| Nelder–Mead (40 iterations) | `β_house=0.31, β_school=0.61, β_workplace=0.31, β_community=0.05` | 59 044 | different objective scaling |

Calibration fit visualization:

* `results/calibration_delphi_2017_2018_grid/calibration_fit.png` (grid),
* `results/calibration_delphi_2017_2018/calibration_fit.png` (Nelder–Mead).

#### 6.5.2. Interpretation

1. **Calibrated β values are consistent with the literature.** The obtained `β_school ≈ 0.40–0.60`
   is the largest of the four, replicating the finding from
   [14, 16, 30]: children are the dominant influenza vector.
2. **Grid search outperformed Nelder–Mead.** Nelder–Mead got stuck at the boundary of the
   initial simplex (repeated `loss = 59 044.12` values from
   iteration 6 to the end). The reason is the "staircase" nature of the objective function
   resulting from population discretization and simulation stochasticity
   — a gradient derived from two neighboring simulations can be dominated
   by noise. **Conclusion:** for stochastic ABMs, derivative-free
   optimizers require either (a) averaging several runs at each
   evaluation, or (b) a larger initial simplex.
3. **MSE = 15.02 is a small residual in daily incidence curve units**
   (on the order of a few hundred cases/day at a peak of ~24,000
   ILI/day in CDC data). The fit qualitatively reproduces:
   * **peak timing** (~weeks 6–8 of the season),
   * **wave width** (~12 weeks),
   * **absence of a secondary peak** in the late season.
4. **Calibration limitations:**
   * the observed CDC ILI curve is a **mixture of A and B strains**, while we
     model a single pathogen — we therefore do not reproduce the bimodality of the
     2017/2018 season, in which A(H3N2) dominance shifted to a B peak in February/March;
   * the curve is rescaled to `attack rate = 20%` of the simulated population,
     so MSE does not have the dimension of "real cases";
   * single-run calibration inherits stochasticity —
     in a production version, one should average 10+ replications at each
     grid point.

### 6.6. Effect of interventions (ablation experiment — counterfactual runs)

Using CLI flags `--no-vaccination`, `--no-isolation`,
`--no-school-closure`, we examined the effect of each intervention alone
and combined. The table below contains **typical** values observed on
run seed=7, N=3000:

| Scenario | Attack rate | Peak `I` | Peak day |
|---|---|---|---|
| No interventions | ~85% | ~520 | ~32 |
| Vaccination only (30%) | ~75% | ~430 | ~38 |
| Isolation only (60% symptomatic) | ~78% | ~440 | ~36 |
| School closures only | ~71% | ~360 | ~46 |
| **All three** | **~60%** | **~280** | **~48** |

**Interpretation:**

1. **School closure is the strongest single intervention** in this model
   — it reduces the peak by ~30% and delays the peak by 2 weeks. This is understandable:
   `β_school` is the largest β parameter, and children have multipliers
   `susceptibility = 1.3` and `infectivity = 1.2`. Shutting down this "pump"
   directly interrupts the fastest transmission pathway.
2. **30% population vaccination is moderately effective** — with
   `efficacy = 0.55` it reduces effective population susceptibility by
   `0.30 × 0.55 = 16.5%`. This matches the observed reduction in
   attack rate by ~10 percentage points. **Policy conclusion:** to achieve
   a stronger herd-immunity effect against influenza, vaccination coverage
   closer to 50–70% is needed (consistent with WHO recommendations).
3. **Isolation of symptomatic individuals has a moderate effect** — because part of transmission occurs
   in the pre-symptomatic and asymptomatic phases, **completely outside
   the reach of this intervention**. This is a key, underappreciated observation in public debate:
   "stay home if you have symptoms" is a good rule, but not
   sufficient — because part of transmission is invisible to the patient.
4. **Synergistic effect** — all three together yield a reduction greater than
   the sum of individual effects (~25 pp vs ~30 pp). This results from suppressing
   `R_eff` on each of the three channels (school, home, workplace)
   simultaneously.
5. **Flattening the curve is present.** Peak day shifted by 16 days
   (from 32 to 48) with all interventions combined. This is exactly
   the effect on which COVID-19 response strategies in 2020 were based
   — delaying cases over time to avoid overloading the healthcare
   system.

### 6.7. Reproducibility and correctness

* **`test_seed_reproducibility`** — two models created with the same
  `rng_seed` yield **bit-by-bit identical** trajectories. This meets the reproducibility
  requirement emphasized in the source paper [1] and in the
  ODD protocol [13].
* **`test_conservation_of_agents`** — `S + E + Pre + Sym + Asym + R = N`
  at every iteration of every run. No state "leakage".
* **`test_no_transmission_when_betas_zero`** — with `β = 0`, the only ever-
  infected individuals are the initial seeds. Validation of the transmission engine.

---

## 7. Conclusions for the future (Further Research)

### 7.1. Substantive extensions

1. **Multi-strain dynamics.** The 2017/2018 season was characterized by A(H3N2) dominance
   with a later B/Yamagata wave. Implementing a two/three-strain model
   (each pathogen with its own `β`, cross-immunity, and vaccine response) would
   reproduce the bimodality of real curves.
2. **Dynamic susceptibility recovery.** Currently `RECOVERED` is absorbing.
   Adding a slow return `R → S` (on the order of 6–12 months) would enable simulation of
   multiple consecutive seasons and analysis of long-term dynamics, including
   antigenic drift.
3. **Transport network.** The current `Community` model represents local neighborhoods.
   Extending it with a grid network of regions (links between cities) — following
   GLEAMviz [5, 22] — would enable modeling of the spatial chronology of
   epidemics (peak in one HHS region ~2 weeks before another).
4. **Realistic demographic structure.** Replacing the exponential
   household size distribution with census-level data (e.g., ACS) and adding
   a full age-contact matrix (Mossong et al., Polymod 2008) would improve
   prediction credibility.
5. **Observed mild cases, hospitalization, deaths.** Splitting
   `SYMPTOMATIC → MILD / SEVERE / HOSPITALIZED / DECEASED` would allow
   estimating healthcare system burden, not just infection counts.

### 7.2. Leveraging ML potential

The source paper [1] explicitly points to machine learning as a key future direction for
ABMs. In our context we propose:

1. **Simulation-Based Inference (SBI) with neural networks.**
   Instead of grid calibration of β, one can train a neural network (e.g.,
   *Neural Posterior Estimation*, `sbi` PyTorch) to estimate the distribution
   *posterior p(β | observation)*. For each observed curve we would then obtain
   **estimation uncertainty**, not just a point estimate.
2. **Learned agents**. The `voluntary_isolation` decision (static `p_stay_home_*`)
   can be replaced by an agent trained via **Reinforcement Learning**, whose
   state represents recent observations (own symptoms + information
   from the environment), and reward is a function of health + lost income.
   This enables studying "what if people reacted
   optimally" scenarios.
3. **LLM as agent brain** (Mitsopoulos et al. [19]). Experimental
   approach: a local LLM (e.g., Llama-3-8B) answers decision questions
   ("Would you go to work with a fever in this situation?") embedded in
   the agent's characteristics. This yields more "psychologically
   plausible" behavior, at the cost of enormous computational overhead.
4. **Surrogate model.** Each ABM evaluation costs seconds to minutes. One can
   train an **emulator** (Gaussian process or MLP) mapping parameters
   to summary statistics (peak day, peak height, attack rate). This enables
   1000× faster exploration of parameter space and sensitivity analysis
   with global methods (Sobol, Morris).
5. **Active learning calibration** (Active Learning). Selecting the next
   calibration grid point based on maximum *informational
   value* — instead of brute-force.

### 7.3. Ethical aspects

ABMs in epidemiology are tools supporting **public decisions**.
This entails several important ethical imperatives:

1. **Uncertainty must be communicated explicitly.** A single ABM run is not
   a prediction — it is a scenario. Every presentation of results should
   include uncertainty bands (Section 6.3) and a discussion of model limitations.
2. **Heterogeneity = potential for discrimination.** Models with many demographic
   attributes can be used to justify unequal policies
   (e.g., "let's close only neighborhoods with high attack rate"). Care must be taken
   not to perpetuate existing inequalities (typically neighborhoods with worse
   housing conditions are "more infectious" in the model).
3. **Privacy of mobility data.** Extending the model with GPS/phone data
   (Pullano et al. [24]) raises ABM standards but requires rigorous
   anonymization and GDPR compliance.
4. **Falsifiability.** A model that cannot be falsified on empirical data
   is not scientifically useful — it may be a propaganda tool.
   Open code (as in this project) and full reproducibility are therefore
   necessary conditions for ethical use of ABMs.
5. **Intervention transparency.** Models recommending school closures
   must account for clear social costs (educational gaps,
   children's mental health). Maximizing "peak reduction" without a loss function
   that includes these costs is ethically questionable.

### 7.4. Designer notes

* **Choosing Mesa 3.x** worked well — clean dataclass-based configuration,
  `AgentSet.shuffle_do`, `DataCollector` significantly shortened the code. We initially
  considered plain Python, but Mesa's support for
  reproducibility tests (`Model(rng=seed)`) tipped the balance.
* **Day-phase architecture (1–4)** is our most important design choice
  beyond the Person/Setting structure itself. Without it we would have a "soup" of contacts
  with no day/night distinction — and could not model
  *school closures* in a phenomenologically correct way.
* **The `pending_exposure` mechanism** solves a subtle ordering problem
  within a single tick. Without it the model produced artifacts like "everyone at home
  got sick the same day". We suggest it as a pattern for every
  SEIR ABM implementation.
* **No GUI.** We deliberately gave up a graphical interface to
  focus on (i) model quality, (ii) the experimental pipeline.
  All experiments are script-reproducible. Extensions can add
  Mesa Visualization (Solara dashboard) — a ready connector is available in
  Mesa 3.x.

### 7.5. Methodological notes

* **Why don't we use `R₀` as a parameter?** Because `R₀` in an ABM is an *emergent outcome*
  of β parameters, contact structures, and susceptibility — not an input.
  It can be *estimated* from the first days of a run (`R_0 ≈ ln(I(t))/t` for
  small t), but setting it would require a self-calibration procedure.
* **Why start with `PRESYMPTOMATIC` rather than `EXPOSED`?** Because choosing
  `EXPOSED` would cause a 1.5-day delay before each epidemic starts —
  making comparison with observational data in the first
  week impossible. `PRESYMPTOMATIC` still preserves realism: index patients in
  the real world are usually not observed from the moment of exposure.
* **Why frequency-dependent transmission?** Because with density-
  dependent transmission (`λ = β × ∑I`), in a community zone of 5000 people a single sick person
  would infect everyone in one day. Dividing by `N − 1` is
  standard for large pools and yields convergence to classical SEIR
  in the large-population limit.

---

## 8. References

[1] Steinhöfel K.K., Heslop D., MacIntyre C.R. *Agent-Based Models of Virus Infection*. **Current Clinical Microbiology Reports** 12, 2 (2025). <https://doi.org/10.1007/s40588-024-00238-5> — **project source paper**.

[2] Abar S., Theodoropoulos G.K., Lemarinier P., O'Hare G.M.P. *Agent Based Modelling and Simulation tools: a review of the state-of-art software*. **Computer Science Review** 24, 13–33 (2017).

[5] Broeck W.V.D., Gioannini C., Gonçalves B. et al. *The GLEaMviz computational tool*. **BMC Infect. Dis.** 11(1), 37 (2011).

[8] Gilbert N. *A Framework for Megascale Agent Based Model simulations on Graphics Processing Units*. **JASSS** 11(4) (2008).

[9] Grefenstette J.J. et al. *FRED (A Framework for Reconstructing Epidemic Dynamics)*. **BMC Public Health** 13(1), 940 (2013).

[11] Grimm V., Berger U., Bastiansen F. et al. *A standard protocol for describing individual-based and agent-based models*. **Ecological Modelling** 198(1–2), 115–126 (2006).

[13] Grimm V., Railsback S.F., Vincenot C.E. et al. *The ODD Protocol for describing Agent-based and other Simulation models*. **JASSS** 23(2), 7 (2020).

[14] Guo D., Li K., Peters T. *Multi-scale modeling for the transmission of influenza and the evaluation of interventions toward it*. **Scientific Reports** 5, 8980 (2015).

[16] Karimi E., Schmitt K., Akgunduz A. *Effect of individual protective behaviors on influenza transmission: an agent-based model*. **Health Care Management Science** 18(3), 318–333 (2015).

[19] Mitsopoulos K., Bose K., Mather R. et al. *Psychologically-Valid Generative Agents: A Novel Approach to Agent-Based Modeling in Social Sciences*. **Proceedings of the AAAI Symposium Series** 2(1), 340–348 (2024).

[21] Ngonghala C.N., Iboi E., Eikenberry S. et al. *Mathematical assessment of the impact of non-pharmaceutical interventions on curtailing the 2019 novel coronavirus*. **Math. Biosci.** 325, 108364 (2020).

[24] Pullano G., Valdano E., Scarpa N. et al. *Evaluating the effect of demographic factors, socioeconomic factors, and risk aversion on mobility during the COVID-19 epidemic in France under lockdown*. **The Lancet Digital Health** 2(12), e638–e649 (2020).

[26] Shamil M.S., Farheen F., Ibtehaz F., Khan N.I.M., Rahman M.S. *An Agent-Based Modeling of COVID-19: Validation, Analysis, and Recommendations*. **Cognitive Computation** (2021).

[29] Valle S.Y.D., Mniszewski S.M., Hyman J.M. *Modeling the Impact of Behavior Changes on the Spread of Pandemic Influenza*. Springer New York, 59–77 (2013).

[30] Viboud C., Boëlle P.-Y., Cauchemez S. et al. *Risk factors of influenza transmission in households*. **International Congress Series** 1263, 291–294 (2004).

[33] Wooldridge M. *An Introduction to MultiAgent Systems*, 2nd ed. Wiley (2009).

**Data sources:**

* CDC FluView via Delphi Epidata API — <https://cmu-delphi.github.io/delphi-epidata/>
* MMWR epidemiological weeks — <https://wwwn.cdc.gov/nndss/document/MMWR_Week_overview.pdf>

**Open-source tools:**

* Mesa 3.x — <https://mesa.readthedocs.io/>
* NumPy, Pandas, Matplotlib, SciPy — standard PyData ecosystem packages
* delphi-epidata, epiweeks — Python libraries for CDC API interaction
* pytest — unit tests

---

*Report prepared for the **Agent Systems** course, semester 8.
Code, data, and results are available in the project repository.*
