# Mathematical models

`episim-core` implements five deterministic compartmental models. This page
gives their equations, the units and valid ranges of every quantity, the
assumptions behind them, and the exact definition of each reported metric.

## Units

| Quantity | Unit |
|---|---|
| Time, duration, timestep | days |
| `beta_per_day`, `sigma_per_day`, `gamma_per_day`, `omega_per_day` | per day |
| Compartments, peak infectious, cumulative infections | individuals |
| `R0`, cumulative incidence fraction, relative drift | dimensionless |

Compartment values are `f64` and may be fractional. A deterministic model
tracks expected counts, not whole individuals.

## Shared assumptions

1. The population has a constant size: there is no migration, and births
   equal deaths at the rate `mu_per_day`, which is 0 by default (see
   [Births and deaths](#births-and-deaths)).
2. Individuals mix homogeneously.
3. Parameters are constant over the simulation, except that a transmission
   schedule can change the transmission rate on given days (see
   "Time-varying transmission").
4. In SIR and SEIR, recovered individuals are permanently immune. In SIRS
   and SEIRS their immunity wanes, and in SIS recovery gives no immunity.
5. Only the infected compartment transmits infection.
6. The dynamics are deterministic.

### Frequency-dependent transmission

New infections occur at the rate

```text
infection flow = beta * (S / N) * I
```

`N` is the sum of the initial compartments. It is computed once and held
fixed for the whole run; it is not recomputed from the evolving state. The
code evaluates `S / N` first, which avoids multiplying two large population
values together.

### Cumulative infections

Every model also integrates the number of new infections since day zero,

```text
dC/dt = beta * S * I / N,    C(0) = 0
```

`C` is not a compartment: nobody moves into or out of it, and it is not part
of `N`. Each observation reports it as `cumulative_infections`. In SIR and
SEIR everyone who leaves `S` is infected, so `C(t) = S(0) - S(t)` exactly. In
SIS, SIRS and SEIRS people can be infected again; `C` counts each infection, so it
can exceed `N`.

## SIR

Compartments: susceptible `S`, infected (infectious) `I`, recovered `R`.

```text
dS/dt = -beta * S * I / N
dI/dt =  beta * S * I / N - gamma * I
dR/dt =  gamma * I
```

| Parameter | Meaning | Valid range |
|---|---|---|
| `beta_per_day` | transmission rate | finite, `>= 0` |
| `gamma_per_day` | recovery rate | finite, `> 0` |

## SEIR

Compartments: susceptible `S`, exposed `E`, infected (infectious) `I`,
recovered `R`. Exposed individuals are infected but not yet infectious. `E`
models a latent period; it should not be read as the clinical incubation
period.

```text
dS/dt = -beta * S * I / N
dE/dt =  beta * S * I / N - sigma * E
dI/dt =  sigma * E - gamma * I
dR/dt =  gamma * I
```

| Parameter | Meaning | Valid range |
|---|---|---|
| `beta_per_day` | transmission rate | finite, `>= 0` |
| `sigma_per_day` | rate of progression from exposed to infectious | finite, `> 0` |
| `gamma_per_day` | recovery rate | finite, `> 0` |

## SIS

Compartments: susceptible `S` and infected (infectious) `I`. Recovered
individuals return to `S` at once, so nobody is ever immune and people can
be infected again and again.

```text
dS/dt = -beta * S * I / N + gamma * I
dI/dt =  beta * S * I / N - gamma * I
```

| Parameter | Meaning | Valid range |
|---|---|---|
| `beta_per_day` | transmission rate | finite, `>= 0` |
| `gamma_per_day` | recovery rate, back to susceptible | finite, `> 0` |

With `S = N - I` this is the logistic equation. With `r = beta - gamma`,
`I* = N (1 - 1/R0)` and `A = I* / I(0) - 1`, its solution is

```text
I(t) = I* / (1 + A * exp(-r t))
```

`I` moves monotonically towards `I*` and never crosses it. When `R0 > 1` the
infection becomes endemic at `I*`; when `R0 <= 1` it dies out. The formula
holds in both cases, with `I* < 0` when `R0 < 1`.

## SIRS

SIR with waning immunity: recovered individuals become susceptible again at
rate `omega`, after an average of `1 / omega` days. The compartments are
those of SIR, and the model uses `SirState`.

```text
dS/dt = -beta * S * I / N + omega * R
dI/dt =  beta * S * I / N - gamma * I
dR/dt =  gamma * I - omega * R
```

| Parameter | Meaning | Valid range |
|---|---|---|
| `beta_per_day` | transmission rate | finite, `>= 0` |
| `gamma_per_day` | recovery rate | finite, `> 0` |
| `omega_per_day` | rate at which immunity wanes | finite, `>= 0` |

With `omega = 0` it is SIR exactly. With `omega > 0` and `R0 > 1` the
infected rise and fall in damped waves and settle at the endemic
equilibrium

```text
S* = N / R0
I* = N * (1 - 1/R0) * omega / (omega + gamma)
R* = N - S* - I*
```

There is no closed form for the path to it. When `R0 <= 1` the infection
dies out.

## SEIRS

SEIR with waning immunity, in the same way as SIRS. The model uses
`SeirState`.

```text
dS/dt = -beta * S * I / N + omega * R
dE/dt =  beta * S * I / N - sigma * E
dI/dt =  sigma * E - gamma * I
dR/dt =  gamma * I - omega * R
```

The parameters are those of SEIR plus `omega_per_day`, finite and `>= 0`.
With `omega = 0` it is SEIR exactly. With `omega > 0` and `R0 > 1` it settles
at

```text
S* = N / R0
I* = N * (1 - 1/R0) / (1 + gamma/sigma + gamma/omega)
E* = (gamma / sigma) * I*
R* = (gamma / omega) * I*
```

## Time-varying transmission

A `TransmissionSchedule` replaces `beta` in every model's equations with

```text
beta(t) = beta * m(t)
```

where `m(t)` is piecewise constant: 1 until the first change, then the
multiplier of the latest change on or before `t`. A multiplier below 1
models fewer contacts, for example a lockdown; above 1, more. The schedule is
attached with `SimulationSettings::with_transmission_schedule`, and every
change day must be a whole number of steps, so each step sees one value of
`beta`.

The metrics follow these rules under a schedule:

| Metric | Under a schedule |
|---|---|
| `basic_reproduction_number`, `herd_immunity_threshold` | The values for `beta`, without the schedule. |
| `final_size_fraction` | `None` once any multiplier differs from 1. The final size equation assumes a constant `beta`; under a lockdown from day 20 to 50 at 40% contacts it would report 0.931 where the run reaches 0.817. |
| `endemic_prevalence` | Computed with `R0 * m`, where `m` is the multiplier in force at the end of the run: that is the equilibrium the run settles to. |
| peak, cumulative infections, incidence | Read from the trajectory as before. |

The effective reproduction number under a schedule is
`m(t) * R0 * S / N`. Multiply the value of `effective_reproduction_number`
by `TransmissionSchedule::multiplier_at(t)`.

## Seasonal forcing

A `SeasonalForcing` multiplies `beta` by a smooth seasonal factor:

```text
beta(t) = beta * m(t) * f(t),    f(t) = 1 + a * cos(2 pi (t - p) / P)
```

with the amplitude `a` in `[0, 1]`, the period `P` in days and the peak day
`p`. `m(t)` is the transmission schedule's multiplier, 1 without one: the
two multiply. Transmission is highest on day `p` and every `P` days after
it, at `(1 + a)` times `beta`, and lowest half a period later, at `(1 - a)`
times; with `a = 1` it reaches 0 once a period. `f` averages 1 over a
period, so `beta` is the time-averaged rate. With `a = 0` the run is
exactly the unforced one, bit for bit.

Seasonal forcing needs the adaptive solver
(`SimulationSettings::with_seasonal_forcing` rejects fixed-step settings
with `SeasonalForcingNeedsAdaptiveStep`); see
[Numerical methods](numerical_methods.md#seasonal-forcing).

The metrics follow these rules under forcing with `a > 0`:

| Metric | Under seasonal forcing |
|---|---|
| `basic_reproduction_number` | The value for `beta`, the time average of the forced rate. |
| `herd_immunity_threshold` | `1 - 1/R0` from that average. It is not a guarantee of control throughout the seasonal cycle: near the peak of the season the reproduction number is up to `1 + a` times higher. |
| `final_size_fraction` | `None`. The final size equation assumes a constant `beta`. |
| `endemic_prevalence` | `None`. A forced model has no equilibrium: the infected keep oscillating. In the design study, a SIRS model whose unforced prevalence is 0.0727 ranged from 0.0003 to 0.354 at `a = 0.9`, with a mean of 0.061. |
| peak, cumulative infections, incidence | Read from the trajectory as before. |

The effective reproduction number on day `t` under forcing is
`f(t) * m(t) * R0 * S / N`: multiply `effective_reproduction_number` by
`SeasonalForcing::multiplier_at(t)` (and by the schedule's multiplier).

## Vaccination

A `VaccinationSchedule` adds a flow from the susceptible to the recovered
compartment in SIR, SEIR, SIRS and SEIRS:

```text
dS/dt = ... - nu(t) * S
dR/dt = ... + nu(t) * S
```

where `nu(t)` is piecewise constant: 0 until the first change, then the
rate of the latest change on or before `t`, per day. It is a per-capita
rate: `nu = 0.01` vaccinates 1% of the remaining susceptibles a day, so the
number of doses falls as `S` does and `S` never goes negative. Vaccinated
people join the recovered compartment, so in SIRS and SEIRS their immunity
wanes at `omega` like natural immunity. Vaccination is not an infection
and does not add to the cumulative infections `C`. SIS has no immune
compartment; a vaccination schedule that vaccinates during the run returns
`VaccinationWithoutImmunity`. The schedule is attached with
`SimulationSettings::with_vaccination_schedule`, and every change day must
be a whole number of steps; unlike a transmission schedule it may start on
day 0.

Runs that vaccinate also count the vaccinations given,
`dW/dt = nu(t) * S`, integrated with the compartments: every `Observation`
has `cumulative_vaccinations`, `W(t)`, and the metrics report the total by
the end. `W` counts administrations, doses given; here every dose moves one
susceptible person, but a model in which people could be vaccinated twice
would count both doses. Without vaccination `W` is 0.

**Doses per day.** A `DoseSchedule` replaces the per-capita flow `nu S`
with a constant number of doses `d(t)` a day:

```text
dS/dt = ... - d(t)        dR/dt (or dV/dt) = ... + d(t)        dW/dt = d(t)
```

The doses go to susceptibles only: the optimistic allocation, in which no
dose is wasted on people who are already immune. A constant flow would
take `S` below 0, so the campaign stops exactly when the susceptibles run
out (the day is reported as `first_vaccination_depletion_day`, and the
number of such stops as `vaccination_depletions`). **Restart rule**: a
campaign that has stopped stays stopped until the next change of the dose
schedule, even if births or waning immunity bring new susceptibles; at that
change the new number of doses applies again. A run takes a dose schedule
or a vaccination schedule, not both, and under a dose schedule it reports
no `final_size_fraction` and no `endemic_prevalence`.

The metrics follow these rules under vaccination:

| Metric | Under vaccination |
|---|---|
| `basic_reproduction_number`, `herd_immunity_threshold` | Unchanged: properties of the infection, not of the intervention. |
| `final_size_fraction` | `None` once any rate in force during the run is above 0. The final size equation assumes infection is the only way out of S. |
| `endemic_prevalence` | Computed with the rate `nu` in force at the end of the run (and `R0` scaled by the transmission multiplier, as above). With `s = 1 / R0`, the equilibrium `S* = N s` and the balance `omega R* = gamma I* + nu S*` give `I*/N = ((1 - s) omega - nu s) / (omega + gamma)` for SIRS and `I*/N = (1 - s - (nu/omega) s) / (1 + gamma/sigma + gamma/omega)` for SEIRS. When that is not positive, vaccination and waning keep the infection below replacement and the prevalence is 0. |
| peak, cumulative infections, incidence | Read from the trajectory as before; vaccination lowers them. |

## Vaccine models

SIRV, SEIRV, SIRSV and SEIRSV add a vaccinated compartment `V` to SIR,
SEIR, SIRS and SEIRS. A `VaccinationSchedule` moves susceptibles to `V`
instead of `R`. The vaccine is **leaky**: its efficacy `e` is the reduction
in susceptibility, so a vaccinated person is infected at `a = 1 - e` times
the rate of a susceptible one. Vaccine protection wanes back to
susceptible at `omega_v`. With births and deaths, `V` loses `mu V` like
every other compartment. For SIRSV (SIRV is `omega = 0`):

```text
dS/dt = mu (N - S) + omega R + omega_v V - beta S I / N - nu S
dV/dt = nu S - a beta V I / N - (omega_v + mu) V
dI/dt = beta (S + a V) I / N - (gamma + mu) I
dR/dt = gamma I - (omega + mu) R
```

In SEIRV and SEIRSV the infections `beta (S + a V) I / N` enter `E`, which
leaves at `sigma + mu`. The cumulative infections count infections of
vaccinated people too; the cumulative vaccinations count `nu S`.

With `e = 1` and no vaccine waning, `V` is the vaccinated part of `R`, and
the model is the existing one with vaccination (SIRSV and SEIRSV need
`omega_v = omega` for that). With `e = 0` vaccination changes nothing but
the labels: `S + V` follows an unvaccinated run's `S`.

`R0` is that of a population without vaccine, as in SIR and SEIR. The
effective reproduction number of a state is `R0 (S + a V) / N`.

**Endemic prevalence** (SIRSV and SEIRSV, and SIRV and SEIRV with
`mu > 0`), under the vaccination rate `nu` in force at the end of the run.
With fractions `s, v, x, r` (and `e` for the exposed), `L = omega_v + mu`
and `k = 1 + gamma / (omega + mu)`, plus `(gamma + mu) / sigma` with an
exposed compartment:

- from `dI = 0`: `s + a v = 1 / R0`;
- from `dV = 0`: `v = nu s / (L + a beta x)`;
- from `dR = 0`: `r = gamma x / (omega + mu)`, and with `E`,
  `e = (gamma + mu) x / sigma`.

Putting these into `s + e + x + r + v = 1` gives a quadratic in `x = I*/N`:

```text
R0 k a beta x^2 + [a beta + R0 k (L + a nu) - R0 a beta] x + (L + nu - R0 (L + a nu)) = 0
```

The infection can invade exactly when the constant term is negative; then
`x` is the one positive root. Otherwise the prevalence is 0, and it is 0
when nobody is infected (or exposed) at the start. `beta` and `R0` are
scaled by the transmission multiplier in force at the end of the run.

| Metric | Vaccine models |
|---|---|
| `basic_reproduction_number`, `herd_immunity_threshold` | As in SIR and SEIR, for a population without vaccine. A vaccinated person counts as `e` of an immune one towards the threshold. |
| `final_size_fraction` | As SIR and SEIR compute it when the vaccine plays no part (nobody vaccinated at the start, no vaccination, no waning, no births); otherwise `None`. |
| `endemic_prevalence` | The root above, for SIRSV and SEIRSV, and for SIRV and SEIRV with `mu > 0`; `None` otherwise. |

**Vaccination at birth.** With births and deaths, a fraction `p`
(`birth_vaccination_coverage`, 0 for none) of births enters `V` instead of
`S`:

```text
dS/dt = (1 - p) mu N - mu S + ...
dV/dt = p mu N + nu S - ...
```

The doses at birth count as vaccinations: `dW/dt = nu S + p mu N`. With
`p > 0`, `dV = 0` gives `v = (p mu + nu s) / D` with `D = L + a beta x`,
and `s + a v = 1/R0` gives `s = (1/R0 - a p mu / D) / (1 + a nu / D)`. The
endemic prevalence `x` then solves `s + v + k x = 1`, which the library
solves by bisection; with `p = 0` it is the quadratic above.

**Vaccinated reproduction number.** `vaccinated_reproduction_number` is
the reproduction number in a population at its disease-free balance, under
the vaccination in force at the end of the run. There `s + v = 1` and
`dV = 0` give

```text
v* = (p mu + nu) / (omega_v + mu + nu)
R_v = R0 (1 - e v*)
```

(when `omega_v + mu + nu = 0`, nothing moves people into or out of `V`, and
`v*` is its initial share). The infection can invade when `R_v > 1`.
Without vaccine waning and without a campaign, `v* = p` and
`R_v = R0 (1 - e p)`, so vaccination at birth eliminates the infection when
`p e > 1 - 1/R0`, the textbook threshold. **That threshold holds only
without vaccine waning.** With waning, `v* < p`, and coverage times
efficacy overstates protection: at `R0 = 5`, `e = 0.9` and `p = 0.95`,
protection lasting a year on average keeps `R_v` close to `R0`, far from
the `0.72` the simple threshold suggests. Use `vaccinated_reproduction_number`.

**All-or-nothing efficacy.** In the existing models a vaccination rate
`nu * e` gives all-or-nothing efficacy `e` (a fraction `e` of the
vaccinated become fully immune) **only if** the people the vaccine did not
protect stay susceptible and eligible to be vaccinated again: the rate then
keeps reaching them. If they cannot be vaccinated again, that recipe
overstates protection; use the vaccine models, whose efficacy is leaky.

## Births and deaths

SIR, SEIR, SIRS and SEIRS take a per-capita rate `mu_per_day` for both
births and deaths; 0, the value for a closed population, turns it off.
Births enter the susceptible compartment and every compartment loses `mu`
times its size:

```text
dS/dt = ... + mu * (N - S)
dX/dt = ... - mu * X        for every other compartment X
```

The population stays `N`, so the conservation check is unchanged. A birth is
not an infection and does not add to the cumulative infections `C`.

Deaths shorten the time a person spends exposed or infected, so `R0` and
everything derived from it (the herd-immunity threshold, the effective
reproduction number) change:

| Model | `R0` |
|---|---|
| SIR, SIRS | `beta / (gamma + mu)` |
| SEIR, SEIRS | `beta * sigma / ((sigma + mu) * (gamma + mu))` |

New susceptibles keep arriving, so with `R0 > 1` the infection does not
burn out. `final_size_fraction` is `None` when `mu > 0`, and
`endemic_prevalence` is reported for SIR and SEIR too. With `s = 1 / R0`,
`L = omega + mu` (`L = mu` in SIR and SEIR) and `nu` the vaccination rate in
force at the end of the run:

| Model | Endemic `I*/N` |
|---|---|
| SIR, SIRS | `((1 - s) L - nu s) / (L + gamma)` |
| SEIR, SEIRS | `(1 - s - (nu / L) s) / (1 + (gamma + mu) / sigma + gamma / L)` |

They follow from `S* = N s`, `sigma E* = (gamma + mu) I*` and the recovered
balance `L R* = gamma I* + nu S*`. When the value is not positive the
infection dies out and the prevalence is 0. With `mu = 0` these are the
formulas of the sections above, and every result is the same as without the
parameter.

SIS has no `mu_per_day`. A death of an infected person replaced by a
susceptible birth is a recovery, so SIS with births and deaths is SIS with
`gamma + mu` in place of `gamma`.

Births and deaths share one rate. A growing or shrinking population and
deaths caused by the disease are not modelled.

## Group structure

Grouped SIR and SEIR split the population into groups (age bands, risk
groups) of fixed sizes `N_i` that mix through a contact matrix `C`. The
force of infection on group `i` is

```text
lambda_i = beta * sum_j C[i][j] * I_j / N_j
dS_i/dt = -lambda_i S_i - nu S_i
dI_i/dt =  lambda_i S_i - gamma I_i
dR_i/dt =  gamma I_i + nu S_i
```

(SEIR puts `E_i` between, left at `sigma`). Each group keeps its
population. A transmission schedule and seasonal forcing multiply `beta`;
a vaccination schedule vaccinates the same fraction `nu` of every group.

**What `C` means.** `C[i][j]` is the rate at which a person in group `i`
meets people in group `j`, relative to the scale `beta` sets: **row `i` is
the person at risk**. With `C` in contacts per day, `beta` is the
transmission probability per contact; with one group and `C = [[1]]` the
model is the scalar one. The library uses `C` as given: it does not
normalise it, and does not require it to be reciprocal
(`C[i][j] N_i == C[j][i] N_j`). Survey matrices often put the participant
on the column; transpose those. Orientation matters even when `R0` does
not show it: with 2,000 children and 8,000 adults and
`C = [[2, 0.5], [0.125, 1]]` (`examples/age_groups.rs`), `R0` is 4.12 for
the matrix and for its transpose, but the adults' peak is 1,946 on day 33
as given and 2,826 on day 25 transposed.

**`R0`.** The next-generation matrix `beta C[i][j] N_i / (N_j gamma)` is
similar to `beta C / gamma`, so `R0 = beta rho(C) / gamma`, where `rho` is
the spectral radius (largest eigenvalue), and the group sizes drop out.
Choose `beta = R0 gamma / rho(C)` for a target `R0`. `rho(C)` is computed
by power iteration with certified bounds; when it does not converge the
run returns `ReproductionNumberNotConverged` with the bounds of `R0`.

**Final size.** Without schedules, the newly infected fraction of each
group, `z_i`, solves
`z_i = s0_i (1 - exp(-(beta / gamma) sum_j C[i][j] (z_j + i0_j)))`, with
`s0_i` and `i0_i` the initial susceptible and infected (plus exposed)
fractions. A group that no seeded group can reach along non-zero entries
gets exactly 0: the equation has a positive root there too, an outbreak
that infection cannot start. The total is `sum_i N_i z_i / N`.

| Metric | Grouped models |
|---|---|
| `metrics.basic_reproduction_number` | `beta rho(C) / gamma` |
| `metrics.herd_immunity_threshold` | `1 - 1/R0` |
| peak, cumulative infections, incidence | of the summed infected |
| `metrics.final_size_fraction` and each group's | as above; `None` under a schedule that varies transmission or vaccinates, or under seasonal forcing |
| `metrics.endemic_prevalence` | `None` |

## Initial state

Every compartment must be finite and non-negative. Their sum `N` must be
finite and strictly positive. The sum is checked separately because finite
compartments can still add up to infinity.

## Population conservation

In every model the derivatives of the compartments sum to zero, so `N(t) = N(0)` for the exact
solution. The library checks this after every integration step; see
[numerical methods](numerical_methods.md).

## Metrics

All metrics are model-derived quantities. None is an estimate from observed
case data.

| Metric | Definition |
|---|---|
| `basic_reproduction_number` | `R0 = beta / gamma`, for every model; with births and deaths see [Births and deaths](#births-and-deaths). The theoretical number of secondary infections from one case in a fully susceptible population. |
| `herd_immunity_threshold` | `1 - 1/R0`, or 0 when `R0 <= 1`: the fraction of the population that must be immune for the infected to decline. An `Option`, `Some` for SIR, SEIR, SIRS and SEIRS. |
| `peak_infectious` | The largest `I` among the recorded observations. |
| `peak_infectious_time_days` | The time of the earliest recorded observation within `64 * f64::EPSILON * max(N0, 1)` individuals of that peak. If `I` never rises above its initial value by more than that, this is day zero. The tolerance matters only where `I` levels off at its peak; there roundoff alone would decide which observation is largest. |
| `cumulative_infections_since_start` | `C(T)`, where `T` is the final simulation time; in SIR and SEIR this is `S(0) - S(T)`. Infections already present at day zero are not counted. |
| `cumulative_incidence_fraction` | `C(T) / N(0)`: new infections per head of the initial population. In SIR and SEIR it is also the fraction of people newly infected. In SIS, SIRS and SEIRS it counts reinfections and can exceed 1. |
| `final_size_fraction` | `(S(0) - S(inf)) / N(0)`: the fraction newly infected by the time the epidemic is over, from the final size equation below. An `Option`, `Some` for SIR and SEIR. |
| `endemic_prevalence` | `I* / N`, or 0 when `R0 <= 1` or when nobody is infected (in SEIRS, exposed or infected) at the start: the fraction infected once the model settles at its endemic equilibrium. It is `1 - 1/R0` for SIS and `(1 - 1/R0) * omega / (omega + gamma)` for SIRS, and `(1 - 1/R0) / (1 + gamma/sigma + gamma/omega)` for SEIRS. It follows from the parameters and from whether the run starts with any infection, not from the simulated duration. An `Option`, `Some` for SIS, SIRS and SEIRS. |

The cumulative metrics refer to the final time `T` only. For any earlier
time `t`, read `cumulative_infections` from the observation at `t`. As `T` grows,
`cumulative_incidence_fraction` approaches `final_size_fraction`; comparing
the two shows whether the simulated period covers the whole epidemic.

SIS has no final size and no herd-immunity threshold, because nobody becomes
immune; both are `None`. Its long-run quantity is `endemic_prevalence`. In
SIS, `1 - 1/R0` is the endemic prevalence: at the equilibrium a fraction
`1/R0` is susceptible and the rest are infected. The infected rise towards
`I*` and level off there, so `peak_infectious_time_days` is the time they
come within roundoff of it.

SIRS and SEIRS have no final size either, so `final_size_fraction` is
`None`, also when `omega = 0`; use `simulate_sir` or `simulate_seir` for that
case. Its herd-immunity threshold
keeps the formula `1 - 1/R0`: it is the fraction of the population that must
be non-susceptible at a given time for infections to decline at that time.
With waning immunity that state is not maintained without continued
infection or vaccination. At the endemic equilibrium the non-susceptible
fraction is exactly `1 - 1/R0`. The peak time is that of the first wave,
which in every measured run was also the highest.

## Effective reproduction number

```text
effective R = R0 * S / N
```

`SirParameters::effective_reproduction_number`,
`SeirParameters::effective_reproduction_number`,
`SisParameters::effective_reproduction_number`,
`SirsParameters::effective_reproduction_number` and
`SeirsParameters::effective_reproduction_number` compute it for any state,
with `N` taken as the total of that state. It is the average number of
people one infected person infects while a fraction `S / N` of the
population is still susceptible. It sets the direction of the epidemic
exactly:

```text
SIR, SIS, SIRS:  dI/dt       = gamma * I * (effective R - 1)
SEIR, SEIRS:     d(E + I)/dt = gamma * I * (effective R - 1)
```

In SIS, SIRS and SEIRS the susceptibles grow again as people recover or lose
their immunity, so effective R does not keep falling. In SIRS and SEIRS it
can rise back above 1, which starts the next wave; in both it tends to 1 as the infection
settles at `I*`.

So in SIR the infected peak exactly when effective R falls to 1, which is
when the susceptible fraction falls to `1 / R0`. The herd-immunity threshold
`1 - 1/R0` is the same condition seen from the immune side.

This is a model-derived quantity. It is not the effective reproduction
number `Rt` that public-health agencies estimate from case data, which
depends on reporting, testing, and statistical assumptions this library does
not model.

## Final size

Dividing `dS/dt = -beta * S * I / N` by `dR/dt = gamma * I` gives
`dS/dR = -R0 * S / N`, in SIR and SEIR. Every exact solution therefore
satisfies

```text
S(t) = S(0) * exp(-R0 * (R(t) - R(0)) / N)
```

at all times. When the epidemic is over, the exposed and infected are gone,
so `R(inf) = N - S(inf)`, and the susceptibles left over solve the final size
equation

```text
S(inf) = S(0) * exp(-R0 * (S(0) + seed - S(inf)) / N)
```

where `seed` is the number infected (plus, for SEIR, exposed) at the start.
With a positive seed the equation has exactly one solution between 0 and
`S(0)`; the library finds it by bisection. With no seed, no transmission, or
no susceptibles, the final size is 0.

For a vanishing seed in a fully susceptible population this is the textbook
relation `z = 1 - exp(-R0 * z)` for the fraction infected `z`: about 80%
when `R0 = 2`, and about 94% when `R0 = 3`.

## Closed-form reference cases

With `beta = 0` there is no transmission and both systems are linear. These
solutions are used as independent references in the test suite.

SIR:

```text
S(t) = S0
I(t) = I0 * exp(-gamma * t)
R(t) = R0 + I0 * (1 - exp(-gamma * t))
```

SEIR, for `gamma != sigma`:

```text
S(t) = S0
E(t) = E0 * exp(-sigma * t)
I(t) = I0 * exp(-gamma * t)
       + sigma * E0 / (gamma - sigma) * (exp(-sigma * t) - exp(-gamma * t))
```

Here `R0` in the SIR solution is the initial recovered count, not the
reproduction number.
