# Numerical methods

`episim-core` has one integrator: the classical fourth-order Runge-Kutta
method (RK4) with a fixed timestep. This page describes the scheme, how
simulation time is handled, the checks applied to every step, and the
limits of the approach.

## The RK4 step

For `dy/dt = f(y)` and a step of size `h`:

```text
k1 = f(y)
k2 = f(y + h/2 * k1)
k3 = f(y + h/2 * k2)
k4 = f(y + h   * k3)

y_next = y + h/6 * (k1 + 2*k2 + 2*k3 + k4)
```

The step works on fixed-size arrays and allocates nothing. Each array holds
the compartments followed by the cumulative infection count `C` (four
values for SIR, five for SEIR), so `C` is integrated with the same step and
the same RK4 stages as the compartments. Each stage input, each slope `k1` to `k4`, and
`y_next` is checked for NaN and infinity. A failure is reported as
`NonFiniteIntermediate { stage }`, where `stage` is `"k1"`, `"k2"`, `"k3"`,
`"k4"`, or `"final"`.

The global error of RK4 is `O(h^4)` for smooth problems: halving the step
should divide the error by about 16 until floating-point roundoff takes
over.

## Time handling

The number of steps is `duration / step` rounded up, and the run uses the
requested step for all of them except possibly the last, which is shortened
to `duration - time` so the simulation never runs past the requested
duration.

Observation times are computed as `index * step`, not by adding the step
repeatedly, so rounding error does not accumulate. The final observation's
time is set to the duration itself, so `time_days == duration_days` holds
exactly.

Two floating-point details are handled explicitly:

- **Step count rounding.** A duration that is a whole number of steps often
  divides to just above that number: `2.7 / 0.3` evaluates to
  `9.000000000000002`. Rounding that up would add a tenth step of
  rounding-error length and two nearly identical final observations. The
  quotient is therefore reduced by four ulps before it is rounded up, so
  `2.7 / 0.3` gives 9 steps. The consequence is that a genuine final
  interval shorter than about `1e-15` times the duration does not get a
  step of its own; the last full step absorbs it.
- **Steps too small for the clock.** If `duration + step == duration` in
  `f64`, the step cannot advance simulation time near the end of the run and
  the run is rejected with `TimeStepTooSmall`. Such a configuration needs
  more than about `2^53` steps, so it is only reached when the step limit
  has been raised far above its default; otherwise `StepLimitExceeded` is
  reported first.

## Resource limits

A run may take at most `max_steps` steps: 1,000,000 by default, changeable
with `SimulationSettings::with_max_steps`. The limit is compared with the
step count described above, before any integration or allocation, and
exceeding it returns `StepLimitExceeded`.

Memory for the recorded trajectory (the initial state plus one observation
per recorded step) is reserved up front with a fallible reservation. By
default every step is recorded; `SimulationSettings::with_record_every`
records every N-th step and always the final state. If it cannot be reserved, the run returns
`AllocationFailure`.

## Checks on every accepted state

The initial state and the state after every step go through the same
checks, in this order, whether or not the step is recorded. They apply to
the compartments only. The cumulative infection count is checked for
finiteness at every RK4 stage like every other value, but it is not a
compartment, so it is neither sign-checked nor summed into `N(t)`.

1. **Finite values.** A NaN or infinite compartment is an error.
2. **Negative values.** RK4 does not guarantee non-negative compartments.
   With tolerance `64 * f64::EPSILON * max(N0, 1)`:
   - a value below `-tolerance` returns `NegativeCompartment`;
   - a value in `[-tolerance, 0)` is accepted, left unchanged in the
     trajectory, and counted in `tolerated_negative_value_count`.

   Values are never clipped to zero. Code that consumes a trajectory may
   therefore see a negative value of roundoff size.
3. **Population conservation.** With `N(t)` the sum of the compartments, a
   relative drift `|N(t) - N0| / N0` above `1e-9` returns
   `PopulationConservationViolation`. The largest absolute and relative
   drift seen are reported in the diagnostics.

## Limitations of a fixed step

- A fixed-step run has no step control and no error estimate. Accuracy
  depends entirely on the step you choose. Adaptive settings choose the
  step for you; see "Adaptive step control" below.
- RK4 is an explicit method. If the step is large compared with the fastest
  time scale (`1 / beta`, `1 / sigma`, or `1 / gamma`), the solution becomes
  inaccurate and, past a limit, unstable.
- **Steps that are too large are rejected up front.** For a compartment
  that should decay at rate `r`, RK4 multiplies it each step by
  `1 - z + z^2/2 - z^3/6 + z^4/24` with `z = r * step`. That factor is 1/3 at
  `z = 2`, rises steeply after it, and exceeds 1 once `z` is above about
  2.785. Past that point the compartment grows when it should shrink, while
  staying positive and conserving the population, so the per-step checks
  cannot see it: with `beta = 0`, `gamma = 3`, and a step of one day the
  infected compartment would grow by 37.5% per step.

  A run is therefore rejected with `TimeStepTooLarge { max_step_days }`
  before integration if the model's fastest decay rate times the step
  exceeds 2. `max_step_days` is the largest step accepted for the same
  parameters, `2 / fastest rate`. The fastest rate is:

  | Model | Fastest decay rate |
  |---|---|
  | SIR | `max(beta, gamma)` |
  | SEIR | `max(beta, (sigma + gamma) / 2 + sqrt(((sigma - gamma) / 2)^2 + sigma * beta))` |
  | SIS | `max(beta + gamma, 1.25 * gamma)` |
  | SIRS | `beta + gamma + omega` |
  | SEIRS | `beta + sigma + gamma + omega` |

  Susceptibles empty at up to `beta` per day. In SEIR the exposed and
  infected compartments feed each other, so together they decay faster than
  `sigma` or `gamma` alone; the second SEIR term is the fast rate of that
  pair in a fully susceptible population. With `beta = 0` it reduces to
  `max(sigma, gamma)`, and with `beta = sigma = gamma` it is twice the rate.
  In SIS, `beta + gamma` is the decay rate of a small departure from the
  state with everyone infected; no single rate is enough. The
  `1.25 * gamma` floor keeps `gamma * step` at most 1.6. Above about 1.62,
  with little transmission and many infected, the RK4 increment of the
  cumulative infections turns negative, so the count would step backwards.
  SIRS and SEIRS use the plain sum of their rates. For SIRS,
  `max(beta + gamma, omega)` is enough for stability but accepts steps
  that are badly inaccurate when `omega` is close to `beta + gamma`: one run
  found by the schedule evidence ended its first one-day step 26% of the
  population away from a fine run. For SEIRS, formulas built from the SEIR
  coupled rate let through runs in which `R` rises over a step where it
  should fall, because the error along the fast `E -> I` chain lands in `R`.
  The step compared with the limit is the step actually taken: a duration
  shorter than the timestep is integrated in one step of that duration.

  The limit of 2 was chosen from measurements, not derived. In 250,000
  random configurations per model, compared with runs at 1/64 of the step,
  no accepted run moved a compartment in the wrong direction or missed the
  final incidence by more than 0.1 (226,590 accepted SIR runs and 107,633
  accepted SEIR runs). For SIS the same draws give 108,560 accepted runs,
  none of which moved the infected away from or across their equilibrium,
  let the cumulative infections fall, or missed the fine run's incidence or
  final infected fraction by more than 0.1. With `beta + gamma` alone,
  113,098 runs are accepted and 374 are flagged. For SIRS, with `omega`
  from a second generator, the sum accepts 35,922 runs, about one
  configuration in seven at a one-day step. None moved a compartment or the
  cumulative infections against the exact flow over a step, missed any final
  value by more than 0.1 N, or failed with an error. At `beta = 0.3`,
  `gamma = 0.1`, `omega = 0.01` it still allows a step of 4.9 days. The
  earlier limit, `max(beta + gamma, omega)`, accepted 106,450 runs, of which
  1,215 more ended with `NegativeCompartment`; `max(beta, gamma, omega)`
  accepts 212,468 and flags 2,410. For SEIRS the sum accepts
  8,501 runs, about one configuration in 29 at a one-day step, with none
  flagged and none failing loudly; at `beta = 0.5`, `sigma = 0.2`,
  `gamma = 0.1`, `omega = 0.01` it still allows a step of 2.47 days. With
  `max(beta + gamma, coupled rate, omega)`, 70,532 are accepted and 563
  flagged. With a limit at the stability boundary of 2.785 such
  runs do occur, from a product of about 2.2. This is evidence, not a proof
  that every accepted run is qualitatively right. The measurement is kept
  as an ignored test; repeat it with
  `cargo test --release --test stability_evidence_tests -- --ignored --nocapture`.
  The GitHub Actions workflow "Stability evidence"
  (`.github/workflows/stability-evidence.yml`) runs it every Monday and on
  demand, with `gh workflow run "Stability evidence"`.
- **With a transmission schedule**, the limit uses the largest `beta * m`
  in force during the run, in the model's own fastest-rate formula. Each
  step sees one multiplier, so within a step the model is an ordinary
  constant-parameter model, and the largest `beta` is the one that must be
  stable. The ignored test `stability_evidence_with_schedules` repeats the
  measurement with random three-segment schedules (multipliers in `[0, 2)`)
  for all five models. It accepts 186,723 SIR, 88,632 SEIR, 89,424 SIS,
  29,479 SIRS and 7,012 SEIRS runs, none flagged. With only the `beta` in
  force at day 0, the design study (`design/016-time-varying-transmission.md`)
  flagged 97 SIR and 57 SEIR runs.
- **With a vaccination schedule**, the limit adds 1.25 times the largest
  vaccination rate `nu` in force during the run to the model's fastest rate.
  Vaccination drains susceptibles at `nu` per day whatever the number of
  infected, so near the limit one step can move most of the population, and
  RK4's decay factor at `z = 2` is 1/3 where the exact one is
  `e^-2 = 0.135`. Counting `nu` once, the ignored test
  `stability_evidence_with_vaccination` flagged one SIRS run: the rates
  summed to 1.98 per day, vaccination at 1.52 per day started on the last day
  of the run, and the final susceptibles were 0.1025 N away from a fine run.
  With `1.25 * nu`, a pure vaccination step is at most `z = 1.6`, where RK4's
  one-step error is 0.07 of the compartment; it reaches 0.1 at about
  `z = 1.73`. The test draws a two-change schedule (rates in `[0, 2)` per day,
  changes on whole days, the first possibly on day 0) on top of the same
  configurations, for every model but SIS, which rejects vaccination. SEIRS,
  whose limit sums four rates, takes 2,000,000 draws of its own. With
  `1.25 * nu` it accepts 51,022 SIR, 17,942 SEIR, 5,889 SIRS and 8,864 SEIRS
  runs, none flagged. With `nu` it flagged the one SIRS run; with `1.5 * nu`
  it flags none but accepts only 4,865 SIRS runs. Runs without vaccination
  keep the limits and counts above.
- **With births and deaths** (`mu_per_day > 0`), every compartment's outflow
  counts `mu`, and SIR and SEIR take the limits of SIRS and SEIRS, because
  their recovered then return to the susceptible pool, through death and
  birth, as they do under waning. The fastest rates are
  `beta + gamma + 2 mu` for SIR, `beta + sigma + gamma + 3 mu` for SEIR,
  `beta + gamma + omega + 2 mu` for SIRS and
  `beta + sigma + gamma + omega + 3 mu` for SEIRS. The ignored test
  `stability_evidence_with_births_and_deaths` draws `mu` on top of the same
  configurations, half the draws in `[0, 2.1)` per day and half in
  `[0, 0.01)`, for every model but SIS, which has no `mu`; SEIRS takes
  2,000,000 draws of its own. It accepts 64,815 SIR, 19,006 SEIR, 19,753 SIRS
  and 35,129 SEIRS runs, none flagged. With the closed-population formulas of
  SIR and SEIR and `mu` only added to `gamma` and `sigma`, it accepted
  166,562 SIR and 63,756 SEIR runs and flagged 939 of them. With `mu = 0`
  every model keeps the limits and counts above, so SIR's and SEIR's limits
  jump when `mu` becomes positive, as they do between SIR and SIRS with
  `omega = 0`.
- **Inaccuracy is not detected.** The limit is a stability guard, not an
  accuracy target. At the limit a run still has large errors: with
  `gamma * step = 2` the infected compartment falls to 33% per step where
  the exact value is 14%. Keep every rate times the step well below 1.
- Positivity is not enforced by the method.
- Peak metrics are taken from recorded observations, so the peak time is
  resolved only to the nearest recorded step.

A practical check is to rerun with half the step and compare.
`estimate_sir_step_error` and `estimate_seir_step_error` do exactly that.

## Transmission and vaccination schedules

A `TransmissionSchedule` changes `beta` on given days. The driver gives the
derivative one multiplier per step, the one in force at the start of the
step. It finds that multiplier by step index, not by comparing times, so
rounding in `index * step` cannot put a step in the wrong segment.

This keeps fourth-order accuracy only if every change falls on the step
grid, so `with_transmission_schedule` rejects a change day that is not a
whole number of steps (within four units in the last place) with
`ScheduleChangeOffStepGrid { day }`. Measured in the design study on SIR
(`beta = 0.3`, `gamma = 0.1`, contacts at 40% from day 20 to day 50), as
the largest error against a fine run:

| Changes | Step 1 day | 1/2 day | 1/4 day |
|---|---|---|---|
| on the step grid | 4.2e-3 | 2.8e-4 | 1.8e-5 people (falls 15x per halving) |
| a third of a day off the grid | 19 | 4.9 | 3.7 people (does not converge at fourth order) |

Reading `beta` at each RK4 stage's own time instead is about 1,000 times
worse on the grid. The last stage of the step before a change would already
see the new value.

A `VaccinationSchedule` follows the same rules: the driver gives the
derivative the vaccination rate in force at the start of each step, found by
step index, and `with_vaccination_schedule` rejects a change day off the step
grid with `ScheduleChangeOffStepGrid { day }`. Day 0 is always on the grid,
so vaccination can start with the run.

## Adaptive step control

`SimulationSettings::adaptive(duration_days, record_interval_days)` selects
a second solver, the Dormand–Prince 5(4) pair: a fifth-order Runge-Kutta
step with an embedded fourth-order one, whose difference estimates the
step's error (Hairer, Nørsett and Wanner, *Solving Ordinary Differential
Equations I*, 2nd ed., Table II.5.2 and §II.6). It needs six derivative
evaluations per step, because the last stage of a step is the first of the
next. Fixed-step RK4 stays the default.

**Tolerances and their units.** `with_tolerances(relative_tolerance,
absolute_tolerance_fraction)`: the first is a fraction of each value, the
second a fraction of the initial population `N`. The defaults are `1e-6`
and `1e-15`. A trial step is accepted when

```text
sqrt(mean_i (error_i / (absolute_fraction * N + relative * max(|before_i|, |after_i|)))^2) <= 1
```

over the compartments and the cumulative infections. The tolerances bound
this estimate for each step, not the error of the run, which accumulates:
for the reference SIR outbreak (`beta = 0.3`, `gamma = 0.1`, 10 infected in
1,000, 160 days) the defaults give an error of 5.4e-4 people, in 66 accepted
and 3 rejected steps. Tolerances looser than the defaults have not been
validated.

**Why the absolute tolerance is so small.** The absolute tolerance is the
size below which a compartment's relative error is no longer held. That is
harmless for a compartment that stays small, but not for one that regrows.
With an absolute tolerance of `1e-9 * N`, a millionth of a person in a
population of 1,000, the evidence below found runs up to 6.1e-4 N away from
a fine run, all with a transmission schedule. In the worst, ten days at 7%
of the contacts took the infected down to 3.5e-7 people, where they were
0.5% off by the end of the lockdown; transmission then doubled, and the
outbreak that regrew from them was 0.6 people off out of 70. At
`1e-12 * N` the same run was 0.11 people off, and at the default,
`1e-15 * N`, 2.8e-3. Fixed-step RK4 has no such floor: a decaying
compartment is multiplied by the same factor each step however small it is.
Raise the absolute tolerance only if no compartment that falls that low can
grow again.

**Step size.** After each trial the step is multiplied by
`0.9 * error^(-1/5)`, kept between 0.2 and 5, and not allowed to grow right
after a rejection. The first step comes from Hairer's rule (`HINIT` in
`DOPRI5`).

**The step cap.** No step is longer than `2 / fastest rate`, with the
fastest rate of "Limitations of a fixed step" above, the vaccination rate
counted 1.25 times: the largest step a fixed-step run with the same rates
would be allowed. Error control alone is not enough. Once an outbreak has
decayed, the error estimate permits ever longer steps, until the method
sits at the edge of its stability region (about 3.3 for `rate * step`).
There a compartment near zero changes sign from step to step, at the size
of the absolute tolerance, while the error estimate stays within tolerance.
The design study (`design/022-adaptive-step-control.md`, Q5) measured this
on a prototype: without a cap, 1% to 17% of random configurations per model
went wrong at these tolerances; with the cap of 2, none of 50,000 per model
did, and a cap of 3 still failed 898 SIS runs. There is therefore no
`TimeStepTooLarge` for adaptive settings, but the stability limit still
applies, as a cap.

**Schedule changes.** The solver stops exactly at every transmission and
vaccination change inside the run and evaluates the derivative again there,
so no step crosses a change and the changes may fall on any day:
`ScheduleChangeOffStepGrid` does not apply. When the time left to a stop is
between one and two steps, it is split into two halves, which avoids a
sliver of a final step without exceeding the cap.

**Recorded observations.** The trajectory holds day zero, every
`record_interval_days`, and the end; times are `index * interval`, never a
running sum. Steps do not land on those times. An observation between two
steps comes from the method's fourth-order dense output, which costs no
extra derivative evaluations.

**Checks.** Every accepted step and every interpolated observation passes
the checks of "Checks on every accepted state": finite, not below the
negative tolerance, population conserved. A rejected trial step is
discarded unchecked. A non-finite value in any stage is an error, as in
RK4, not a rejected step.

**Limits.** `max_steps` counts accepted and rejected steps together, so
`StepLimitExceeded` can be returned part-way through a run. It also limits
the number of recorded observations, and that part is checked before the
run starts. `steps_executed` in the diagnostics is the number of accepted
steps and `rejected_steps` the number of rejected ones.

**Evidence.** Three ignored tests in `tests/stability_evidence_tests.rs`
keep the evidence for this solver, as others do for the fixed-step limit.
Each draws 250,000 configurations: the rates, durations and initial states
of the fixed-step evidence, with rates up to 2.1 per day. No draw is
rejected, since there is no step to reject. Each model is run adaptively at
the default tolerances with one record a day, and with RK4 at 1/64 day
recording the same days. A run is flagged if, over a recorded day, a
compartment or the cumulative infections move against the exact flow from
the same state, or if any recorded value is more than 0.1 N from the fine
run. Every recorded value is compared, and the recorded values of an
adaptive run are interpolated, so this checks the dense output too. A run
that returns an error fails the test: the state checks are enforced, on
accepted steps and on interpolated observations.

- `adaptive_evidence`: no schedule.
- `adaptive_evidence_with_schedules`: a transmission schedule with two
  changes and multipliers in `[0, 2)`.
- `adaptive_evidence_with_vaccination`: a vaccination schedule with two
  changes and rates in `[0, 2)` per day, for every model but SIS.

Schedule changes fall on a day and a half (`k + 0.5`), so the solver must
stop between two records.

| Test | Model | Completed | Flagged | Failed | Largest difference from the fine run |
|---|---|---:|---:|---:|---:|
| no schedule | SIR | 250,000 | 0 | 0 | 2.2e-6 N |
| | SEIR | 250,000 | 0 | 0 | 4.8e-7 N |
| | SIS | 250,000 | 0 | 0 | 2.9e-6 N |
| | SIRS | 250,000 | 0 | 0 | 1.8e-6 N |
| | SEIRS | 250,000 | 0 | 0 | 4.7e-7 N |
| transmission schedule | SIR | 250,000 | 0 | 0 | 1.3e-5 N |
| | SEIR | 250,000 | 0 | 0 | 4.8e-7 N |
| | SIS | 250,000 | 0 | 0 | 3.1e-5 N |
| | SIRS | 250,000 | 0 | 0 | 5.7e-6 N |
| | SEIRS | 250,000 | 0 | 0 | 1.5e-6 N |
| vaccination schedule | SIR | 250,000 | 0 | 0 | 1.9e-6 N |
| | SEIR | 250,000 | 0 | 0 | 3.9e-7 N |
| | SIRS | 250,000 | 0 | 0 | 3.0e-6 N |
| | SEIRS | 250,000 | 0 | 0 | 4.0e-7 N |

Rejected trial steps were 0.4%, 1.4% and 1.5% of the accepted ones in the
three tests. The largest differences are with a transmission schedule, in
runs where a lockdown takes the infected far below one person before the
outbreak regrows (see "Why the absolute tolerance is so small").

The tests can fail. With the step cap removed, 64,523 SIR, 34,603 SEIR,
23,633 SIS, 16,728 SIRS and 7,689 SEIRS runs of the first test return
`NegativeCompartment`, and up to 34,881 more per model are flagged. With the
derivative not evaluated again at a schedule change, the second test flags
86 SIR, 7 SEIR, 8 SIS and 1 SIRS run, with differences up to 0.07 N. Both
were measured with the absolute tolerance at `1e-9 * N`, before the default
was lowered.

This is evidence, not a proof, and it covers what it ran: the default
tolerances, one record a day, a population of 1,000, and rates up to 2.1
per day (4.2 under a schedule). Other tolerances and recording intervals
are not covered. All six evidence tests together take about 15 minutes in
release mode; repeat them with
`cargo test --release --test stability_evidence_tests -- --ignored --nocapture`.
The weekly "Stability evidence" workflow runs them.

## Grouped models

Grouped SIR and SEIR run on slices, because the number of groups comes from
data at run time; the scalar models keep their fixed-size arrays. They have
their own copy of the adaptive solver (the same Dormand–Prince coefficients,
controller, step cap, stops at schedule changes and dense output), and
**only the adaptive solver**: a fixed-step run returns
`GroupedModelNeedsAdaptiveStep`. The design study
(`design/028-group-structure.md`) found that a one-day RK4 step under the
safest bound it tried flagged no run, but ended 0.7% of accepted runs in
`NegativeCompartment`, against 0.007% for scalar SIR.

The step cap is `2 / rate` with `rate` the scalar model's formula at the
largest force of infection, `beta * maxrow(C)` (no group is infected
faster, since `I_j / N_j <= 1`), plus `gamma` for the coupled infected
modes, plus `1.25 nu`. Every group is checked as a scalar run is: no
non-finite value, nothing below `-64 eps max(N_i, 1)`, and a relative drift
of each group's population of at most 1e-9.

**Evidence.** `grouped_evidence_sir` and `grouped_evidence_seir`, ignored
tests in `src/grouped/evidence.rs`
(`cargo test --release --lib grouped_evidence -- --ignored --nocapture`),
draw 250,000 configurations of 2 to 8 groups each: reciprocal contact
matrices with 30% of pairs not mixing, scaled so that their largest row sum
lies in `[0.25, 2)`. Each is run adaptively at the default tolerances with
one record a day, and compared with RK4 at 1/64 day:

| Model | Completed | Flagged | Failed | Largest difference | Rejected / accepted steps |
|---|---|---|---|---|---|
| grouped SIR | 250,000 | 0 | 0 | 2.5e-6 `N_i` | 0.0008 |
| grouped SEIR | 250,000 | 0 | 0 | 7.8e-7 `N_i` | 0.0001 |

Both tests together take about 15 minutes in release mode on the advisor's
laptop.

## Doses per day

A dose campaign stops exactly when the susceptibles run out. The adaptive
solver finds that moment within the step in which it happens: when an
accepted step would leave the susceptibles below 0, the step is cut to the
longest length that keeps them at or above 0 (by bisection on its length,
to adjacent floating-point values), the campaign stops there, and the
slope is evaluated afresh, as at a schedule change. The step size in use
is kept for the next step. The design study measured that locating the end
this way keeps the solver accurate (`design/030-vaccination-detail.md`,
Q3); a switch inside the derivative instead failed the state checks.

**Adaptive only.** `with_dose_schedule` rejects fixed-step settings with
`DosesNeedAdaptiveStep`. A one-day RK4 step can miss a depletion inside a
step: in one SIRS case the exact solution ran out of susceptibles on day
8.85 and stopped the campaign, while RK4 kept them positive at every step
end (lowest 0.85), kept vaccinating, and ended 0.9 N away. The restart rule
turns such a miss into a different epidemic. The fixed-step evidence with
this rule flagged 29 SIRS, 33 SEIRS, 1 SIRV and 4 SEIRSV runs of 35,922,
68,405, 131,672 and 40,530 accepted.

**Evidence.** `adaptive_evidence_with_doses` in
`tests/stability_evidence_tests.rs` draws 250,000 configurations of each
of SIR, SEIR, SIRS, SEIRS and the four vaccine models, with two dose
changes of 0 to 100 doses a day on a population of 1,000, and compares the
adaptive run at the default tolerances with the same run at rtol 1e-12:

| Model | Completed | Flagged | Failed | Runs in which a campaign ran out |
|---|---:|---:|---:|---:|
| SIR | 250,000 | 0 | 0 | 165,248 |
| SEIR | 250,000 | 0 | 0 | 185,694 |
| SIRS | 250,000 | 0 | 0 | 5,134 |
| SEIRS | 250,000 | 0 | 0 | 5,937 |
| SIRV | 250,000 | 0 | 0 | 115,759 |
| SEIRV | 250,000 | 0 | 0 | 135,163 |
| SIRSV | 250,000 | 0 | 0 | 24,440 |
| SEIRSV | 250,000 | 0 | 0 | 27,361 |

No run is flagged or fails, in about 37 minutes in release mode.

## Vaccine models

The vaccine models (SIRV, SEIRV, SIRSV, SEIRSV) take the stability limit of
the waning model (SIRS for SIRV and SIRSV, SEIRS for SEIRV and SEIRSV) with
`omega + omega_v` in place of `omega`, plus `1.25 nu`, counting births and
deaths when `mu > 0`. Without any waning and without births it is the SIR
or SEIR limit. People whose vaccine protection wanes return to the
susceptibles as people whose immunity wanes do, and that inflow is what the
plain SIR and SEIR limits miss. The design study
(`design/030-vaccination-detail.md`) measured three candidates on 250,000
draws:

- the existing limit plus `1.25 nu`, ignoring vaccine waning: 252 runs
  flagged;
- with `omega_v` added to it: 2 SEIR-V runs flagged. In both, vaccine
  waning made the exact susceptibles rise over the first step while the
  coarse step moved them down;
- the waning model's formula: none flagged.

The limit is supported by measurement, not derived, and it does not
guarantee that every accepted run stays positive. In the study, 2 SEIR-V
runs accepted by it still ended in `NegativeCompartment`: an error, never a
wrong result.

**Evidence.** `stability_evidence_with_vaccine_models` and
`adaptive_evidence_with_vaccine_models` in `tests/stability_evidence_tests.rs`
draw the vaccination evidence's configurations, with a random efficacy,
vaccine waning and initial vaccinated share. The fixed-step tables run at a
one-day step against 1/64 day, with and without births and deaths. The
adaptive tables run at the default tolerances, without and with seasonal
forcing. "Failed" counts accepted runs that end in a state-check error.

| Table | Model | Drawn | Accepted | Flagged | Failed | Largest difference |
|---|---|---:|---:|---:|---:|---:|
| fixed step | SIRV | 250,000 | 28,475 | 0 | 0 | — |
| | SEIRV | 250,000 | 9,536 | 0 | 2 | — |
| | SIRSV | 250,000 | 3,530 | 0 | 0 | — |
| | SEIRSV | 2,000,000 | 5,224 | 0 | 0 | — |
| fixed step, births and deaths | SIRV | 500,000 | 17,133 | 0 | 0 | — |
| | SEIRV | 500,000 | 3,638 | 0 | 0 | — |
| | SIRSV | 500,000 | 3,704 | 0 | 0 | — |
| | SEIRSV | 4,000,000 | 5,305 | 0 | 0 | — |
| adaptive | SIRV | 250,000 | 250,000 | 0 | 0 | 2.8e-6 N |
| | SEIRV | 250,000 | 250,000 | 0 | 0 | 9.7e-7 N |
| | SIRSV | 250,000 | 250,000 | 0 | 0 | 1.5e-6 N |
| | SEIRSV | 250,000 | 250,000 | 0 | 0 | 1.1e-6 N |
| adaptive, seasonal forcing | SIRV | 250,000 | 250,000 | 0 | 0 | 3.1e-6 N |
| | SEIRV | 250,000 | 250,000 | 0 | 0 | 1.8e-6 N |
| | SIRSV | 250,000 | 250,000 | 0 | 0 | 5.3e-6 N |
| | SEIRSV | 250,000 | 250,000 | 0 | 0 | 1.9e-6 N |

The two failed SEIR-V runs end in `NegativeCompartment` for the infected,
as in the design study: an error, never a wrong result. Most fixed-step
draws are rejected by the limit at a one-day step, which is why SEIRSV and
the births table take more draws.

## Seasonal forcing

A `SeasonalForcing` multiplies `beta` by
`f(t) = 1 + a cos(2 pi (t - p) / P)`. Only the adaptive solver takes it:
`with_seasonal_forcing` rejects fixed-step settings with
`SeasonalForcingNeedsAdaptiveStep`.

**Why adaptive only.** The design study (`design/027-seasonal-forcing.md`)
ran the fixed-step evidence harness on forced runs at a one-day step,
with the stability limit taking the largest multiplier `1 + a`. Of 337,447
accepted runs, 14 were flagged (13 SIR, 1 SEIR). Every one had a period of
3 to 22 days, so the multiplier changed too much within one step for RK4
to follow it. A limit on rates alone cannot see that. The adaptive solver
flagged none, because its error control shortens the step where the
forcing changes quickly. Fixed-step forcing would need a second limit
(for example a step of at most `P / 32`) and fresh evidence of its own.

**Evaluation at each stage.** The derivative reads `f` at the time of each
of the solver's stages. Read once per step instead, as a step schedule is,
RK4 drops from fourth to first order, and the step-error estimate does not
see the error. Read at each stage, the adaptive solver's step-error estimate
tracked the true error to within 3% in the study (estimate over true error
0.972 to 1.012, SIR and SIS, rtol 1e-4 to 1e-8). Without a forcing the
factor is not evaluated at all, so unforced runs are unchanged.

**Stability limit.** The step cap uses the largest transmission rate,
`beta` times the largest scheduled multiplier times `1 + a`.

**Evidence.** `adaptive_evidence_with_seasonal_forcing` in
`tests/stability_evidence_tests.rs` draws 250,000 configurations of every
model. Each has a random forcing: amplitude in `[0, 1)`, period from 2 to
400 days, random peak day. Each is run adaptively at the default
tolerances with one record a day and compared with the same run at rtol
1e-12. The comparison flags any run in which an entry moves against the
exact flow over a recorded day, or misses the reference by more than
0.1 N:

| Model | Completed | Flagged | Failed | Largest difference from the reference |
|---|---|---|---|---|
| SIR | 250,000 | 0 | 0 | 3.4e-6 N |
| SEIR | 250,000 | 0 | 0 | 1.5e-6 N |
| SIS | 250,000 | 0 | 0 | 6.4e-5 N |
| SIRS | 250,000 | 0 | 0 | 5.5e-6 N |
| SEIRS | 250,000 | 0 | 0 | 2.0e-6 N |

The solver rejected 0.62% of its trial steps. The test takes about 21
minutes in release mode on the advisor's dual-core laptop.

### Sensitive regimes

Strongly forced models whose susceptibles are replenished, by births or by
waning immunity, can settle into cycles longer than the forcing's period,
or into irregular ones. The design study ran a measles-like SEIR with
births and deaths for 50 years (`beta = 3.4`, `sigma = 1/8`, `gamma = 1/5`,
`mu = 1/(50 years)`, N = 10^6, period 365 days):

- At amplitude 0.1 the yearly peaks alternated: a two-year cycle.
- From amplitude 0.2 the yearly peaks no longer repeated.
- From amplitude 0.4 the step-error estimate no longer shrank as the
  tolerance was tightened (it reached 2.8e-5 N at rtol 1e-10 and amplitude
  0.8). Runs at a tolerance and at a tolerance 32 times tighter drift
  apart over the years, so the later years of a single trajectory cannot
  be made precise by tightening the tolerance.
- In the troughs the infected fell to 1e-25 N, about 1e-19 people.

A forced SEIRS without births settled into a yearly cycle at every
amplitude up to 0.9.

These measurements show irregular behaviour. They do not establish that
every such trajectory is chaotic. In practice:

- After a few cycles, read the pattern of the peaks (the cycle length, the
  range of peak sizes), not the date or size of a given peak.
- Compare a run with one at a tighter tolerance. When the step-error
  estimate does not fall as the tolerance is tightened, the trajectory is
  sensitive to small changes, and its later years are not reliable.
- Troughs below one person are an artefact of the continuous model. It
  keeps a fraction of a person infected and lets the infection grow back
  from it, where a real population would have lost the infection. The
  library does not model this fade-out.

## Reproducibility across platforms

Results are deterministic for identical inputs on one platform: the same
build, run twice, gives the same bits.

Across platforms the evidence is narrower. In the tests of the bindings
spike (`design/031-bindings.md`; x86_64 macOS natively against WebAssembly
in Node 22):

- fixed-step SIR and SEIR runs of 160 days at a quarter-day step were
  identical bit for bit (3,205 and 3,846 values);
- the adaptive SIR run at the default tolerances differed in 460 of 805
  values, by at most 5.8e-15 relative. The step controller's `powf` (and
  `exp` and `exp_m1`, which the final size uses) round differently in the
  last bit in different maths libraries: on 100,000 inputs they differed on
  7% to 11% of them, by 1 unit in the last place. A step size one ulp
  different moves everything after it;
- the SIR final size differed in 298 of 10,000 tested cases, by up to 7
  units in the last place.

These are measurements of the cases tested, not a guarantee for other runs
or other platforms. Linux and Windows were not compared, and their maths
libraries differ from macOS's as well. Long or sensitive trajectories, such
as strongly forced seasonal runs, can amplify last-bit differences into
visible ones; compare such runs at the pattern level (see "Seasonal
forcing", "Sensitive regimes").

## Estimating the step error

Halving the step divides RK4's error by about 16. The difference between a
run and the same run at half the step is therefore about 15/16 of the first
run's error, and

```text
estimated error = 16/15 * largest difference between the two runs
```

taken over every compartment at every recorded time. The half-step run
splits every step the original takes into two equal halves, including a
final step shortened to the duration and a single step shorter than the
nominal one, so it records the same times on the same grid. (Halving the
nominal step instead would leave such steps unrefined; with a step of 2
days over 1 day it reported an error of 0.)

| Field | Meaning |
|---|---|
| `max_absolute_error` | Estimated largest error of any compartment at any recorded time, in individuals. |
| `max_relative_error` | The same, divided by the initial population. |

With adaptive settings there is no step to halve. The second run has both
tolerances divided by 32 instead, records the same times, and the largest
difference between the two runs is reported as it is, without the 16/15
factor: a tolerance 32 times tighter leaves about 3% of the error. For the
reference SIR outbreak at the default tolerances the estimate is 5.2e-4
people, and the error measured against RK4 at 1/1024 day is 5.4e-4. Each of
the two runs has its own step limit.

Limits of the estimate:

- It costs about three times one run.
- It assumes the step is small enough for the sixteenfold rule to hold. In
  the reference scenarios (SIR with `beta = 0.5`, `gamma = 0.1`; SEIR with
  `beta = 0.5`, `sigma = 0.2`, `gamma = 0.1`; 40 days) it was within 4% of
  the error measured against a run at 1/256 day, for steps from 4 days, the
  largest the stability limit accepts there, down to 1/8 day.
- It covers the recorded times only. With a recording interval above one, an
  error peak between recorded steps is not seen.
- It is an estimate of discretisation error. It does not judge the model.

## Verification

The test suite checks the solver in three ways.

- **Order of accuracy.** For `dy/dt = -y` the error ratio between
  successive step halvings must lie between 14 and 18.
- **Closed-form references.** With `beta = 0` the SIR and SEIR trajectories
  are compared with the exact exponential solutions in
  [mathematical models](mathematical_models.md).
- **Refinement on the nonlinear models.** Runs with steps of 1, 0.5, and
  0.25 days are compared with a reference run at 1/64 day. The reference is
  numerical, not exact; its own error is about `16^4` times smaller than
  that of the finest step tested. The release criterion is an
  error-reduction factor of at least 8 per halving. The measured factors
  were 13.9 and 14.9 for SIR, and 15.6 and 15.8 for SEIR.

Population drift is checked across whole trajectories for populations of
`1e3` and `1e9`. The `1e-9` threshold is far above the drift observed in
these scenarios, which is around `1e-15`.
