# Design 022: Adaptive step control

A design study on whether adding an adaptive Dormand–Prince 5(4) solver
next to the fixed-step RK4 is worth it, and how. Run on branch
`spike/022-adaptive-step`, from `advisor/020-publish-to-crates-io`
(0.2.2, `a821145`). Vaccination (plan 021) was not merged and is not part
of the prototype; see Q4. The prototype on that branch is not for merging.
This document, and the build plans written from it, move on.

| File | What it is |
|---|---|
| `src/solver/dp54.rs` | One Dormand–Prince 5(4) step: the fifth-order solution, the embedded error estimate, the end slope for FSAL, and the coefficients of Shampine's fourth-order dense output. Coefficients from Hairer, Nørsett and Wanner, *Solving ODEs I*, Table II.5.2 and §II.6 (`DOPRI5`). |
| `src/spike.rs` | `#[doc(hidden)]`. A bare adaptive driver with Hairer's initial-step rule, a standard controller (safety factor 0.9, growth limited to between 0.2× and 5×, no growth right after a rejection), dense output onto a recording grid, exact stops at schedule changes, an optional step cap, and counters. Also one wrapper per model. It records the state checks instead of enforcing them. |
| `tests/adaptive_spike_tests.rs` | Measurements M0 to M7 below. M6 and M7 are ignored. |

Every number below comes from this command, run on the branch in release
mode on the advisor's machine. M7 is wall-clock time and varies by about
10% between runs.

```sh
cargo test --release --test adaptive_spike_tests -- --include-ignored --nocapture --test-threads=1
```

Errors are the largest absolute difference, in people (N = 1000), over all
compartments and the cumulative infections, at every recorded day. They are
measured against RK4 at 1/1024 day. That reference agrees with RK4 at
1/2048 day to 4.1e-11 people, and with the exact logistic SIS solution to
5.2e-11 people (M0).

## Summary

1. **An adaptive solver still needs a stability limit.** Without one, on the
   decaying tail of an epidemic the controller grows the step until DP5
   reaches the edge of its stability region, about 3.3 for h × rate.
   - There the small compartments oscillate in sign at the size of the
     absolute tolerance.
   - The step-error estimate cannot see this, because the error stays
     within tolerance.
   - The library's checks would reject these runs: −2.9e-6 people against
     a negative tolerance of 1.4e-11.
   - Over the stability-evidence draws, 1–17% of runs were flagged at
     rtol 1e-6, and 41–52% at rtol 1e-2.

   **With every step capped at 2 / fastest rate, the existing per-model
   limit, no run was flagged at rtol 1e-6 and none went negative** (M6).
   So the per-model formulas and their evidence stay central. They change
   from a check that rejects a run to a cap on each step.
2. **Adaptive control pays off on long or settling runs, and less on short
   ones.** At comparable accuracy:
   - SIR over 160 days: DP5 needs about 2.6 times fewer derivative
     evaluations than RK4.
   - SEIRS over 1,000 days: about 3 times fewer with the step cap, and 8
     times fewer without it (M2).

   In wall-clock time, DP5 at rtol 1e-6 runs SIR in 24–27 µs, against
   32–34 µs for RK4 at a half-day step (M7). Today's RK4 is already very
   accurate on these smooth systems: 4.2e-3 people at a one-day step.
3. **The clearest user benefit is not speed:**
   - the user no longer has to choose a step;
   - schedule changes no longer have to fall on a step grid (M5).
4. **Use dense output for the recording grid** (M4). Stepping onto every
   recorded day costs 1.5 to 12 times as many evaluations. The
   dense-output error is within 2 times the error at the step ends.
5. **Default tolerances: rtol = 1e-6 and atol = 1e-6 × N**, with an RMS
   norm that includes the cumulative infections (M2, M3). Absolute
   tolerances in people do not scale with the population.
6. **Recommended API: a solver choice on `SimulationSettings`, not new
   functions** (Q9). The ten `simulate_*` and `estimate_*` functions stay as
   they are.
7. **Worth building, as an opt-in in 0.3.0**, after plan 021 settles its
   vaccination limit, since the step cap must include it.

## Q1 Method

DP5 was prototyped as the plan recommended. M1 confirms the coefficients:

| Problem | h = 0.1 | h = 0.05 | Ratio |
|---|---|---|---|
| `y' = -y`, error at t = 1, fixed step | 1.21e-9 | 3.48e-11 | 34.8 (32 expected for fifth order) |

Bogacki–Shampine 3(2) and Cash–Karp were **not measured** within the time
box. DP5 is the standard choice: SciPy's `RK45`, MATLAB's `ode45` and
deSolve's `ode45` all use it. It needs six derivative evaluations per
accepted step because the last stage is reused as the next step's first
(FSAL), and its dense output costs no extra evaluations. The measured cost
per accepted step is 6.0 to 6.4 evaluations, counting rejections and the
initial-step rule. Recommendation: DP5.

## Q2 Error norm and controller

M2, SIR (`beta = 0.3`, `gamma = 0.1`, `S = 990`, `I = 10`), 160 days,
output daily:

| Method | Setting | Max error (people) | Evaluations | Accepted | Rejected |
|---|---|---|---|---|---|
| RK4 | step 1 | 4.2e-3 | 640 | | |
| RK4 | step 0.5 | 2.8e-4 | 1280 | | |
| RK4 | step 0.25 | 1.8e-5 | 2560 | | |
| RK4 | step 0.125 | 1.1e-6 | 5120 | | |
| DP5 | rtol 1e-4, atol = rtol | 7.1e-2 | 152 | 24 | 1 |
| DP5 | rtol 1e-4, atol = rtol × N | 3.8e0 | 86 | 14 | 0 |
| DP5 | rtol 1e-6, atol = rtol | 5.5e-4 | 338 | 53 | 3 |
| DP5 | rtol 1e-6, atol = rtol × N | 8.2e-3 | 188 | 29 | 2 |
| DP5 | rtol 1e-7, atol = rtol | 1.1e-4 | 500 | 81 | 2 |
| DP5 | rtol 1e-8, atol = rtol | 4.2e-6 | 770 | 126 | 2 |
| DP5 | rtol 1e-8, atol = rtol × N | 7.0e-5 | 404 | 64 | 3 |
| DP5 | rtol 1e-10, atol = rtol | 1.5e-7 | 1844 | 307 | 0 |

The error follows the tolerance. With `atol = rtol × N` it is about 8 ×
rtol × N, so the relative error is about 10 × rtol. At most 6% of steps
are rejected at any tolerance.

M3, the same run at rtol = atol = 1e-6:

| Norm | Cumulative infections controlled | Max error | Error in `C` | Evaluations |
|---|---|---|---|---|
| RMS | yes | 5.5e-4 | 5.5e-4 | 338 |
| RMS | no | 8.3e-4 | 8.3e-4 | 344 |
| max | yes | 4.5e-4 | 4.5e-4 | 374 |
| max | no | 4.1e-4 | 4.1e-4 | 374 |

The differences are small. The cumulative count carries the largest error,
so controlling it is cheap and right.

Recommendation:
- RMS norm, as in DOPRI5 and SciPy;
- the cumulative infections included in the norm;
- `atol = rtol × N` by default, so that a population of 1e9 and one of
  1,000 get the same relative accuracy;
- the standard controller as prototyped. A PI controller is not needed at
  these rejection rates.

## Q3 Output grid

M4, SIR, output daily:

| rtol = atol | Dense output: max error at records | At step ends | Evaluations | Stepping onto each record: max error | Evaluations |
|---|---|---|---|---|---|
| 1e-3 | 5.4e0 | 5.4e0 | 98 | 2.2e-5 | 1133 |
| 1e-6 | 5.5e-4 | 2.8e-4 | 338 | 2.2e-5 | 1139 |
| 1e-9 | 6.0e-7 | 1.8e-7 | 1190 | 1.4e-7 | 1781 |

Stepping onto every record only looks more accurate at loose tolerances
because it forces steps no longer than a day, at 12 times the cost.
Recommendation:
- Use dense output. The recorded times stay exactly
  `k × record_interval` plus the end, as today.
- The trajectory can still be reserved exactly up front, because its
  length depends only on the recording grid.

## Q4 Schedule changes

M5, SIR with contacts at 40% from day **20.3** to day **50.7**, which is off
any grid. The reference is RK4 at 1/1000 day, a grid both days lie on.

| rtol = atol | Max error | Evaluations | Rejected |
|---|---|---|---|
| 1e-3 | 1.0e0 | 94 | 1 |
| 1e-6 | 5.5e-4 | 262 | 3 |
| 1e-9 | 4.9e-7 | 850 | 3 |

The driver stops exactly at each change and evaluates the slope again
there. FSAL cannot be reused across a change, because the parameters
change. The accuracy is the same as without a schedule.

Recommendation:
- Drop `ScheduleChangeOffStepGrid` for adaptive runs, and keep it for RK4.
- Vaccination change days (plan 021) are step changes too. They join the
  same list of stops, with no other difference.

## Q5 Stability and the evidence harness

M6 applies the stability evidence's flagging rule:
- wrong direction against the exact flow over a recorded day, or
- any final entry off by more than 0.1 N from RK4 at 1/64 day.

It runs on the first 50,000 draws of `gather` (generators with seeds 42
and 7), with output daily.

| Model | rtol 1e-6, no cap | rtol 1e-2, no cap | rtol 1e-6, cap 2 / rate | rtol 1e-2, cap 2 / rate | rtol 1e-6, cap 3 / rate |
|---|---|---|---|---|---|
| SIR | 2,107 flagged | 24,348 | **0** | 64 | 0 |
| SEIR | 432 | 20,658 | **0** | 2 | 0 |
| SIS | 8,227 | 24,425 | **0** | 0 | 898 |
| SIRS | 6,788 | 26,114 | **0** | 0 | 0 |
| SEIRS | 4,002 | 21,056 | **0** | 0 | 0 |

Rejected steps, as a fraction of accepted steps:
- 0.010 to 0.025 without the cap;
- 0.003 to 0.017 with it, at 1e-6.

Without the cap, one flagged run, examined day by day:
- SIR, `beta = 1.018`, `gamma = 1.297`, `S = 389`, `I = 606`, 39 days.
- By day 20, I has decayed to 3.5e-7.
- From then on it alternates between −9.1e-7 and +1.7e-6.
- S moves up and down by about 5e-7.

On that tail the step is limited by stability, not by accuracy: the error
estimate stays within tolerance, so the controller keeps the largest step
DP5 can survive. The global error stays at 1.5e-4 people throughout, so an
accuracy measure cannot see it. Only the direction and sign checks can.

The cap of 2 is the same constant RK4 uses, applied to the existing
per-model fastest-rate formulas. It removes every flag at the default
tolerance. A cap of 3, closer to DP5's real stability boundary, flags 898
SIS runs. At rtol 1e-2 with the cap, the 66 remaining flags are accuracy
failures, final errors above 0.1 N, at a tolerance no one should use.

Recommendation:
- An adaptive run caps every step at `2 / fastest_rate(largest beta)`,
  plus the largest vaccination rate if plan 021 adds it to the limit.
- `TimeStepTooLarge` does not apply to adaptive runs: there is no
  user-chosen step to reject.
- The evidence harness gains an adaptive variant, run at the default
  tolerance, that must flag nothing.
- Consider a lower bound on rtol for the public API, such as rejecting
  rtol > 1e-3, or document that loose tolerances can be qualitatively
  wrong.

## Q6 Checks

In every M6 run, the largest relative population drift was 1.5e-15. DP5
conserves linear invariants, and the population is one. The drift check
(1e-9) stays as it is.

Without the cap, compartments went as low as −2.9e-6 people at 1e-6
and −2.9e-2 at 1e-2. Any of these would fail `NegativeCompartment`, whose
tolerance is `64 × EPSILON × N` = 1.4e-11 at N = 1000. With the cap at
1e-6, no compartment went negative.

Recommendation:
- Run `check_state` on accepted steps only. A rejected trial step can be
  anything; that is why it was rejected.
- Keep the negative tolerance unchanged. With the cap it is not hit, and
  loosening it would hide exactly the problem M6 found.

## Q7 Limits and allocation

- `max_steps` should count accepted plus rejected steps, as the prototype
  does. That bounds the work, which is the limit's purpose.
- The number of steps is not known in advance. `StepLimitExceeded` is then
  returned partway through a run rather than before it; the docs must say
  so.
- The trajectory length is known from the recording grid, so
  `try_reserve_exact` and `AllocationFailure` work as now.
- A step that shrinks until `t + h == t` returns `TimeStepTooSmall`, which
  already exists. This was not reached in any measured run. With the step
  cap and these non-stiff models, it would take a non-finite derivative.

## Q8 Step-error estimate

For adaptive runs, `estimate_*_step_error` should rerun at `rtol / 32` and
`atol / 32` and compare the two runs, as it compares half-step runs today.
The error scales with the tolerance (M2), so the comparison is meaningful.
It costs about 3 to 4 times one run.

Reporting the controller's own estimate in the diagnostics is cheaper but
weaker: it is a local estimate per step, not the global error the user
cares about. Recommendation: rerun at a tighter tolerance; no new
diagnostics field. `SimulationDiagnostics` is not `#[non_exhaustive]`
(`src/result.rs:19`), so adding `rejected_steps` would break code that
builds the struct, and it would have to wait for a breaking release.

## Q9 Public API

| Shape | Breaking? | Notes |
|---|---|---|
| **A.** `SimulationSettings::adaptive(duration_days, record_interval_days)?` and `.with_tolerances(rtol, atol_fraction)?`. `step_days()` and `record_every()` keep their meaning for fixed-step settings. | No | **Recommended.** All ten functions work unchanged. `with_transmission_schedule` skips the grid check for adaptive settings. `step_days()` returns the record interval or an `Option`; this needs a decision (open question 3). |
| **B.** A `Solver` enum (`Rk4 { step_days }`, `Dp54 { rtol, atol }`) passed to `SimulationSettings::new`. | Yes | Clearer types, but it breaks every caller of `new`. |
| **C.** `simulate_*_adaptive` and `estimate_*_adaptive`: ten new functions. | No | Doubles the API surface. The architecture document already rejected a public model trait to keep the surface small. Rejected. |

Errors that change meaning for adaptive runs:
- `TimeStepTooLarge` is never returned.
- `ScheduleChangeOffStepGrid` is never returned.
- `StepLimitExceeded` can arrive mid-run.
- New: `InvalidTolerance` for a tolerance that is not finite and positive.
  `SimulationError` is `#[non_exhaustive]`, so adding it is not breaking.

## Q10 Cost

M7, SIR over 160 days with output daily, mean of 2,000 runs (two runs of
the measurement):

| Method | µs per run | Max error (M2) |
|---|---|---|
| RK4 step 0.5 | 32.0–34.0 | 2.8e-4 |
| RK4 step 0.25 | 61.7–65.4 | 1.8e-5 |
| RK4 step 0.125 | 120.1–128.1 | 1.1e-6 |
| DP5 rtol 1e-4 | 17.3–18.4 | 7.1e-2 |
| DP5 rtol 1e-6 | 23.6–27.0 | 5.5e-4 |
| DP5 rtol 1e-8 | 45.5–49.3 | 4.2e-6 |

For equal accuracy, DP5 is about 1.5 to 2.5 times faster on this run. M2's
evaluation counts for SEIRS over 1,000 days point the same way:
- RK4 at step 0.5: 2.4e-4 people in 8,000 evaluations.
- DP5 with the cap at rtol 1e-6: 1.2e-4 in 2,546 evaluations.
- DP5 without the cap: 1,046 evaluations.

`benches/simulation_bench.rs` was not extended; the timings above use
`std::time::Instant` instead.

## Q11 Seasonality

With adaptive steps, a smooth multiplier such as
`m(t) = 1 + a sin(2 pi t / P + phi)` could be evaluated at each stage's own
time, and the controller would hold its error. The driver already passes a
time to the derivative. The stability cap would use `max m`, which is
`1 + |a|`. So the adaptive design makes seasonality cheap. It was not
prototyped.

## Owner decisions

Answered on 2026-11-15. They overrule the recommendations above and below
where they differ.

1. **Build it**, opt-in, for 0.3.0. The benefits that count are automatic
   step selection and schedule changes on any day. The speed figures in this
   study are preliminary until the planned benchmarks are done.
2. **API shape A**: `SimulationSettings::adaptive(duration_days,
   record_interval_days)`; the `simulate_*` functions stay. The proposal is
   not fully backward compatible, despite the table in Q9: the getters
   change (decision 3).
3. **`step_days()` returns `Option<f64>`**: `Some(step)` for RK4, `None` for
   adaptive settings. The same for `record_every()`. The adaptive recording
   interval gets its own getter.
4. **Default tolerances: `rtol = 1e-6` and `atol = 1e-9 × N`**, subject to
   validation. The study's `atol = 1e-6 × N` gave an SIR error of 8.2e-3
   people, above the plan's target of 1e-3. At N = 1000 the chosen default
   is the absolute tolerance of the study's zero-flag evidence run. The
   units of both tolerances are explicit in the API. No rejection threshold
   such as 1e-3 is adopted as a safety guarantee: the study did not
   establish one.
5. **Keep the step cap**: `2 / (fastest rate + 1.25 × largest vaccination
   rate)`, plan 021's settled limit. The solver stops exactly at
   transmission and vaccination changes and evaluates the derivative again
   there.
6. **Step-error estimate**: rerun with both tolerances divided by 32 and
   compare at the same recorded times. It is an estimated discretisation
   error, not a bound, and it does not use RK4's 16/15 factor. The
   diagnostics gain `rejected_steps`; `steps_executed` counts accepted
   steps; both count towards the step limit.
7. **RK4 stays the default.** Reconsider after a release with both solvers.
8. **Seasonality is deferred** to its own design. The adaptive derivative
   interface takes the stage time now, so it can be added later.

**Amendment, 2026-11-15: the default absolute tolerance is `1e-15 × N`.**
The evidence required below, once run at `1e-9 × N`, found nothing flagged
but a largest difference from a fine run of 6.1e-4 N with transmission
schedules. A lockdown took the infected to 3.5e-7 people, below the
absolute tolerance of 1e-6 people, where their relative error is not held
(0.5% by the end of the lockdown), and the outbreak regrew from them: 0.6
people off out of 70. At `1e-12 × N` the same run was still 0.11 people
off; at `1e-15 × N`, 2.8e-3. The owner chose `1e-15 × N` and a rerun of the
evidence.

**Evidence required before shipping.** The study ran 50,000 unscheduled
draws, not the 250,000 planned, and its zero-flag evidence used a different
absolute tolerance from the default it recommended. Before release:

- 250,000 draws at the default tolerances;
- the scheduled and vaccination cases;
- state checks enforced, not only recorded;
- interpolated observations checked;
- benchmarks of the capped configuration that ships.

## Questions for the owner

Each question has a recommended answer.

1. **Build the adaptive solver?** Recommended: yes, opt-in, in 0.3.0. The
   benefits are no step to choose, schedules off the grid, and 1.5 to 3
   times less work at equal accuracy. The cost is a second solver to test
   and keep evidence for.
2. **API shape?** Recommended: A, settings constructors, not breaking.
3. **What does `step_days()` return for adaptive settings?** Recommended:
   make it `Option<f64>`, a breaking change, but 0.3.0 can take it. The
   alternative is returning the record interval, which is misleading.
4. **Default tolerances?** Recommended: `rtol = 1e-6`,
   `atol = 1e-6 × N`, with tolerances above 1e-3 rejected.
5. **Step cap?** Recommended: `2 / fastest rate`, exactly the existing
   per-model formulas, plus the vaccination rate if plan 021 lands.
6. **Step-error estimate for adaptive runs?** Recommended: rerun at
   tolerance / 32.
7. **Keep RK4 as the default?** Recommended: yes. It is the tested,
   documented baseline. Revisit after a release with both.
8. **Seasonality?** Recommended: a separate design after the adaptive solver
   lands (Q11).

## Proposed build plans

If the owner accepts:

1. **A private solver choice in the driver.** Split `run_simulation` into
   the fixed-step loop and a solver-agnostic part that records and checks
   states. Make no behaviour change, so all existing output stays
   byte-identical (as plan 017 did).
2. **The DP5 solver and the adaptive settings**:
   - `SimulationSettings::adaptive` and `with_tolerances`;
   - the step cap and stops at schedule changes;
   - dense output, and the errors from Q9;
   - tests against the exact references (logistic SIS, the SIR S–R
     relation, final size, endemic equilibria).
3. **Evidence and the step-error estimate for adaptive runs.** An adaptive
   variant of the stability evidence that must flag nothing at the default
   tolerance, the tolerance / 32 estimate, docs and the changelog.

Plan 021's vaccination limit must be settled before plan 2, because the
step cap uses the same fastest-rate formula.
