# episim-wasm: calling episim-core from WebAssembly

A small, working example of using `episim-core` from JavaScript through
[`wasm-bindgen`](https://rustwasm.github.io/wasm-bindgen/). It wraps one
function, `simulateSir`, in about 200 lines of `src/lib.rs`. It is an
example to copy into your own project, not a published package: wrap the
models and options you need the same way.

## Build and run

You need the `wasm32-unknown-unknown` target and the `wasm-bindgen`
command-line tool at the version in `Cargo.lock` (0.2.130):

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130 --locked
```

From the repository root:

```sh
cargo build --release --target wasm32-unknown-unknown --manifest-path bindings/wasm/Cargo.toml
wasm-bindgen bindings/wasm/target/wasm32-unknown-unknown/release/episim_wasm.wasm \
    --target nodejs --out-dir bindings/wasm/pkg
node bindings/wasm/test.mjs
```

For a web page, use `--target web` and load the module:

```js
import init, { simulateSir } from "./pkg/episim_wasm.js";
await init();
const run = simulateSir({
  betaPerDay: 0.3, gammaPerDay: 0.1,
  susceptible: 990, infected: 10, recovered: 0,
  durationDays: 160, recordIntervalDays: 1, // or stepDays: 0.25
});
const infected = run.column(2); // a Float64Array, one value a day
```

## The JavaScript API

- **In: an options object.** Named fields, so a new option cannot shift the
  others: `betaPerDay`, `gammaPerDay`, `susceptible`, `infected`,
  `recovered`, `durationDays`, an optional `muPerDay` (0 by default), and
  exactly one of `stepDays` (fixed-step RK4) and `recordIntervalDays` (the
  adaptive solver).
- **Out: typed arrays.** `run.column(i)` is a `Float64Array`;
  `run.columnNames()` names them (`timeDays`, the compartments,
  `cumulativeInfections`, `cumulativeVaccinations`); `run.length`; and the
  metrics as getters (`finalSizeFraction` is `undefined` when the run has
  none).
- **Errors: an `Error` with a stable `code`.** `INVALID_INPUT` for a missing
  or mistyped option; a code per core error (`INVALID_PARAMETER`,
  `TIME_STEP_TOO_LARGE` with `maxStepDays`, ...); and `SIMULATION_ERROR` for
  a core error this example does not name. The message is the core's.

## Reproducibility

In the bindings spike (`design/031-bindings.md`), fixed-step SIR and SEIR
runs gave identical results, bit for bit, natively and in WebAssembly, and
the tested adaptive runs differed by about 1e-14 relative. That is not a
guarantee for other runs or platforms; see "Reproducibility across
platforms" in `docs/numerical_methods.md`.
