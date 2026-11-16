//! A WebAssembly integration example: `simulateSir` for JavaScript, with an
//! options object in and typed arrays out. See `README.md`.

use episim_core::{
    EpidemicMetrics, SimulationError, SimulationSettings, SirParameters, SirState, simulate_sir,
};
use js_sys::{Error, Reflect};
use wasm_bindgen::prelude::*;

/// A completed run: one `Float64Array` per column, and the metrics.
#[wasm_bindgen]
pub struct Run {
    columns: Vec<Vec<f64>>,
    metrics: EpidemicMetrics,
}

const COLUMNS: [&str; 6] = [
    "timeDays",
    "susceptible",
    "infected",
    "recovered",
    "cumulativeInfections",
    "cumulativeVaccinations",
];

#[wasm_bindgen]
impl Run {
    /// The column names, in order.
    #[wasm_bindgen(js_name = columnNames)]
    pub fn column_names(&self) -> Vec<String> {
        COLUMNS.map(String::from).to_vec()
    }

    /// One column as a `Float64Array`, copied out of WebAssembly memory.
    pub fn column(&self, index: usize) -> Vec<f64> {
        self.columns[index].clone()
    }

    /// The number of recorded observations.
    #[wasm_bindgen(getter)]
    pub fn length(&self) -> usize {
        self.columns[0].len()
    }

    /// `R0`.
    #[wasm_bindgen(getter, js_name = basicReproductionNumber)]
    pub fn basic_reproduction_number(&self) -> f64 {
        self.metrics.basic_reproduction_number
    }

    /// The largest recorded infectious population.
    #[wasm_bindgen(getter, js_name = peakInfectious)]
    pub fn peak_infectious(&self) -> f64 {
        self.metrics.peak_infectious
    }

    /// The day of that peak.
    #[wasm_bindgen(getter, js_name = peakInfectiousTimeDays)]
    pub fn peak_infectious_time_days(&self) -> f64 {
        self.metrics.peak_infectious_time_days
    }

    /// The final size, or `undefined` where the run defines none.
    #[wasm_bindgen(getter, js_name = finalSizeFraction)]
    pub fn final_size_fraction(&self) -> Option<f64> {
        self.metrics.final_size_fraction
    }
}

/// A stable code for each error, so that JavaScript can branch on it
/// without parsing the message. `SimulationError` is `#[non_exhaustive]`: a
/// variant this example does not name reaches JavaScript as
/// `SIMULATION_ERROR`, with the core's message.
fn code(error: &SimulationError) -> &'static str {
    match error {
        SimulationError::InvalidParameter { .. } => "INVALID_PARAMETER",
        SimulationError::InvalidInitialState { .. } => "INVALID_INITIAL_STATE",
        SimulationError::InvalidPopulation => "INVALID_POPULATION",
        SimulationError::InvalidDuration => "INVALID_DURATION",
        SimulationError::InvalidTimeStep => "INVALID_TIME_STEP",
        SimulationError::InvalidRecordInterval => "INVALID_RECORD_INTERVAL",
        SimulationError::TimeStepTooLarge { .. } => "TIME_STEP_TOO_LARGE",
        SimulationError::StepLimitExceeded => "STEP_LIMIT_EXCEEDED",
        SimulationError::NegativeCompartment { .. } => "NEGATIVE_COMPARTMENT",
        _ => "SIMULATION_ERROR",
    }
}

/// A JavaScript `Error` with `message` and a `code` property.
fn js_error(code: &str, message: &str) -> Error {
    let error = Error::new(message);
    Reflect::set(&error, &"code".into(), &code.into()).expect("an Error takes properties");
    error
}

fn core_error(error: SimulationError) -> JsValue {
    let js = js_error(code(&error), &error.to_string());
    if let SimulationError::TimeStepTooLarge { max_step_days } = error {
        Reflect::set(&js, &"maxStepDays".into(), &max_step_days.into())
            .expect("an Error takes properties");
    }
    js.into()
}

/// A number field of the options object: `Ok(None)` if absent, an
/// `INVALID_INPUT` error if present but not a number.
fn number(options: &JsValue, field: &str) -> Result<Option<f64>, JsValue> {
    let value = Reflect::get(options, &field.into())
        .map_err(|_| js_error("INVALID_INPUT", "options must be an object"))?;
    if value.is_undefined() {
        return Ok(None);
    }
    value
        .as_f64()
        .map(Some)
        .ok_or_else(|| js_error("INVALID_INPUT", &format!("`{field}` must be a number")).into())
}

fn required(options: &JsValue, field: &str) -> Result<f64, JsValue> {
    number(options, field)?
        .ok_or_else(|| js_error("INVALID_INPUT", &format!("`{field}` is required")).into())
}

/// Simulates SIR. `options` is an object with the numbers `betaPerDay`,
/// `gammaPerDay`, `susceptible`, `infected`, `recovered` and `durationDays`,
/// an optional `muPerDay` (0 by default), and exactly one of `stepDays`
/// (fixed-step RK4) and `recordIntervalDays` (the adaptive solver).
///
/// Throws an `Error` with a `code`: `INVALID_INPUT` for a missing or
/// mistyped option, a code per core error (`maxStepDays` too for
/// `TIME_STEP_TOO_LARGE`), or `SIMULATION_ERROR` for one this example does
/// not name.
#[wasm_bindgen(js_name = simulateSir)]
pub fn simulate_sir_js(options: &JsValue) -> Result<Run, JsValue> {
    if !options.is_object() {
        return Err(js_error("INVALID_INPUT", "options must be an object").into());
    }
    let parameters = SirParameters {
        beta_per_day: required(options, "betaPerDay")?,
        gamma_per_day: required(options, "gammaPerDay")?,
        mu_per_day: number(options, "muPerDay")?.unwrap_or(0.0),
    };
    let initial = SirState {
        susceptible: required(options, "susceptible")?,
        infected: required(options, "infected")?,
        recovered: required(options, "recovered")?,
    };
    let duration = required(options, "durationDays")?;
    let settings = match (
        number(options, "stepDays")?,
        number(options, "recordIntervalDays")?,
    ) {
        (Some(step), None) => SimulationSettings::new(duration, step),
        (None, Some(interval)) => SimulationSettings::adaptive(duration, interval),
        _ => {
            return Err(js_error(
                "INVALID_INPUT",
                "give exactly one of `stepDays` and `recordIntervalDays`",
            )
            .into());
        }
    }
    .map_err(core_error)?;
    let result = simulate_sir(parameters, initial, settings).map_err(core_error)?;
    let t = &result.trajectory;
    Ok(Run {
        columns: vec![
            t.iter().map(|o| o.time_days).collect(),
            t.iter().map(|o| o.state.susceptible).collect(),
            t.iter().map(|o| o.state.infected).collect(),
            t.iter().map(|o| o.state.recovered).collect(),
            t.iter().map(|o| o.cumulative_infections).collect(),
            t.iter().map(|o| o.cumulative_vaccinations).collect(),
        ],
        metrics: result.metrics,
    })
}
