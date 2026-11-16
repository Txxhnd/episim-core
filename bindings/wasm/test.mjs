// The example's test: `node bindings/wasm/test.mjs` after building it (see
// README.md). Prints `ok`.
import assert from "node:assert/strict";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { simulateSir } = require("./pkg/episim_wasm.js");

const base = {
  betaPerDay: 0.3, gammaPerDay: 0.1,
  susceptible: 990, infected: 10, recovered: 0,
  durationDays: 160,
};

// Fixed step: 641 observations, six named columns.
const fixed = simulateSir({ ...base, stepDays: 0.25 });
assert.equal(fixed.length, 641);
assert.deepEqual(fixed.columnNames(), [
  "timeDays", "susceptible", "infected", "recovered",
  "cumulativeInfections", "cumulativeVaccinations",
]);

// Fixed-step SIR uses only + - * /, so its values are the same, bit for bit,
// on every IEEE platform. These are a native run's infected counts.
const infected = new BigUint64Array(new Float64Array(fixed.column(2)).buffer);
for (const [index, bits] of [[0, "4024000000000000"], [320, "402006ed0a6fe445"], [640, "3f86b8167f80ecfd"]]) {
  assert.equal(infected[index].toString(16).padStart(16, "0"), bits, `infected at record ${index}`);
}
assert.ok(fixed.finalSizeFraction > 0.9);

// Adaptive: one record a day. Its last bits may differ across platforms.
assert.equal(simulateSir({ ...base, recordIntervalDays: 1 }).length, 161);

// Errors carry a stable code.
const code = (options) => {
  try {
    simulateSir(options);
    return "no error";
  } catch (error) {
    assert.ok(error instanceof Error);
    return error;
  }
};
assert.equal(code({ ...base, betaPerDay: -0.3, stepDays: 0.25 }).code, "INVALID_PARAMETER");
const tooLarge = code({ ...base, betaPerDay: 3, stepDays: 1 });
assert.equal(tooLarge.code, "TIME_STEP_TOO_LARGE");
assert.equal(typeof tooLarge.maxStepDays, "number");
const { gammaPerDay, ...missing } = base;
assert.equal(code({ ...missing, stepDays: 0.25 }).code, "INVALID_INPUT");
assert.equal(code({ ...base, stepDays: "0.25" }).code, "INVALID_INPUT");
assert.equal(code({ ...base, stepDays: 0.25, recordIntervalDays: 1 }).code, "INVALID_INPUT");
assert.equal(code(42).code, "INVALID_INPUT");

console.log("ok");
