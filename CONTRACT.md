# seqe-guard — contract

SeqE-Guard: online closed testing with sequential e-values — simultaneous
true-discovery lower bounds for arbitrary queried subsets (Fischer &
Ramdas, arXiv:2407.15733). Zero dependencies in the Rust crate, MIT.
Python and TypeScript ports live in `python/` and `typescript/`.

## Public surface

```rust
pub enum Error { /* typed refusals */ }
pub enum Calibrator { /* p-to-e calibration choices */ }
pub struct SeqEGuard { /* online closed-testing state over hypotheses */ }
pub const DEFAULT_GUARD_EPS: f64 = 0.0089; // suggested bet-cap fraction (0.1.2)
pub fn guarded_e(e: f64, eps: f64) -> Result<f64, Error>;
pub fn guarded_log_e(log_e: f64, eps: f64) -> Result<f64, Error>;
fn SeqEGuard::observe_e_guarded(&mut self, e: f64, eps: f64, include: bool) -> Result<usize, Error>;
fn SeqEGuard::observe_log_e_guarded(&mut self, log_e: f64, eps: f64, include: bool) -> Result<usize, Error>;
pub fn bonferroni_rejections(p_values: &[f64], alpha: f64) -> usize;
pub fn holm_rejections(p_values: &[f64], alpha: f64) -> usize;
```

## Invariants guaranteed

- Anytime-valid: you may peek, stop, and query subsets online; the
  true-discovery lower bound for any queried subset holds simultaneously,
  not just at a fixed horizon.
- Bet cap (0.1.2): a guarded factor is at least eps, so one outside zero
  e-value costs at most -log10(eps) dex instead of freezing the product
  forever. Opt-in only - the unguarded procedures are unchanged. Same
  guard as e-process 0.1.3's `EValue::guarded`, re-implemented here
  (no new dependency). Python/TypeScript ports carry it too.
- The linear shortcut agrees with exponential closed testing where both
  apply (that equivalence is the paper's contribution, and is tested).

## Refusals / errors

- Invalid inputs (non-finite or out-of-range e/p-values, bad alpha) are
  typed `Error`s, not silent clamps.

## When NOT to use

Not a single-hypothesis fixed-horizon test: this is online closed testing
for many hypotheses/subsets with sequential e-values. For one stream use
`e-process`. For a fixed-horizon A/B test use `ab-testing`.

## Not this? Look next

- One hypothesis, peeking allowed? `e-process`.
- Fixed horizon, no peeking? `ab-testing` (chi-squared / Welch).
- Need the decision itself to carry a checkable certificate?
  `proof-carrying-decision`.

## Goes with

Recipe 03 (peek-proof monitoring): e-process + seqe-guard +
proof-carrying-decision — monitor many streams, peek freely, and hand a
third party a decision they can re-check.

## Help improve / expand

Add a simulation test pinning family-wise error under adversarial stopping
at a stated alpha; done = `cargo test` green.
