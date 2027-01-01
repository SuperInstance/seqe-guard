//! # seqe-guard
//!
//! **SeqE-Guard**: online closed testing with sequential e-values, giving
//! simultaneous lower bounds on the number of *true discoveries* in
//! data-adaptively chosen query sets.
//!
//! Implementation of the procedure of Fischer & Ramdas,
//! *"Admissible online closed testing must employ e-values"*
//! (arXiv:2407.15733). This is an independent implementation, not the
//! authors' code.
//!
//! ## The problem
//!
//! Hypotheses `H_1, H_2, ...` arrive one by one. After seeing each one you
//! may pick (data-adaptively, post hoc, as often as you like) a *query set*
//! `S` of the hypotheses seen so far and ask: *how many of these are
//! certainly false nulls — true discoveries?* SeqE-Guard returns a lower
//! bound `d(S)` such that
//!
//! ```text
//! P( d(S) <= |S ∩ I_1|  for every finite S ) >= 1 - alpha,
//! ```
//!
//! where `I_1` is the (unknown) set of false null hypotheses. The bound
//! holds **simultaneously over all query sets and all times**, so you may
//! peek, stop early, cherry-pick `S` after seeing the data, and query many
//! sets — the guarantee is not spent. Equivalently it upper-bounds the
//! false discovery proportion of any `S` you might report:
//! `FDP(S) <= 1 - d(S)/|S|` with probability at least `1 - alpha`,
//! simultaneously.
//!
//! ## The input: sequential e-values
//!
//! For each hypothesis you supply an **e-value** `E_t >= 0`: a nonnegative
//! statistic with `E[E_t | past] <= 1` whenever `H_t` is a true null.
//! Large `E_t` is evidence against `H_t` (roughly, `E_t >= 1/alpha` alone
//! rejects at level `alpha`, by Markov's inequality). The conditioning on
//! the past is what "sequential" means: designs, hypotheses and e-value
//! constructions may adapt to previous data, as long as each new e-value is
//! valid conditional on everything before it (typically: fresh data per
//! hypothesis). No independence between e-values beyond this conditional
//! validity is needed, because conditional expectations telescope:
//! `E[prod_{t in I} E_t] <= 1` for any set `I` of true nulls, so the
//! product is itself an e-value for the intersection hypothesis
//! `∩_{t in I} H_t`, and Ville's inequality makes
//! `sup_t prod_{t in I, t' <= t} E_{t'} >= 1/alpha` an anytime-valid
//! intersection test. Closed testing over all `2^t` intersections would be
//! exponential; SeqE-Guard is its **linear-time shortcut** (Theorem 3.1 of
//! the paper): one pass, one product, same bounds.
//!
//! If you only have p-values, use a *p-to-e calibrator* ([`Calibrator`]):
//! a decreasing `f` with `∫_0^1 f <= 1`, applied to conditionally valid
//! p-values, yields sequential e-values.
//!
//! ## The algorithm (Algorithm 1 of the paper)
//!
//! Maintain a query path `S_1 ⊆ S_2 ⊆ ...` (at each step, decide whether
//! the new index joins `S`), a bound `d`, a set `A` of queried indices not
//! yet "spent", and a set `U` of unqueried indices whose e-value was `< 1`.
//! When index `t` joins `S`, add it to `A`; if
//! `prod_{i in A ∪ U} E_i >= 1/alpha`, increment `d` by one and remove the
//! largest e-value from `A` (it has paid for one certified discovery).
//! When index `t` does not join `S` and `E_t < 1`, add it to `U`: small
//! e-values outside `S` *hurt* the product, because an intersection
//! hypothesis explaining away the discoveries in `S` may also include
//! those indices. That is the price of post-hoc freedom, and it is exactly
//! what makes the bound simultaneous over all `S`.
//!
//! Any subset `S` of the hypotheses seen so far can be queried after the
//! fact with [`SeqEGuard::true_discovery_lower_bound`], which replays the
//! stream with `S_t = S ∩ {1..t}` in time linear in the stream length
//! (Corollary 3.2: all query paths simultaneously, same e-values).
//!
//! All state is kept in the **log domain**, so e-values of size `e^1000`
//! or products over millions of hypotheses neither overflow nor underflow.
//!
//! ## Example
//!
//! ```
//! use seqe_guard::{Calibrator, SeqEGuard};
//!
//! let mut guard = SeqEGuard::new(0.05).unwrap();
//! // Stream p-values; query the ones that look interesting (p <= 0.01).
//! for &p in &[0.4, 0.001, 0.9, 0.0002, 0.003, 0.7] {
//!     guard.observe_p(p, Calibrator::Kappa(0.5), p <= 0.01).unwrap();
//! }
//! // Lower bound on true discoveries among the queried set {1, 3, 4}:
//! println!("at least {} true discoveries", guard.bound());
//! // Any other subset can be queried post hoc, same guarantee:
//! let d = guard.true_discovery_lower_bound(&[1, 3]).unwrap();
//! println!("subset {{1,3}}: at least {d}");
//! ```
//!
//! ## Scope and caveats
//!
//! * This crate implements the **product** SeqE-Guard for sequential
//!   (conditionally valid) e-values. The paper's further constructions —
//!   hedging/boosting, GRO e-values, and the separate procedures for
//!   exchangeable or arbitrarily dependent e-values — are not implemented.
//!   In particular, if your e-values are only marginally valid and
//!   arbitrarily dependent, the product is *not* a valid e-value and this
//!   procedure does not apply.
//! * The bound certifies *how many* discoveries are in `S`, not *which*
//!   ones. That is weaker per-hypothesis than Bonferroni/Holm rejections
//!   but far more powerful as a count, especially for many weak signals
//!   (see the simulations in the README).
//! * An e-value of exactly `0` in `A ∪ U` makes the product zero and
//!   freezes further increments (already-earned bound is kept). This is
//!   mathematically correct — an intersection containing that index can
//!   never be rejected — and is why hedged calibrators that never return
//!   exactly 0 are often preferable in practice. If your e-values come
//!   from outside and a zero would be an accident (an underflow, a
//!   confidently-wrong sample) rather than evidence, the bet-capped
//!   entry points [`SeqEGuard::observe_e_guarded`] /
//!   [`SeqEGuard::observe_log_e_guarded`] floor each factor at `eps`
//!   so the stream survives it, at a bounded cost per step. The same
//!   guard, with its pre-registered verdict rule as the shipped test,
//!   lives in the `e-process` crate (`EValue::guarded`).

#![forbid(unsafe_code)]
#![warn(missing_docs)]

/// Compiles and runs every Rust code block in README.md as a doctest.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fmt;

/// Errors returned by this crate.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `alpha` was not in the open interval `(0, 1)`.
    InvalidAlpha(f64),
    /// An e-value was negative or NaN. (`+∞` is allowed: conclusive evidence.)
    InvalidEValue(f64),
    /// A log e-value was NaN. (`-∞` = e-value 0 and `+∞` are allowed.)
    InvalidLogEValue(f64),
    /// A p-value was outside `[0, 1]` or NaN.
    InvalidPValue(f64),
    /// A calibrator parameter was outside its valid range.
    InvalidCalibratorParameter(f64),
    /// A queried index was `>=` the number of hypotheses seen so far.
    IndexOutOfRange {
        /// The offending index.
        index: usize,
        /// Number of hypotheses seen so far.
        seen: usize,
    },
    /// A queried subset contained the same index twice.
    DuplicateIndex(usize),
    /// A bet-cap fraction `eps` (see [`guarded_e`]) was not in `(0, 1)`.
    InvalidGuardEps(f64),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::InvalidAlpha(a) => write!(f, "alpha must be in (0, 1), got {a}"),
            Error::InvalidEValue(e) => write!(f, "e-value must be >= 0 and not NaN, got {e}"),
            Error::InvalidLogEValue(l) => write!(f, "log e-value must not be NaN, got {l}"),
            Error::InvalidPValue(p) => write!(f, "p-value must be in [0, 1], got {p}"),
            Error::InvalidCalibratorParameter(x) => {
                write!(f, "invalid calibrator parameter {x}")
            }
            Error::IndexOutOfRange { index, seen } => {
                write!(f, "index {index} out of range: only {seen} hypotheses seen")
            }
            Error::DuplicateIndex(i) => write!(f, "duplicate index {i} in query subset"),
            Error::InvalidGuardEps(x) => {
                write!(f, "bet-cap fraction eps must be in (0, 1), got {x}")
            }
        }
    }
}

impl std::error::Error for Error {}

/// A p-to-e calibrator: a decreasing function `f` with `∫_0^1 f(p) dp <= 1`,
/// so `f(P)` is an e-value whenever `P` is a valid p-value (and a sequential
/// e-value when `P` is valid conditional on the past).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Calibrator {
    /// Vovk–Wang power calibrator `f(p) = kappa * p^(kappa-1)`, `0 < kappa < 1`.
    /// Smaller `kappa` bets more on very small p-values; `kappa = 0.5` gives
    /// `f(p) = 1 / (2 sqrt(p))`. `f(0) = +∞`, `f(1) = kappa`.
    Kappa(f64),
    /// Log calibrator `f(p) = -ln p`. `f(0) = +∞`, `f(1) = 0`, and
    /// `f(p) > 1` iff `p < 1/e ≈ 0.368`.
    Log,
    /// All-or-nothing calibrator `f(p) = 1{a}`-style:
    /// `f(p) = 1/a` if `p <= a`, else `0`, for `0 < a <= 1`.
    /// Warning: the exact zeros freeze the SeqE-Guard product (see crate
    /// docs); prefer [`Calibrator::Kappa`] unless you specifically want
    /// threshold behaviour.
    Threshold(f64),
}

impl Calibrator {
    /// The inverse-square-root calibrator `f(p) = 1 / (2 sqrt(p))`,
    /// i.e. `Kappa(0.5)`.
    pub const INVERSE_SQRT: Calibrator = Calibrator::Kappa(0.5);

    /// Log e-value `ln f(p)` for p-value `p`. Computed directly in the log
    /// domain, so tiny p-values do not overflow.
    pub fn log_e(&self, p: f64) -> Result<f64, Error> {
        if p.is_nan() || !(0.0..=1.0).contains(&p) {
            return Err(Error::InvalidPValue(p));
        }
        match *self {
            Calibrator::Kappa(kappa) => {
                if kappa.is_nan() || !(0.0 < kappa && kappa < 1.0) {
                    return Err(Error::InvalidCalibratorParameter(kappa));
                }
                if p == 0.0 {
                    Ok(f64::INFINITY)
                } else {
                    Ok(kappa.ln() + (kappa - 1.0) * p.ln())
                }
            }
            Calibrator::Log => {
                if p == 0.0 {
                    Ok(f64::INFINITY)
                } else {
                    Ok((-p.ln()).ln())
                }
            }
            Calibrator::Threshold(a) => {
                if a.is_nan() || !(0.0 < a && a <= 1.0) {
                    return Err(Error::InvalidCalibratorParameter(a));
                }
                if p <= a {
                    Ok(-a.ln())
                } else {
                    Ok(f64::NEG_INFINITY)
                }
            }
        }
    }

    /// E-value `f(p)` for p-value `p`. Prefer [`Calibrator::log_e`] when
    /// feeding SeqE-Guard: it avoids overflow for very small `p`.
    pub fn e(&self, p: f64) -> Result<f64, Error> {
        Ok(self.log_e(p)?.exp())
    }
}

/// Suggested bet-cap fraction for [`guarded_e`] / [`guarded_log_e`]:
/// `eps = 0.0089`, chosen so the worst single-step loss it permits is
/// `-log10(eps) ≈ 2.05` dex. A documented suggestion, not a default:
/// the guard is never applied unless you call a guarded entry point,
/// and `eps` must be fixed before the stream is seen. (Same value and
/// reasoning as the `e-process` crate's `DEFAULT_GUARD_EPS`, where the
/// guard's pre-registered verdict rule is the shipped test.)
pub const DEFAULT_GUARD_EPS: f64 = 0.0089;

fn check_guard_eps(eps: f64) -> Result<f64, Error> {
    if eps.is_nan() || !(0.0 < eps && eps < 1.0) {
        Err(Error::InvalidGuardEps(eps))
    } else {
        Ok(eps)
    }
}

/// An e-value with a **bet cap** applied: `(1 - eps) * e + eps`.
///
/// An e-value of exactly 0 freezes the SeqE-Guard product forever (see
/// the crate docs). The cap mixes the factor with the no-bet factor 1,
/// so the result is at least `eps` and one bad sample can multiply the
/// running product by no less than `eps` — a worst single-step loss of
/// `-log10(eps)` dex, stated before any data is seen. The guarded value
/// is still an e-value: `E[(1 - eps) e + eps] = (1 - eps) E[e] + eps
/// <= 1` whenever `E[e] <= 1`, and conditional validity is preserved,
/// so a guarded stream carries the same simultaneous guarantee, with
/// the guarded e-values as its input. The cost is the stake tax
/// `(1 - eps)` on every ordinary factor.
///
/// # Errors
/// [`Error::InvalidEValue`] if `e` is negative or NaN (`+∞` is
/// allowed and stays `+∞`); [`Error::InvalidGuardEps`] unless
/// `0 < eps < 1`.
pub fn guarded_e(e: f64, eps: f64) -> Result<f64, Error> {
    if e.is_nan() || e < 0.0 {
        return Err(Error::InvalidEValue(e));
    }
    let eps = check_guard_eps(eps)?;
    Ok((1.0 - eps) * e + eps)
}

/// [`guarded_e`] in the log domain: `ln((1 - eps) * e^log_e + eps)`,
/// computed with log-sum-exp so no magnitude overflows or underflows.
/// `log_e = -∞` (e-value 0) maps to exactly `ln eps`; `+∞` stays `+∞`.
///
/// # Errors
/// [`Error::InvalidLogEValue`] if `log_e` is NaN;
/// [`Error::InvalidGuardEps`] unless `0 < eps < 1`.
pub fn guarded_log_e(log_e: f64, eps: f64) -> Result<f64, Error> {
    if log_e.is_nan() {
        return Err(Error::InvalidLogEValue(log_e));
    }
    let eps = check_guard_eps(eps)?;
    // ln(a + b) with a = (1 - eps) e, b = eps, as log-sum-exp. Both
    // `ln_1p` calls keep full precision when eps is tiny; the Python and
    // TypeScript ports use the same expression, so all three agree.
    let a = (-eps).ln_1p() + log_e; // -inf iff log_e = -inf; +inf iff +inf
    let b = eps.ln();
    if a == f64::INFINITY {
        return Ok(f64::INFINITY);
    }
    let (hi, lo) = if a > b { (a, b) } else { (b, a) };
    Ok(hi + (lo - hi).exp().ln_1p())
}

/// Wrapper giving `f64` a total order for use in a max-heap.
#[derive(Debug, Clone, Copy, PartialEq)]
struct OrderedF64(f64);

impl Eq for OrderedF64 {}
impl PartialOrd for OrderedF64 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for OrderedF64 {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0)
    }
}

/// SeqE-Guard state for one query path, plus the full log-e-value history
/// so arbitrary subsets can be queried post hoc.
///
/// Indices are 0-based in arrival order.
#[derive(Debug, Clone)]
pub struct SeqEGuard {
    alpha: f64,
    log_threshold: f64, // ln(1/alpha)
    bound: usize,       // d_t for the live query path
    queried: usize,     // |S_t| for the live query path
    // A: queried, not yet spent. Max-heap of log e-values so the largest
    // can be removed in O(log n) when it pays for a discovery.
    active: BinaryHeap<OrderedF64>,
    active_finite_log_sum: f64, // sum of finite log e-values in A
    active_pos_inf: usize,      // # of +inf log e-values in A
    active_neg_inf: usize,      // # of -inf log e-values (e = 0) in A
    log_u: f64,                 // sum of log e over U (unqueried, e < 1); may be -inf
    history: Vec<f64>,          // every log e-value seen, in order
}

impl SeqEGuard {
    /// New procedure at level `alpha ∈ (0, 1)`. The simultaneous guarantee
    /// holds with probability at least `1 - alpha`.
    pub fn new(alpha: f64) -> Result<Self, Error> {
        if alpha.is_nan() || !(0.0 < alpha && alpha < 1.0) {
            return Err(Error::InvalidAlpha(alpha));
        }
        Ok(SeqEGuard {
            alpha,
            log_threshold: -alpha.ln(),
            bound: 0,
            queried: 0,
            active: BinaryHeap::new(),
            active_finite_log_sum: 0.0,
            active_pos_inf: 0,
            active_neg_inf: 0,
            log_u: 0.0,
            history: Vec::new(),
        })
    }

    /// The level `alpha`.
    pub fn alpha(&self) -> f64 {
        self.alpha
    }

    /// Number of hypotheses observed so far.
    pub fn seen(&self) -> usize {
        self.history.len()
    }

    /// Size `|S_t|` of the live query set.
    pub fn queried_size(&self) -> usize {
        self.queried
    }

    /// Current true-discovery lower bound `d_t` for the live query set:
    /// with probability at least `1 - alpha` (simultaneously over all
    /// times and all query sets), at least this many queried hypotheses
    /// are false nulls.
    pub fn bound(&self) -> usize {
        self.bound
    }

    /// Upper bound on the false discovery proportion of the live query
    /// set, `1 - d_t / |S_t|`, under the same simultaneous guarantee.
    /// `None` if the query set is empty.
    pub fn fdp_upper_bound(&self) -> Option<f64> {
        if self.queried == 0 {
            None
        } else {
            Some(1.0 - self.bound as f64 / self.queried as f64)
        }
    }

    /// Log of the current product `prod_{i in A ∪ U} E_i` — the quantity
    /// compared against `ln(1/alpha)`. Diagnostic; may be `±∞`.
    pub fn active_log_product(&self) -> f64 {
        if self.active_neg_inf > 0 || self.log_u == f64::NEG_INFINITY {
            f64::NEG_INFINITY
        } else if self.active_pos_inf > 0 {
            f64::INFINITY
        } else {
            self.active_finite_log_sum + self.log_u
        }
    }

    /// Observe the next hypothesis's e-value `e >= 0` (`+∞` allowed) and
    /// decide whether its index joins the live query set (`include`).
    /// Returns the updated bound `d_t`.
    pub fn observe_e(&mut self, e: f64, include: bool) -> Result<usize, Error> {
        if e.is_nan() || e < 0.0 {
            return Err(Error::InvalidEValue(e));
        }
        self.observe_log_e(e.ln(), include)
    }

    /// Observe the next hypothesis's **log** e-value. Preferred when
    /// e-values are huge or tiny: no overflow at any magnitude.
    /// `-∞` means `E = 0`; `+∞` means conclusive evidence.
    /// Returns the updated bound `d_t`.
    pub fn observe_log_e(&mut self, log_e: f64, include: bool) -> Result<usize, Error> {
        if log_e.is_nan() {
            return Err(Error::InvalidLogEValue(log_e));
        }
        self.history.push(log_e);
        if include {
            self.queried += 1;
            self.active.push(OrderedF64(log_e));
            if log_e == f64::INFINITY {
                self.active_pos_inf += 1;
            } else if log_e == f64::NEG_INFINITY {
                self.active_neg_inf += 1;
            } else {
                self.active_finite_log_sum += log_e;
            }
            if self.active_log_product() >= self.log_threshold {
                // One certified discovery; the largest active e-value pays.
                self.bound += 1;
                let largest = self.active.pop().expect("active nonempty after push").0;
                if largest == f64::INFINITY {
                    self.active_pos_inf -= 1;
                } else if largest == f64::NEG_INFINITY {
                    self.active_neg_inf -= 1;
                } else {
                    self.active_finite_log_sum -= largest;
                }
            }
        } else if log_e < 0.0 {
            // Unqueried and E < 1: joins U and drags the product down.
            self.log_u += log_e;
        }
        Ok(self.bound)
    }

    /// Observe the next hypothesis's e-value with a **bet cap**
    /// applied first: the factor that enters the product is
    /// [`guarded_e`]`(e, eps) >= eps`, so a single zero (or underflowed)
    /// e-value costs at most `-log10(eps)` dex instead of freezing the
    /// product forever. Opt-in: [`SeqEGuard::observe_e`] is unchanged.
    /// `eps` must be fixed before the stream is seen; see
    /// [`DEFAULT_GUARD_EPS`] for a suggested value and the `e-process`
    /// crate for the guard's pre-registered verdict rule.
    pub fn observe_e_guarded(&mut self, e: f64, eps: f64, include: bool) -> Result<usize, Error> {
        self.observe_log_e_guarded(guarded_e(e, eps)?.ln(), eps, include)
    }

    /// [`SeqEGuard::observe_e_guarded`] in the log domain: the factor
    /// that enters the product is [`guarded_log_e`]`(log_e, eps)`.
    pub fn observe_log_e_guarded(
        &mut self,
        log_e: f64,
        eps: f64,
        include: bool,
    ) -> Result<usize, Error> {
        let guarded = guarded_log_e(log_e, eps)?;
        self.observe_log_e(guarded, include)
    }

    /// Observe the next hypothesis's p-value, converted to a sequential
    /// e-value with `calibrator`. The p-value must be valid conditional on
    /// the past for the guarantee to apply. Returns the updated bound.
    pub fn observe_p(
        &mut self,
        p: f64,
        calibrator: Calibrator,
        include: bool,
    ) -> Result<usize, Error> {
        let log_e = calibrator.log_e(p)?;
        self.observe_log_e(log_e, include)
    }

    /// True-discovery lower bound for an **arbitrary subset** of the
    /// hypotheses seen so far, queried post hoc. Replays the stream with
    /// `S_t = S ∩ {1..t}`: `O(seen)` time, versus `2^seen` intersection
    /// tests for naive closed testing. The bound is covered by the same
    /// simultaneous `1 - alpha` guarantee as every other query, no matter
    /// how `subset` was chosen (Corollary 3.2 of the paper).
    ///
    /// Indices are 0-based; duplicates and out-of-range indices are errors.
    pub fn true_discovery_lower_bound(&self, subset: &[usize]) -> Result<usize, Error> {
        let mut in_subset = vec![false; self.history.len()];
        for &i in subset {
            if i >= self.history.len() {
                return Err(Error::IndexOutOfRange {
                    index: i,
                    seen: self.history.len(),
                });
            }
            if in_subset[i] {
                return Err(Error::DuplicateIndex(i));
            }
            in_subset[i] = true;
        }
        let mut replay = SeqEGuard::new(self.alpha)?;
        for (i, &log_e) in self.history.iter().enumerate() {
            replay.observe_log_e(log_e, in_subset[i])?;
        }
        Ok(replay.bound)
    }

    /// FDP upper bound `1 - d(S)/|S|` for an arbitrary post-hoc subset,
    /// under the simultaneous guarantee. `None` for the empty subset.
    pub fn subset_fdp_upper_bound(&self, subset: &[usize]) -> Result<Option<f64>, Error> {
        if subset.is_empty() {
            return Ok(None);
        }
        let d = self.true_discovery_lower_bound(subset)?;
        Ok(Some(1.0 - d as f64 / subset.len() as f64))
    }
}

/// Number of Bonferroni rejections among `p_values` at family-wise level
/// `alpha` (reject `p_i <= alpha / n`). Provided for comparison: unlike
/// SeqE-Guard's count bound, each Bonferroni rejection is individually
/// certified, but the count is typically far smaller under many weak
/// signals. Invalid p-values are simply never rejected.
pub fn bonferroni_rejections(p_values: &[f64], alpha: f64) -> usize {
    if p_values.is_empty() || alpha.is_nan() || alpha <= 0.0 {
        return 0;
    }
    let threshold = alpha / p_values.len() as f64;
    p_values.iter().filter(|&&p| p <= threshold).count()
}

/// Number of Holm rejections among `p_values` at family-wise level `alpha`.
/// Uniformly at least as many as Bonferroni; same comparison caveat as
/// [`bonferroni_rejections`].
pub fn holm_rejections(p_values: &[f64], alpha: f64) -> usize {
    if p_values.is_empty() || alpha.is_nan() || alpha <= 0.0 {
        return 0;
    }
    let mut sorted: Vec<f64> = p_values.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let n = sorted.len();
    let mut rejected = 0;
    for (i, &p) in sorted.iter().enumerate() {
        if p <= alpha / (n - i) as f64 {
            rejected += 1;
        } else {
            break;
        }
    }
    rejected
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calibrator_values() {
        let k = Calibrator::Kappa(0.5);
        assert!((k.e(0.25).unwrap() - 1.0).abs() < 1e-12);
        assert!((k.e(0.01).unwrap() - 5.0).abs() < 1e-12);
        assert_eq!(k.e(0.0).unwrap(), f64::INFINITY);
        assert!((Calibrator::Log.e(1.0).unwrap()).abs() < 1e-12);
        assert!((Calibrator::Log.e((-1.0f64).exp()).unwrap() - 1.0).abs() < 1e-12);
        assert!((Calibrator::Threshold(0.05).e(0.05).unwrap() - 20.0).abs() < 1e-9);
        assert_eq!(Calibrator::Threshold(0.05).e(0.06).unwrap(), 0.0);
        assert!(Calibrator::Kappa(1.0).e(0.5).is_err());
        assert!(Calibrator::Kappa(0.0).e(0.5).is_err());
        assert!(k.e(-0.1).is_err());
        assert!(k.e(1.1).is_err());
        assert!(k.e(f64::NAN).is_err());
    }

    #[test]
    fn invalid_inputs() {
        assert!(SeqEGuard::new(0.0).is_err());
        assert!(SeqEGuard::new(1.0).is_err());
        assert!(SeqEGuard::new(f64::NAN).is_err());
        let mut g = SeqEGuard::new(0.05).unwrap();
        assert!(g.observe_e(-1.0, true).is_err());
        assert!(g.observe_e(f64::NAN, true).is_err());
        assert!(g.observe_log_e(f64::NAN, true).is_err());
        g.observe_e(2.0, true).unwrap();
        assert!(matches!(
            g.true_discovery_lower_bound(&[1]),
            Err(Error::IndexOutOfRange { .. })
        ));
        assert!(matches!(
            g.true_discovery_lower_bound(&[0, 0]),
            Err(Error::DuplicateIndex(0))
        ));
    }

    #[test]
    fn single_huge_e_value_certifies_one() {
        let mut g = SeqEGuard::new(0.05).unwrap();
        // E = 20 = 1/alpha exactly: bound 1. E = 19.9: bound 0.
        assert_eq!(g.observe_e(20.0, true).unwrap(), 1);
        let mut g = SeqEGuard::new(0.05).unwrap();
        assert_eq!(g.observe_e(19.9, true).unwrap(), 0);
        // One increment per included step, even for astronomical E:
        // the largest is spent, the rest of A must re-earn the next.
        let mut g = SeqEGuard::new(0.05).unwrap();
        assert_eq!(g.observe_log_e(1000.0, true).unwrap(), 1);
        assert_eq!(g.observe_log_e(1000.0, true).unwrap(), 2);
    }

    #[test]
    fn unqueried_small_e_values_drag_product() {
        // Two E=10 queried: product 100 >= 20, but only after the second
        // inclusion; bound 1, largest (10) spent.
        let mut g = SeqEGuard::new(0.05).unwrap();
        assert_eq!(g.observe_e(10.0, true).unwrap(), 0);
        assert_eq!(g.observe_e(10.0, true).unwrap(), 1);
        // Same, but an unqueried E=0.01 first: product 100*0.01=1 < 20.
        let mut g = SeqEGuard::new(0.05).unwrap();
        g.observe_e(0.01, false).unwrap();
        assert_eq!(g.observe_e(10.0, true).unwrap(), 0);
        assert_eq!(g.observe_e(10.0, true).unwrap(), 0);
        // Unqueried E >= 1 does not enter U and does not help either.
        let mut g = SeqEGuard::new(0.05).unwrap();
        g.observe_e(1000.0, false).unwrap();
        assert_eq!(g.observe_e(10.0, true).unwrap(), 0);
    }

    #[test]
    fn zero_e_value_freezes_but_keeps_bound() {
        let mut g = SeqEGuard::new(0.05).unwrap();
        assert_eq!(g.observe_e(100.0, true).unwrap(), 1);
        assert_eq!(g.observe_e(0.0, true).unwrap(), 1);
        // Product now 0 forever: no further increments.
        assert_eq!(g.observe_log_e(1000.0, true).unwrap(), 1);
        assert_eq!(g.active_log_product(), f64::NEG_INFINITY);
    }

    #[test]
    fn guard_matches_closed_form_across_magnitudes() {
        let eps = 0.01;
        for e in [0.0_f64, 1e-300, 0.5, 1.0, 3.0, 1e12] {
            let g = guarded_log_e(e.ln(), eps).unwrap();
            let want = ((1.0 - eps) * e + eps).ln();
            assert!((g - want).abs() <= 1e-12 * want.abs().max(1.0), "e={e}");
            assert!(g >= eps.ln() - 1e-15);
            let n = guarded_e(e, eps).unwrap().ln();
            assert!((g - n).abs() <= 1e-12 * n.abs().max(1.0), "e={e}");
        }
        // Far above eps the guard only charges the stake tax ln(1 - eps).
        let big = guarded_log_e(1e6, eps).unwrap();
        assert!((big - (1e6 + (-eps).ln_1p())).abs() < 1e-9);
        // NaN eps is refused with the eps error, not the e-value error.
        assert!(matches!(
            guarded_log_e(0.0, f64::NAN),
            Err(Error::InvalidGuardEps(x)) if x.is_nan()
        ));
        assert!(matches!(
            guarded_log_e(f64::NAN, eps),
            Err(Error::InvalidLogEValue(x)) if x.is_nan()
        ));
    }

    #[test]
    fn guard_keeps_full_precision_for_tiny_eps() {
        // 0.1.2 computed ln(1 - eps) and the final ln(1 + x) without
        // ln_1p, which loses most digits of eps when eps is tiny
        // (relative error ~1e-13 at eps = 1e-15, log_e = -0.001). Reference values from 60-digit
        // decimal arithmetic.
        let cases = [
            (1e-15, -1e-3, -0.000_999_999_999_999_999_f64),
            (1e-12, 5.0, 4.999_999_999_999_007_f64),
        ];
        for (eps, log_e, want) in cases {
            let g = guarded_log_e(log_e, eps).unwrap();
            assert!(
                (g - want).abs() <= 1e-15 * want.abs(),
                "eps={eps}: {g} vs {want}"
            );
        }
    }

    #[test]
    fn paper_example_2_weak_signals() {
        // Fischer & Ramdas, Example 2: alpha=0.05, 300 e-values of 0.9 and
        // 700 of 1.1; query S = {E > 1}. Paper states d >= 306 (a loose
        // bound); the exact SeqE-Guard bound is 337.
        let mut g = SeqEGuard::new(0.05).unwrap();
        for _ in 0..300 {
            g.observe_e(0.9, false).unwrap();
        }
        for _ in 0..700 {
            g.observe_e(1.1, true).unwrap();
        }
        assert_eq!(g.bound(), 337);
        assert_eq!(g.queried_size(), 700);
        let fdp = g.fdp_upper_bound().unwrap();
        assert!((fdp - (1.0 - 337.0 / 700.0)).abs() < 1e-12);
    }

    #[test]
    fn subset_query_matches_live_path_and_is_post_hoc() {
        let es = [0.5, 30.0, 0.9, 25.0, 1.2, 40.0, 0.1];
        let mut g = SeqEGuard::new(0.05).unwrap();
        for (i, &e) in es.iter().enumerate() {
            g.observe_e(e, i % 2 == 1).unwrap();
        }
        assert_eq!(g.true_discovery_lower_bound(&[1, 3, 5]).unwrap(), g.bound());
        // Post-hoc subsets never queried live:
        assert_eq!(g.true_discovery_lower_bound(&[]).unwrap(), 0);
        // [1] alone: unqueried E=0.5 before it drags product to 15 < 20.
        assert_eq!(g.true_discovery_lower_bound(&[1]).unwrap(), 0);
        assert_eq!(g.true_discovery_lower_bound(&[1, 3]).unwrap(), 1);
        assert!(g.subset_fdp_upper_bound(&[]).unwrap().is_none());
        let d_all = g
            .true_discovery_lower_bound(&[0, 1, 2, 3, 4, 5, 6])
            .unwrap();
        assert!(d_all <= 7);
    }

    #[test]
    fn bonferroni_and_holm() {
        let ps = [0.009, 0.011, 0.5, 0.6, 0.7];
        assert_eq!(bonferroni_rejections(&ps, 0.05), 1); // thr 0.01
        assert_eq!(holm_rejections(&ps, 0.05), 2); // 0.009<=.01, 0.011<=.0125, then stop
        assert_eq!(bonferroni_rejections(&[], 0.05), 0);
        assert_eq!(holm_rejections(&[], 0.05), 0);
    }
}
