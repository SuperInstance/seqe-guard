# AGENTS.md — using `seqe-guard` without a tutor

Written for an AI agent (or a human's agent) picking up this crate
cold. Everything here is backed by a doc-test or an example that
runs in CI; if this file and the code ever disagree, the code and
its tests win — file the disagreement as a documentation bug.

## What this crate is for

Use it when hypotheses arrive one by one and you want, at any
moment, a lower bound `d(S)` on the number of **true discoveries**
in any query set `S` you choose *after seeing the data* — with the
bound holding simultaneously over all `S` and all times at level
`1 − α` (Fischer & Ramdas, arXiv:2407.15733; the linear-time
shortcut for online closed testing with sequential e-values).

Do not use it for a single hypothesis (use `e-process`), for named
per-hypothesis rejections (use Holm — this crate certifies *how
many*, not *which*), or when your e-values are only marginally
valid under arbitrary dependence (the product is then not an
e-value and the procedure does not apply).

## Decision tree

**What do you have?**

| Input | Entry point |
|---|---|
| E-values on the natural scale | `SeqEGuard::observe_e(e, include)` |
| Log e-values (huge/tiny magnitudes) | `SeqEGuard::observe_log_e(log_e, include)` — preferred |
| P-values, valid conditional on the past | `SeqEGuard::observe_p(p, calibrator, include)` |
| Outside e-values that can be exactly 0 or underflow | `observe_e_guarded(e, eps, include)` / `observe_log_e_guarded(log_e, eps, include)` |

**Which calibrator?** (p-values only)

| Situation | Calibrator |
|---|---|
| Many weak signals to aggregate | `Calibrator::Kappa(κ)` with `κ` near 1 (README simulation table) |
| General default | `Calibrator::Kappa(0.5)` = `1/(2√p)` |
| Simple, interpretable | `Calibrator::Log` (`−ln p`) |
| Hard threshold behaviour | `Calibrator::Threshold(a)` — **warning:** returns exact zeros, which freeze the unguarded product; pair it with the guarded entry points if later discoveries must remain reachable |

**Guarded or not?** The unguarded product is the mathematically
exact procedure and a zero factor freezes it forever (bound kept,
never raised). If a zero would be *evidence* (the intersection
really can never be rejected), stay unguarded. If a zero would be an
*accident* (underflow, a confidently-wrong outside score), cap each
factor with `eps` fixed in advance — `DEFAULT_GUARD_EPS = 0.0089`,
worst one-step loss ≈ 2.05 dex. The guard is opt-in; it is the same
bet cap as `e-process`'s `EValue::guarded`, re-implemented here
(this crate has no dependencies).

**Querying.** Live path: `.bound()` / `.fdp_upper_bound()`. Any
other subset, post hoc, same guarantee:
`.true_discovery_lower_bound(&[...])` (0-based indices, `O(seen)`
replay) / `.subset_fdp_upper_bound(&[...])`.

## Failure modes and remedies

| Symptom | Cause | Remedy |
|---|---|---|
| Bound stops rising and `active_log_product()` is `-inf` | A zero e-value entered `A ∪ U` unguarded; the product is frozen | Expected, exact behaviour. Restart is wrong (it would spend the guarantee twice); for future streams, use the guarded entry points where zeros are accidents |
| `Error::InvalidEValue` / `InvalidLogEValue` | Negative or NaN e-value (NaN log) | `+∞` is allowed (conclusive); fix the producer |
| `Error::InvalidGuardEps` | `eps ∉ (0, 1)` on a guarded entry point | Fix `eps` in `(0, 1)` before the stream; see `DEFAULT_GUARD_EPS` |
| `Error::InvalidCalibratorParameter` | `Kappa(κ)` with `κ ∉ (0, 1)`, or `Threshold(a)` with `a ∉ (0, 1]` | Stay in range |
| `Error::IndexOutOfRange` / `DuplicateIndex` | Post-hoc subset names an unseen or repeated index | Indices are 0-based over hypotheses *seen so far*; deduplicate |
| Bound far below the true count | Expected conservatism: simultaneity over all subsets and times is expensive (README power table) | Not a bug; if you need named rejections, report Holm's set alongside |
| Sparse, strong signals: Holm certifies more | Expected (README: SeqE-Guard is slightly below Holm there) | Use both: Holm for the named set, `d(S)` for exploratory sets |

## Recipes (copyable)

### 1. Stream p-values, query what looks interesting

See the crate doc example and `examples/basic.rs` (run in CI).

```rust
use seqe_guard::{Calibrator, SeqEGuard};
let mut guard = SeqEGuard::new(0.05)?;
for &p in &p_values {
    guard.observe_p(p, Calibrator::Kappa(0.5), p <= 0.01)?;
}
println!("at least {} true discoveries", guard.bound());
```

### 2. Outside e-values that must survive a zero

See `examples/guarded.rs` (runs in CI).

```rust
use seqe_guard::SeqEGuard;
let mut guard = SeqEGuard::new(0.05)?;
guard.observe_e_guarded(100.0, 0.01, true)?;
guard.observe_e_guarded(0.0, 0.01, true)?; // costs 2.00 dex, not the stream
```

### 3. Post-hoc subset query

```rust
let d = guard.true_discovery_lower_bound(&[1, 3])?;
let fdp = guard.subset_fdp_upper_bound(&[1, 3])?;
```

## Reading order

README (problem → input → algorithm → bet cap → simulations →
scope) → crate docs (`src/lib.rs`) → `docs/PREREG.md` (the 0.1.2
guard contract, written before the code) → `docs/CLAIM-AUDIT.md`.
Python (`python/`) and TypeScript (`typescript/`) ports mirror the
Rust API, guarded entry points included.
