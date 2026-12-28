# PREREG — seqe-guard 0.1.2: the bet cap for outside e-values

Written before the implementation, 2026-12-28. Governed by the Duet
Round 6 Q2 ruling: seqe-guard carries the same guard as a few lines of
its own code, with a pointer to `e-process`. It has no dependencies,
and a one-line transform does not justify adding one — so the guard is
re-implemented here, not imported.

## The hole being closed

SeqE-Guard's product is the load-bearing quantity: an e-value of
exactly `0` in `A ∪ U` makes the product zero and freezes further
increments forever (the already-earned bound is kept). That is
mathematically correct for an intersection containing that index — and
operationally it means one bad sample, e.g. a `Threshold` calibrator
returning exactly `0`, or an outside e-value that underflowed, blinds
the procedure to every later discovery. The unguarded procedures
(`observe_e`, `observe_log_e`, `observe_p`) keep exactly that
behaviour; it is the mathematically exact SeqE-Guard of Fischer &
Ramdas and it does not change.

## What ships (additive only, nothing default-on)

- `guarded_e(e, eps)` / `guarded_log_e(log_e, eps)` — the bet cap
  `ẽ = (1 − ε)·e + ε`, the log form computed with log-sum-exp.
  `ẽ ≥ ε` always.
- `SeqEGuard::observe_e_guarded(e, eps, include)` and
  `SeqEGuard::observe_log_e_guarded(log_e, eps, include)` — observe
  with each incoming e-value capped before it enters the product.
- `DEFAULT_GUARD_EPS = 0.0089` — a documented *suggestion* (same value
  and reasoning as `e-process` 0.1.3: `−log10(0.0089) ≈ 2.05`, so the
  worst single-step loss is ≈ 2.05 dex). ε must be fixed before the
  stream is seen.
- The Python and TypeScript ports get the same helpers
  (`guarded_e` / `guardedE`, `observe_e_guarded` / `observeEGuarded`)
  so the ports stay in lockstep with the Rust crate.

Validity: a guarded e-value is an e-value (convex mixture with the
constant e-value 1), and conditional validity is preserved, so the
simultaneous guarantee applies to a guarded stream exactly as to an
unguarded one — with the guarded e-values as the input. What the guard
buys is survival, not a stronger guarantee: after a zero, the guarded
product drops by at most `−log10 ε` dex instead of freezing.

## The shipped tests (`tests/guard.rs`, written with this document)

1. `guarded_e(0, ε) = ε` exactly; `guarded_e(e, ε) = (1−ε)e + ε` on a
   grid; invalid ε (`0`, `1`, negative, NaN) is a typed error.
2. Worst single-step drop of a guarded factor is `≤ −log10 ε`
   (≤ 2.05 dex at paper 13's ε = 0.01; ≤ 2.06 at ε = 0.0089).
3. The freeze, and the survival: a stream that earns bound 1, then a
   zero, then two large e-values — unguarded stays at bound 1 forever
   (existing behaviour, pinned); guarded reaches bound 2.
4. Unguarded behaviour unchanged: the pre-existing test suite passes
   untouched.

## Wording rule (binding, Duet §8 A2)

The guard section of the README leads with the failure (one bad sample
freezes the naive product) and its cost, and calls the guard a **bet
cap**. The word "immunity" does not headline anything.
