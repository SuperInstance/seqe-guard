# Changelog

## 0.1.4 (2027-01-01)

Docs-only release; no code change from 0.1.3. The README, which is also the
crate's front page on docs.rs and crates.io, now explains the math behind the crate from
the intuition to the exact statements, with figures, references, runnable examples and the
numbers those examples print.

## 0.1.3 — 2026-12-29

Patch release on top of 0.1.2. No public API change; one numerical fix.

### Fixed
- `guarded_log_e` (and so `observe_e_guarded` / `observe_log_e_guarded`)
  computed `ln(1 − ε)` and the final `ln(1 + x)` without `ln_1p`. The
  Rust crate already disagreed with its own Python port on the first
  term, and both lost most digits of `ε` when `ε` is tiny (relative
  error ~1e-13 at `ε = 1e-15`, `log_e = −0.001`). All three ports now
  use the same `log1p` form, pinned by the same two reference cases.
  At the suggested `ε` (0.0089, 0.01) results change by at most a few
  ulps.
- 0.1.2 failed its own CI: `cargo fmt --check` rejected
  `examples/guarded.rs` and `tests/guard.rs`. Formatted.
- The manifest's `homepage` repeated `repository`, which Cargo now
  warns about. Removed.

### Added
- `tests/guard_simulation.rs`: the guarantee 0.1.2 argued but did not
  test. Under the global null, with every e-value guarded at ε = 0.01
  and the zero-producing `Threshold(0.25)` calibrator, the violation
  rate is 0.0103 over 4,000 seeded runs (α = 0.05). In the README's
  power design with one queried e-value of exactly 0 at index 50, the
  mean bound over 1,000 runs is 3.6 raw and 47.8 guarded (54.7 raw
  without the zero, 54.8 guarded), with 0 violations.
- Unit tests: the guard against its closed form from `e = 0` to `1e12`,
  NaN `eps` refused with `InvalidGuardEps`, and the tiny-ε precision
  cases.
- The README is compiled and run as a doctest (the formula block is now
  marked `text`), so its Rust example can no longer drift from the API.
- `rust-version = "1.70"`, checked with `cargo +1.70.0 test`; CI now
  runs the MSRV build and `cargo doc` with warnings denied.
- Python and TypeScript ports bumped to 0.1.3 with the same fix and test.

## 0.1.2 — 2026-12-28

- Bet cap for outside e-values: `guarded_e`, `guarded_log_e`,
  `SeqEGuard::observe_e_guarded`, `SeqEGuard::observe_log_e_guarded`,
  `DEFAULT_GUARD_EPS = 0.0089`, `Error::InvalidGuardEps`; the same
  helpers in the Python and TypeScript ports. `tests/guard.rs`,
  `examples/guarded.rs`, `docs/PREREG.md`, `docs/CLAIM-AUDIT.md`.

## 0.1.1

- `CONTRACT.md` and a patch bump.

## 0.1.0

- SeqE-Guard (Fischer & Ramdas, arXiv:2407.15733) with Python and
  TypeScript ports.
