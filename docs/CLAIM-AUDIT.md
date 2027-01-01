# Claim audit — seqe-guard 0.1.3 (2026-12-29)

## Changes in 0.1.3

| Claim | Status |
|---|---|
| Guarded e-values keep the simultaneous guarantee | was *proved, untested*; now also **tested**: `guarded_stream_keeps_validity_under_global_null` (violation rate 0.0103 ≤ 0.065 over 4,000 seeded runs) |
| A guarded stream survives one corrupted zero at scale | **tested**: `one_corrupted_e_value_freezes_the_raw_bound_but_not_the_guarded_one` (mean bound 3.6 raw vs 47.8 guarded; clean 54.7 / 54.8) |
| The three ports compute the same guard | was *untested* (Rust used `(1−ε).ln()`, the ports `log1p`); now the same expression in all three, pinned by the same reference cases in each test suite |
| README example compiles against the API | **tested** (README is a doctest) |
| MSRV 1.70 | **tested** (`cargo +1.70.0 test`, CI job) |

# Claim audit — seqe-guard 0.1.2 (2026-12-28)

Method (claim-debt rule, Duet Round 6 Q3): every capability and
number in the description, README, docs and linked paper is marked
**implemented + tested**, **implemented, untested**, or **absent**;
anything in the last two columns is debt, paid by a test or by
narrowing the text.

## New in 0.1.2 — the bet cap

| Claim | Status |
|---|---|
| `guarded_e` / `guarded_log_e` compute `(1−ε)·e + ε` (log form via log-sum-exp); `e = 0` → exactly `ε` (log: exactly `ln ε`); `+∞` stays `+∞` | implemented + tested in Rust (`tests/guard.rs`), Python and TypeScript ports (their test suites) |
| `observe_e_guarded` / `observe_log_e_guarded` floor each factor at ε; worst single-step loss ≤ `−log10 ε` (2.00 dex at ε = 0.01; ≤ 2.06 at the suggested 0.0089) | implemented + tested (`worst_single_step_drop_is_capped`, `zero_freezes_unguarded_and_guarded_survives`) |
| A zero freezes the unguarded product; the guarded stream survives the same sequence and earns a further discovery | implemented + tested (Rust, Python, TypeScript) + `examples/guarded.rs` |
| Guarded e-values keep the simultaneous guarantee (mixture with the constant e-value 1; conditional validity preserved) | proved (convex-mixture argument, README guard section); the underlying shortcut-vs-closed-testing equivalence is tested in `tests/simulations.rs` |
| Unguarded behaviour unchanged | the full pre-existing suite passes untouched |
| Ports carry the same guard | implemented + tested in all three (`guarded_e`/`guardedE`, `observe_e_guarded`/`observeEGuarded`); port versions bumped to 0.1.2 |
| Pointer to `e-process` for the verdict rule | text only; the rule itself is e-process 0.1.3's shipped test, not re-claimed here |

## Carried from 0.1.1 (re-checked, not re-measured)

| Claim | Status |
|---|---|
| Simultaneous `1 − α` true-discovery bound over all subsets and times | the paper's theorem (Fischer & Ramdas); implementation equivalence with brute-force closed testing tested on 600 small instances (`tests/simulations.rs`) |
| Paper Example 2 bound = 337 | unit test |
| Null validity rates 0.0253 / 0.0283; power table | `examples/simulations.rs` + simulation tests, seeded and reproducible; README labels the designs |
| Log-domain state; `e^1000` without overflow | unit test (`single_huge_e_value_certifies_one`) |
| Zero dependencies (Rust crate) | manifest |

## Debt found and paid in this release

- The 0.1.1 README and crate docs stated the zero-freeze as a caveat
  with only "prefer hedged calibrators" as the remedy, while the
  fleet's own guard existed in paper 13 but in no published crate.
  Paid: the guarded entry points above, in all three ports.
- `CONTRACT.md` predates the guard; updated by hand for 0.1.2.

## Explicitly NOT claimed

- No claim that the guarded stream is the paper's exact procedure:
  the README states the guarantee applies *with the guarded
  e-values as the input*. The unguarded path is the paper's
  Algorithm 1, unchanged.
- The word "immunity" does not headline anything in the README or
  docs; it appears only inside the internal wording-rule statements
  (PREREG.md) that ban it.
