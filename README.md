# seqe-guard

**SeqE-Guard: online closed testing with sequential e-values — simultaneous
true-discovery lower bounds for arbitrary, data-adaptively chosen query sets.**

Rust crate (zero dependencies), with Python and TypeScript ports in this repo.
An independent implementation of the procedure of Fischer & Ramdas,
*"Admissible online closed testing must employ e-values"*
([arXiv:2407.15733](https://arxiv.org/abs/2407.15733)) — not the authors' code.
(The paper's own simulation code is at
[github.com/fischer23/online_true_discovery](https://github.com/fischer23/online_true_discovery).)

## The problem

Hypotheses `H₁, H₂, …` arrive one by one — A/B tests, gene knockouts,
candidate signals — and decisions must be made in real time, without knowing
the future. At any moment you may pick a *query set* `S` of the hypotheses
seen so far — chosen **after looking at the data**, changed as often as you
like — and ask: *how many of these are certainly real?*

SeqE-Guard returns a lower bound `d(S)` on the number of true discoveries
(false nulls) in `S` such that

```text
P( d(S) ≤ |S ∩ I₁|  for every finite S, at every time ) ≥ 1 − α,
```

where `I₁` is the unknown set of false nulls. The guarantee is
**simultaneous over all query sets and all times**: peek, stop early,
cherry-pick `S`, query a thousand subsets — the error budget is not spent.
Equivalently, `FDP(S) ≤ 1 − d(S)/|S|` simultaneously for every `S` you
might report. This is strictly stronger than FDR control (which bounds an
expectation for one pre-committed rejection set) and different from FWER
control (which certifies individual hypotheses, at a steep power cost).

The paper's headline result is that this is not one option among many:
any admissible online procedure with a simultaneous true-discovery
guarantee *must* proceed through online closed testing with anytime-valid
intersection tests, which in turn must be built from test martingales —
sequential e-values. Even a procedure written purely in p-values implicitly
contains e-values and can be reconstructed (and improved) in e-value form.

## The input: sequential e-values

For each hypothesis you supply an **e-value** `E_t ≥ 0` with
`E[E_t | past] ≤ 1` whenever `H_t` is a true null. Large `E_t` is evidence
against `H_t`; `E_t ≥ 1/α` alone rejects at level `α` (Markov). The
conditioning is the "sequential" part: hypotheses, designs and e-value
constructions may adapt to previous data, as long as each new e-value is
valid conditional on the past (in practice: fresh data per hypothesis).
No further independence is needed — conditional expectations telescope, so
`∏_{t∈I} E_t` is an e-value for every intersection hypothesis `∩_{t∈I} H_t`,
and Ville's inequality turns the running product into an anytime-valid
intersection test.

Only have p-values? A **p-to-e calibrator** (decreasing `f` with `∫₀¹ f ≤ 1`)
applied to conditionally valid p-values yields sequential e-values.
This crate ships:

| Calibrator | `f(p)` | Notes |
|---|---|---|
| `Kappa(κ)`, `0<κ<1` | `κ · p^(κ−1)` | Vovk–Wang. `κ=0.5`: `1/(2√p)`. `κ→1` bets on frequent mild evidence — best for aggregating many weak signals. |
| `Log` | `−ln p` | `f(p) > 1` iff `p < 1/e`. |
| `Threshold(a)` | `1/a` if `p ≤ a`, else `0` | All-or-nothing. ⚠️ exact zeros freeze the product (below). |

## The algorithm: linear shortcut vs exponential closed testing

Closed testing over all `2^t` intersection hypotheses is exponential.
SeqE-Guard (Algorithm 1 of the paper, Theorem 3.1) computes *exactly the
same bounds* in one pass. Maintain a query path `S₁ ⊆ S₂ ⊆ …`, a bound `d`,
a set `A` of queried indices not yet "spent", and a set `U` of unqueried
indices whose e-value was `< 1`:

- Index `t` joins `S`: add it to `A`. If `∏_{i∈A∪U} E_i ≥ 1/α`, increment
  `d` by one and remove the largest e-value from `A` — it has paid for one
  certified discovery.
- Index `t` does not join `S` and `E_t < 1`: add it to `U`. Small e-values
  *outside* `S` drag the product down, because an intersection hypothesis
  that explains away the discoveries in `S` may include those indices too.
  That drag is the price of post-hoc freedom — and exactly what makes the
  bound simultaneous over all `S`.

Any subset `S` of the hypotheses seen so far can be queried after the fact
by replaying the stream with `S_t = S ∩ {1..t}` — linear time per query
(Corollary 3.2: all query paths simultaneously, same e-values).
All state is kept in the **log domain**: e-values of size `e^1000` and
products over millions of hypotheses neither overflow nor underflow.
The active set `A` is a max-heap, so each step costs `O(log |A|)`.

## The bet cap for outside e-values (0.1.2)

**One bad sample freezes the naive product.** The product above is the
load-bearing quantity, and it has an absorbing zero: a single e-value
of exactly 0 in `A ∪ U` — an underflowed plug-in score, a `Threshold`
calibrator returning the 0 it is designed to return — makes the
product zero forever. The already-earned bound is kept, but no later
evidence, however strong, can raise it: the procedure is blind to
every later discovery. That is mathematically correct for an
intersection containing that index, and operationally it means the
stream's worst sample decides whether it can ever learn anything
again.

The 0.1.2 fix is a **bet cap** for e-values fed in from outside:
`observe_e_guarded(e, eps, include)` and
`observe_log_e_guarded(log_e, eps, include)` replace each factor by
`ẽ = (1 − ε)·e + ε ≥ ε` before it enters the product, so the zero
costs `-log10 ε` dex instead of the whole stream. The cost is the
`(1 − ε)` stake tax on every ordinary factor: at the suggested
`DEFAULT_GUARD_EPS = 0.0089` the worst single-step loss is ≈ 2.05 dex;
at `ε = 0.01` it is exactly 2.00 dex. A guarded e-value is still an
e-value (a convex mixture with the constant e-value 1), and
conditional validity is preserved, so the simultaneous guarantee
applies to a guarded stream exactly as to an unguarded one, with the
guarded e-values as its input. `eps` must be fixed before the stream
is seen. The cap is opt-in — `observe_e` / `observe_log_e` /
`observe_p` are unchanged — and the Python and TypeScript ports carry
the same helpers (`guarded_e` / `guardedE`,
`observe_e_guarded` / `observeEGuarded`). Worked example:
`cargo run --example guarded`; tests: `tests/guard.rs` (formula) and
`tests/guard_simulation.rs` (measured, 0.1.3: guarded null violation
rate 0.0103 at α = 0.05; one corrupted zero drops the mean bound from
54.7 to 3.6 raw but only to 47.8 guarded).

The same guard, with its pre-registered verdict rule as the shipped
test (guarded min `log10 E > −300`; worst single-step drop ≤ 2.05 dex;
in-distribution cost ≤ 2%; steps-to-threshold inflation ≤ 25%), lives
in the [`e-process`](https://crates.io/crates/e-process) crate as
`EValue::guarded` / `EValue::guarded_product` (0.1.3). This crate
re-implements the same few lines rather than depending on it: it has
no dependencies, and a one-line transform does not justify one.

### Why it aggregates weak signals

Paper Example 2: `α = 0.05`, 300 e-values equal `0.9`, 700 equal `1.1`,
query `S = {E > 1}`. No per-hypothesis method sees anything (`E = 1.1` is
nowhere near `1/α = 20`; e-BH rejects nothing at any level). SeqE-Guard
certifies **at least 337 of the 700** are true discoveries (the paper
states the looser bound `≥ 306`). Multiplied evidence is the point:
`0.9³⁰⁰ · 1.1³⁶⁴ ≥ 20`.

## Usage

### Rust

```rust
use seqe_guard::{Calibrator, SeqEGuard};

let mut guard = SeqEGuard::new(0.05).unwrap();
// Stream p-values; query the ones that look interesting (p <= 0.01).
for &p in &[0.4, 0.001, 0.9, 0.0002, 0.003, 0.7] {
    guard.observe_p(p, Calibrator::Kappa(0.5), p <= 0.01).unwrap();
}
println!("at least {} true discoveries", guard.bound());
println!("FDP <= {:.3}", guard.fdp_upper_bound().unwrap());
// Any other subset, post hoc, same guarantee:
let d = guard.true_discovery_lower_bound(&[1, 3]).unwrap();
```

Direct e-values: `observe_e(e, include)`; log-domain: `observe_log_e(log_e, include)`.
Indices are 0-based in arrival order.

```sh
cargo add seqe-guard
cargo run --example basic
cargo run --release --example simulations
```

### Python (`python/`)

```python
from seqe_guard import SeqEGuard, kappa_calibrator

guard = SeqEGuard(0.05)
cal = kappa_calibrator(0.5)
for p in [0.4, 0.001, 0.9, 0.0002, 0.003, 0.7]:
    guard.observe_p(p, cal, include=p <= 0.01)
print(guard.bound, guard.true_discovery_lower_bound([1, 3]))
```

### TypeScript (`typescript/`, Node ≥ 22.6, zero dependencies)

```ts
import { SeqEGuard, kappaCalibrator } from "./src/index.ts";

const guard = new SeqEGuard(0.05);
const cal = kappaCalibrator(0.5);
for (const p of [0.4, 0.001, 0.9, 0.0002, 0.003, 0.7]) {
  guard.observeP(p, cal, p <= 0.01);
}
console.log(guard.bound, guard.trueDiscoveryLowerBound([1, 3]));
```

## Simulation evidence

Deterministic (fixed-seed SplitMix64), `α = 0.05`, `S = {E > 1}`.
Reproduce: `cargo run --release --example simulations` and
`cargo test --release -- --nocapture`.

**Validity under the global null** (all `n = 200` hypotheses true nulls,
p ~ Uniform, calibrator `κ = 0.5`; any `d > 0` is a violation):
`P(d > 0) = 0.0253` over 10,000 replications — inside the `α = 0.05`
budget, with the usual e-value conservatism. The test suite additionally
checks post-hoc subsets (the queried set, half of it, and all hypotheses)
in every replication: violation rate `0.0283` over 4,000 replications.

**Shortcut correctness**: on 600 random small instances (`n ≤ 9`), the
linear shortcut's bound equals brute-force closed testing over all `2^n`
intersections (with Ville suprema over partial products) every time.

**Power** (`n = 500`, 2,000 replications, calibrator `κ = 0.8` — near-1 κ
aggregates frequent mild evidence; `κ = 0.5` gives `d = 28.7` instead of
`55.2` on the first row). Alternative p-values are `p = U^k` (`U` uniform;
larger `k` = stronger signals), `π₁` = fraction of false nulls:

| Design | `\|S\|` | true in `S` | SeqE-Guard `d` | Bonferroni | Holm | `P(d > true)` |
|---|---:|---:|---:|---:|---:|---:|
| `π₁=0.3, U⁴` | 229 | 114 | **55.2** | 15.0 | 15.1 | 0.0000 |
| `π₁=0.1, U⁴` | 185 | 38 | **9.9** | 5.0 | 5.0 | 0.0000 |
| `π₁=0.3, U²` (very weak) | 201 | 86 | **15.7** | 1.5 | 1.5 | 0.0000 |
| `π₁=0.05, U⁸` (sparse, strong) | 177 | 22 | 7.5 | 7.9 | **8.0** | 0.0000 |

Honest reading: the count bound is 2–10× the Holm count when signals are
numerous and weak — the regime the method exists for — and slightly
*below* Holm when signals are sparse and strong, where per-hypothesis
certification is cheap. The bound is also conservative as a count
(`d ≈ 55` certified of `114` actual in row 1): simultaneity over all
subsets and times is a strong guarantee, and e-value methods pay for it.
And the comparison is not like-for-like: `d` certifies *how many*, Holm
certifies *which ones*. If you need named rejections, use Holm (or
intersect: report Holm's set, and use `d(S)` for larger exploratory sets).

## Scope and caveats

- **Implemented**: product SeqE-Guard for sequential (conditionally valid)
  e-values, p-to-e calibrators, arbitrary post-hoc subset queries, FDP
  bounds, Bonferroni/Holm counters for comparison.
- **Not implemented** (paper's further constructions): hedging/boosting of
  e-values, GRO e-values, and the separate procedures for exchangeable or
  arbitrarily dependent e-values. If your e-values are only marginally
  valid and arbitrarily dependent, the product is *not* a valid e-value
  and this procedure does not apply — conditional validity given the past
  is the load-bearing assumption.
- An e-value of exactly `0` in `A ∪ U` makes the product zero and freezes
  further increments (the already-earned bound is kept). This is
  mathematically correct — an intersection containing that index can never
  be rejected — and is why hedged calibrators that never return exactly 0
  (e.g. `Kappa`) are preferable to `Threshold` in practice. Where a zero
  would be an accident rather than evidence, the bet-capped entry points
  (above) floor each factor at `eps` so the stream survives it.
- One increment per included step, even for astronomical `E`: the largest
  active e-value is spent, and the remainder must re-earn the next
  discovery. That is Algorithm 1 as stated, and it matches brute-force
  closed testing in our tests.

## Citation

```bibtex
@misc{fischer2024admissible,
  author       = {Lasse Fischer and Aaditya Ramdas},
  title        = {Admissible online closed testing must employ e-values},
  year         = {2024},
  eprint       = {2407.15733},
  archivePrefix = {arXiv},
  url          = {https://arxiv.org/abs/2407.15733}
}
```

## License

MIT. See [LICENSE](LICENSE).
