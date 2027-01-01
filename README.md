# seqe-guard

**SeqE-Guard: online closed testing with sequential e-values — simultaneous
true-discovery lower bounds for arbitrary, data-adaptively chosen query sets.**

Rust crate (zero dependencies), with Python and TypeScript ports in this repo.
An independent implementation of the procedure of Fischer & Ramdas,
*"Admissible online closed testing must employ e-values"*
([arXiv:2407.15733](https://arxiv.org/abs/2407.15733)) — not the authors' code.
(The paper's own simulation code is at
[github.com/fischer23/online_true_discovery](https://github.com/fischer23/online_true_discovery).)

![SeqE-Guard on ten p-values: the e-value of each, and the running log product that certifies a discovery each time it reaches ln 20](docs/figures/stream.svg)

**New here?** Read [the idea, from intuition to equations](#the-idea-from-intuition-to-equations)
first (it starts from betting, shared with the sibling crates `e-fixed` and
`e-process`), then [when to reach for it](#when-to-reach-for-it).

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

## The idea, from intuition to equations

### The intuition: betting against the null

*This section is shared, word for word, by the three evidence crates
(`e-fixed`, `e-process`, `seqe-guard`).*

Someone claims a coin is fair; you suspect it favours heads. Instead of
computing a p-value, bet against the claim. Start with wealth 1. Before each
toss, stake part of your current wealth on heads at the odds the claim calls
fair. If the claim is true, no betting strategy can be expected to make money:
your wealth is a fair game at best. If the claim is false, a sensible strategy
grows your wealth multiplicatively. So **wealth is evidence**: it measures how
badly the claim would lose to you, and a wealth of 1/α is evidence at level α.

The guarantee that makes this useful is **Ville's inequality** (1939): wealth
that starts at 1 and is a fair game (or worse) under the claim ever reaches
1/α with probability at most α. "Ever" is the point. You may look after every
observation and stop the first time wealth reaches 1/α, or stop for any other
reason, and the false-alarm rate is still at most α. A classical p-value has
no such property: checked after every observation, it eventually dips below α
even when the claim is true.

The words, made precise:

- An **e-value** is a number E ≥ 0 whose expected value under the null is at
  most 1. Markov's inequality gives P(E ≥ 1/α) ≤ α.
- A **test supermartingale** is wealth W₀ = 1, W_t ≥ 0, with
  E[W_t | past] ≤ W_{t−1} under the null. Its value at any stopping time is an
  e-value (**optional stopping**), and Ville's inequality says
  P(W_t ≥ 1/α for some t) ≤ α.
- A **bet cap** bounds what one observation can cost before any data is seen:
  if every factor W_t / W_{t−1} is at least ε > 0, no single bad sample can wipe
  out the evidence.

| | `e-fixed` | `e-process` | `seqe-guard` |
|---|---|---|---|
| Question | one stream of wins and losses: is the win rate above 1/2? | one stream of values in [0, 1]: is the mean m, and where is it? | many hypotheses arriving over time: how many of the ones I pick are real? |
| Wealth kept as | `i64`, log2 in Q16, tables rounded down | `f64` log-wealth | `f64` log of a product of your e-values |
| Bet | fixed fraction λ = k/16 | adaptive (aGRAPA, plug-in) or fixed | you supply e-values (or p-values and a calibrator) |
| Answer | `ACCEPT` / `REFUSE-EVIDENCE` with a certificate | e-value, anytime p-value, confidence sequence | lower bound on true discoveries in any chosen set |
| Bet cap | built in: a loss costs at most −log2(1 − k/16) bits, at most 4 | every factor ≥ 1 − c inside; `guarded(ε)` for outside e-values | `observe_*_guarded(ε)` for outside e-values |
| Runs on | `no_std`, no float, no allocation | `std` | `std`; Python and TypeScript ports |
| Pick it when | bits must replay exactly, or there is no FPU | you want general sequential statistics | you test many things and choose what to report after looking |


### From one bettor to many hypotheses: closed testing

Give every set `I` of hypotheses its own bettor, whose wealth after step `t`
is the product of the e-values of the members of `I` seen so far. If every
hypothesis in `I` is a true null, that wealth is a test supermartingale, so
by Ville's inequality the chance that it *ever* reaches `1/α` is at most `α`.
Call `I` **rejected** once its bettor has reached `1/α`.

Now look at one particular set: `I₀`, all the true nulls. With probability
at least `1 − α` its bettor never reaches `1/α`, so `I₀` is never rejected.
On that one event, for every query set `S` at every time,
`|S ∩ I₀| ≤ max{ |S ∩ I| : I not rejected }`, so the number of true
discoveries in `S` is at least

```text
d(S) = |S| − max{ |S ∩ I| : I not (yet) rejected }.
```

That is **closed testing** (Marcus, Peritz and Gabriel 1976; Goeman and
Solari 2011 for true-discovery bounds; cited from memory). One event of
probability at least `1 − α` covers every `S` and every time, which is why
the guarantee is simultaneous and why choosing `S` after looking costs
nothing. Read `d(S)` as: how many members of `S` survive the most charitable
explanation, the largest set of hypotheses that could all be null and whose
bettor has stayed poor. That explanation happily includes every hypothesis
*outside* `S` with an e-value below 1, since each one lowers the product;
that is the set `U` of the algorithm below, and the drag it causes is the
price of post-hoc freedom.

There are `2^t` sets `I`. The paper's Theorem 3.1 shows that one pass with
one running product gives exactly the same `d(S)`; this crate checks that
against brute force on 600 random small instances.

| Statement | Status |
|---|---|
| The product of sequential e-values over a set of true nulls is a test supermartingale | proven: `E[E_t | past] ≤ 1` for each null factor, and conditional expectations telescope |
| Ville: that product ever reaches `1/α` with probability at most `α` | theorem (Ville 1939; cited from memory) |
| The bound holds simultaneously for every `S` and every time | proven above (closed testing), given the two lines before |
| The linear shortcut equals closed testing over all `2^t` sets | theorem of the paper (Theorem 3.1, not re-proven here); tested equal on 600 random instances with `n ≤ 9` (`tests/simulations.rs`) |
| Validity in practice | tested: global null, `P(d > 0) = 0.0253` over 10,000 runs; post-hoc subsets 0.0283 over 4,000 (below) |
| A bet-capped e-value is still an e-value | proven: a fixed mixture with the constant e-value 1; tested, null violation rate 0.0103 (below) |

### A worked example, by hand

The ten p-values of `examples/basic.rs`, through the `Kappa(0.5)` calibrator
(`E = 0.5/√p`), querying `p ≤ 0.01`. `A` holds the queried e-values not yet
spent and `U` the unqueried ones below 1 (see [the algorithm](#the-algorithm-linear-shortcut-vs-exponential-closed-testing)).
The product column is `ln Π_{i ∈ A ∪ U} E_i` after the step's entry and
before any spend; printed by
`cargo run --release --example simulations -- md`:

| t | p | E = 0.5/√p | joins S? | ln Π over A ∪ U | reaches ln 20 = 2.996? | d |
|---:|---:|---:|---|---:|---|---:|
| 1 | 0.42 | 0.772 | no (E < 1: joins U) | -0.259 | (not queried) | 0 |
| 2 | 0.001 | 15.811 | yes | 2.501 | no | 0 |
| 3 | 0.87 | 0.536 | no (E < 1: joins U) | 1.878 | (not queried) | 0 |
| 4 | 0.0002 | 35.355 | yes | 5.443 | **yes**: d + 1, spend the largest | 1 |
| 5 | 0.003 | 9.129 | yes | 4.089 | **yes**: d + 1, spend the largest | 2 |
| 6 | 0.71 | 0.593 | no (E < 1: joins U) | 0.807 | (not queried) | 2 |
| 7 | 0.008 | 5.590 | yes | 2.528 | no | 2 |
| 8 | 0.55 | 0.674 | no (E < 1: joins U) | 2.133 | (not queried) | 2 |
| 9 | 0.0009 | 16.667 | yes | 4.947 | **yes**: d + 1, spend the largest | 3 |
| 10 | 0.31 | 0.898 | no (E < 1: joins U) | 2.026 | (not queried) | 3 |

At `t = 4` the product reaches `ln 20`: one discovery is certified and the
largest e-value (35.4) leaves `A`. At `t = 5` the remaining 15.8 and the new
9.1 still clear the bar after paying for the two small e-values in `U`, so
`d = 2`. At `t = 7`, 9.1 and the new 5.6 fall short (2.528). At `t = 9`, 16.7 joins and `d = 3`: at least
three of the five queried hypotheses are real, with 95% confidence, so the
false discovery proportion of `S` is at most `1 − 3/5 = 0.4`.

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

By hand: the 300 unqueried `0.9`s all join `U`, so the product starts the
queried stretch at `300 · ln 0.9 = −31.608`. Each `1.1` adds
`ln 1.1 = 0.0953`, and the product first reaches `ln 20 = 2.996` at the
364th (`−31.608 + 364 · 0.0953 = 3.085`; 363 give 2.989). That certifies one
discovery and spends one `1.1`, leaving 363, so every later `1.1` brings it
back to 364 and certifies one more: `d = 1 + (700 − 364) = 700 − 363 = 337`.
The example prints `first discovery at step 664 (E = 1.1 number 364); final
d = 337` (`cargo run --release --example simulations -- md`). And e-BH sees
nothing: it would need some `k` with the `k`-th largest e-value at least
`1000/(α·k)`, but that is above `1000/700 > 1.1` for every `k ≤ 700` and
every `α < 1`.

![The log product over 1,000 hypotheses falls to −31.6 over the 300 unqueried 0.9s, climbs back over the 1.1s, and from step 664 on every new 1.1 adds one to the bound, which ends at 337](docs/figures/weak.svg)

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
aggregates frequent mild evidence; `κ = 0.5` gives `d = 28.9` instead of
`55.2` on the first row, table below). Alternative p-values are `p = U^k` (`U` uniform;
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

![Mean certified counts for the four designs: true discoveries in S, SeqE-Guard's d, Holm, Bonferroni](docs/figures/power.svg)

**Which calibrator.** The same 2,000 runs of the first design, with the
query set `S = {E > 1}` for each calibrator
(`cargo run --release --example simulations -- md`):

| calibrator on `π₁=0.3, U⁴` | `S = {E > 1}` is `p <` | `\|S\|` | true in `S` | SeqE-Guard `d` |
|---|---:|---:|---:|---:|
| `Kappa(0.5)` | 0.2500 | 194 | 106 | 28.9 |
| `Kappa(0.8)` | 0.3277 | 229 | 114 | 55.2 |

`Kappa(0.8)` bets on frequent mild evidence, and here that is what the
alternatives look like; `Kappa(0.5)` bets harder on very small p-values and
certifies about half as many. The calibrator must be fixed before the data
(it defines the e-values); choosing it after looking at the results voids
the guarantee.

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

## When to reach for it

- **A stream of experiments or hypotheses** (A/B tests, model evaluations,
  feature flags, gene knockouts) where you will decide what to report after
  looking: `d(S)` holds for any `S` you pick, at any time.
- **Many weak signals.** The count bound was 2 to 10 times Holm's count in
  the designs above where signals are numerous and weak.
- **E-values that already exist**: likelihood ratios, betting e-values from
  `e-process`, an `e-fixed` monitor's final wealth (its log2 Q16 value times
  `ln 2` is a valid log e-value, since its rounding errs low), or p-values
  through a calibrator.

**Look elsewhere** if you need to name which hypotheses are real (Holm or
Bonferroni, or an online FWER method); for false discovery rate control of
one pre-committed rejection set (BH or e-BH); for one stream and one
hypothesis (`e-process`, or `e-fixed` in integers); and for e-values that are
only marginally valid and arbitrarily dependent (the paper's other
constructions, not implemented here).

**Cost.** Each `observe_*` is `O(log |A|)` (a max-heap) and allocates one
history entry; memory is `O(n)` for `n` hypotheses seen. Each post-hoc
`true_discovery_lower_bound` replays the stream: `O(n log n)` time, `O(n)`
memory. No dependencies; the Python and TypeScript ports are single files.

## How it fits the fleet

In the fleet math doc ("The mathematics under the fleet") this is row 7,
"E-processes and anytime validity, with a bet cap", applied to many
hypotheses at once: Ville's inequality on every intersection, and the bet
cap (`observe_*_guarded`, opt-in) so that one exact zero costs a stated
`−log10 ε` dex instead of the stream. `d(S)` is an honest quantity in the
doc's sense: a certified lower bound ("at least 3 of these 5"), never a point
estimate of how many are real, and it only ever grows as evidence arrives.
The sibling crates share the explanation above: `e-process` for one bounded
mean in `f64`, `e-fixed` for one binary stream in integers.

## What this version does and does not do

Checked against 0.1.3 on 2026-12-29 by the tests (Rust, Python and
TypeScript) and `examples/simulations.rs`:

1. **Corrected number.** The earlier README said `κ = 0.5` gives `d = 28.7`
   on the first power design; with the same seed and design the example
   prints 28.9 (table above).
2. **Cited, not re-checked:** the paper's looser bound `≥ 306` for Example 2
   and its Theorem 3.1 (the shortcut equals closed testing). The theorem is
   tested here on 600 instances with `n ≤ 9` only.
3. **The Holm and Bonferroni counts are offline.** They are computed on all
   500 p-values at the end, knowing `n`; an online method could not do that.
   The comparison favours them.
4. **The simulations use independent p-values.** The guarantee also covers
   adaptive designs where each e-value is valid given the past; no such
   design is simulated here.
5. **History grows with the stream.** Every log e-value is kept so that any
   subset can be queried later; there is no way to drop old history.
6. **It counts, it does not name.** `d(S)` says how many in `S` are real,
   not which ones (see Scope and caveats).
7. **"Linear time per query"** means one replay of the stream; each step is a
   heap operation, so a query is `O(n log n)` in the worst case.

## Reproduce the numbers and figures

```text
cargo test --release                                   # Rust tests, the README's code among them
cargo run --example basic                              # the usage example
cargo run --release --example simulations              # the simulation summary
cargo run --release --example simulations -- md        # every table in this README
cargo test --release -- --nocapture                    # the test-suite measurements quoted above
python3 docs/figures/make_figures.py                   # redraw the figures
python -m unittest discover -s python/tests            # Python port
(cd typescript && node --test "test/*.test.ts")        # TypeScript port
```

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
