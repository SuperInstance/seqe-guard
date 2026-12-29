//! Simulation study printed as a table (same designs as tests/simulations.rs,
//! more replications). Run: `cargo run --release --example simulations`
//!
//! With `-- md` it prints the README's tables as markdown rows (checked
//! verbatim against README.md); with `-- json` it prints the data the
//! README's figures are drawn from (`docs/figures/make_figures.py`).

use seqe_guard::{bonferroni_rejections, holm_rejections, Calibrator, SeqEGuard};

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
}

const ALPHA: f64 = 0.05;
/// The four power designs: (pi1, alternative p = U^power).
const DESIGNS: [(f64, i32); 4] = [(0.3, 4), (0.1, 4), (0.3, 2), (0.05, 8)];

/// Section 1, global null: the bound must be 0 in >= 95% of runs.
fn global_null() -> (usize, usize, usize) {
    let (n, reps) = (200, 10_000);
    let mut rng = Rng(0x5EED_0002);
    let mut violations = 0;
    for _ in 0..reps {
        let mut guard = SeqEGuard::new(ALPHA).unwrap();
        for _ in 0..n {
            let p = rng.uniform();
            guard
                .observe_p(p, Calibrator::Kappa(0.5), p < 0.25)
                .unwrap();
        }
        if guard.bound() > 0 {
            violations += 1;
        }
    }
    (n, reps, violations)
}

/// Averages over replications for one design.
struct PowerRow {
    s: f64,
    truth: f64,
    d: f64,
    bonf: f64,
    holm: f64,
    viol: f64,
}

/// Section 2: many weak signals against Bonferroni and Holm, with the
/// calibrator Kappa(kappa) and the query set S = {E > 1}.
fn power(pi1: f64, power: i32, kappa: f64) -> PowerRow {
    let qthr = kappa.powf(1.0 / (1.0 - kappa));
    let (n, reps) = (500, 2_000);
    let mut rng = Rng(0x5EED_0003);
    let (mut d, mut bonf, mut holm, mut truth, mut s, mut viol) =
        (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
    for _ in 0..reps {
        let mut guard = SeqEGuard::new(ALPHA).unwrap();
        let mut ps = Vec::with_capacity(n);
        let mut true_in_s = 0;
        for _ in 0..n {
            let is_false = rng.uniform() < pi1;
            let u = rng.uniform();
            let p = if is_false { u.powi(power) } else { u };
            ps.push(p);
            if p < qthr && is_false {
                true_in_s += 1;
            }
            guard
                .observe_p(p, Calibrator::Kappa(kappa), p < qthr)
                .unwrap();
        }
        d += guard.bound();
        s += guard.queried_size();
        truth += true_in_s;
        bonf += bonferroni_rejections(&ps, ALPHA);
        holm += holm_rejections(&ps, ALPHA);
        if guard.bound() > true_in_s {
            viol += 1;
        }
    }
    let r = reps as f64;
    PowerRow {
        s: s as f64 / r,
        truth: truth as f64 / r,
        d: d as f64 / r,
        bonf: bonf as f64 / r,
        holm: holm as f64 / r,
        viol: viol as f64 / r,
    }
}

/// One step of a traced run: log e-value, included, log product of A ∪ U
/// after adding this step and before any spend, bound after the step.
struct Step {
    log_e: f64,
    include: bool,
    product: f64,
    bound: usize,
}

/// Observe a stream and record the quantity the algorithm compares with
/// ln(1/alpha) at every step. The pre-spend product is the product before
/// the step plus this step's log e-value if it enters A or U (Algorithm 1).
fn trace(stream: &[(f64, bool)]) -> Vec<Step> {
    let mut g = SeqEGuard::new(ALPHA).unwrap();
    let mut out = Vec::new();
    for &(log_e, include) in stream {
        let before = g.active_log_product();
        let product = if include || log_e < 0.0 {
            before + log_e
        } else {
            before
        };
        let bound = g.observe_log_e(log_e, include).unwrap();
        out.push(Step {
            log_e,
            include,
            product,
            bound,
        });
    }
    out
}

/// The README's basic example: ten p-values, Kappa(0.5), include p <= 0.01.
const BASIC_P: [f64; 10] = [
    0.42, 0.001, 0.87, 0.0002, 0.003, 0.71, 0.008, 0.55, 0.0009, 0.31,
];

fn basic_stream() -> Vec<(f64, bool)> {
    BASIC_P
        .iter()
        .map(|&p| (Calibrator::Kappa(0.5).log_e(p).unwrap(), p <= 0.01))
        .collect()
}

/// Paper Example 2: 300 x E = 0.9 (not queried), 700 x E = 1.1 (queried).
fn weak_stream() -> Vec<(f64, bool)> {
    let mut v = vec![(0.9f64.ln(), false); 300];
    v.extend(vec![(1.1f64.ln(), true); 700]);
    v
}

fn main() {
    let mode = std::env::args().nth(1).unwrap_or_default();
    match mode.as_str() {
        "md" => print_md(),
        "json" => print_json(),
        _ => print_plain(),
    }
}

/// The original report (unchanged since 0.1.0).
fn print_plain() {
    println!("SeqE-Guard simulations (alpha={ALPHA}, S={{E>1}})\n");
    let (n, reps, violations) = global_null();
    println!(
        "global null   n={n} reps={reps}: P(d>0) = {:.4}  (must be <= {ALPHA})",
        violations as f64 / reps as f64
    );
    for &(pi1, power_) in &DESIGNS {
        let r = power(pi1, power_, 0.8);
        println!(
            "pi1={pi1} p_alt=U^{power_} n=500: |S|={:.0} true-in-S={:.0}  d={:.1}  Bonferroni={:.1}  Holm={:.1}  P(d>true)={:.4}",
            r.s, r.truth, r.d, r.bonf, r.holm, r.viol
        );
    }
    println!(
        "\nNote: d certifies a count of true discoveries inside S, not which ones;\n\
         Bonferroni/Holm certify individual rejections. The comparison shows\n\
         aggregation power, not a like-for-like replacement."
    );
}

fn design_label(pi1: f64, power_: i32) -> String {
    let sup = match power_ {
        2 => "²",
        4 => "⁴",
        8 => "⁸",
        _ => "?",
    };
    // In DESIGNS the powers 2 and 8 each occur once.
    let note = match power_ {
        2 => " (very weak)",
        8 => " (sparse, strong)",
        _ => "",
    };
    format!("`π₁={pi1}, U{sup}`{note}")
}

/// The README's tables, as markdown rows.
fn print_md() {
    let (n, reps, violations) = global_null();
    println!(
        "global null n={n} reps={reps}: P(d>0) = {:.4}",
        violations as f64 / reps as f64
    );
    println!();
    println!(
        "| Design | `\\|S\\|` | true in `S` | SeqE-Guard `d` | Bonferroni | Holm | `P(d > true)` |"
    );
    println!("|---|---:|---:|---:|---:|---:|---:|");
    for &(pi1, power_) in &DESIGNS {
        let r = power(pi1, power_, 0.8);
        let best = r.d.max(r.bonf).max(r.holm);
        let cell = |v: f64| {
            if v == best {
                format!("**{v:.1}**")
            } else {
                format!("{v:.1}")
            }
        };
        println!(
            "| {} | {:.0} | {:.0} | {} | {} | {} | {:.4} |",
            design_label(pi1, power_),
            r.s,
            r.truth,
            cell(r.d),
            cell(r.bonf),
            cell(r.holm),
            r.viol
        );
    }

    println!();
    println!("| calibrator on `π₁=0.3, U⁴` | `S = {{E > 1}}` is `p <` | `\\|S\\|` | true in `S` | SeqE-Guard `d` |");
    println!("|---|---:|---:|---:|---:|");
    for kappa in [0.5f64, 0.8] {
        let r = power(0.3, 4, kappa);
        println!(
            "| `Kappa({kappa})` | {:.4} | {:.0} | {:.0} | {:.1} |",
            kappa.powf(1.0 / (1.0 - kappa)),
            r.s,
            r.truth,
            r.d
        );
    }

    println!();
    println!("| t | p | E = 0.5/√p | joins S? | ln Π over A ∪ U | reaches ln 20 = 2.996? | d |");
    println!("|---:|---:|---:|---|---:|---|---:|");
    for (i, (st, p)) in trace(&basic_stream()).iter().zip(BASIC_P).enumerate() {
        let enters = st.include || st.log_e < 0.0;
        let prod = if enters {
            format!("{:.3}", st.product)
        } else {
            "(unchanged)".to_string()
        };
        let cross = if !st.include {
            "(not queried)"
        } else if st.product >= (1.0 / ALPHA).ln() {
            "**yes**: d + 1, spend the largest"
        } else {
            "no"
        };
        println!(
            "| {} | {p} | {:.3} | {} | {prod} | {cross} | {} |",
            i + 1,
            st.log_e.exp(),
            if st.include {
                "yes"
            } else {
                "no (E < 1: joins U)"
            },
            st.bound
        );
    }

    println!();
    let w = trace(&weak_stream());
    let first = w.iter().position(|s| s.bound > 0).unwrap() + 1;
    println!(
        "weak signals: ln product after the 300 E = 0.9: {:.3}; first discovery at step {first} (E = 1.1 number {}); final d = {}",
        w[299].product,
        first - 300,
        w.last().unwrap().bound
    );
}

fn print_json() {
    let mut out = String::from("{");
    let b = trace(&basic_stream());
    let rows: Vec<String> = b
        .iter()
        .map(|s| {
            format!(
                "[{:.5},{},{:.5},{}]",
                s.log_e,
                u8::from(s.include),
                s.product,
                s.bound
            )
        })
        .collect();
    out += &format!("\"basic\":[{}],", rows.join(","));
    let w = trace(&weak_stream());
    let prod: Vec<String> = w.iter().map(|s| format!("{:.4}", s.product)).collect();
    let bound: Vec<String> = w.iter().map(|s| s.bound.to_string()).collect();
    out += &format!(
        "\"weak_product\":[{}],\"weak_bound\":[{}],",
        prod.join(","),
        bound.join(",")
    );
    let rows: Vec<String> = DESIGNS
        .iter()
        .map(|&(pi1, power_)| {
            let r = power(pi1, power_, 0.8);
            format!(
                "[{pi1},{power_},{:.4},{:.4},{:.4},{:.4},{:.4}]",
                r.s, r.truth, r.d, r.bonf, r.holm
            )
        })
        .collect();
    out += &format!(
        "\"power\":[{}],\"ln_threshold\":{:.6}}}",
        rows.join(","),
        (1.0 / ALPHA).ln()
    );
    println!("{out}");
}
