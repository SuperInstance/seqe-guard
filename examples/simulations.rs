//! Simulation study printed as a table (same designs as tests/simulations.rs,
//! more replications). Run: `cargo run --release --example simulations`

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

fn main() {
    let alpha = 0.05;
    println!("SeqE-Guard simulations (alpha={alpha}, S={{E>1}})\n");

    // 1. Global null: bound must be 0 in >= 95% of runs.
    {
        let (n, reps) = (200, 10_000);
        let mut rng = Rng(0x5EED_0002);
        let mut violations = 0;
        for _ in 0..reps {
            let mut guard = SeqEGuard::new(alpha).unwrap();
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
        println!(
            "global null   n={n} reps={reps}: P(d>0) = {:.4}  (must be <= {alpha})",
            violations as f64 / reps as f64
        );
    }

    // 2. Many weak signals vs Bonferroni/Holm. Kappa=0.8: bets on
    // frequent mild evidence, which is what aggregation needs.
    let kappa = 0.8f64;
    let qthr = kappa.powf(1.0 / (1.0 - kappa));
    for &(pi1, power) in &[(0.3f64, 4i32), (0.1, 4), (0.3, 2), (0.05, 8)] {
        let (n, reps) = (500, 2_000);
        let mut rng = Rng(0x5EED_0003);
        let (mut d, mut bonf, mut holm, mut truth, mut s, mut viol) =
            (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
        for _ in 0..reps {
            let mut guard = SeqEGuard::new(alpha).unwrap();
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
            bonf += bonferroni_rejections(&ps, alpha);
            holm += holm_rejections(&ps, alpha);
            if guard.bound() > true_in_s {
                viol += 1;
            }
        }
        let r = reps as f64;
        println!(
            "pi1={pi1} p_alt=U^{power} n={n}: |S|={:.0} true-in-S={:.0}  d={:.1}  Bonferroni={:.1}  Holm={:.1}  P(d>true)={:.4}",
            s as f64 / r,
            truth as f64 / r,
            d as f64 / r,
            bonf as f64 / r,
            holm as f64 / r,
            viol as f64 / r
        );
    }
    println!(
        "\nNote: d certifies a count of true discoveries inside S, not which ones;\n\
         Bonferroni/Holm certify individual rejections. The comparison shows\n\
         aggregation power, not a like-for-like replacement."
    );
}
