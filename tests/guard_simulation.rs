//! The bet cap (`guarded_log_e`, 0.1.2) in the settings that matter for SeqE-Guard:
//! it keeps the simultaneous guarantee, and one corrupted e-value no
//! longer freezes the bound. Scenarios were fixed before the first run.
//! `tests/guard.rs` pins the formula; this file measures the guarantee
//! (null validity) and the recovery at scale, which 0.1.2 argued but did
//! not test.

use seqe_guard::{guarded_log_e, Calibrator, SeqEGuard};

/// The guard fraction used throughout (worst single-step loss 2.00 dex).
const EPS: f64 = 0.01;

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

fn guarded(log_e: f64) -> f64 {
    guarded_log_e(log_e, EPS).unwrap()
}

#[test]
fn guarded_stream_keeps_validity_under_global_null() {
    // As `validity_under_global_null` in simulations.rs, with every
    // e-value guarded and the zero-producing Threshold calibrator, which
    // the guard makes usable.
    let alpha = 0.05;
    let (n, reps) = (200, 4000);
    let mut rng = Rng(0x5EED_0102);
    let mut violations = 0usize;
    for _ in 0..reps {
        let mut guard = SeqEGuard::new(alpha).unwrap();
        let mut queried = Vec::new();
        for i in 0..n {
            let p = rng.uniform();
            let include = p < 0.25;
            if include {
                queried.push(i);
            }
            let log_e = Calibrator::Threshold(0.25).log_e(p).unwrap();
            guard.observe_log_e(guarded(log_e), include).unwrap();
        }
        let mut violated = guard.bound() > 0;
        if !queried.is_empty() {
            violated |= guard.true_discovery_lower_bound(&queried).unwrap() > 0;
        }
        if violated {
            violations += 1;
        }
    }
    let rate = violations as f64 / reps as f64;
    println!("guarded null validity: violation rate {rate:.4} over {reps} reps");
    assert!(rate <= 0.065, "violation rate {rate}");
}

#[test]
fn one_corrupted_e_value_freezes_the_raw_bound_but_not_the_guarded_one() {
    // The power design of simulations.rs (n = 500, 30% false nulls with
    // p = U^4, Kappa(0.8), S = {E > 1}), plus one queried e-value of
    // exactly 0 at index 50 (a corrupted upstream result).
    let alpha = 0.05;
    let (n, reps, bad_at) = (500, 1000, 50);
    let mut rng = Rng(0x5EED_0103);
    let mut sums = [0usize; 4]; // raw clean, raw corrupted, guarded clean, guarded corrupted
    let mut truth_sum = 0usize;
    let mut violations = [0usize; 2]; // guarded clean, guarded corrupted
    for _ in 0..reps {
        let mut g = [
            SeqEGuard::new(alpha).unwrap(),
            SeqEGuard::new(alpha).unwrap(),
            SeqEGuard::new(alpha).unwrap(),
            SeqEGuard::new(alpha).unwrap(),
        ];
        let mut true_in_s = 0usize;
        for i in 0..n {
            let is_false_null = rng.uniform() < 0.3;
            let u = rng.uniform();
            let p = if is_false_null { u.powi(4) } else { u };
            let include = p < 0.8f64.powf(1.0 / 0.2) || i == bad_at;
            if include && is_false_null && i != bad_at {
                true_in_s += 1;
            }
            let clean = Calibrator::Kappa(0.8).log_e(p).unwrap();
            let corrupted = if i == bad_at {
                f64::NEG_INFINITY
            } else {
                clean
            };
            g[0].observe_log_e(clean, include).unwrap();
            g[1].observe_log_e(corrupted, include).unwrap();
            g[2].observe_log_e(guarded(clean), include).unwrap();
            g[3].observe_log_e(guarded(corrupted), include).unwrap();
        }
        for (s, x) in sums.iter_mut().zip(&g) {
            *s += x.bound();
        }
        truth_sum += true_in_s;
        // The corrupted hypothesis is counted as a true null: a bound
        // above the false nulls in S (index 50 excluded) is a violation.
        violations[0] += usize::from(g[2].bound() > true_in_s);
        violations[1] += usize::from(g[3].bound() > true_in_s);
    }
    let m = |x: usize| x as f64 / reps as f64;
    println!(
        "mean bound: raw clean {:.1}, raw corrupted {:.1}, guarded clean {:.1}, \
         guarded corrupted {:.1}; false nulls in S {:.1}; guarded violations {}/{} and {}/{}",
        m(sums[0]),
        m(sums[1]),
        m(sums[2]),
        m(sums[3]),
        m(truth_sum),
        violations[0],
        reps,
        violations[1],
        reps
    );
    // The raw bound freezes at the zero; the guarded one keeps most of
    // its clean value and costs little when nothing is corrupted.
    assert!(m(sums[1]) < 0.5 * m(sums[0]), "raw bound should freeze");
    assert!(
        m(sums[3]) > 0.8 * m(sums[2]),
        "guarded bound should survive"
    );
    assert!(m(sums[2]) > 0.9 * m(sums[0]), "guard should cost little");
    assert!(violations[0] as f64 / reps as f64 <= 0.08);
    assert!(violations[1] as f64 / reps as f64 <= 0.08);
}
