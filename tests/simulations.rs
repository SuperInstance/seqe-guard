//! Simulation tests: (1) the linear shortcut equals brute-force closed
//! testing over all 2^n intersections; (2) validity under the global null
//! (bound must not exceed true discoveries, i.e. must be 0, in >= 1-alpha
//! of runs); (3) power against Bonferroni/Holm under many weak signals.
//! All randomness is a fixed-seed SplitMix64, so results are reproducible.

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
        // In (0, 1): never exactly 0 or 1.
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
}

/// Brute-force closed testing: d(S) = |S| - max{|I ∩ S| : I not rejected},
/// where intersection I is rejected iff sup over t in I of the partial
/// product prod_{i in I, i <= t} E_i reaches 1/alpha (Ville).
fn brute_force_bound(log_es: &[f64], subset: &[bool], alpha: f64) -> usize {
    let n = log_es.len();
    let threshold = -alpha.ln();
    let mut max_unrejected_overlap = 0usize;
    for mask in 0..(1usize << n) {
        let mut partial = 0.0f64;
        let mut rejected = false;
        let mut overlap = 0usize;
        for i in 0..n {
            if mask & (1 << i) != 0 {
                partial += log_es[i];
                if partial >= threshold {
                    rejected = true;
                }
                if subset[i] {
                    overlap += 1;
                }
            }
        }
        if !rejected {
            max_unrejected_overlap = max_unrejected_overlap.max(overlap);
        }
    }
    subset.iter().filter(|&&b| b).count() - max_unrejected_overlap
}

#[test]
fn shortcut_equals_brute_force_closed_testing() {
    let mut rng = Rng(0x5EED_0001);
    for _trial in 0..600 {
        let n = 1 + (rng.next_u64() % 9) as usize;
        let log_es: Vec<f64> = (0..n).map(|_| rng.uniform() * 5.0 - 2.0).collect();
        let subset: Vec<bool> = (0..n).map(|_| rng.uniform() < 0.6).collect();
        let mut guard = SeqEGuard::new(0.05).unwrap();
        for (i, &le) in log_es.iter().enumerate() {
            guard.observe_log_e(le, subset[i]).unwrap();
        }
        let expected = brute_force_bound(&log_es, &subset, 0.05);
        assert_eq!(
            guard.bound(),
            expected,
            "log_es={log_es:?} subset={subset:?}"
        );
        // Post-hoc subset query must agree with the live path.
        let indices: Vec<usize> = (0..n).filter(|&i| subset[i]).collect();
        assert_eq!(
            guard.true_discovery_lower_bound(&indices).unwrap(),
            expected
        );
    }
}

#[test]
fn validity_under_global_null() {
    // All hypotheses true nulls: true discoveries in any S is 0, so any
    // bound d > 0 is a violation. Simultaneous guarantee: P(violation)
    // <= alpha = 0.05, even though S = {p < 0.25} is chosen from the data
    // and we also check several post-hoc subsets per run.
    let alpha = 0.05;
    let n = 200;
    let reps = 4000;
    let mut rng = Rng(0x5EED_0002);
    let mut violations = 0usize;
    let mut bound_sum = 0usize;
    for _ in 0..reps {
        let mut guard = SeqEGuard::new(alpha).unwrap();
        let mut queried = Vec::new();
        for i in 0..n {
            let p = rng.uniform();
            let include = p < 0.25; // E = 1/(2 sqrt p) > 1
            if include {
                queried.push(i);
            }
            guard.observe_p(p, Calibrator::Kappa(0.5), include).unwrap();
        }
        bound_sum += guard.bound();
        // Violation if the live bound OR any post-hoc subset bound > 0.
        let mut violated = guard.bound() > 0;
        if !queried.is_empty() {
            violated |= guard.true_discovery_lower_bound(&queried).unwrap() > 0;
            let half = &queried[..queried.len() / 2];
            violated |= guard.true_discovery_lower_bound(half).unwrap() > 0;
        }
        let all: Vec<usize> = (0..n).collect();
        violated |= guard.true_discovery_lower_bound(&all).unwrap() > 0;
        if violated {
            violations += 1;
        }
    }
    let rate = violations as f64 / reps as f64;
    println!(
        "null validity: violation rate {rate:.4} over {reps} reps (alpha={alpha}), mean bound {:.4}",
        bound_sum as f64 / reps as f64
    );
    // Deterministic seed; tolerance is ~4.6 standard errors above alpha.
    assert!(
        rate <= 0.065,
        "violation rate {rate} exceeds alpha + tolerance"
    );
}

#[test]
fn power_many_weak_signals_vs_bonferroni_holm() {
    // n=500, 30% false nulls with p = U^4 (weak-ish signals, mean p=0.2),
    // 70% true nulls with p ~ Uniform. Calibrator kappa=0.8 (kappa near 1
    // bets on frequent mild evidence and aggregates weak signals; kappa=0.5
    // gives d=28.7 on this design, still ~2x Holm). Query S = {E > 1},
    // i.e. p < kappa^(1/(1-kappa)) = 0.328.
    // SeqE-Guard certifies a *count* of true discoveries in S; Bonferroni
    // and Holm certify individual rejections. Both numbers are reported;
    // the count bound should be much larger, and must (simultaneously)
    // not exceed the actual number of false nulls in S except with
    // probability <= alpha.
    let alpha = 0.05;
    let n = 500;
    let reps = 1000;
    let mut rng = Rng(0x5EED_0003);
    let (mut d_sum, mut bonf_sum, mut holm_sum, mut true_in_s_sum, mut s_sum) =
        (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut violations = 0usize;
    for _ in 0..reps {
        let mut guard = SeqEGuard::new(alpha).unwrap();
        let mut p_values = Vec::with_capacity(n);
        let mut true_in_s = 0usize;
        for _ in 0..n {
            let is_false_null = rng.uniform() < 0.3;
            let u = rng.uniform();
            let p = if is_false_null { u.powi(4) } else { u };
            p_values.push(p);
            let include = p < 0.8f64.powf(1.0 / 0.2);
            if include && is_false_null {
                true_in_s += 1;
            }
            guard.observe_p(p, Calibrator::Kappa(0.8), include).unwrap();
        }
        d_sum += guard.bound();
        s_sum += guard.queried_size();
        true_in_s_sum += true_in_s;
        bonf_sum += bonferroni_rejections(&p_values, alpha);
        holm_sum += holm_rejections(&p_values, alpha);
        if guard.bound() > true_in_s {
            violations += 1;
        }
    }
    let (d, bonf, holm, truth, s) = (
        d_sum as f64 / reps as f64,
        bonf_sum as f64 / reps as f64,
        holm_sum as f64 / reps as f64,
        true_in_s_sum as f64 / reps as f64,
        s_sum as f64 / reps as f64,
    );
    println!(
        "power: |S|={s:.1} true-in-S={truth:.1} SeqE-Guard d={d:.1} \
         Bonferroni={bonf:.1} Holm={holm:.1} violations={violations}/{reps}"
    );
    assert!(d > 3.0 * holm, "expected count bound >> Holm rejections");
    assert!(d < truth, "bound should be conservative on average");
    assert!(
        violations as f64 / reps as f64 <= 0.08,
        "bound exceeded true discoveries too often: {violations}/{reps}"
    );
}
