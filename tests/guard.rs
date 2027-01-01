//! Tests for the 0.1.2 bet cap, written with `docs/PREREG.md` before
//! the implementation. The unguarded procedures keep their exact
//! behaviour (a zero freezes the product); the guarded observe paths
//! cap each incoming e-value at `ẽ = (1 − ε)·e + ε ≥ ε` so one bad
//! sample costs at most `−log10 ε` dex instead of freezing the stream.

use seqe_guard::{guarded_e, guarded_log_e, SeqEGuard, DEFAULT_GUARD_EPS};

#[test]
fn guarded_formula_and_validation() {
    assert_eq!(guarded_e(0.0, 0.01).unwrap(), 0.01);
    for &e in &[0.0, 0.25, 1.0, 1.5, 20.0, 1e6] {
        let g = guarded_e(e, 0.01).unwrap();
        let want = 0.99 * e + 0.01;
        assert!(
            (g - want).abs() <= 1e-12 * want.max(1.0),
            "guarded_e({e}) = {g}"
        );
    }
    // Log form agrees with the natural form, and tames both infinities:
    // e = 0 maps to exactly ln eps; e = +inf stays +inf.
    assert_eq!(
        guarded_log_e(f64::NEG_INFINITY, 0.01).unwrap(),
        0.01f64.ln()
    );
    assert_eq!(guarded_log_e(f64::INFINITY, 0.01).unwrap(), f64::INFINITY);
    for &bad in &[0.0, 1.0, -0.5, f64::NAN, f64::INFINITY] {
        assert!(guarded_e(1.0, bad).is_err(), "eps {bad} must fail");
        assert!(guarded_log_e(0.0, bad).is_err(), "eps {bad} must fail");
    }
    assert!(guarded_e(-1.0, 0.01).is_err());
    assert!(guarded_e(f64::NAN, 0.01).is_err());
}

#[test]
fn worst_single_step_drop_is_capped() {
    // A guarded factor is at least eps, so as a multiplier of the
    // running product it can cost at most -log10(eps) dex.
    for &(eps, bound) in &[(0.01f64, 2.05f64), (DEFAULT_GUARD_EPS, 2.06)] {
        assert_eq!(DEFAULT_GUARD_EPS, 0.0089);
        let worst = -guarded_e(0.0, eps).unwrap().log10();
        assert!(worst <= bound, "eps {eps}: worst drop {worst} dex");
        assert!((worst - (-eps.log10())).abs() < 1e-12);
    }
}

#[test]
fn zero_freezes_unguarded_and_guarded_survives() {
    // Unguarded (existing behaviour, pinned): bound 1 earned, then a
    // zero freezes the product; no later evidence can move it.
    let mut g = SeqEGuard::new(0.05).unwrap();
    assert_eq!(g.observe_e(100.0, true).unwrap(), 1);
    assert_eq!(g.observe_e(0.0, true).unwrap(), 1);
    assert_eq!(g.observe_e(1000.0, true).unwrap(), 1);
    assert_eq!(g.observe_e(1000.0, true).unwrap(), 1);
    assert_eq!(g.active_log_product(), f64::NEG_INFINITY);

    // Guarded at paper 13's eps: the zero costs a factor of eps, and
    // the stream goes on to earn a second discovery.
    let mut g = SeqEGuard::new(0.05).unwrap();
    assert_eq!(g.observe_e_guarded(100.0, 0.01, true).unwrap(), 1);
    assert_eq!(g.observe_e_guarded(0.0, 0.01, true).unwrap(), 1);
    assert!(g.active_log_product().is_finite());
    assert_eq!(g.observe_e_guarded(1000.0, 0.01, true).unwrap(), 1);
    assert_eq!(g.observe_e_guarded(1000.0, 0.01, true).unwrap(), 2);

    // Same via the log-domain entry point.
    let mut g = SeqEGuard::new(0.05).unwrap();
    assert_eq!(g.observe_log_e_guarded(100f64.ln(), 0.01, true).unwrap(), 1);
    assert_eq!(
        g.observe_log_e_guarded(f64::NEG_INFINITY, 0.01, true)
            .unwrap(),
        1
    );
    assert_eq!(
        g.observe_log_e_guarded(1000f64.ln(), 0.01, true).unwrap(),
        1
    );
    assert_eq!(
        g.observe_log_e_guarded(1000f64.ln(), 0.01, true).unwrap(),
        2
    );
}
