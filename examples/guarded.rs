//! The bet cap: one bad sample freezes the naive product; the guarded
//! stream survives it.
//!
//! Narrated example for seqe-guard 0.1.2. The unguarded procedure is
//! the mathematically exact SeqE-Guard, and its product has an
//! absorbing zero: an e-value of exactly 0 — an underflow, a
//! `Threshold` calibrator doing what it is designed to do — freezes
//! further increments forever. The already-earned bound is kept, but
//! no later evidence, however strong, can raise it.
//!
//! The guarded observe paths cap each incoming factor at
//! `ẽ = (1 − ε)·e + ε ≥ ε` (a bet cap: the factor is mixed with the
//! no-bet factor 1), so the zero costs `-log10 ε` dex instead of the
//! whole stream. Same value and reasoning as the `e-process` crate's
//! `EValue::guarded`, where the guard's pre-registered verdict rule
//! is the shipped test. Run with: `cargo run --example guarded`.

use seqe_guard::SeqEGuard;

fn main() -> Result<(), seqe_guard::Error> {
    // Unguarded: bound 1 is earned, the zero lands, and two enormous
    // e-values afterwards change nothing.
    let mut g = SeqEGuard::new(0.05)?;
    println!(
        "unguarded: bound after E=100:  {}",
        g.observe_e(100.0, true)?
    );
    println!("unguarded: bound after E=0:    {}", g.observe_e(0.0, true)?);
    println!(
        "unguarded: bound after E=1000: {}",
        g.observe_e(1000.0, true)?
    );
    println!(
        "unguarded: bound after E=1000: {}",
        g.observe_e(1000.0, true)?
    );
    println!("unguarded: active log product = {}", g.active_log_product());

    // Guarded at eps = 0.01 (worst single-step loss 2.00 dex): the
    // zero costs a factor of 0.01, and the stream goes on to certify
    // a second discovery.
    let eps = 0.01;
    let mut g = SeqEGuard::new(0.05)?;
    println!(
        "guarded:   bound after E=100:  {}",
        g.observe_e_guarded(100.0, eps, true)?
    );
    println!(
        "guarded:   bound after E=0:    {}",
        g.observe_e_guarded(0.0, eps, true)?
    );
    println!(
        "guarded:   bound after E=1000: {}",
        g.observe_e_guarded(1000.0, eps, true)?
    );
    println!(
        "guarded:   bound after E=1000: {}",
        g.observe_e_guarded(1000.0, eps, true)?
    );
    println!(
        "guarded:   active log product = {:.2}",
        g.active_log_product()
    );
    Ok(())
}
