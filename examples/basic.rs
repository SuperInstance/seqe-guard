//! Streaming p-values into SeqE-Guard and querying subsets post hoc.
//! Run: `cargo run --example basic`

use seqe_guard::{Calibrator, SeqEGuard};

fn main() {
    let mut guard = SeqEGuard::new(0.05).unwrap();

    // A stream of p-values (say, A/B tests or gene knockouts arriving
    // over time). Query path: include a hypothesis when p <= 0.01.
    let p_values = [
        0.42, 0.001, 0.87, 0.0002, 0.003, 0.71, 0.008, 0.55, 0.0009, 0.31,
    ];
    for (t, &p) in p_values.iter().enumerate() {
        let d = guard
            .observe_p(p, Calibrator::Kappa(0.5), p <= 0.01)
            .unwrap();
        println!(
            "t={:2} p={:<7} queried={:2}  at least {d} true discoveries among queried",
            t + 1,
            p,
            guard.queried_size()
        );
    }

    println!(
        "\nFinal: |S|={}, d={}, FDP <= {:.3} (simultaneous, 95%)",
        guard.queried_size(),
        guard.bound(),
        guard.fdp_upper_bound().unwrap()
    );

    // Post-hoc subsets — chosen after seeing all the data, same guarantee.
    for subset in [&[1usize, 3][..], &[3, 8][..], &[0, 1, 2, 3, 4][..]] {
        let d = guard.true_discovery_lower_bound(subset).unwrap();
        println!("subset {subset:?}: at least {d} true discoveries");
    }

    // Paper Example 2: many weak signals no per-hypothesis method can see.
    let mut guard = SeqEGuard::new(0.05).unwrap();
    for _ in 0..300 {
        guard.observe_e(0.9, false).unwrap();
    }
    for _ in 0..700 {
        guard.observe_e(1.1, true).unwrap();
    }
    println!(
        "\nWeak signals (300x E=0.9, 700x E=1.1): at least {} of the 700 queried are true discoveries",
        guard.bound()
    );
}
