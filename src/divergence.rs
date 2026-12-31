//! Divergence (kappa, substitutions per site) from the fraction of matching k-mers.

use serde::{Deserialize, Serialize};

/// Uniform divergence: a k-mer survives if none of its k sites changed, `P = (1 - kappa)^k`.
pub fn kappa_ud(match_rate: f64, k: usize) -> f64 {
    1.0 - match_rate.powf(1.0 / k as f64)
}

/// Codon-dominated divergence: only one site in three can change, `P = (1 - kappa)^(k/3)`.
pub fn kappa_cud(match_rate: f64, k: usize) -> f64 {
    1.0 - match_rate.powf(3.0 / k as f64)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Divergence {
    /// Mean fraction of a storm's usable clouds that match.
    pub match_rate: f64,
    /// Absent if nothing matched.
    pub kappa_ud: Option<f64>,
    pub kappa_cud: Option<f64>,
}

impl Divergence {
    pub fn new(match_rate: f64, k: usize) -> Self {
        let known = match_rate > 0.0;
        Divergence {
            match_rate,
            kappa_ud: known.then(|| kappa_ud(match_rate, k)),
            kappa_cud: known.then(|| kappa_cud(match_rate, k)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reproduces_the_values_in_the_paper() {
        assert!((kappa_ud(0.2869, 12) - 0.099).abs() < 5e-4);
        assert!((kappa_cud(0.2869, 12) - 0.268).abs() < 5e-4);
        assert_eq!(kappa_ud(1.0, 12), 0.0);
        assert_eq!(Divergence::new(0.0, 12).kappa_ud, None);
    }
}
