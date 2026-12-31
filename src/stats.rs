//! Summary statistics of the hits in one comparison.

use serde::{Deserialize, Serialize};

use crate::matching::Hit;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Stats {
    pub hits: usize,
    pub mean_matches: f64,
    /// Sample variance; absent for a single hit, where the original computed NaN.
    pub variance_matches: Option<f64>,
    pub max_matches: usize,
}

/// Uses the original's formulas in the original's order, so results are bit-identical.
/// Like the original, reports zeros when there are no hits.
pub fn summarize_compat(hits: &[Hit]) -> Stats {
    if hits.is_empty() {
        return Stats {
            hits: 0,
            mean_matches: 0.0,
            variance_matches: Some(0.0),
            max_matches: 0,
        };
    }
    let n = hits.len() as f64;
    let (mut sum, mut sum_sq, mut max) = (0.0, 0.0, 0);
    for hit in hits {
        let m = hit.matches as f64;
        sum += m;
        sum_sq += m * m;
        max = max.max(hit.matches);
    }
    let mean = sum / n;
    let population = sum_sq / n - mean * mean;
    Stats {
        hits: hits.len(),
        mean_matches: mean,
        variance_matches: (hits.len() > 1).then(|| population * n / (n - 1.0)),
        max_matches: max,
    }
}
