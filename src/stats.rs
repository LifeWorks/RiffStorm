//! Summary statistics of the hits in one comparison.

use serde::{Deserialize, Serialize};

use crate::chain::Blocks;
use crate::config::Params;
use crate::divergence::Divergence;
use crate::kappa::{correct, Corrected};
use crate::matching::Hit;
use crate::significance::Significance;
use crate::storm::Storm;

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

/// Statistics of the default mode, based on distinct clouds instead of matched positions.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CloudStats {
    /// Storms too short or ambiguous to have a hit; not included in any other number.
    pub unsearchable_storms: usize,
    /// Clouds skipped because of `max_occurrences`.
    pub masked_clouds: usize,
    /// Expected number of hits between unrelated sequences.
    pub expected_random_hits: f64,
    pub storms_hit: usize,
    /// Fraction of storms with at least one hit; absent without storms.
    pub storms_hit_fraction: Option<f64>,
    /// Absent without hits.
    pub mean_clouds: Option<f64>,
    /// Sample variance; absent for fewer than two hits.
    pub variance_clouds: Option<f64>,
    pub max_clouds: usize,
    /// Mean over hits; absent without hits. Storms without a hit are ignored, so the
    /// divergence is underestimated.
    pub over_hits: Option<Divergence>,
    /// Mean over storms of the best hit, counting 0 for storms without one; absent without
    /// storms. Regions missing from the target count as divergence.
    pub over_storms: Option<Divergence>,
    /// Corrected for the threshold and for missing regions; absent without hits.
    pub corrected: Option<Corrected>,
    pub chained: Chained,
    /// Only with expanded clouds. All other numbers here are from seeds alone.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expanded: Option<Expanded>,
}

/// Statistics of the hits with expanded clouds, as in the table of hits.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Expanded {
    /// Variants used, over all clouds.
    pub variants: usize,
    pub expected_random_hits: f64,
    pub storms_hit: usize,
    pub storms_hit_fraction: Option<f64>,
}

impl Expanded {
    pub fn new(storms: &[Storm], hits: &[Hit], significance: &Significance) -> Self {
        // Hits are in order of storm.
        let storms_hit = hits.chunk_by(|a, b| a.storm == b.storm).count();
        Expanded {
            variants: storms.iter().flat_map(|s| &s.variants).map(Vec::len).sum(),
            expected_random_hits: significance.random_hits(),
            storms_hit,
            storms_hit_fraction: (!storms.is_empty())
                .then(|| storms_hit as f64 / storms.len() as f64),
        }
    }
}

/// Statistics of the collinear blocks. Each cloud counts once.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Chained {
    pub blocks: usize,
    /// Fraction of the clouds that lie in blocks; absent without storms.
    pub covered: Option<f64>,
    /// Mean over the clouds in blocks; absent without blocks.
    pub over_blocks: Option<Divergence>,
    /// Mean over all clouds; absent without storms. Missing regions count as divergence.
    pub over_genome: Option<Divergence>,
}

pub fn summarize_clouds(
    storms: &[Storm],
    unsearchable_storms: usize,
    masked_clouds: usize,
    hits: &[Hit],
    blocks: &Blocks,
    significance: &Significance,
    params: &Params,
) -> CloudStats {
    let k = params.k;
    let mean = |sum: f64, n: usize| (n > 0).then(|| sum / n as f64);
    let mut best = vec![0.0f64; storms.len()];
    let mut sum_rates = 0.0;
    for h in hits {
        let rate = h.clouds as f64 / storms[h.storm].usable_clouds() as f64;
        best[h.storm] = best[h.storm].max(rate);
        sum_rates += rate;
    }
    let storms_hit = best.iter().filter(|&&b| b > 0.0).count();
    let mean_clouds = mean(hits.iter().map(|h| h.clouds as f64).sum(), hits.len());
    let variance_clouds = mean_clouds.filter(|_| hits.len() > 1).map(|m| {
        let squares: f64 = hits.iter().map(|h| (h.clouds as f64 - m).powi(2)).sum();
        squares / (hits.len() - 1) as f64
    });
    let usable = storms.iter().map(Storm::usable_clouds).sum();
    let matched = blocks.matched as f64;
    CloudStats {
        unsearchable_storms,
        masked_clouds,
        expected_random_hits: significance.random_hits(),
        storms_hit,
        storms_hit_fraction: mean(storms_hit as f64, storms.len()),
        mean_clouds,
        variance_clouds,
        max_clouds: hits.iter().map(|h| h.clouds).max().unwrap_or(0),
        over_hits: mean(sum_rates, hits.len()).map(|p| Divergence::new(p, k)),
        over_storms: mean(best.iter().sum(), storms.len()).map(|p| Divergence::new(p, k)),
        corrected: correct(storms, hits, significance, params),
        chained: Chained {
            blocks: blocks.blocks.len(),
            covered: mean(blocks.covered as f64, usable),
            over_blocks: mean(matched, blocks.covered).map(|p| Divergence::new(p, k)),
            over_genome: mean(matched, usable).map(|p| Divergence::new(p, k)),
        },
        expanded: None,
    }
}
