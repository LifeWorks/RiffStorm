//! Maximum-likelihood divergence, corrected for the hit threshold and for missing regions.
//!
//! Model: a storm is absent from the target with probability `absent`; otherwise each of its clouds
//! matches with a probability that varies between storms as a beta distribution. A storm shows up
//! only if at least `good_min` clouds match, one of them near the seed.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::config::Params;
use crate::matching::Hit;
use crate::significance::Significance;
use crate::storm::Storm;

const REPLICATES: usize = 200;
/// Storms per bootstrap block, since neighbouring storms are alike.
const BLOCK: usize = 20;
const MIN_BLOCKS: usize = 20;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Estimate {
    pub value: f64,
    /// 95% interval from a block bootstrap along the reference.
    pub low: f64,
    pub high: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Corrected {
    /// Fraction of storms absent from the target.
    pub absent: Estimate,
    /// Mean match rate of the storms that are present.
    pub match_rate: Estimate,
    /// Mean divergence of the storms that are present.
    pub kappa_ud: Estimate,
    pub kappa_cud: Estimate,
    /// False if the data cannot tell absent storms from diverged ones; see docs/STATISTICS.md.
    pub reliable: bool,
}

/// What was seen of one storm.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Seen {
    usable: usize,
    /// Usable clouds that can start a hit.
    starts: usize,
    /// Clouds in the best hit; 0 without one.
    clouds: usize,
}

/// Numbers of storms with the same `usable` and `starts`, by clouds.
struct Group {
    usable: usize,
    starts: usize,
    counts: Vec<(usize, f64)>,
}

fn group(seen: impl Iterator<Item = Seen>) -> Vec<Group> {
    let mut map = BTreeMap::new();
    for s in seen {
        *map.entry(s).or_insert(0.0) += 1.0;
    }
    let mut out: Vec<Group> = vec![];
    for (s, n) in map {
        match out.last_mut() {
            Some(g) if (g.usable, g.starts) == (s.usable, s.starts) => g.counts.push((s.clouds, n)),
            _ => out.push(Group {
                usable: s.usable,
                starts: s.starts,
                counts: vec![(s.clouds, n)],
            }),
        }
    }
    out
}

struct Model<'a> {
    good_min: usize,
    /// Expected random hits per storm, by clouds.
    random: &'a [f64],
}

/// Unconstrained parameters: logits of the absent fraction, of the mean match rate and of the
/// correlation of clouds in a storm.
pub(crate) type Point = [f64; 3];

fn logistic(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

pub(crate) fn logit(p: f64) -> f64 {
    (p / (1.0 - p)).ln()
}

/// Absent fraction and the two beta parameters.
pub(crate) fn natural(p: &Point) -> (f64, f64, f64) {
    let bounded = |x: f64| logistic(x.clamp(-14.0, 14.0));
    let (absent, mean, correlation) = (bounded(p[0]), bounded(p[1]), bounded(p[2].min(4.0)));
    let size = (1.0 - correlation) / correlation;
    (absent, mean * size, (1.0 - mean) * size)
}

impl Model<'_> {
    fn log_likelihood(&self, groups: &[Group], point: &Point) -> f64 {
        let (absent, a, b) = natural(point);
        let random_total: f64 = self.random.iter().skip(self.good_min).sum();
        let mut sum = 0.0;
        for g in groups {
            let n = g.usable;
            // Beta-binomial, built up from m = 0.
            let mut p = (0..n).fold(1.0, |p, i| p * (b + i as f64) / (a + b + i as f64));
            // Chance that none of m matches can start a hit.
            let mut no_start = 1.0;
            let mut found = vec![0.0; n + 1];
            for (m, f) in found.iter_mut().enumerate() {
                if m >= self.good_min {
                    *f = p * (1.0 - no_start);
                }
                if m < n {
                    let left = (n - m) as f64;
                    p *= left / (m + 1) as f64 * (a + m as f64) / (left - 1.0 + b);
                    no_start *= (left - g.starts as f64).max(0.0) / left;
                }
            }
            let missed = (1.0 - found.iter().sum::<f64>()).max(0.0);
            for &(clouds, count) in &g.counts {
                let likelihood = if clouds == 0 {
                    absent * (1.0 - random_total).max(0.0) + (1.0 - absent) * missed
                } else {
                    let random = self.random.get(clouds).copied().unwrap_or(0.0).min(1.0);
                    absent * random + (1.0 - absent) * found[clouds]
                };
                sum += count * likelihood.max(1e-300).ln();
            }
        }
        sum
    }

    fn fit(&self, groups: &[Group], start: Point, step: f64, tolerance: f64) -> Point {
        // Weak pull towards the middle keeps parameters without information finite.
        let cost = |p: &Point| {
            let far: f64 = p.iter().map(|x| (x / 14.0).powi(2)).sum();
            0.01 * far - self.log_likelihood(groups, p)
        };
        minimize(cost, start, step, tolerance)
    }
}

/// Nelder-Mead, until the costs of the simplex are within `tolerance`.
pub(crate) fn minimize<const N: usize>(
    cost: impl Fn(&[f64; N]) -> f64,
    start: [f64; N],
    step: f64,
    tolerance: f64,
) -> [f64; N] {
    let mut simplex: Vec<(f64, [f64; N])> = (0..=N)
        .map(|i| {
            let mut p = start;
            if i > 0 {
                p[i - 1] += step;
            }
            (cost(&p), p)
        })
        .collect();
    for _ in 0..400 * N / 3 {
        simplex.sort_by(|a, b| a.0.total_cmp(&b.0));
        if simplex[N].0 - simplex[0].0 < tolerance {
            break;
        }
        let along = |t: f64| {
            let mut p = [0.0; N];
            for (d, x) in p.iter_mut().enumerate() {
                let centre = simplex[..N].iter().map(|s| s.1[d]).sum::<f64>() / N as f64;
                *x = centre + t * (simplex[N].1[d] - centre);
            }
            (cost(&p), p)
        };
        let reflected = along(-1.0);
        let next = if reflected.0 < simplex[0].0 {
            let expanded = along(-2.0);
            if expanded.0 < reflected.0 {
                expanded
            } else {
                reflected
            }
        } else if reflected.0 < simplex[N - 1].0 {
            reflected
        } else if reflected.0 < simplex[N].0 {
            along(-0.5)
        } else {
            along(0.5)
        };
        if next.0 < simplex[N].0 {
            simplex[N] = next;
        } else {
            let best = simplex[0].1;
            for s in &mut simplex[1..] {
                for (x, b) in s.1.iter_mut().zip(best) {
                    *x = (*x + b) / 2.0;
                }
                s.0 = cost(&s.1);
            }
        }
    }
    simplex.sort_by(|a, b| a.0.total_cmp(&b.0));
    simplex[0].1
}

/// `ln(gamma(x + d) / gamma(x))` for `x > 0` and `0 <= d <= 3`.
fn ln_gamma_ratio(mut x: f64, d: f64) -> f64 {
    let mut out = 0.0;
    while x < 30.0 {
        out += (x / (x + d)).ln();
        x += 1.0;
    }
    let stirling = |x: f64| (x - 0.5) * x.ln() - x + 1.0 / (12.0 * x) - 1.0 / (360.0 * x.powi(3));
    out + stirling(x + d) - stirling(x)
}

/// Absent fraction, match rate and the two kappas.
pub(crate) fn quantities(point: &Point, chance: f64, k: usize) -> [f64; 4] {
    let (absent, a, b) = natural(point);
    // Mean of `P^power` over storms.
    let moment = |power: f64| (ln_gamma_ratio(a, power) - ln_gamma_ratio(a + b, power)).exp();
    // A cloud also matches if it occurs by chance.
    let rate = ((a / (a + b) - chance) / (1.0 - chance)).max(0.0);
    let shift = rate / (a / (a + b));
    let kappa = |power: f64| 1.0 - moment(power) * shift.powf(power);
    [absent, rate, kappa(1.0 / k as f64), kappa(3.0 / k as f64)]
}

/// Small deterministic generator (splitmix64).
pub(crate) struct Rng(pub u64);

impl Rng {
    pub fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((u128::from(z ^ (z >> 31)) * n as u128) >> 64) as usize
    }
}

/// Returns `None` without hits.
pub fn correct(
    storms: &[Storm],
    hits: &[Hit],
    significance: &Significance,
    params: &Params,
) -> Option<Corrected> {
    if hits.is_empty() {
        return None;
    }
    let mut seen: Vec<Seen> = storms
        .iter()
        .map(|s| Seen {
            usable: s.usable_clouds(),
            starts: s.starting_clouds(params),
            clouds: 0,
        })
        .collect();
    for h in hits {
        seen[h.storm].clouds = seen[h.storm].clouds.max(h.clouds);
    }
    let usable: usize = seen.iter().map(|s| s.usable).sum();
    let expected: f64 = hits
        .iter()
        .map(|h| significance.expected_clouds(&storms[h.storm], h))
        .sum();
    // Chance that a cloud occurs at random near a hit.
    let chance = expected / hits.len() as f64 / (usable as f64 / storms.len() as f64);

    let random = significance.mean_random_hits();
    let model = Model {
        good_min: params.good_min,
        random: &random,
    };
    let groups = group(seen.iter().copied());
    let storms_hit = seen.iter().filter(|s| s.clouds > 0).count();
    let matched: usize = seen.iter().map(|s| s.clouds).sum();
    let hit_usable: usize = seen.iter().filter(|s| s.clouds > 0).map(|s| s.usable).sum();
    let missing = 1.0 - storms_hit as f64 / storms.len() as f64;
    let rate = (matched as f64 / hit_usable as f64).clamp(0.001, 0.999);
    // Unhit storms may be absent or diverged: start from both ends.
    let best = [missing, missing * 0.1]
        .map(|m| {
            model.fit(
                &groups,
                [logit(m.clamp(0.001, 0.999)), logit(rate), -3.0],
                1.0,
                1e-7,
            )
        })
        .into_iter()
        .max_by(|a, b| {
            let of = |p| model.log_likelihood(&groups, p);
            of(a).total_cmp(&of(b))
        })?;

    let block = BLOCK.min(seen.len().div_ceil(MIN_BLOCKS));
    let blocks: Vec<&[Seen]> = seen.chunks(block).collect();
    let mut rng = Rng(1);
    let mut replicates: Vec<[f64; 4]> = (0..REPLICATES)
        .map(|_| {
            let sample = (0..blocks.len()).flat_map(|_| blocks[rng.below(blocks.len())]);
            let point = model.fit(&group(sample.copied()), best, 0.2, 1e-3);
            quantities(&point, chance, params.k)
        })
        .collect();
    let values = quantities(&best, chance, params.k);
    let estimate = |i: usize, replicates: &mut Vec<[f64; 4]>| {
        replicates.sort_by(|a, b| a[i].total_cmp(&b[i]));
        let at = |q: f64| replicates[(q * (REPLICATES - 1) as f64).round() as usize][i];
        Estimate {
            value: values[i],
            low: at(0.025),
            high: at(0.975),
        }
    };
    let kappa_ud = estimate(2, &mut replicates);
    let mut absent = estimate(0, &mut replicates);
    // Less than one storm cannot be told from none.
    if absent.low * (storms.len() as f64) < 1.0 {
        absent.low = 0.0;
    }
    Some(Corrected {
        absent,
        match_rate: estimate(1, &mut replicates),
        kappa_ud,
        kappa_cud: estimate(3, &mut replicates),
        reliable: storms_hit >= 20
            && kappa_ud.high - kappa_ud.low <= 0.05
            && absent.high - absent.low <= 0.2,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gamma_ratio() {
        // gamma(x + 1) / gamma(x) = x
        for x in [0.001, 0.5, 3.0, 29.5, 1e6] {
            assert!((ln_gamma_ratio(x, 1.0) - f64::ln(x)).abs() < 1e-8, "{x}");
        }
        assert!((ln_gamma_ratio(0.5, 0.5) + 0.5 * std::f64::consts::PI.ln()).abs() < 1e-10);
    }

    #[test]
    fn finds_a_minimum() {
        let p = minimize(
            |p| (p[0] - 1.0).powi(2) + (p[1] + 2.0).powi(2) + (p[2] - p[0]).powi(2),
            [0.0; 3],
            1.0,
            1e-9,
        );
        for (x, want) in p.iter().zip([1.0, -2.0, 1.0]) {
            assert!((x - want).abs() < 0.01);
        }
    }
}
