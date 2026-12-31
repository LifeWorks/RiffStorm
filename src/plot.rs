//! SVG plots, drawn from the output files.

use std::collections::HashMap;
use std::path::Path;

use plotters::prelude::*;

use crate::report::{HitRow, Summary};
use crate::{Error, Result};

fn failed(path: &Path) -> impl Fn(DrawingAreaErrorKind<std::io::Error>) -> Error + '_ {
    move |e| Error::parse(path, e)
}

/// Lays contigs end to end, in order of appearance in the table.
///
/// Tables do not contain contig lengths, so each contig extends to its last hit.
fn offsets<'a>(positions: impl Iterator<Item = (&'a str, i64)>) -> HashMap<&'a str, i64> {
    let mut lengths: Vec<(&str, i64)> = vec![];
    let mut slots = HashMap::new();
    for (name, pos) in positions {
        let slot = *slots.entry(name).or_insert_with(|| {
            lengths.push((name, 0));
            lengths.len() - 1
        });
        lengths[slot].1 = lengths[slot].1.max(pos + 1);
    }
    let mut next = 0;
    lengths
        .into_iter()
        .map(|(name, length)| {
            next += length;
            (name, next - length)
        })
        .collect()
}

/// Draws target position, matches and hits per storm against reference position.
///
/// Hits on the minus strand are red.
pub fn hits(rows: &[HitRow], out: &Path) -> Result<()> {
    let fail = failed(out);
    let root = SVGBackend::new(out, (1000, 1500)).into_drawing_area();
    root.fill(&WHITE).map_err(&fail)?;
    let refs = offsets(rows.iter().map(|r| (r.ref_contig.as_str(), r.ref_pos)));
    let targets = offsets(
        rows.iter()
            .map(|r| (r.target_contig.as_str(), r.target_pos)),
    );
    let x = |r: &HitRow| refs[r.ref_contig.as_str()] + r.ref_pos;
    let mut per_storm = std::collections::BTreeMap::new();
    for r in rows {
        *per_storm.entry(x(r)).or_insert(0) += 1;
    }
    let of_rows = |y: &dyn Fn(&HitRow) -> i64| -> Vec<(i64, i64, bool)> {
        rows.iter().map(|r| (x(r), y(r), r.minus)).collect()
    };
    let panels = [
        (
            "Storm hit positions",
            "Target position",
            of_rows(&|r| targets[r.target_contig.as_str()] + r.target_pos),
        ),
        ("Matches per hit", "Matches", of_rows(&|r| r.score)),
        (
            "Hits per reference position",
            "Hits",
            per_storm.into_iter().map(|(x, n)| (x, n, false)).collect(),
        ),
    ];
    for (area, (title, label, points)) in root.split_evenly((3, 1)).iter().zip(panels) {
        let max_x = points.iter().map(|p| p.0).max().unwrap_or(0).max(1);
        let max_y = points.iter().map(|p| p.1).max().unwrap_or(0).max(1);
        let min_y = points.iter().map(|p| p.1).min().unwrap_or(0).min(0);
        let mut chart = ChartBuilder::on(area)
            .caption(title, ("sans-serif", 22))
            .margin(12)
            .x_label_area_size(45)
            .y_label_area_size(90)
            .build_cartesian_2d(0..max_x + max_x / 50 + 1, min_y..max_y + max_y / 20 + 1)
            .map_err(&fail)?;
        chart
            .configure_mesh()
            .x_desc("Reference position")
            .y_desc(label)
            .draw()
            .map_err(&fail)?;
        chart
            .draw_series(points.iter().map(|&(x, y, minus)| {
                let colour = if minus { RED } else { BLUE };
                Circle::new((x, y), 2, colour.mix(0.6).filled())
            }))
            .map_err(&fail)?;
    }
    root.present().map_err(&fail)
}

/// Draws mean matches per hit for every reference (row) and target (column).
///
/// In the default mode, draws the match rate over hits in percent.
pub fn heatmap(summary: &Summary, out: &Path) -> Result<()> {
    let fail = failed(out);
    let names = |f: fn(&crate::report::Comparison) -> &String| {
        let mut v: Vec<&String> = summary.comparisons.iter().map(f).collect();
        v.sort();
        v.dedup();
        v
    };
    let (refs, targets) = (names(|c| &c.reference), names(|c| &c.target));
    let (cell, left, top) = (60, 340, 340);
    let size = (
        (left + cell * targets.len() as i32 + 20) as u32,
        (top + cell * refs.len() as i32 + 20) as u32,
    );
    let root = SVGBackend::new(out, size).into_drawing_area();
    root.fill(&WHITE).map_err(&fail)?;
    let font = ("sans-serif", 13).into_font();
    for (i, name) in refs.iter().enumerate() {
        let at = (10, top + cell * i as i32 + cell / 2 - 6);
        root.draw_text(name, &font.clone().into(), at)
            .map_err(&fail)?;
    }
    for (i, name) in targets.iter().enumerate() {
        let style = font.clone().transform(FontTransform::Rotate270);
        let at = (left + cell * i as i32 + cell / 2 - 6, top - 10);
        root.draw_text(name, &style.into(), at).map_err(&fail)?;
    }
    for c in &summary.comparisons {
        let row = refs.iter().position(|n| **n == c.reference).unwrap_or(0) as i32;
        let col = targets.iter().position(|n| **n == c.target).unwrap_or(0) as i32;
        let (x, y) = (left + col * cell, top + row * cell);
        let (value, full) = match &c.cloud_stats {
            None => (c.stats.mean_matches, summary.params.storm_size as f64),
            Some(s) => (
                s.over_hits.as_ref().map_or(0.0, |d| 100.0 * d.match_rate),
                100.0,
            ),
        };
        let level = (value / full).clamp(0.0, 1.0);
        let shade = (255.0 * (1.0 - 0.8 * level)) as u8;
        root.draw(&Rectangle::new(
            [(x, y), (x + cell - 2, y + cell - 2)],
            RGBColor(shade, shade, 255).filled(),
        ))
        .map_err(&fail)?;
        let ink = if level > 0.6 { &WHITE } else { &BLACK };
        let label = format!("{value:.1}");
        root.draw_text(&label, &font.clone().color(ink), (x + 14, y + cell / 2 - 8))
            .map_err(&fail)?;
    }
    root.present().map_err(&fail)
}
