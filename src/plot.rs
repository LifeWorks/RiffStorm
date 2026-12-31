//! SVG plots, drawn from the output files.

use std::path::Path;

use plotters::prelude::*;

use crate::report::Summary;
use crate::{Error, Result};

fn failed(path: &Path) -> impl Fn(DrawingAreaErrorKind<std::io::Error>) -> Error + '_ {
    move |e| Error::parse(path, e)
}

/// Draws target position, match count and hits per storm against reference position.
pub fn hits(rows: &[[i64; 3]], out: &Path) -> Result<()> {
    let fail = failed(out);
    let root = SVGBackend::new(out, (1000, 1500)).into_drawing_area();
    root.fill(&WHITE).map_err(&fail)?;
    let mut per_storm = std::collections::BTreeMap::new();
    for r in rows {
        *per_storm.entry(r[0]).or_insert(0) += 1;
    }
    let panels = [
        (
            "Storm hit positions",
            "Target position",
            rows.iter().map(|r| (r[0], r[1])).collect(),
        ),
        (
            "Matches per hit",
            "Matches",
            rows.iter().map(|r| (r[0], r[2])).collect(),
        ),
        (
            "Hits per reference position",
            "Hits",
            per_storm.into_iter().collect::<Vec<(i64, i64)>>(),
        ),
    ];
    for (area, (title, label, points)) in root.split_evenly((3, 1)).iter().zip(panels) {
        let max = |f: fn(&(i64, i64)) -> i64| points.iter().map(f).max().unwrap_or(0).max(1);
        let min_y = points.iter().map(|p| p.1).min().unwrap_or(0).min(0);
        let (max_x, max_y) = (max(|p| p.0), max(|p| p.1));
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
            .draw_series(
                points
                    .iter()
                    .map(|&p| Circle::new(p, 2, BLUE.mix(0.6).filled())),
            )
            .map_err(&fail)?;
    }
    root.present().map_err(&fail)
}

/// Draws mean matches per hit for every reference (row) and target (column).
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
        let level = (c.stats.mean_matches / summary.params.storm_size as f64).clamp(0.0, 1.0);
        let shade = (255.0 * (1.0 - 0.8 * level)) as u8;
        root.draw(&Rectangle::new(
            [(x, y), (x + cell - 2, y + cell - 2)],
            RGBColor(shade, shade, 255).filled(),
        ))
        .map_err(&fail)?;
        let ink = if level > 0.6 { &WHITE } else { &BLACK };
        let label = format!("{:.1}", c.stats.mean_matches);
        root.draw_text(&label, &font.clone().color(ink), (x + 14, y + cell / 2 - 8))
            .map_err(&fail)?;
    }
    root.present().map_err(&fail)
}
