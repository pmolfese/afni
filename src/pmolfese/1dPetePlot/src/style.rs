//! Presentation overrides. Source values, bounds, and scientific annotations stay untouched.
use crate::model::{Content, Plot};
use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};

pub const PALETTES: [&str; 3] = ["viridis", "Reds_and_Blues", "Reds_and_Blues_Inv"];
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Marker {
    Circle,
    Square,
    Diamond,
}

/// Contiguous groups in source matrix order; the row origin is at the top.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct MatrixStyle {
    pub groups: Vec<(String, usize)>,
    pub labels: Vec<String>,
    pub cell_values: bool,
    pub highlight_row: Option<usize>,
    pub colorbar_label: String,
}

/// Optional decorations use plot coordinates and preserve the source samples.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct AxesStyle {
    pub x_ticks: Vec<(f64, String)>,
    pub hlines: Vec<(f64, String)>,
    pub matrix: MatrixStyle,
}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SeriesStyle {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub marker: Option<Marker>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub dashed: bool,
    pub color: Option<String>,
    pub label: Option<String>,
    pub line_width: Option<f64>,
    pub marker_radius: Option<f64>,
}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PlotStyle {
    #[serde(skip_serializing_if = "AxesStyle::is_empty")]
    pub axes: AxesStyle,
    pub series: Vec<SeriesStyle>,
    pub line_width: Option<f64>,
    pub marker_radius: Option<f64>,
    pub legend: Option<bool>,
    pub palette: Option<String>,
}
impl PlotStyle {
    pub fn validate(&self, plot: &Plot) -> Result<()> {
        ensure!(
            self.series.len() <= plot.style_series().len(),
            "style has more series than its graph"
        );
        let widths = matches!(plot.content, Content::Lines(_) | Content::Intervals { .. });
        let markers = widths || matches!(plot.content, Content::Scatter(_));
        let legends = matches!(
            plot.content,
            Content::Lines(_) | Content::Scatter(_) | Content::Histogram { .. }
        );
        ensure!(
            widths
                || (self.line_width.is_none()
                    && self.series.iter().all(|s| s.line_width.is_none())),
            "line width requires lines or intervals"
        );
        ensure!(
            markers
                || (self.marker_radius.is_none()
                    && self.series.iter().all(|s| s.marker_radius.is_none())),
            "marker size requires lines, scatter, or intervals"
        );
        ensure!(
            legends || (self.legend.is_none() && self.series.iter().all(|s| s.label.is_none())),
            "series legend requires lines, scatter, or histogram"
        );
        for width in self
            .line_width
            .iter()
            .chain(self.series.iter().filter_map(|s| s.line_width.as_ref()))
        {
            ensure!(
                width.is_finite() && (0.25..=12.).contains(width),
                "line width must be between 0.25 and 12"
            );
        }
        for radius in self
            .marker_radius
            .iter()
            .chain(self.series.iter().filter_map(|s| s.marker_radius.as_ref()))
        {
            ensure!(
                radius.is_finite() && (0.5..=20.).contains(radius),
                "marker radius must be between 0.5 and 20"
            );
        }
        self.axes.validate(plot)?;
        for s in &self.series {
            ensure!(
                !s.dashed || matches!(plot.content, Content::Lines(_)),
                "dash pattern needs lines"
            );
            ensure!(
                s.marker.is_none()
                    || matches!(plot.content, Content::Lines(_) | Content::Scatter(_)),
                "marker shape needs lines or scatter"
            );
            if let Some(c) = &s.color {
                // Store canonical colors so renderer interpolation is always safe.
                ensure!(
                    crate::model::color(c).as_ref().is_ok_and(|v| v == c),
                    "style color must be canonical #rrggbb"
                );
            }
            if let Some(label) = &s.label {
                ensure!(label.len() <= 1024, "legend label exceeds 1024 bytes");
            }
        }
        if let Some(palette) = &self.palette {
            ensure!(
                PALETTES.contains(&palette.as_str()),
                "unknown style palette"
            );
            ensure!(
                matches!(plot.content, Content::Heat { .. }),
                "palette requires a heatmap"
            );
        }
        Ok(())
    }
    pub fn color<'a>(&'a self, index: usize, original: &'a str) -> &'a str {
        self.series
            .get(index)
            .and_then(|s| s.color.as_deref())
            .unwrap_or(original)
    }
    pub fn label<'a>(&'a self, index: usize, original: &'a str) -> &'a str {
        self.series
            .get(index)
            .and_then(|s| s.label.as_deref())
            .unwrap_or(original)
    }
    pub fn width(&self, index: usize, original: f64) -> f64 {
        self.series
            .get(index)
            .and_then(|s| s.line_width)
            .or(self.line_width)
            .unwrap_or(original)
    }
    pub fn radius(&self, index: usize, original: f64) -> f64 {
        self.series
            .get(index)
            .and_then(|s| s.marker_radius)
            .or(self.marker_radius)
            .unwrap_or(original)
    }
    pub fn cmap<'a>(&'a self, original: &'a str) -> &'a str {
        self.palette.as_deref().unwrap_or(original)
    }
}
impl Plot {
    /// Stable source series order, independent of user-facing legend names.
    pub fn style_series(&self) -> Vec<(&str, &str)> {
        match &self.content {
            Content::Lines(s) | Content::Scatter(s) | Content::Histogram { series: s, .. } => s
                .iter()
                .map(|s| (s.label.as_str(), s.color.as_str()))
                .collect(),
            Content::Intervals { color, .. } => vec![("Estimates and confidence intervals", color)],
            Content::Heat { .. } | Content::Timeline { .. } => vec![],
        }
    }
}

impl AxesStyle {
    pub fn is_empty(&self) -> bool {
        self == &Self::default()
    }
    /// Check labels and block sizes against the actual loaded matrix before rendering.
    fn validate(&self, p: &Plot) -> Result<()> {
        for (value, label) in self.x_ticks.iter().chain(&self.hlines) {
            ensure!(
                value.is_finite() && label.len() <= 1024,
                "invalid axis annotation"
            );
        }
        if let Content::Heat { matrix, labels, .. } = &p.content {
            ensure!(
                self.x_ticks.is_empty() && self.hlines.is_empty(),
                "use matrix groups for heatmap axes"
            );
            let m = &self.matrix;
            ensure!(
                m.colorbar_label.len() <= 1024 && m.highlight_row.is_none_or(|r| r < matrix.len()),
                "invalid matrix annotation"
            );
            ensure!(
                m.labels.is_empty()
                    || (m.labels.len() == matrix.len()
                        && m.labels.len() == labels.len()
                        && m.labels
                            .iter()
                            .all(|name| !name.is_empty() && name.len() <= 1024)),
                "matrix labels must name every row and column"
            );
            if !m.groups.is_empty() {
                let mut count = 0;
                for (label, size) in &m.groups {
                    ensure!(
                        !label.is_empty()
                            && label.len() <= 1024
                            && *size > 0
                            && *size <= matrix.len() - count,
                        "invalid matrix group"
                    );
                    count += size;
                }
                ensure!(
                    count == matrix.len() && count == labels.len(),
                    "matrix groups must cover both axes"
                );
            }
        } else {
            ensure!(
                self.matrix == MatrixStyle::default(),
                "matrix styling needs a heatmap"
            );
        }
        Ok(())
    }
}
