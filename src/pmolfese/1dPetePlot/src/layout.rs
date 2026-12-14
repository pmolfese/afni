//! Optional weighted grid. Indices and spans refer to display rows and columns.
use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Grid {
    pub rows: Vec<f64>,
    pub columns: Vec<f64>,
    pub cells: Vec<Cell>,
    #[serde(default)]
    pub link_x_by_column: bool,
    #[serde(default)]
    pub link_y_by_row: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Cell {
    pub row: usize,
    pub column: usize,
    #[serde(default = "one")]
    pub rows: usize,
    #[serde(default = "one")]
    pub columns: usize,
}
fn one() -> usize {
    1
}

impl Grid {
    #[cfg(feature = "gui")]
    pub fn regular(count: usize, columns: usize) -> Self {
        Self {
            rows: vec![1.; count.div_ceil(columns)],
            columns: vec![1.; columns],
            cells: (0..count)
                .map(|i| Cell {
                    row: i / columns,
                    column: i % columns,
                    rows: 1,
                    columns: 1,
                })
                .collect(),
            link_x_by_column: false,
            link_y_by_row: false,
        }
    }
    /// Allocate a separate full-width row for an additional graph.
    #[cfg(feature = "gui")]
    pub fn add_panel(&mut self, index: usize) {
        self.cells.insert(
            index,
            Cell {
                row: self.rows.len(),
                column: 0,
                rows: 1,
                columns: self.columns.len(),
            },
        );
        self.rows.push(1.);
    }
    /// Check occupancy before indexing any user-supplied grid coordinates.
    pub fn validate(&self, count: usize, columns: usize) -> Result<()> {
        ensure!(
            self.columns.len() == columns
                && (1..=4).contains(&columns)
                && (1..=64).contains(&self.rows.len())
                && self.cells.len() == count,
            "grid needs one cell per graph and matching row/column tracks"
        );
        for weights in [&self.rows, &self.columns] {
            ensure!(
                weights.iter().all(|w| w.is_finite() && *w > 0.)
                    && weights.iter().sum::<f64>().is_finite(),
                "invalid grid weights"
            );
        }
        let mut occupied = vec![false; columns * self.rows.len()];
        for c in &self.cells {
            ensure!(
                c.row < self.rows.len()
                    && c.column < columns
                    && (1..=self.rows.len() - c.row).contains(&c.rows)
                    && (1..=columns - c.column).contains(&c.columns),
                "grid cell outside tracks"
            );
            for r in c.row..c.row + c.rows {
                for col in c.column..c.column + c.columns {
                    ensure!(
                        !std::mem::replace(&mut occupied[r * columns + col], true),
                        "overlapping grid cells"
                    );
                }
            }
        }
        Ok(())
    }

    /// Allocate the axis margins first so equal time intervals have equal pixel widths.
    pub fn tracks(weights: &[f64], extent: f64, gap: f64, margin: f64) -> Result<Vec<[f64; 2]>> {
        let available = extent + gap - (gap + margin) * weights.len() as f64;
        ensure!(available > 0., "figure is too small for the weighted grid");
        let sum = weights.iter().sum::<f64>();
        let mut start = 0.;
        Ok(weights
            .iter()
            .map(|weight| {
                let end = start + margin + available * (weight / sum);
                let track = [start, end];
                start = end + gap;
                track
            })
            .collect())
    }

    /// Give linked axes their common extent, including when initial data ranges differ.
    pub fn shared_ranges(&self, views: &mut [crate::model::Bounds]) {
        for (i, c) in self.cells.iter().enumerate() {
            for (j, other) in self.cells.iter().enumerate().skip(i + 1) {
                if self.link_x_by_column && (c.column, c.columns) == (other.column, other.columns) {
                    let x = [
                        views[i].x[0].min(views[j].x[0]),
                        views[i].x[1].max(views[j].x[1]),
                    ];
                    views[i].x = x;
                    views[j].x = x;
                }
                if self.link_y_by_row && (c.row, c.rows) == (other.row, other.rows) {
                    let y = [
                        views[i].y[0].min(views[j].y[0]),
                        views[i].y[1].max(views[j].y[1]),
                    ];
                    views[i].y = y;
                    views[j].y = y;
                }
            }
        }
    }

    /// Propagate only the requested dimension to panels sharing the entire track span.
    #[cfg(feature = "gui")]
    pub fn link_view(&self, views: &mut [crate::model::Bounds], index: usize) {
        let source = self.cells[index];
        let bounds = views[index];
        for (cell, view) in self.cells.iter().zip(views) {
            if self.link_x_by_column
                && (cell.column, cell.columns) == (source.column, source.columns)
            {
                view.x = bounds.x;
            }
            if self.link_y_by_row && (cell.row, cell.rows) == (source.row, source.rows) {
                view.y = bounds.y;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Bounds;

    #[test]
    fn weighted_tracks_span_and_link_independent_dimensions() {
        let grid: Grid = serde_json::from_str(
            r#"{
            "rows":[1,1],"columns":[2,1],"link_x_by_column":true,"link_y_by_row":true,
            "cells":[{"row":0,"column":0},{"row":1,"column":0},{"row":0,"column":1,"rows":2}]
        }"#,
        )
        .unwrap();
        grid.validate(3, 2).unwrap();
        let widths = Grid::tracks(&grid.columns, 520., 20., 100.).unwrap();
        assert_eq!(widths, [[0., 300.], [320., 520.]]);
        let mut views = vec![
            Bounds {
                x: [0., 2.],
                y: [-1., 1.],
            },
            Bounds {
                x: [-1., 4.],
                y: [0., 3.],
            },
            Bounds {
                x: [0., 9.],
                y: [-5., 1.],
            },
        ];
        grid.shared_ranges(&mut views);
        assert_eq!(views[0].x, [-1., 4.]);
        assert_eq!(views[0].y, [-1., 1.]);
        assert_eq!(views[2].x, [0., 9.]);
        let mut invalid = grid.clone();
        invalid.cells[2].column = 0;
        assert!(invalid.validate(3, 2).is_err());
        invalid.cells[2].rows = usize::MAX;
        assert!(invalid.validate(3, 2).is_err());
        invalid.rows[0] = f64::NAN;
        assert!(invalid.validate(3, 2).is_err());
    }
}
