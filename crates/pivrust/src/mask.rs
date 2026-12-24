//! Masks: which pixels to leave out.

use crate::{Error, Result};

/// Marks the pixels to leave out of the analysis: walls, reflections, anything without tracer particles.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mask {
    width: usize,
    height: usize,
    data: Vec<bool>,
}

impl Mask {
    /// A mask that excludes nothing.
    pub fn none(width: usize, height: usize) -> Self {
        Self { width, height, data: vec![false; width * height] }
    }

    /// A mask that excludes the pixels for which `f(x, y)` is true.
    pub fn from_fn(width: usize, height: usize, mut f: impl FnMut(usize, usize) -> bool) -> Self {
        let data = (0..height).flat_map(|y| (0..width).map(move |x| (x, y))).map(|(x, y)| f(x, y)).collect();
        Self { width, height, data }
    }

    /// A mask that excludes the pixels whose centre lies inside any of the polygons.
    pub fn from_polygons(width: usize, height: usize, polygons: &[Vec<(f64, f64)>]) -> Self {
        let mut mask = Self::none(width, height);
        for polygon in polygons.iter().filter(|p| p.len() >= 3) {
            for y in 0..height {
                let row = y as f64;
                let mut crossings: Vec<f64> = polygon
                    .iter()
                    .zip(polygon.iter().cycle().skip(1))
                    .filter(|((_, y0), (_, y1))| (*y0 > row) != (*y1 > row))
                    .map(|((x0, y0), (x1, y1))| x0 + (row - y0) / (y1 - y0) * (x1 - x0))
                    .collect();
                crossings.sort_by(f64::total_cmp);
                for pair in crossings.chunks_exact(2) {
                    let first = pair[0].ceil().max(0.0) as usize;
                    let end = ((pair[1].floor() + 1.0).max(0.0) as usize).min(width);
                    for x in first..end {
                        mask.data[y * width + x] = true;
                    }
                }
            }
        }
        mask
    }

    /// Number of columns.
    pub fn width(&self) -> usize {
        self.width
    }

    /// Number of rows.
    pub fn height(&self) -> usize {
        self.height
    }

    /// Row by row, true where a pixel is excluded.
    pub fn data(&self) -> &[bool] {
        &self.data
    }

    /// Whether the pixel in column `x` and row `y` is excluded.
    pub fn is_excluded(&self, x: usize, y: usize) -> bool {
        self.data[y * self.width + x]
    }

    /// A mask that excludes what either mask excludes.
    ///
    /// # Errors
    /// If the masks differ in size.
    pub fn union(&self, other: &Self) -> Result<Self> {
        if (self.width, self.height) != (other.width, other.height) {
            return Err(Error::Size("masks of different sizes cannot be combined".into()));
        }
        let data = self.data.iter().zip(&other.data).map(|(a, b)| *a || *b).collect();
        Ok(Self { data, ..*self })
    }

    /// A mask that excludes exactly what this one keeps.
    pub fn inverted(&self) -> Self {
        Self { data: self.data.iter().map(|m| !m).collect(), ..*self }
    }
}
