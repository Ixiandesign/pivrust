//! Greyscale images.

use crate::{Error, Result};

/// A greyscale image. Intensities are `f32`, by convention 0 (black) to 1 (the camera's full scale).
///
/// Pixel centres lie at whole numbers: the first pixel is (0, 0), `x` runs to the right and `y` runs down.
#[derive(Clone, Debug, PartialEq)]
pub struct Image {
    width: usize,
    height: usize,
    data: Vec<f32>,
}

/// A rectangle of pixels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Roi {
    /// First column.
    pub x: usize,
    /// First row.
    pub y: usize,
    /// Number of columns.
    pub width: usize,
    /// Number of rows.
    pub height: usize,
}

impl Roi {
    /// Whether it holds a pixel and lies inside an image of this size.
    pub(crate) fn fits(self, width: usize, height: usize) -> bool {
        let inside = |start: usize, length: usize, side: usize| {
            length > 0 && start.checked_add(length).is_some_and(|end| end <= side)
        };
        inside(self.x, self.width, width) && inside(self.y, self.height, height)
    }
}

impl Image {
    /// An image from its rows, one after the other.
    ///
    /// # Errors
    /// If the image is empty or `data` does not hold `width * height` values.
    pub fn new(width: usize, height: usize, data: Vec<f32>) -> Result<Self> {
        if width == 0 || height == 0 || data.len() != width * height {
            return Err(Error::Size(format!(
                "an image of {width} x {height} pixels cannot hold {} values",
                data.len()
            )));
        }
        Ok(Self { width, height, data })
    }

    /// An image whose pixel `(x, y)` is `f(x, y)`. The size must not be zero.
    pub fn from_fn(width: usize, height: usize, mut f: impl FnMut(usize, usize) -> f32) -> Self {
        assert!(width > 0 && height > 0, "an image needs at least one pixel");
        let data = (0..height).flat_map(|y| (0..width).map(move |x| (x, y))).map(|(x, y)| f(x, y)).collect();
        Self { width, height, data }
    }

    /// An image from 8-bit pixels; 255 becomes 1.
    ///
    /// # Errors
    /// As [`Image::new`].
    pub fn from_u8(width: usize, height: usize, pixels: &[u8]) -> Result<Self> {
        Self::new(width, height, pixels.iter().map(|&p| f32::from(p) / 255.0).collect())
    }

    /// An image from 16-bit pixels; 65535 becomes 1.
    ///
    /// # Errors
    /// As [`Image::new`].
    pub fn from_u16(width: usize, height: usize, pixels: &[u16]) -> Result<Self> {
        Self::new(width, height, pixels.iter().map(|&p| f32::from(p) / 65535.0).collect())
    }

    /// Number of columns.
    pub fn width(&self) -> usize {
        self.width
    }

    /// Number of rows.
    pub fn height(&self) -> usize {
        self.height
    }

    /// The pixels, row by row.
    pub fn data(&self) -> &[f32] {
        &self.data
    }

    /// The pixels, row by row, to change in place.
    pub fn data_mut(&mut self) -> &mut [f32] {
        &mut self.data
    }

    /// The pixel in column `x` and row `y`.
    pub fn get(&self, x: usize, y: usize) -> f32 {
        self.data[y * self.width + x]
    }

    /// Row `y`.
    pub fn row(&self, y: usize) -> &[f32] {
        &self.data[y * self.width..(y + 1) * self.width]
    }

    /// The pixels as 8-bit values, clipped to 0..=1 first.
    pub fn to_u8(&self) -> Vec<u8> {
        self.data.iter().map(|v| (v.clamp(0.0, 1.0) * 255.0).round() as u8).collect()
    }

    /// The part of the image inside `roi`.
    ///
    /// # Errors
    /// If the region is empty or reaches outside the image.
    pub fn crop(&self, roi: Roi) -> Result<Self> {
        if !roi.fits(self.width, self.height) {
            return Err(Error::Size(format!(
                "the region {roi:?} is outside the {} x {} image",
                self.width, self.height
            )));
        }
        let rows = (roi.y..roi.y + roi.height).flat_map(|y| self.row(y)[roi.x..roi.x + roi.width].iter().copied());
        Self::new(roi.width, roi.height, rows.collect())
    }

    /// Whether both images have the same size, as an error if not.
    pub(crate) fn same_size(&self, other: &Self) -> Result<()> {
        if (self.width, self.height) == (other.width, other.height) {
            return Ok(());
        }
        let (w, h, a, b) = (self.width, self.height, other.width, other.height);
        Err(Error::Size(format!("the images differ in size: {w} x {h} and {a} x {b}")))
    }
}
