//! Synthetic particle images with known motion, for tests, training and planning experiments.
//!
//! Particles are drawn as Gaussian spots averaged over each pixel, the usual model of a synthetic image generator
//! (Lecordier and Westerweel 2004; Raffel et al. 2018, section 5.2.1).

use crate::numerics::random::Random;
use crate::Image;

/// What the synthetic camera sees.
///
/// ```
/// use pivrust::synthetic::{flow, Scene};
/// let scene = Scene { width: 128, height: 128, ..Scene::default() };
/// let (first, second) = scene.render(flow::uniform(2.4, -1.0));
/// # assert_eq!(first.width(), second.width());
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(default, deny_unknown_fields))]
pub struct Scene {
    /// Columns of the images.
    pub width: usize,
    /// Rows of the images.
    pub height: usize,
    /// Particles per pixel.
    pub density: f64,
    /// Particle image diameter in px: four standard deviations of the Gaussian spot (its e^-2 width).
    pub diameter: f64,
    /// Standard deviation of the diameter in px.
    pub diameter_spread: f64,
    /// Peak brightness of a particle in the middle of the light sheet; 1 is the camera's full scale.
    pub brightness: f64,
    /// Whether particles are dimmer away from the middle of a Gaussian light sheet, or all equally bright.
    pub light_sheet: bool,
    /// Share of the particles seen in one image only, from 0 to 1.
    pub lost: f64,
    /// Standard deviation of the camera noise; 1 is full scale.
    pub noise: f64,
    /// Brightness of the background.
    pub background: f64,
    /// Bits per pixel of the camera; 0 keeps exact values.
    pub bits: u32,
    /// Start of the random numbers. The same seed always gives the same images.
    pub seed: u64,
}

impl Default for Scene {
    fn default() -> Self {
        Self {
            width: 512,
            height: 512,
            density: 0.04,
            diameter: 2.5,
            diameter_spread: 0.0,
            brightness: 0.8,
            light_sheet: true,
            lost: 0.0,
            noise: 0.0,
            background: 0.0,
            bits: 8,
            seed: 0,
        }
    }
}

impl Scene {
    /// Equally bright particles, no noise and no rounding to whole grey levels.
    pub fn clean() -> Self {
        Self { light_sheet: false, bits: 0, brightness: 0.5, ..Self::default() }
    }

    /// Two images of particles that move by `flow(x, y)` px between them.
    ///
    /// The displacement belongs to the point midway between a particle's two positions, which is where a PIV analysis
    /// with symmetric offsets reports it.
    pub fn render(&self, flow: impl Fn(f64, f64) -> (f64, f64)) -> (Image, Image) {
        let mut random = Random::new(self.seed);
        let (width, height) = (self.width as f64, self.height as f64);
        let mut fastest = 0.0f64;
        for i in 0..=32 {
            for j in 0..=32 {
                let (u, v) = flow(width * f64::from(i) / 32.0, height * f64::from(j) / 32.0);
                fastest = fastest.max(u.abs()).max(v.abs());
            }
        }
        // particles start outside the image too, so that those entering it are there
        let margin = fastest + 2.0 * self.diameter + 2.0;
        let count = (self.density * (width + 2.0 * margin) * (height + 2.0 * margin)).round() as usize;
        let place = |random: &mut Random| {
            (random.uniform() * (width + 2.0 * margin) - margin, random.uniform() * (height + 2.0 * margin) - margin)
        };
        let mut images = [self.blank(), self.blank()];
        for _ in 0..count {
            let (x, y) = place(&mut random);
            let depth = random.uniform() - 0.5;
            let shine = if self.light_sheet { (-8.0 * depth * depth).exp() } else { 1.0 };
            let diameter = (self.diameter + self.diameter_spread * random.normal()).max(0.2);
            let (u, v) = flow(x, y);
            self.draw(&mut images[0], x - u / 2.0, y - v / 2.0, diameter, shine);
            if random.uniform() < self.lost {
                let (x, y) = place(&mut random);
                self.draw(&mut images[1], x, y, diameter, shine);
            } else {
                self.draw(&mut images[1], x + u / 2.0, y + v / 2.0, diameter, shine);
            }
        }
        self.expose(images, &mut random)
    }

    /// Two images of the particles at the given positions (midway between the exposures).
    pub fn render_particles(&self, at: &[(f64, f64)], flow: impl Fn(f64, f64) -> (f64, f64)) -> (Image, Image) {
        let mut images = [self.blank(), self.blank()];
        for &(x, y) in at {
            let (u, v) = flow(x, y);
            self.draw(&mut images[0], x - u / 2.0, y - v / 2.0, self.diameter, 1.0);
            self.draw(&mut images[1], x + u / 2.0, y + v / 2.0, self.diameter, 1.0);
        }
        self.expose(images, &mut Random::new(self.seed))
    }

    fn blank(&self) -> Image {
        Image::from_fn(self.width, self.height, |_, _| self.background as f32)
    }

    /// Add one particle. Its Gaussian is averaged over each pixel.
    fn draw(&self, image: &mut Image, x: f64, y: f64, diameter: f64, shine: f64) {
        let sigma = diameter / 4.0;
        let reach = 6.0 * sigma + 1.0;
        let range = |centre: f64, size: usize| {
            let first = (centre - reach).ceil().max(0.0) as usize;
            let end = ((centre + reach).floor() + 1.0).clamp(0.0, size as f64) as usize;
            first.min(end)..end
        };
        let scale = 1.0 / (sigma * std::f64::consts::SQRT_2);
        let share = |centre: f64, pixel: usize| {
            let d = pixel as f64 - centre;
            0.5 * (libm::erf((d + 0.5) * scale) - libm::erf((d - 0.5) * scale))
        };
        let columns = range(x, self.width);
        let along_x: Vec<f64> = columns.clone().map(|c| share(x, c)).collect();
        let light = self.brightness * shine * 2.0 * std::f64::consts::PI * sigma * sigma;
        let width = self.width;
        for row in range(y, self.height) {
            let part = light * share(y, row);
            let pixels = &mut image.data_mut()[row * width + columns.start..row * width + columns.end];
            for (pixel, s) in pixels.iter_mut().zip(&along_x) {
                *pixel += (part * s) as f32;
            }
        }
    }

    fn expose(&self, mut images: [Image; 2], random: &mut Random) -> (Image, Image) {
        let levels = if self.bits > 0 { (2.0f64.powi(self.bits as i32) - 1.0) as f32 } else { 0.0 };
        for pixel in images.iter_mut().flat_map(|i| i.data_mut()) {
            if self.noise > 0.0 {
                *pixel += (self.noise * random.normal()) as f32;
            }
            if levels > 0.0 {
                *pixel = (pixel.clamp(0.0, 1.0) * levels).round() / levels;
            }
        }
        let [first, second] = images;
        (first, second)
    }
}

/// Displacement fields with a formula. Each function returns a closure from position to displacement in px.
pub mod flow {
    use std::f64::consts::PI;

    /// The same displacement everywhere.
    pub fn uniform(u: f64, v: f64) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        move |_, _| (u, v)
    }

    /// Solid rotation about `(cx, cy)` by `angle` rad per pair, clockwise on screen.
    pub fn rotation(cx: f64, cy: f64, angle: f64) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        move |x, y| (-angle * (y - cy), angle * (x - cx))
    }

    /// Simple shear: `u` grows by `rate` px per px in `y` and is zero at `y0`.
    pub fn shear(y0: f64, rate: f64) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        move |_, y| (rate * (y - y0), 0.0)
    }

    /// `v = amplitude * sin(2 pi x / wavelength)`: the test for spatial resolution.
    pub fn sinusoid(amplitude: f64, wavelength: f64) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        move |x, _| (0.0, amplitude * (2.0 * PI * x / wavelength).sin())
    }

    /// Rows of counter-rotating vortices (Taylor and Green).
    pub fn taylor_green(amplitude: f64, wavelength: f64) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        let k = 2.0 * PI / wavelength;
        move |x, y| (amplitude * (k * x).cos() * (k * y).sin(), -amplitude * (k * x).sin() * (k * y).cos())
    }

    fn swirl(cx: f64, cy: f64, speed: impl Fn(f64) -> f64 + Copy) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        move |x, y| {
            let (dx, dy) = (x - cx, y - cy);
            let r = dx.hypot(dy);
            if r == 0.0 {
                (0.0, 0.0)
            } else {
                (-speed(r) * dy / r, speed(r) * dx / r)
            }
        }
    }

    /// Rankine vortex: solid rotation inside `radius`, `peak` px at `radius`, falling as 1/r outside.
    pub fn rankine(cx: f64, cy: f64, peak: f64, radius: f64) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        swirl(cx, cy, move |r| if r <= radius { peak * r / radius } else { peak * radius / r })
    }

    /// Lamb-Oseen vortex with total `circulation` (px^2 per pair) and `core` radius.
    pub fn lamb_oseen(cx: f64, cy: f64, circulation: f64, core: f64) -> impl Fn(f64, f64) -> (f64, f64) + Copy {
        swirl(cx, cy, move |r| circulation / (2.0 * PI * r) * (1.0 - (-r * r / (core * core)).exp()))
    }
}
