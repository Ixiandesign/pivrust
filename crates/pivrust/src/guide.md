How to build pivrust into another program. This page is for developers and for the coding agents that work with them.

All Rust code on this page is compiled and run as part of pivrust's tests, so it works with the version you are reading about. The
page also ships with the crate, as `src/guide.md`.

# Choose the library or the command line

| Your program is written in | Use |
| --- | --- |
| Rust | This library |
| Python, MATLAB, C++ or anything else | The [command line](#from-another-language), started as a process |

# 1. Add the library

```text
cargo add pivrust
```

Without optimisation, an analysis takes about a hundred times as long. To keep `cargo run` and `cargo test` fast, optimise the
dependencies in debug builds as well. Add this to the `Cargo.toml` of your program, or of its workspace:

```toml
[profile.dev.package."*"]
opt-level = 3
```

# 2. Pass in the images

An [`Image`](crate::Image) is greyscale. Its pixels are stored row by row from the top left, and 1 is full scale:

| You have | Call |
| --- | --- |
| 8-bit pixels | [`Image::from_u8`](crate::Image::from_u8) |
| 16-bit pixels, all 16 bits used | [`Image::from_u16`](crate::Image::from_u16) |
| 10- or 12-bit pixels in `u16`, or `f32` | [`Image::new`](crate::Image::new), divided by the camera's largest value |
| Another memory layout, colours, padding at the ends of rows | [`Image::from_fn`](crate::Image::from_fn) with `(x, y)`: column first, then row |
| A file | [`io::read_image`](crate::io::read_image), or [`io::read_frame`](crate::io::read_frame) for one page of a TIFF |

# 3. Analyse a pair and read the vectors

```
use pivrust::{piv, synthetic};

# let (first, second) = synthetic::Scene { width: 256, height: 192, ..Default::default() }
#     .render(synthetic::flow::lamb_oseen(128.0, 96.0, 300.0, 30.0));
let settings = piv::Settings {
    passes: vec![piv::Pass::new(64, 32), piv::Pass::new(32, 16)], // window and step in px
    ..piv::Settings::default()
};
let field = piv::analyze(&first, &second, None, &settings)?;

for row in 0..field.rows() {
    for column in 0..field.columns() {
        let k = field.index(column, row);
        if field.status[k].is_measured() {
            let (x, y) = (field.x[column], field.y[row]);
            let (u, v) = (field.u[k], field.v[k]);
#           assert!(x < 256.0 && y < 192.0 && u.is_finite() && v.is_finite());
            // use the vector (u, v) at (x, y)
        }
    }
}
# Ok::<(), pivrust::Error>(())
```

- `x` has one value per **column** and `y` has one per **row**. All other arrays have one value per vector, row by row.
- `u` and `v` are displacements in **pixels per image pair**, from the first image to the second. **`y` and `v` point down.**
- **A missing vector is `NaN`.** One missing vector is enough to make a sum over `u` come out as `NaN`, so check
  [`Status::is_measured`](crate::Status::is_measured) first. If a later step needs a complete field,
  [`validate::fill_gaps`](crate::validate::fill_gaps) fills the gaps. Filled vectors count as `Replaced`, not as measured.
- `field.reason[k]` says which check a vector failed, and `field.uncertainty_u[k]` estimates its random error.

To find good settings, let [`suggest::suggest`](crate::suggest::suggest) look at one pair. If you choose them yourself, make the
first window at least four times as wide as the largest displacement, and the last one large enough for about ten particles.

# 4. Physical units

```
use pivrust::calibration::Calibration;
# let field = pivrust::VectorField::from_fn(vec![0.0, 16.0], vec![0.0, 16.0], |_, _| (5.0, 0.0));

let calibration = Calibration {
    length_per_px: 0.02, // mm
    length_unit: "mm".into(),
    interval: 1e-4, // s between the two images of a pair
    time_unit: "s".into(),
    y_up: true,
    ..Calibration::default()
};
let velocity = calibration.apply(&field); // now in mm and mm/s
assert_eq!(velocity.units.velocity, "mm/s");
# assert!((velocity.u[0] - 1000.0).abs() < 1e-9);
```

Quantities calculated from a field, for example with [`derive::compute`](crate::derive::compute), are in the units of that field.

# 5. Test the integration with a known displacement

Swapped axes, a wrong sign or a wrong row length can all give vectors that look plausible. To catch these mistakes, send images with
a known displacement through your own code, from start to finish. Use a width that differs from the height, and a `u` that differs
from `v`:

```
use pivrust::synthetic::{flow, Scene};
use pivrust::{piv, Image, Result, VectorField};

/// Stands for your code: here, frames of a 12-bit camera.
fn measure(width: usize, height: usize, first: &[u16], second: &[u16]) -> Result<VectorField> {
    let image = |raw: &[u16]| Image::new(width, height, raw.iter().map(|&p| f32::from(p) / 4095.0).collect());
    piv::analyze(&image(first)?, &image(second)?, None, &piv::Settings::default())
}

let (first, second) = Scene { width: 256, height: 192, ..Scene::default() }.render(flow::uniform(3.2, -1.5));
let raw = |image: &Image| image.data().iter().map(|p| (p * 4095.0).round() as u16).collect::<Vec<_>>();

let field = measure(256, 192, &raw(&first), &raw(&second))?;
assert_eq!((field.columns(), field.rows()), (15, 11));
assert!(field.valid_share() > 0.95);
for k in (0..field.len()).filter(|&k| field.status[k].is_measured()) {
    assert!((field.u[k] - 3.2).abs() < 0.2 && (field.v[k] + 1.5).abs() < 0.2);
}
# Ok::<(), pivrust::Error>(())
```

# 6. Series of images

- **Files on disk**: call [`batch::run`](crate::batch::run) with a [`config::Config`](crate::config::Config). A `Config` can be read
  from the settings file that the app and the command line write, so your users can find their settings in the app.
- **Frames in memory**: call [`piv::analyze`](crate::piv::analyze) for each pair. [`Statistics`](crate::statistics::Statistics) adds up
  the mean flow and the Reynolds stresses, so you do not have to keep the fields.
- **Steady flow with few particles**: [`piv::analyze_ensemble`](crate::piv::analyze_ensemble) makes one field from all pairs.

The [examples](https://github.com/Ixiandesign/pivrust/tree/main/crates/pivrust/examples) show all three.

# Errors, threads and interruption

- Every function that can fail returns an [`Error`](crate::Error). `Error::Setting` names the setting and says what would be accepted.
  The library never prints anything and never ends your program.
- The work is spread over the global [rayon](https://docs.rs/rayon) thread pool. To use fewer threads, call pivrust inside
  `ThreadPool::install`. The number of threads does not change the results.
- An analysis that has started cannot be interrupted. A series can: `batch::run` stops between pairs once its `cancel` flag is true.
- `piv::analyze` blocks. In async code, call it through `spawn_blocking` or an equivalent.

# From another language

Start the program `pivrust` with `--json`, and it prints one JSON document on standard output. If something goes wrong, the exit
code is not 0 and standard error holds `{"error": …, "code": …}`. In Python:

```python
import json, subprocess
import numpy as np

done = subprocess.run(
    ["pivrust", "run", "first.tif", "second.tif", "-o", "results", "-f", "npz", "--force", "--json"],
    capture_output=True, text=True, encoding="utf-8")
if done.returncode:
    raise RuntimeError(json.loads(done.stderr)["error"])

for result in json.loads(done.stdout)["results"]:
    field = np.load(result["files"][0])
    measured = field["status"] <= 1           # 0 valid, 1 second peak, 2 replaced, 3 rejected, 4 masked
    u = np.where(measured, field["u"], np.nan)  # rows x columns, px per pair; y and v point down
```

Some other useful options and commands:

- `-f` also accepts `csv`, `txt`, `mat`, `vtk`, `nc`, `dat` and `json`.
- `pivrust config` prints every setting with its default, and `pivrust config --check FILE` checks a settings file.
- `pivrust synth` makes images with a known displacement, for the test in section 5.
