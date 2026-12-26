Building pivrust into another program: a page for developers and their coding agents.

The Rust code here is compiled and run with the tests of pivrust, so it fits the version you are reading. The same page is in the
source of the crate, as `src/guide.md`.

# Which way in

| Your program | Use |
| --- | --- |
| is written in Rust | This library |
| is written in Python, MATLAB, C++ or anything else | The [command line](#from-another-language), started as a process |

# 1. Add the library

```text
cargo add pivrust
```

Without optimisation, an analysis takes about a hundred times as long. So that `cargo run` and `cargo test` stay fast, optimise the
dependencies in debug builds, too. In the `Cargo.toml` of your program, or of its workspace:

```toml
[profile.dev.package."*"]
opt-level = 3
```

# 2. Hand over the images

An [`Image`](crate::Image) is greyscale, row by row from the top left, with 1 as full scale:

| You have | Call |
| --- | --- |
| 8-bit pixels | [`Image::from_u8`](crate::Image::from_u8) |
| 16-bit pixels, all 16 bits used | [`Image::from_u16`](crate::Image::from_u16) |
| 10- or 12-bit pixels in `u16`, or `f32` | [`Image::new`](crate::Image::new), divided by the camera's largest value |
| Another memory layout, colours, padding at the ends of rows | [`Image::from_fn`](crate::Image::from_fn) with `(x, y)`: column first, then row |
| A file | [`io::read_image`](crate::io::read_image), or [`io::read_frame`](crate::io::read_frame) for one page of a TIFF |

# 3. Analyse, and read the vectors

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

- `x` has one value per **column** and `y` one per **row**. All other arrays have one value per vector, row by row.
- `u` and `v` are displacements in **pixels per image pair**, from the first image to the second. **`y` and `v` point down.**
- **A missing vector is `NaN`.** A sum over `u` is `NaN` as soon as one is missing, so ask [`Status::is_measured`](crate::Status::is_measured)
  first. [`validate::fill_gaps`](crate::validate::fill_gaps) fills them for a later step that cannot do without; they then count as
  `Replaced`, not as measured.
- `field.reason[k]` says which check a vector failed, `field.uncertainty_u[k]` how large its random error is.

Which settings? [`suggest::suggest`](crate::suggest::suggest) looks at a pair and proposes some. By hand: the first window is at
least four times as wide as the largest displacement, and the last holds about ten particles.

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

Derived quantities, such as [`derive::compute`](crate::derive::compute), take the units of the field that they are given.

# 5. Test the integration with a known displacement

Swapped axes, a wrong sign and a wrong row length all give vectors that look plausible. Images with a known displacement show
them. Let them take the whole way through your code, with a width that differs from the height and a `u` that differs from `v`:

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

- **Files on disk**: [`batch::run`](crate::batch::run) with a [`config::Config`](crate::config::Config). It reads the settings file that the
  app and the command line write, so users can find their settings in the app and your program uses them.
- **Frames from memory**: call [`piv::analyze`](crate::piv::analyze) for each pair. [`Statistics`](crate::statistics::Statistics) adds up the mean
  flow and the Reynolds stresses without keeping the fields.
- **Few particles, steady flow**: [`piv::analyze_ensemble`](crate::piv::analyze_ensemble) makes one field from all pairs.

The [examples](https://github.com/Ixiandesign/pivrust/tree/main/crates/pivrust/examples) show all three.

# Errors, threads, interruption

- Every function that can fail returns [`Error`](crate::Error). `Error::Setting` names the setting and says what would be accepted. The
  library never prints and never ends your program.
- The work is spread over the global [rayon](https://docs.rs/rayon) thread pool. To limit it, call `pivrust` inside
  `ThreadPool::install`. The results do not depend on the number of threads.
- One analysis runs to its end. `batch::run` stops between pairs when its `cancel` becomes true.
- `piv::analyze` blocks. In async code, call it through `spawn_blocking` or its equivalent.

# From another language

Start the program `pivrust` with `--json`. It prints one JSON document on standard output. If it fails, the exit code is
not 0 and standard error holds `{"error": …, "code": …}`. In Python:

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

`-f` also writes `csv`, `mat`, `vtk`, `nc`, `dat` and `json`. `pivrust config` prints every setting with its default, `pivrust config --check FILE`
tests a settings file, and `pivrust synth` makes images with a known displacement for the test in section 5.
