# pivrust-app

PIVRust with a graphical interface: open the images of a recording, get suggested settings, see the vectors on the
image, save the results. No programming needed.

![Settings on the left, vectors in the middle, numbers on the right](https://raw.githubusercontent.com/Ixiandesign/pivrust/main/docs/images/app.png)

## Install

**Windows**: download the `setup.exe` from the [releases](https://github.com/Ixiandesign/pivrust/releases). It installs for
your user account and needs no administrator rights. The installer is not signed, so Windows may warn; compare the file
with the published `SHA256SUMS` if in doubt. The command-line program `pivrust.exe` is installed beside the app.

**Linux** (x86-64, glibc 2.35 or newer, such as Ubuntu 22.04): a `.deb` package and an AppImage are in the same place.
Install the package with `sudo apt install ./pivrust-app_*.deb`, or make the AppImage executable with `chmod +x` and start it.

**From source**, also on macOS, with [Rust](https://rustup.rs) 1.95 or newer:

```text
cargo install pivrust-app
```

It needs a graphics driver for Direct3D 12, Vulkan or, on macOS, Metal.

## Use

Press **Try an example** for a first try, or drop images on the window. The
[guide to the app](https://github.com/Ixiandesign/pivrust/blob/main/docs/app.md) walks through an analysis, and the
[PIV guide](https://github.com/Ixiandesign/pivrust/blob/main/docs/guide.md) explains how to choose settings and judge results.
How accurate and how fast it is, next to eight other open programs, is in the
[benchmarks](https://github.com/Ixiandesign/pivrust/blob/main/docs/benchmarks.md).

The same engine is available as a [command line](https://crates.io/crates/pivrust-cli) and as a
[Rust library](https://crates.io/crates/pivrust). Settings files work in all of them.

## Licence

MIT or Apache-2.0, at your option.
