# pivrust-app

The desktop app for pivrust, a program for particle image velocimetry (PIV). Open the images of a recording, let the app
suggest settings, look at the vectors on top of the image and save the results. You do not need to write any code.

![Settings on the left, vectors in the middle, numbers on the right](https://raw.githubusercontent.com/Ixiandesign/pivrust/main/docs/images/app.png)

## Install

**Windows**: download `setup.exe` from the [releases page](https://github.com/Ixiandesign/pivrust/releases). It installs the
app for your user account and needs no administrator rights. The installer is not signed, so Windows may show a warning. If in
doubt, compare the file with the published `SHA256SUMS`. The command-line program `pivrust.exe` is installed next to the app.

**Linux** (x86-64, glibc 2.35 or newer, such as Ubuntu 22.04): the same page has a `.deb` package and an AppImage. Install the
package with `sudo apt install ./pivrust-app_*.deb`, or make the AppImage executable with `chmod +x` and start it.

**From source**, with [Rust](https://rustup.rs) 1.95 or newer. This is also the way to try it on macOS, where it has not been tested:

```text
cargo install pivrust-app
```

The app needs a graphics driver for Direct3D 12, Vulkan or, on macOS, Metal.

## Use

Press **Try an example** to see how it works, or drop your own images on the window.

- The [guide to the app](https://github.com/Ixiandesign/pivrust/blob/main/docs/app.md) walks through an analysis.
- The [PIV guide](https://github.com/Ixiandesign/pivrust/blob/main/docs/guide.md) explains how to choose settings and judge the
  results.
- The [benchmarks](https://github.com/Ixiandesign/pivrust/blob/main/docs/benchmarks.md) compare its accuracy and speed with eight
  other open programs.

There is also a [command-line program](https://crates.io/crates/pivrust-cli) and a
[Rust library](https://crates.io/crates/pivrust). All of them run the same code and read the same settings files.

## Licence

MIT or Apache-2.0, at your option.
