# Contributing

The most useful thing you can do is report a wrong result. Please open an
[issue](https://github.com/Ixiandesign/pivrust/issues) with the version (`pivrust --version`), your settings file and an image
pair that you are allowed to share. A `pivrust synth` command that makes such a pair works just as well.

## Set up

You need Rust 1.95 or newer. On Linux, the app also needs the packages that
[eframe](https://github.com/emilk/egui/tree/main/crates/eframe) lists.

```sh
cargo test                                            # everything; the tests of the app open no window
cargo clippy --all-targets -- -D warnings
cargo fmt --all
cargo run --release -p pivrust-validation             # downloads 290 MB the first time
```

| Folder | What is in it |
| --- | --- |
| `crates/pivrust` | The library. All behaviour that the command line and the app share lives here |
| `crates/pivrust-cli` | The command line: reads arguments, calls the library and prints the result |
| `crates/pivrust-app` | The desktop app |
| `crates/pivrust-validation` | The studies on open data; writes `docs/validation.md` |
| `benchmarks` | Scripts that run pivrust and eight other programs on the same images; they write the tables of `docs/benchmarks.md` and `README.md` |
| `bindings/python` | A thin Python module over some functions, not published. `cargo` leaves it out unless asked with `-p` |
| `skills/pivrust` | What a coding agent reads to build pivrust into another program; `AGENTS.md` is for changing pivrust |
| `docs/design` | The reasons behind design decisions |

## Rules

- **Write the test first**, against a known answer: the displacement of synthetic images, a formula or a published value. A number
  copied from an earlier run is not a known answer.
- **A change to a method needs the validation.** Run it and commit the new `docs/validation.md`. If a result exceeds
  its limit, the change has made something worse, so please do not raise the limit to hide it. For a change to the correlation, the predictor or the checks,
  run the [benchmarks](benchmarks/README.md) for pivrust as well, before and after.
- **No images without a licence.** Data without a clear licence is downloaded when needed and never committed.
- **No code from GPL, LGPL or AGPL projects** (OpenPIV, PIVTOOLs, Prana, PaIRS, ffpiv). Reading the papers is fine. Code under MIT, BSD or
  Apache terms is welcome with its notice in `crates/pivrust/NOTICE`.
- The library never prints, exits or opens a window; it returns errors.
- Results must not depend on the number of threads.

pivrust is licensed under MIT or Apache-2.0, at the user's option. Unless you state otherwise, any contribution you submit for inclusion, as
defined in the Apache-2.0 licence, is licensed in the same way without further conditions.

## Releasing

1. Set the version in `Cargo.toml` (once for the workspace, and in the `pivrust` dependency of the command line and the
   app), and the date in `CHANGELOG.md` and `CITATION.cff`.
2. Run the validation and commit its page. If the method or its speed changed, repeat the [benchmarks](benchmarks/README.md) for pivrust, too.
3. Push a tag such as `v0.1.0`. The workflow *Release* builds the installers, tries the Windows one, and makes a draft release.
4. Check the files of the draft and publish it. Then rehearse the next step, which uploads nothing yet. Without `cargo clean`, cargo may
   check the programs against the library of an earlier rehearsal:
   `cargo clean -p pivrust`, `cargo publish --dry-run -p pivrust -p pivrust-cli -p pivrust-app`.
5. Start the workflow *Publish on crates.io*. For the very first release, publish by hand instead, in this order, and then
   name the workflow as a trusted publisher in the settings of each crate:
   `cargo publish -p pivrust`, `cargo publish -p pivrust-cli`, `cargo publish -p pivrust-app`.
