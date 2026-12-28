# 1. One repository, three packages

Date: 2026-12-23. Status: accepted.

## Decision

One Cargo workspace holds everything:

| Package | Kind | Published to | For |
|---|---|---|---|
| `crates/pivrust` | library | crates.io, docs.rs | developers |
| `crates/pivrust-cli` | binary `pivrust` | crates.io, GitHub releases | people and agents at a terminal |
| `crates/pivrust-app` | binary `pivrust-app` | crates.io; GitHub releases, as an installer | people who prefer windows and buttons |
| `crates/pivrust-validation` | binary, not published | – | anyone who wants to check the results |
| `bindings/python` | extension module, not published | – | the project that part of this code came from |

## Why not separate repositories

The command line and the app are thin layers over the library. A change to a setting touches all three, and the
validation run has to test the same commit that is released. Three repositories would mean three pull requests for one
change and versions that can disagree. Separate *packages* still keep the costs apart: someone who depends on the
library does not download a GUI toolkit, because Cargo resolves each package's dependencies separately.

Splitting the repository would make sense if the app got its own maintainers or release schedule. Nothing here prevents that.

## Why one library crate

The numerical helpers could be a crate of their own, but crates.io requires every dependency of a published crate to be
published too, so a helper crate would become a public API that has to be kept stable. They are a hidden module instead.

## Rules that follow from this

- The library never prints, never exits and never opens a window. It returns `Result` with a typed error.
- Reading images and configuration files is behind the default feature `io`; without it the library needs no file access.
- Anything that both the command line and the app do belongs in the library (`batch`, `config`, `render`).
- All packages share one version number. The library follows semantic versioning; `pivrust::numerics` is exempt.
- Minimum supported Rust: 1.95 for the workspace (set by the GUI toolkit).
- Licence: MIT OR Apache-2.0, the convention for Rust crates. GPL and AGPL code must not be copied in.
