# Python bindings

A small Python module, `pivrust`, that gives access to the optical-flow solver, the post-processing and the cutting analysis. It is
here for programs that already call these functions. It does not cover the whole crate and is not published on PyPI.

If you are writing a new script, use the [command line](../../crates/pivrust-cli/README.md) instead. It writes files that NumPy can
open.

To build the module:

    uv tool run maturin build --release --manifest-path bindings/python/Cargo.toml
