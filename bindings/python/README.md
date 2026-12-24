# Python bindings

A thin module, `pivrust`, over the optical-flow solver, the post-processing and the cutting analysis. It exists for programs that
already call these functions; it is not published to PyPI and does not cover the whole crate. For scripts use the
[command line](../../crates/pivrust-cli/README.md), which reads and writes files that NumPy opens.

    uv tool run maturin build --release --manifest-path bindings/python/Cargo.toml
