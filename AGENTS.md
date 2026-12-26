# pivrust, for coding agents

Two different jobs bring you here:

- **Building pivrust into another program, or analysing images with it**: follow [skills/pivrust/SKILL.md](skills/pivrust/SKILL.md). Nothing
  below concerns you.
- **Changing pivrust itself**: read on.

## Changing pivrust

[CONTRIBUTING.md](CONTRIBUTING.md) has the set-up, the folders and the rules. Read it before the first edit; the rules on tests, licences and
validation are strict. The table at the top of [lib.rs](crates/pivrust/src/lib.rs) says which module does what, and [docs/design](docs/design)
why it is so. This page adds what those do not say.

**Behaviour lives in the library.** The command line and the app read arguments or clicks, call `crates/pivrust`, and show the result.

**A new analysis setting** goes into `Settings` in `crates/pivrust/src/piv.rs`, with its limits in `Settings::check`. The command line reads it from
settings files by itself. The app needs a control in `crates/pivrust-app/src/settings.rs`, and `docs/methods.md` a sentence with the paper it
comes from.

**Written by programs, so change the program instead:**

| File | Written by |
| --- | --- |
| `docs/validation.md`, its charts | `cargo run --release -p pivrust-validation`, from `src/intro.md` and `src/references.md` in its crate |
| `docs/charts/bench_*.svg`; in `docs/benchmarks.md` and `README.md` the tables between `<!-- name -->` and `<!-- /name -->` | `benchmarks/report.py` |

**`crates/pivrust/src/guide.md` is documentation and test at once.** Its Rust code runs with `cargo test --doc -p pivrust`. Change it together with
the interface that it describes, and check that `skills/pivrust/SKILL.md` still agrees.

**The last digits matter.** Several tests compare with reference values of PIVlab, and results must be the same on any number of threads. Keep the
order of floating-point operations unless the change is about it.

**Search with `git grep` or `rg`.** `data/` and `target/` are ignored by git and hold many gigabytes once the validation or the benchmarks have run.

**Style:** short, plain sentences in documents and messages, for readers whose first language may not be English. An error says what would be
accepted. The name of a test is a sentence that is true when it passes.

**Done** means that every command in [ci.yml](.github/workflows/ci.yml) passes on your machine, a change that users notice stands in
[CHANGELOG.md](CHANGELOG.md), and `docs/validation.md` is new if a method changed. Publishing, tags and releases are left to the maintainer.
