# pivrust-validation

Tests pivrust on open datasets and synthetic images and writes [`docs/validation.md`](../../docs/validation.md) with its
charts. This package is not published.

```sh
cargo run --release -p pivrust-validation                  # everything; writes the page
cargo run --release -p pivrust-validation -- --list        # names of the studies
cargo run --release -p pivrust-validation -- disc jet      # some studies; prints them
cargo run --release -p pivrust-validation -- --data D:/piv # keep the images elsewhere than in data/
```

It ends with exit code 1 if a result breaks its limit and 2 if something went wrong, such as a download.

## Limits

A limit is either a number from the literature (such as the share of wrong vectors of a commercial program on the same test)
or, where there is none, a little above the result of the first release. The second kind only guards against getting worse.
**If a limit breaks, find out why before you change it.**

## Other programs

`others/results` holds what PIVlab and OpenPIV found on the same images, so the page can be written without them. To make the
results anew, first run the validation once, which downloads and draws the images. Then:

```sh
cd crates/pivrust-validation/others
uv run --no-project --with openpiv==0.27.1 --with imagecodecs python openpiv_fields.py ../../../data results/openpiv
matlab -batch "pivlab_fields('PIVLAB', '../../../data', 'results/pivlab')"
```

`PIVLAB` is a copy of [PIVlab](https://github.com/Shrediquette/PIVlab); it needs MATLAB with the Image Processing Toolbox.
Both scripts only call the programs and contain none of their code.

## Add a study

Write a function `fn(&Store) -> Result<Section, Box<dyn Error>>` in `src/cases`, add it to `STUDIES` in `src/main.rs`, and
give it at least one limit. Files from the internet get an address and a SHA-256 checksum in `src/data.rs`. Do not add images
to the repository unless their licence allows it.
