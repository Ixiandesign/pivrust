# pivrust-validation

This package tests pivrust on open datasets and synthetic images and writes [`docs/validation.md`](../../docs/validation.md) with
its charts. It is not published.

```sh
cargo run --release -p pivrust-validation                  # everything; writes the page
cargo run --release -p pivrust-validation -- --list        # lists the studies
cargo run --release -p pivrust-validation -- disc jet      # runs some studies and prints them
cargo run --release -p pivrust-validation -- --data D:/piv # keeps the images in another folder than data/
```

The exit code is 1 if a result exceeds its limit, and 2 if something else went wrong, such as a download.

## Limits

Where possible, a limit comes from the literature, such as the share of wrong vectors that a commercial program gave on the same
test. Where there is no such number, the limit is a little above the result of the first release, so it only shows when pivrust gets
worse. **If a result exceeds its limit, find out why before you change the limit.**

## Other programs

`others/results` holds the results of PIVlab and OpenPIV on the same images, so you do not need these programs to write the page. To
produce the results again, first run the validation once, because it downloads and creates the images. Then:

```sh
cd crates/pivrust-validation/others
uv run --no-project --with openpiv==0.27.1 --with imagecodecs python openpiv_fields.py ../../../data results/openpiv
matlab -batch "pivlab_fields('PIVLAB', '../../../data', 'results/pivlab')"
```

`PIVLAB` is the folder with your copy of [PIVlab](https://github.com/Shrediquette/PIVlab), which needs MATLAB with the Image
Processing Toolbox. Both scripts only call the programs and contain none of their code.

## Add a study

Write a function `fn(&Store) -> Result<Section, Box<dyn Error>>` in `src/cases`, add it to `STUDIES` in `src/main.rs`, and
give it at least one limit. If it downloads files, add their address and SHA-256 checksum to `src/data.rs`. Do not add images
to the repository unless their licence allows it.
