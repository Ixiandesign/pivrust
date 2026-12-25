# Benchmarks against other open PIV programs

These scripts run pivrust and eight other open programs on the same images and compare their errors and times. The results are in
[docs/benchmarks.md](../docs/benchmarks.md).

The other programs are not part of pivrust. Some are under the GPL, LGPL or AGPL, so the scripts here only call them, and none of their code
may be copied into the crates ([rule](../CONTRIBUTING.md)).

## Data

`DATA` is any folder with 15 GB of space; the examples use `data` in the repository, which Git ignores.

```sh
cargo run --release -p pivrust-validation -- --data data   # PIV Challenge, VSJ standard images, air jet, PIVlab's own test
python benchmarks/fetch_cai.py data                        # eight kinds of flow by Cai et al.
python benchmarks/fetch_channel.py data                    # turbulent channel flow, 3 GB
cd benchmarks && matlab -batch "make_robustness('../data')"
python benchmarks/prepare.py data                          # the same layout for all programs, in data/bench
```

| Images | Truth | Source | Terms |
| --- | --- | --- | --- |
| `cai_*`: 20 pairs each of 8 flows, 256 px | known at every pixel | [Cai et al. 2019](https://doi.org/10.1007/s00348-019-2717-2) | research only |
| `disc`: photographs of a rotating disc | rigid rotation | 4th PIV Challenge, case F ([Kähler et al. 2016](https://doi.org/10.1007/s00348-016-2173-1)) | with source |
| `waves`: sine waves of 400 to 20 px | amplitudes | 3rd PIV Challenge, case A4 ([Stanislas et al. 2008](https://doi.org/10.1007/s00348-008-0462-z)) | with source |
| `standard`: images 01 and 03 to 08 | computed flow | [VSJ, Okamoto et al. 2000](https://doi.org/10.1088/0957-0233/11/6/311) | with source |
| `jet_*`: photographs of an air jet | a second camera with almost four times as many pixels per mm | [Neal et al. 2015](https://doi.org/10.1088/0957-0233/26/7/074003) | with source |
| `noise_*`: uniform motion with more and more noise | known | script of [Thielicke & Sonntag 2021](https://doi.org/10.5334/jors.334) | with source |
| `channel_*`: 200 pairs of 4 MP, clean and noisy | statistics of the particles | [PIVTOOLs' authors](https://doi.org/10.5258/SOTON/D3981) | CC BY 4.0 |

## Programs

`TOOLS` holds one Python 3.12 environment per program, so that their requirements do not mix, and the two programs that are not on PyPI.

```sh
cd data/tools
for e in openpiv pairs fluid ffpiv pivtools gpu torch; do uv venv --python 3.12 env-$e; done
uv pip install -p env-openpiv  openpiv==0.27.1 openpiv-rust==0.27.1 pillow
uv pip install -p env-pairs    PaIRS-UniNa==0.2.12 pillow
uv pip install -p env-fluid    fluidimage==0.5.5 pillow
uv pip install -p env-ffpiv    ffpiv==0.2.1 rocket-fft==0.4.1 pillow
uv pip install -p env-pivtools pivtools==0.7.0 pillow
uv pip install -p env-gpu      cupy-cuda12x==14.3.0 scipy pillow
uv pip install -p env-torch    torchpiv==0.1.18 pillow torch==2.14.1 --index-strategy unsafe-best-match --extra-index-url https://download.pytorch.org/whl/cu126
git clone https://github.com/ali-sh-96/openpiv-python-gpu openpiv-gpu-ali && git -C openpiv-gpu-ali checkout d50d505
```

PIVlab 3.14.1 is unpacked to `TOOLS/PIVlab-3.14.1` and needs MATLAB (R2024b here) with the Image Processing, Parallel Computing and,
for optical flow, Wavelet toolboxes.

## Running

```sh
cd benchmarks
cargo build --release -p pivrust-validation --bin pivrust-bench
./run_fields.sh ../data/tools ../data/bench ../data/results        # every setting on every case
PROGRAMS="pivrust openpiv" ONLY="default" ./run_fields.sh ../data/tools ../data/bench ../data/results channel_clean channel_noisy
QUICK=1 ./run_speed.sh ../data/tools ../data/bench ../data/quick   # tries whether everything runs
./run_speed.sh ../data/tools ../data/bench ../data/results         # with nothing else running
python judge.py ../data ../data/results                            # errors, in results/accuracy.json and ensemble.json
python report.py ../data/results ../docs                           # tables and charts of docs/benchmarks.md and README.md
```

Every program runs as its documentation says. That includes the numbers of processes: as many as there are threads for Python programs, and as many
workers as MATLAB starts by itself for PIVlab. fluidimage needs `OMP_NUM_THREADS=1`, without which it was up to 15 times slower here.
`ONLY="fast;default"` measures only these settings.

`tools/run_NAME` runs one program. The settings are at its top, with where they come from. To add a program, write a runner that
returns x, y, u, v for two images and check its places with `judge.py --places`.

### Keeping the processor free

A time means little if another program takes cores meanwhile, or if Windows slows the measured one down. `run_speed.sh` therefore starts
`tools/full_speed.py`, which does three things for the measured programs and changes no other:

- It gives them high priority, so others get only the time that they leave. As a test, 12 other threads were kept busy: at normal priority
  pivrust then got 8 of the 16 threads, and at high priority it took as long as alone. The desktop may respond slowly meanwhile;
  `PRIORITY=normal` or `PRIORITY=above` before the command changes that.
- It switches off the power saving by which Windows 11 runs programs without a window on slow cores. That alone doubled the times here.
- It writes to `RESULTS/load.txt` every 10 s how many threads the measured programs and all others kept busy, which others took most,
  and how much memory was free. Repeat what was disturbed.

Priority does not protect memory or the graphics card. Close what needs either.
