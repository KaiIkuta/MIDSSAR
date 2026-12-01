# MIDSSAR: MId Dispersion Spectrograph for Stellar Activity Research
Reduction module for MIDSSAR on the Seimei telescope:
[https://www.kusastro.kyoto-u.ac.jp/~iwamuro/CaHa/index.html](https://www.kusastro.kyoto-u.ac.jp/~iwamuro/CaHa/index.html)

The module runs the reduction procedure of
[Iwamuro's MIDSSAR page](https://www.kusastro.kyoto-u.ac.jp/~iwamuro/MIDSSAR/index.html)
(Bias → high-frequency Flat → Sky → Anchor → targets) automatically, using the original
C programs in `src/mzr/code`.

## Requirements

* Python ≥ 3.8 (standard library only)
* `gcc` and **cfitsio** — Colab/Ubuntu: `apt-get install -y libcfitsio-dev`, macOS: `brew install cfitsio`
* data files in `src/mzr/code`: `cal_C.dat`, `cal_H.dat`, `mzr_bundle.pos` and the **current**
  amp-glow templates `ampgC1.fits` … `ampgH3.fits` (downloaded from Iwamuro's page on first
  use if missing, or with `mzr.download_aux_files()`).

gnuplot is not needed: `double`, `merge` and `mzwarp` try to draw quick-look plots and only
print an error message (in `pipeline.log`) when gnuplot or its templates are missing.

The C programs are compiled automatically on first use (`mzr.build(force=True)` to rebuild);
`import mzr` itself has no side effects.

## Installation

```bash
pip install git+https://github.com/KaiIkuta/MIDSSAR.git
```

## Usage (Google Colab)

```python
from google.colab import drive
drive.mount('/content/drive')

!apt-get -qq install -y libcfitsio-dev > /dev/null
!pip -q install git+https://github.com/KaiIkuta/MIDSSAR.git

import mzr
red = mzr.mzr_reduction("20260921", base_dir="/content/drive/MyDrive/MIDSSAR")
red.target()    # objects in mzrc.log / mzrh.log
red.plan()      # frames chosen for each step (nothing is run, nothing is moved)
red.run_all()   # bias -> flat -> sky -> anchor -> targets, for C and H
```

`target()` prints one table per log and returns the object names:

```
[20260921H] 20260921/mzrh.log  (night 20260921)
    object       frames  exptime[s]   JST            total
    EK_Dra           20  60           18:39-18:59    20.0 min
    V889_Her        249  60/180       19:09-23:41   251.0 min
    EV_Lac            5  60           23:45-23:50     5.0 min
```

Objects chosen with `targets=[...]` are marked with `*`.  A single log can be listed with
`mzr.read_obslog("mzrh.log").target()`.

### Directory layout

The raw data of a night (`mzrc*.fits`, `mzrh*.fits`, `mzrc.log`, `mzrh.log`) are looked for in
`base_dir/20260921/`, `base_dir/260921/` or `base_dir` itself; the work directories are created
next to them, as in the manual procedure:

```
base_dir/20260921/
    20260921C/   mzrc*.fits  mzrc.log  camnum(=0)  bias.fits flat.fits ... <target>_dC_x.dat
    20260921H/   mzrh*.fits  mzrh.log  camnum(=1)  ...
```

Only the frames listed in that night's log are moved (nights are told apart by the time stamps
in the log; frames after midnight belong to the previous date).

### Options

```python
mzr.mzr_reduction(
    ["20260921", "20260922"],     # one or several nights (YYYYMMDD)
    channels=("C", "H"),          # CaHK and/or H-alpha
    base_dir=".",
    targets=None,                 # None = every object in the log, or e.g. ["V889_Her", "EK_Dra"]
    skyflat="auto",               # "auto" | "own" | "library" | "YYYYMMDD" (see below)
    skyflat_dirs=None,            # extra skyflat libraries, searched before mzr/skyflat
    use_local_skyflat=True,       # also use other nights under base_dir reduced with their own SKYFLAT
    save_skyflat=False,           # True: copy own sky products to mzr/skyflat (or give a directory)
    sky_set="auto",               # SKYFLAT set: "auto", "all" or index (0 = first set of 100)
    n_sky_iter=3,                 # (cp double_rf.fits flats.fits; cp double_y.dat flat.dat; double) x 3
    exclude_incomplete=True,      # skip calibration sets cancelled part-way (see below)
    set_size=None,                # e.g. {"anchor": 10, "bias": 100} to change the set sizes
    fringe_correction=True,       # frcor on the merged H-alpha spectrum -> *_dH_xf.dat
    make_gif=True,                # only if gnuplot made spec_*.png
    ampg_suffix="",               # "_20260720" to use the dated amp-glow templates
    auto_download=True,
    keep_going=True,              # continue with other targets/channels after an error
    verbose=1,                    # 0: summary, 1: commands, 2: full output of the C programs
).run_all(steps=None)             # or e.g. steps="target" / ("anchor", "target")
```

### What `run_all()` does

| step | manual procedure | automated selection |
|---|---|---|
| bias | `grep BIAS mzrc.log > bias; ../sigclip bias bias.fits` | all complete BIAS sets |
| flat | `sigclip flatd/flat1/flat2`, `ave`, `mkflat`, `mv flat0_xy.fits flat.fits` | complete 100-frame blocks; flat1/flat2 split by slit position (= alternating blocks) |
| sky | `sigclip skyd/sky`, `mzwarp`, `double` + 3 × (cp, `double`) | complete SKYFLAT set with median max between 20000 ADU and saturation (last one), darks = the complete set taken just before it |
| anchor | `split -l 10 anc/ancd`, `sigclip ancd_NNN`, `sigclip anc_NNN` | complete sets of 10 found from the time stamps, each paired with the dark set taken just before it |
| target | `reduc`, `double ... anc`, `convert`, `merge`, (`frcor`) | every object name in the log (replaces `grep OBJECT`) |

### Cancelled sets

Calibration frames are taken in sets of fixed size: Anchor and its darks 10, Bias, INSTFLAT
(per slit position), the LED darks and Sky 100, sky darks 10.  A set is the frames taken in
one go (found from the time stamps in the log, INSTFLAT also from the slit position).  Sets
whose number of frames is not a multiple of the set size were cancelled part-way and are
**not used** (`[WARN] cancelled ... set skipped` in the output and in `pipeline.log`; shown by
`plan()` as `skip cancelled [...]`).  When a set was restarted immediately after the cancel,
the run is split at the pause and the complete set is still used.  Use
`exclude_incomplete=False` to use every frame, or `set_size={...}` if the set sizes change.

### Nights without SKYFLAT

With `skyflat="auto"` a night without SKYFLAT frames (or whose SKYFLAT reduction fails) uses
`mzwarp_dxdy.fits`, `flats.fits` and `flat.dat` of the **nearest date** found in
`skyflat_dirs`, `src/mzr/skyflat` and (with `use_local_skyflat`) other nights under `base_dir`
reduced with their own SKYFLAT. See [`src/mzr/skyflat/README.md`](src/mzr/skyflat/README.md)
for the library layout; add a night with
`mzr.save_skyflat("<base>/20260922/20260922H", "20260922", "H")`. The source used is written
to `skyflat_info.json` in the work directory.

### Outputs (per work directory)

| file | content |
|---|---|
| `<target>_d<ch>_x.dat` | merged spectrum (`merge`) — the final product |
| `<target>_d<ch>_NNN_x.dat` | spectrum of each frame (columns 7–10 added by `merge`) |
| `<target>_dH_xf.dat` | fringe-corrected merged H-alpha spectrum (`frcor`) |
| `<OBJECT>_<ch>.log` | EW log written by `double` |
| `<target>_<ch>.gif`, `<target>_<ch>r.gif` | animations of spec.png (`double` / `merge`) |
| `pipeline.log` | every command and the full output of the C programs |

Target names are used as file prefixes; characters other than `A-Za-z0-9._+-` are replaced
(`*__16_Sgr` → `16_Sgr`).

### Notes on running the C programs

* The programs find `cal_?.dat`, `ampg*.fits`, `mzr_bundle.pos` and the gnuplot templates via
  `argv[0]` (`../double` → `../`), and copy `argv[0]` into a 32-byte buffer. For every night the
  module therefore makes a short directory (`/tmp/mzrXXXXXXXX/`) with links to the binaries and
  data files and private copies of `cal_C.dat`/`cal_H.dat` (`mzwarp` rewrites their first line).
  The package directory is never modified.
* Most programs exit with status 0 after an error, so every step checks that its output files
  were written.
* `double` needs at least two `anc_NNN.fits` when given the prefix `anc`; with a single anchor set
  `anc_000.fits` is passed directly. `merge` needs ≥ 2 frames (and handles at most 512).
* Old `<target>_r<ch>_NNN.fits` / `_d<ch>_NNN*` files are removed before a target is reduced
  again, because `double` and `merge` read consecutive numbers until one is missing.

## Tests

```bash
pip install pytest numpy
python -m pytest tests                       # fast unit tests
MZR_SLOW_TESTS=1 python -m pytest tests      # + end-to-end run of all C programs on synthetic data (~0.5 GB)
```

## Analysis procedure (Japanese): 

[https://www.kusastro.kyoto-u.ac.jp/~iwamuro/MIDSSAR/index.html](https://www.kusastro.kyoto-u.ac.jp/~iwamuro/MIDSSAR/index.html)

## Paper

[Iwamuro et al. 2026, PASJ, psag158](https://doi.org/10.1093/pasj/psag158)

## Citation

```bash
@ARTICLE{Iwamuro2026,
       author = {{Iwamuro}, Fumihde and {Nogami}, Daisaku and {Maehara}, Hiroyuki and {Kino}, Masaru and {Ikuta}, Kai and {Tajitsu}, Akito and {Lee}, Sanghee and {Kawabata}, Miho and {Isogai}, Keisuke and {Taguchi}, Kenta and et al.},
        title = "{MIDSSAR: MId dispersion spectrograph for stellar activity research}",
      journal = {\pasj},
     keywords = {Instrumentation and Methods for Astrophysics, Solar and Stellar Astrophysics},
         year = 2026,
        month = nov,
          doi = {10.1093/pasj/psag158},
archivePrefix = {arXiv},
       eprint = {2610.22834},
 primaryClass = {astro-ph.IM},
       adsurl = {https://scixplorer.org/abs/2026PASJ..tmp..246I},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```

