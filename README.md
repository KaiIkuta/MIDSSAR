# MIDSSAR: MId Dispersion Spectrograph for Stellar Activity Research
Reduction module for MIDSSAR on Seimei telescope:
[https://www.kusastro.kyoto-u.ac.jp/~iwamuro/CaHa/index.html](https://www.kusastro.kyoto-u.ac.jp/~iwamuro/CaHa/index.html)


## Installation

```bash
pip install git+https://github.com/KaiIkuta/MIDSSAR.git
```

## Import (To be developed soon)

```python
import mzr
mzr.mzr_reduction(obs_dates=["20260425"],observer=["Ikuta"]).run_all()
```
### Memorandum
If skyflat was not taken, it should be downloaded from our folder (or copied from your recent analysis).

Calibration should be analysed automatically (easily), and the target should be designated from observer name.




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

