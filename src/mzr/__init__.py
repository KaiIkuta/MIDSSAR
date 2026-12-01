"""mzr -- reduction pipeline for MIDSSAR (MId Dispersion Spectrograph for Stellar Activity Research).

Quick start::

    import mzr
    red = mzr.mzr_reduction("20260921", base_dir="/content/drive/MyDrive/MIDSSAR")
    red.target()     # objects observed (from mzrc.log / mzrh.log)
    red.plan()       # which frames will be used (nothing is executed)
    red.run_all()    # bias -> flat -> sky -> anchor -> targets

The C programs of the procedure (https://www.kusastro.kyoto-u.ac.jp/~iwamuro/MIDSSAR/)
live in ``mzr/code`` and are compiled on first use (``mzr.build()`` to force).
Reduced skyflat products for nights without SKYFLAT frames are taken from ``mzr/skyflat``.
Importing the package has no side effects.
"""
from ._version import __version__
from ._build import (CODE_DIR, BuildError, Runtime, bin_dir, build, check_aux_files,
                     download_aux_files, ensure_binaries, print_environment)
from .obslog import SET_SIZE, ObsLog, LogEntry, complete_sets, read_obslog, target_prefix
from .core import mzr_core
from .skylib import SKYFLAT_DIR, find_skyflat, list_skyflats, save_skyflat
from .reduction import StepError, mzr_reduction

__all__ = [
    "__version__", "CODE_DIR", "SKYFLAT_DIR", "BuildError", "StepError", "Runtime",
    "bin_dir", "build", "ensure_binaries", "check_aux_files", "download_aux_files",
    "print_environment", "ObsLog", "LogEntry", "read_obslog", "complete_sets", "SET_SIZE",
    "mzr_core", "mzr_reduction",
    "find_skyflat", "list_skyflats", "save_skyflat", "target_prefix",
]
