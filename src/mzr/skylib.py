"""Library of reduced skyflat products for nights without SKYFLAT frames.

Iwamuro's procedure: *if there is no Sky data on the night, bring mzwarp_dxdy.fits,
flats.fits and flat.dat from the nearest observation date.*  This module looks for
those products in

1. directories given by the user (``skyflat_dirs``),
2. the package directory ``mzr/skyflat`` (shared library, kept in the repository),
3. optionally other nights already reduced under ``base_dir`` whose sky products were
   made from their own SKYFLAT frames,

and picks the entry closest in date (ties -> the earlier date).

Accepted layouts inside a library directory (any depth)::

    skyflat/20260922H/mzwarp_dxdy.fits(.gz)   flats.fits(.gz)   flat.dat   [cal_H.dat]
    skyflat/20260922/20260922C/...            (same files, date sub-directory)
    skyflat/20260922H/20260922H_mzwarp_dxdy.fits ...   ("*_" prefixed names, as distributed)
    skyflat/20260922H_mzwarp_dxdy.fits, 20260922H_flats.fits, 20260922H_flat.dat   (flat)
"""
from __future__ import annotations

import datetime as _dt
import gzip
import json
import os
import re
import shutil
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence

from ._build import PACKAGE_DIR

SKYFLAT_DIR = str(PACKAGE_DIR / "skyflat")
SKY_FILES = ("mzwarp_dxdy.fits", "flats.fits", "flat.dat")
INFO_FILE = "skyflat_info.json"

_DIR_RE = re.compile(r"^(\d{8})([CH])$")
_LOOSE_RE = re.compile(r"^(\d{8})([CH])_(mzwarp_dxdy\.fits|flats\.fits|flat\.dat|cal_[CH]\.dat)(\.gz)?$")


@dataclass
class SkyflatEntry:
    date: str
    channel: str
    files: Dict[str, str]           # canonical name -> path (may end with .gz)
    location: str
    kind: str                       # "library" or "local"
    cal: Optional[str] = None       # cal_?.dat snapshot written after mzwarp, if any
    info: Dict[str, object] = field(default_factory=dict)

    def days_from(self, date: str) -> int:
        return _ordinal(self.date) - _ordinal(date)

    def __str__(self) -> str:
        return f"{self.date}{self.channel} ({self.kind}: {self.location})"


def _ordinal(date: str) -> int:
    return _dt.datetime.strptime(date, "%Y%m%d").toordinal()


def _valid_date(s: str) -> bool:
    try:
        _ordinal(s)
        return True
    except ValueError:
        return False


def _pick(filenames: Sequence[str], name: str) -> Optional[str]:
    for cand in (name, name + ".gz"):
        if cand in filenames:
            return cand
    pref = sorted(f for f in filenames if f.endswith("_" + name) or f.endswith("_" + name + ".gz"))
    return pref[0] if pref else None


def _read_info(path: str) -> Dict[str, object]:
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def _walk(root: str, max_depth: int):
    root = os.path.abspath(root)
    base_depth = root.rstrip(os.sep).count(os.sep)
    for dirpath, dirnames, filenames in os.walk(root):
        if dirpath.count(os.sep) - base_depth >= max_depth:
            dirnames[:] = []
        dirnames[:] = [d for d in dirnames if not d.startswith(".")]
        yield dirpath, filenames


def scan(root: str, kind: str = "library", max_depth: int = 4) -> List[SkyflatEntry]:
    """List complete skyflat entries under ``root``.

    For ``kind="local"`` (reduction directories) only directories whose sky products
    were made from that night's own SKYFLAT frames are returned.
    """
    out: List[SkyflatEntry] = []
    if not root or not os.path.isdir(root):
        return out
    for dirpath, filenames in _walk(root, max_depth):
        name = os.path.basename(dirpath)
        m = _DIR_RE.match(name)
        if m and _valid_date(m.group(1)):
            date, ch = m.groups()
            files = {n: _pick(filenames, n) for n in SKY_FILES}
            if all(files.values()):
                info = _read_info(os.path.join(dirpath, INFO_FILE))
                if kind == "local":
                    own = info.get("source") == "own" or (not info and "sky.fits" in filenames)
                    if not own:
                        continue
                cal = _pick(filenames, f"cal_{ch}.dat")
                out.append(SkyflatEntry(
                    date, ch, {n: os.path.join(dirpath, f) for n, f in files.items()},
                    dirpath, kind, os.path.join(dirpath, cal) if cal else None, info))
                continue
        if kind != "library":
            continue
        loose: Dict[tuple, Dict[str, str]] = {}
        for f in filenames:
            lm = _LOOSE_RE.match(f)
            if lm and _valid_date(lm.group(1)):
                loose.setdefault((lm.group(1), lm.group(2)), {})[lm.group(3)] = os.path.join(dirpath, f)
        for (date, ch), files in sorted(loose.items()):
            if all(n in files for n in SKY_FILES):
                out.append(SkyflatEntry(date, ch, {n: files[n] for n in SKY_FILES}, dirpath,
                                        kind, files.get(f"cal_{ch}.dat")))
    return out


def list_skyflats(channel: Optional[str] = None, skyflat_dirs: Iterable[str] = (),
                  include_package: bool = True, local_dirs: Iterable[str] = ()) -> List[SkyflatEntry]:
    """All available skyflat entries (optionally for one channel), sorted by date."""
    roots = [(d, "library") for d in skyflat_dirs]
    if include_package:
        roots.append((SKYFLAT_DIR, "library"))
    roots += [(d, "local") for d in local_dirs]
    seen, out = set(), []
    for root, kind in roots:
        for e in scan(os.path.expanduser(root), kind):
            key = os.path.realpath(e.location), e.date, e.channel
            if key in seen or (channel and e.channel != channel):
                continue
            seen.add(key)
            out.append(e)
    return sorted(out, key=lambda e: (e.date, e.channel))


def find_skyflat(date: str, channel: str, skyflat_dirs: Iterable[str] = (),
                 include_package: bool = True, local_dirs: Iterable[str] = (),
                 exclude: Iterable[str] = (), only_date: Optional[str] = None
                 ) -> Optional[SkyflatEntry]:
    """Entry nearest in date to ``date`` for ``channel`` (ties: earlier date, then search order)."""
    excl = {os.path.realpath(p) for p in exclude}
    roots = [(d, "library") for d in skyflat_dirs]
    if include_package:
        roots.append((SKYFLAT_DIR, "library"))
    roots += [(d, "local") for d in local_dirs]
    cands = []
    for order, (root, kind) in enumerate(roots):
        for e in scan(os.path.expanduser(root), kind):
            if e.channel != channel or os.path.realpath(e.location) in excl:
                continue
            if only_date and e.date != only_date:
                continue
            d = e.days_from(date)
            cands.append((abs(d), d > 0, order, e))
    if not cands:
        return None
    cands.sort(key=lambda c: c[:3])
    return cands[0][3]


def _copy_maybe_gz(src: str, dst: str) -> None:
    tmp = dst + ".part"
    if src.endswith(".gz"):
        with gzip.open(src, "rb") as fi, open(tmp, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    else:
        shutil.copyfile(src, tmp)
    os.replace(tmp, dst)


def read_fits_header(path: str) -> Dict[str, str]:
    """Minimal primary-header reader (keyword -> raw value string); handles .gz."""
    opener = gzip.open if path.endswith(".gz") else open
    hdr: Dict[str, str] = {}
    with opener(path, "rb") as fh:
        while True:
            block = fh.read(2880)
            if len(block) < 2880:
                break
            for i in range(0, 2880, 80):
                card = block[i:i + 80].decode("ascii", "replace")
                key = card[:8].strip()
                if key == "END":
                    return hdr
                if card[8:10] == "= ":
                    hdr[key] = card[10:].split("/")[0].strip().strip("'").strip()
    return hdr


def install_skyflat(entry: SkyflatEntry, work_dir: str) -> Dict[str, object]:
    """Copy (and un-gzip) the three products into ``work_dir`` and record where they came from."""
    hdr = read_fits_header(entry.files["mzwarp_dxdy.fits"])
    if "MZ_ANCX1" not in hdr:
        raise ValueError(f"{entry.files['mzwarp_dxdy.fits']} does not look like an mzwarp_dxdy.fits")
    for name, src in entry.files.items():
        _copy_maybe_gz(src, os.path.join(work_dir, name))
    icen = None
    if entry.cal:
        try:
            opener = gzip.open if entry.cal.endswith(".gz") else open
            with opener(entry.cal, "rt") as fh:
                icen = int(fh.readline().split()[2])
        except (OSError, ValueError, IndexError):
            icen = None
    info = {
        "source": entry.kind,
        "date": entry.date,
        "channel": entry.channel,
        "origin": entry.location,
        "spec_ctr": hdr.get("SPEC-CTR"),
        "cal_icen": icen,
        "installed": _dt.datetime.now().isoformat(timespec="seconds"),
    }
    with open(os.path.join(work_dir, INFO_FILE), "w") as fh:
        json.dump(info, fh, indent=2)
    return info


def save_skyflat(work_dir: str, date: str, channel: str, dest_root: Optional[str] = None,
                 compress: bool = True, overwrite: bool = False) -> str:
    """Export the sky products of a reduced night into a library (default: ``mzr/skyflat``).

    Creates ``<dest_root>/<date><channel>/`` with mzwarp_dxdy.fits.gz, flats.fits.gz,
    flat.dat, the cal_?.dat snapshot and skyflat_info.json.  Commit the directory to
    the repository (src/mzr/skyflat) to share it.
    """
    dest_root = os.path.expanduser(dest_root or SKYFLAT_DIR)
    dest = os.path.join(dest_root, f"{date}{channel}")
    if os.path.isdir(dest) and os.listdir(dest) and not overwrite:
        raise FileExistsError(f"{dest} already exists (use overwrite=True)")
    os.makedirs(dest, exist_ok=True)
    for name in SKY_FILES:
        src = os.path.join(work_dir, name)
        if not os.path.isfile(src):
            raise FileNotFoundError(src)
        for old in (name, name + ".gz"):
            if os.path.exists(os.path.join(dest, old)):
                os.remove(os.path.join(dest, old))
        if compress and name.endswith(".fits"):
            with open(src, "rb") as fi, gzip.open(os.path.join(dest, name + ".gz"), "wb") as fo:
                shutil.copyfileobj(fi, fo)
        else:
            shutil.copyfile(src, os.path.join(dest, name))
    for extra in (f"cal_{channel}.dat", INFO_FILE):
        if os.path.isfile(os.path.join(work_dir, extra)):
            shutil.copyfile(os.path.join(work_dir, extra), os.path.join(dest, extra))
    return dest
