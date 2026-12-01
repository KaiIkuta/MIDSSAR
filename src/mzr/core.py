"""Directory preparation for MIDSSAR data (``mkdir 2026XXXXC; mv mzrc* 2026XXXXC; echo 0 > camnum``)."""
from __future__ import annotations

import datetime as _dt
import glob
import os
import re
import shutil
from typing import Dict, Iterable, List, Optional, Tuple, Union

from .obslog import ObsLog, target_prefix as _prefix

#: channel -> (raw-file prefix, camera number written to ``camnum``)
CHANNELS: Dict[str, Tuple[str, int]] = {"C": ("mzrc", 0), "H": ("mzrh", 1)}


def normalize_dates(obs_dates: Union[str, int, Iterable[Union[str, int]]]) -> List[str]:
    if isinstance(obs_dates, (str, int)):
        obs_dates = [obs_dates]
    out = []
    for d in obs_dates:
        s = str(d).strip()
        try:
            ok = re.fullmatch(r"\d{8}", s) is not None and bool(_dt.datetime.strptime(s, "%Y%m%d"))
        except ValueError:
            ok = False
        if not ok:
            raise ValueError(f"observation date must be YYYYMMDD, got {d!r}")
        if s not in out:
            out.append(s)
    if not out:
        raise ValueError("no observation date given")
    return out


def normalize_channels(channels: Union[str, Iterable[str]]) -> List[str]:
    if isinstance(channels, str):
        channels = list(channels)  # "CH" -> ["C", "H"]
    out = []
    for c in channels:
        c = str(c).upper()
        if c not in CHANNELS:
            raise ValueError(f"channel must be 'C' (CaHK) or 'H' (H-alpha), got {c!r}")
        if c not in out:
            out.append(c)
    return out


class mzr_core:
    """Creates ``<date>C`` / ``<date>H``, moves the raw frames there and writes ``camnum``.

    Raw data of a night (``mzrc*.fits``, ``mzrh*.fits``, ``mzrc.log``, ``mzrh.log``) are
    looked for in ``base_dir/<YYYYMMDD>``, ``base_dir/<YYMMDD>`` or ``base_dir`` itself,
    and the work directories are created next to them, e.g.
    ``base_dir/20260921/20260921H`` (layout of the manual / Colab notebook).
    Only the frames listed in that night's log are moved, so raw data of several
    nights can share a directory as long as the logs differ.
    """

    def __init__(self, obs_dates, base_dir: str = ".", channels=("C", "H"), verbose: int = 1):
        self.obs_dates = normalize_dates(obs_dates)
        self.base_dir = os.path.abspath(os.path.expanduser(str(base_dir)))
        self.channels = normalize_channels(channels)
        self.verbose = int(verbose)

    # ------------------------------------------------------------------------------
    def _say(self, msg: str) -> None:
        if self.verbose:
            print(msg)

    def _has_data(self, root: str, date: str) -> bool:
        for ch in self.channels:
            if os.path.isdir(os.path.join(root, f"{date}{ch}")):
                return True
            if glob.glob(os.path.join(glob.escape(root), CHANNELS[ch][0] + "*.log")):
                return True
        return False

    def date_root(self, date: str) -> str:
        """Directory that holds the raw data and the work directories of ``date``."""
        for cand in (os.path.join(self.base_dir, date), os.path.join(self.base_dir, date[2:]),
                     self.base_dir):
            if os.path.isdir(cand) and self._has_data(cand, date):
                return cand
        return self.base_dir

    def work_dir(self, date: str, ch: str) -> str:
        return os.path.join(self.date_root(date), f"{date}{ch}")

    # ------------------------------------------------------------------------------
    def find_log(self, directory: str, date: str, ch: str) -> Optional[str]:
        """Observation log of ``ch`` for night ``date`` in ``directory`` (``mzrc*.log`` / ``mzrh*.log``)."""
        prefix = CHANNELS[ch][0]
        paths = sorted(glob.glob(os.path.join(glob.escape(directory), prefix + "*.log")))
        logs = []
        for p in paths:
            try:
                lg = ObsLog.read(p)
            except OSError:
                continue
            if len(lg):
                logs.append((p, lg))
        if not logs:
            return None
        match = [(p, lg) for p, lg in logs if lg.night == date]
        if match:
            # prefer the plain name (mzrc.log), then the longest log
            match.sort(key=lambda x: (os.path.basename(x[0]) != prefix + ".log", -len(x[1])))
            if len(match) > 1:
                self._say(f"  [WARN] several logs for {date}{ch}: "
                          f"{[os.path.basename(p) for p, _ in match]}; using {os.path.basename(match[0][0])}")
            return match[0][0]
        if len(logs) == 1:
            p, lg = logs[0]
            self._say(f"  [WARN] {os.path.basename(p)} contains night {lg.night}, not {date}; using it anyway")
            return p
        self._say(f"  [WARN] none of {[os.path.basename(p) for p, _ in logs]} is for night {date}")
        return None

    def locate_log(self, date: str, ch: str) -> Optional[str]:
        """Log of ``date``/``ch`` wherever it is now (work directory first, then raw directory)."""
        root = self.date_root(date)
        wd = os.path.join(root, f"{date}{ch}")
        found = self.find_log(wd, date, ch) if os.path.isdir(wd) else None
        return found or self.find_log(root, date, ch)

    def prepare(self, date: str, ch: str) -> Optional[str]:
        """Prepare ``<date><ch>``; returns the work directory or None if there are no data."""
        root = self.date_root(date)
        wd = os.path.join(root, f"{date}{ch}")
        log_path = self.locate_log(date, ch)
        if log_path is None:
            self._say(f"[{date}{ch}] no observation log ({CHANNELS[ch][0]}*.log) in {root} or {wd}; skipped")
            return None
        os.makedirs(wd, exist_ok=True)
        log = ObsLog.read(log_path)
        moved = missing = 0
        for e in log:
            src, dst = os.path.join(root, e.filename), os.path.join(wd, e.filename)
            if os.path.isfile(dst):
                continue
            if os.path.isfile(src):
                shutil.move(src, dst)
                moved += 1
            else:
                missing += 1
        if os.path.dirname(os.path.abspath(log_path)) != os.path.abspath(wd):
            dst = os.path.join(wd, os.path.basename(log_path))
            if os.path.exists(dst):
                os.remove(dst)
            shutil.move(log_path, dst)
            moved += 1
        with open(os.path.join(wd, "camnum"), "w") as fh:
            fh.write(f"{CHANNELS[ch][1]}\n")
        msg = f"[{date}{ch}] {wd}: moved {moved} file(s)"
        if missing:
            msg += f", {missing} frame(s) listed in the log not found"
        self._say(msg)
        return wd

    def _target_selection(self) -> Optional[List[str]]:
        """Names chosen for reduction (marked with * by :meth:`target`); None = all."""
        return None

    def target(self, show: bool = True) -> List[str]:
        """List the objects observed in ``mzrc.log`` / ``mzrh.log`` of every date and channel.

        Works before and after the data are moved (the logs are read where they are).
        Prints one table per log and returns the object names (first appearance order),
        which can be passed to ``mzr_reduction(..., targets=[...])``.
        """
        names: List[str] = []
        sel = self._target_selection()
        for date in self.obs_dates:
            for ch in self.channels:
                path = self.locate_log(date, ch)
                if path is None:
                    if show:
                        print(f"[{date}{ch}] no log found")
                    continue
                log = ObsLog.read(path)
                if show:
                    print(f"[{date}{ch}] {os.path.relpath(path, self.base_dir)}  (night {log.night})")
                for n in log.target(show=show, selected=None if sel is None else
                                    [k for k in log.target_frames() if k in sel or _prefix(k) in sel]):
                    if n not in names:
                        names.append(n)
        return names

    def run(self) -> Dict[str, Dict[str, Optional[str]]]:
        """Prepare all dates/channels (kept for compatibility with the first version)."""
        out: Dict[str, Dict[str, Optional[str]]] = {}
        for date in self.obs_dates:
            out[date] = {ch: self.prepare(date, ch) for ch in self.channels}
        return out
