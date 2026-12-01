"""MIDSSAR reduction pipeline (Bias -> high-frequency Flat -> Sky -> Anchor -> targets).

Follows the procedure of https://www.kusastro.kyoto-u.ac.jp/~iwamuro/MIDSSAR/index.html
with the C programs in ``mzr/code``.  Example::

    import mzr
    red = mzr.mzr_reduction("20260921", base_dir="/content/drive/MyDrive/MIDSSAR")
    red.target()    # objects in the logs
    red.plan()      # show which frames will be used (nothing is run)
    red.run_all()
"""
from __future__ import annotations

import datetime as _dt
import glob
import json
import os
import re
import shlex
import shutil
import subprocess
from collections import deque
from typing import Dict, Iterable, List, Optional, Sequence

from ._version import __version__
from ._build import Runtime, ensure_binaries
from .core import mzr_core
from .obslog import (SET_SIZE, LogEntry, ObsLog, complete_sets, describe, existing,
                     pair_preceding, select_sky_sets, split_instflat, target_prefix, write_list)
from .skylib import INFO_FILE, SKY_FILES, SKYFLAT_DIR, find_skyflat, install_skyflat, save_skyflat

STEPS = ("bias", "flat", "sky", "anchor", "target")
MAX_SIGCLIP = 1000   # NCUBE in sigclip.c
MAX_MERGE = 500      # NMAX=512 in merge.c (no bound check)
PIPELINE_LOG = "pipeline.log"


class StepError(RuntimeError):
    """A reduction step failed (missing input, program error or missing output)."""


class _Ctx:
    def __init__(self, date, ch, wd, log, rt, result):
        self.date, self.ch, self.wd, self.log, self.rt, self.result = date, ch, wd, log, rt, result
        self.logfile = os.path.join(wd, PIPELINE_LOG)

    def path(self, name: str) -> str:
        return os.path.join(self.wd, name)


class mzr_reduction(mzr_core):
    """Calibration and target reduction of MIDSSAR data.

    Parameters
    ----------
    obs_dates : str or list of str
        Observation night(s), ``"YYYYMMDD"`` (frames after midnight belong to the previous date).
    channels : "C" (CaHK) and/or "H" (H-alpha)
    base_dir : directory with the raw data (or with ``YYYYMMDD/`` / ``YYMMDD/`` sub-directories).
    targets : None (all objects in the log) or list of object names as written in the log
        (see :meth:`target`).
    skyflat : "auto" (own SKYFLAT if taken, otherwise nearest reduced skyflat),
        "own", "library" (always use the library) or a date "YYYYMMDD" of the library entry to use.
    skyflat_dirs : extra skyflat library directories searched before ``mzr/skyflat``.
    use_local_skyflat : also consider other nights under ``base_dir`` reduced with their own SKYFLAT.
    save_skyflat : False, True (save own sky products to ``mzr/skyflat``) or a directory.
    sky_set : "auto", "all" or index of the SKYFLAT set (0 = first set of 100 frames).
    n_sky_iter : number of (cp double_rf.fits flats.fits; cp double_y.dat flat.dat; double) iterations.
    exclude_incomplete : skip calibration sets cancelled part-way (frame count not a multiple of
        the set size: Anchor/dark 10, Bias/INSTFLAT/flat dark/Sky 100, sky dark 10).
    set_size : dict overriding these set sizes, e.g. ``{"anchor": 5}``.
    fringe_correction : run ``frcor`` on the merged H-alpha spectrum (``*_dH_xf.dat``).
    make_gif : make GIF animations of spec_*.png if gnuplot produced them.
    ampg_suffix : "" for ampg[CH][123].fits, e.g. "_20260720" for the dated templates.
    auto_download : download missing ampg*.fits / plot templates from Iwamuro's page.
    keep_going : continue with other targets/channels/dates after an error.
    verbose : 0 = summary, 1 = commands (default), 2 = full program output.
    """

    def __init__(self, obs_dates, channels=("C", "H"), base_dir: str = ".", *, targets=None,
                 skyflat: str = "auto", skyflat_dirs=None, use_local_skyflat: bool = True,
                 save_skyflat=False, sky_set="auto", n_sky_iter: int = 3,
                 exclude_incomplete: bool = True, set_size: Optional[Dict[str, int]] = None,
                 fringe_correction: bool = True, make_gif: bool = True, ampg_suffix: str = "",
                 auto_download: bool = True, keep_going: bool = True, verbose: int = 1):
        super().__init__(obs_dates, base_dir=base_dir, channels=channels, verbose=verbose)
        skyflat = str(skyflat)
        if skyflat not in ("auto", "own", "library") and not re.fullmatch(r"\d{8}", skyflat):
            raise ValueError("skyflat must be 'auto', 'own', 'library' or a date 'YYYYMMDD'")
        self.skyflat = skyflat
        if isinstance(skyflat_dirs, str):
            skyflat_dirs = [skyflat_dirs]
        self.skyflat_dirs = [os.path.abspath(os.path.expanduser(d)) for d in (skyflat_dirs or [])]
        self.use_local_skyflat = use_local_skyflat
        self.save_skyflat = save_skyflat
        self.sky_set = sky_set
        self.n_sky_iter = int(n_sky_iter)
        self.exclude_incomplete = exclude_incomplete
        self.set_size = dict(SET_SIZE)
        for k, v in (set_size or {}).items():
            if k not in SET_SIZE or int(v) < 1:
                raise ValueError(f"set_size: unknown kind {k!r} or size {v!r}; kinds: {list(SET_SIZE)}")
            self.set_size[k] = int(v)
        if isinstance(targets, str):
            targets = [targets]
        self.target_selection = None if targets is None else list(targets)
        self.fringe_correction = fringe_correction
        self.make_gif = make_gif
        self.ampg_suffix = ampg_suffix
        self.auto_download = auto_download
        self.keep_going = keep_going
        self.results: Dict[str, Dict[str, dict]] = {}

    # ==================================================================================
    # public API
    # ==================================================================================
    def run_all(self, steps: Optional[Iterable[str]] = None) -> Dict[str, Dict[str, dict]]:
        """Prepare directories and run ``steps`` (default: all) for every date and channel."""
        steps = tuple(STEPS if steps is None else [steps] if isinstance(steps, str) else steps)
        bad = [s for s in steps if s not in STEPS]
        if bad:
            raise ValueError(f"unknown step(s) {bad}; choose from {STEPS}")
        ensure_binaries(verbose=bool(self.verbose))
        for date in self.obs_dates:
            self.results[date] = {}
            todo = []
            for ch in self.channels:
                try:
                    wd = self.prepare(date, ch)
                except OSError as exc:
                    self._say(f"[{date}{ch}] preparation failed: {exc}")
                    self.results[date][ch] = {"status": "failed", "errors": [str(exc)]}
                    if not self.keep_going:
                        raise
                    continue
                if wd:
                    todo.append((ch, wd))
                else:
                    self.results[date][ch] = {"status": "no data", "errors": []}
            if not todo:
                continue
            with Runtime(self.ampg_suffix, self.auto_download, self.verbose) as rt:
                for ch, wd in todo:
                    self._reduce_channel(date, ch, wd, rt, steps)
        self.print_summary()
        return self.results

    def plan(self) -> Dict[str, Dict[str, dict]]:
        """Show (without running anything or moving files) which frames each step would use."""
        out: Dict[str, Dict[str, dict]] = {}
        for date in self.obs_dates:
            out[date] = {}
            for ch in self.channels:
                path = self.locate_log(date, ch)
                if path is None:
                    print(f"[{date}{ch}] no log found")
                    continue
                log = ObsLog.read(path)
                print(f"\n[{date}{ch}] {path}  ({len(log)} frames, night {log.night})")
                out[date][ch] = info = self._selections(log, date, ch)
                for k, v in info.items():
                    print(f"  {k:12s}: {v}")
        return out

    # ==================================================================================
    # selection (shared by plan() and the steps)
    # ==================================================================================
    def _sets(self, entries: Sequence[LogEntry], kind: str):
        """(complete sets, cancelled sets) of a calibration kind."""
        unit = self.set_size[kind] if self.exclude_incomplete else 1
        return complete_sets(entries, unit, by_slit=(kind == "instflat"))

    def _incomplete_hint(self) -> str:
        return ("; cancelled sets are skipped (exclude_incomplete=False to use them)"
                if self.exclude_incomplete else "")

    @staticmethod
    def _dropped_note(bad) -> str:
        return f"; skip cancelled {[len(b) for b in bad]}" if bad else ""

    def _selections(self, log: ObsLog, date: str, ch: str) -> dict:
        info: dict = {}
        good, bad = self._sets(log.bias(), "bias")
        info["BIAS"] = f"{sum(map(len, good))} frames {[len(g) for g in good]}" + self._dropped_note(bad)
        fl, flb = self._sets(log.instflat(), "instflat")
        fd, fdb = self._sets(log.flat_dark(), "flat_dark")
        f1, f2 = split_instflat([e for g in fl for e in g])
        info["INSTFLAT"] = (f"flat1 {len(f1)} + flat2 {len(f2)} frames, flatd {sum(map(len, fd))} darks"
                            + self._dropped_note(flb + fdb))
        sky, skyb = self._sets(log.skyflat(), "skyflat")
        if sky and self.skyflat in ("auto", "own"):
            idx, why = select_sky_sets(sky, self.sky_set)
            dseqs, _ = self._sets(log.sky_dark(), "sky_dark")
            darks = [pair_preceding(sky[i], dseqs, max_sep=1800)[0] for i in idx]
            nd = sum(len(d) for d in darks if d)
            info["SKYFLAT"] = (f"{len(sky)} set(s) {[len(x) for x in sky]}; use {why}; "
                               + (f"{nd} dark frames" if nd else "no darks -> bias.fits")
                               + self._dropped_note(skyb))
        else:
            entry = self._find_library(date, ch, exclude=[self.work_dir(date, ch)])
            info["SKYFLAT"] = ("none on this night -> " if not sky else "library -> ") + (
                f"{entry} ({entry.days_from(date):+d} d)" if entry else "NO reduced skyflat found"
            ) + self._dropped_note(skyb)
        anc, ancb = self._sets(log.anchor(), "anchor")
        n_img = sum(len(a) // (self.set_size["anchor"] if self.exclude_incomplete else len(a)) for a in anc)
        info["ANCHOR"] = f"{n_img} image(s) from sets {[len(a) for a in anc]}" + self._dropped_note(ancb)
        tg = self._selected_targets(log)
        info["targets"] = {k: len(v) for k, v in tg.items()}
        return info

    def _target_selection(self) -> Optional[List[str]]:
        return self.target_selection

    def _selected_targets(self, log: ObsLog) -> "Dict[str, List[LogEntry]]":
        groups = log.target_frames()
        if self.target_selection is None:
            return groups
        wanted = {}
        for name in self.target_selection:
            hit = [k for k in groups if k == name or target_prefix(k) == name]
            for k in hit:
                wanted[k] = groups[k]
        return wanted

    def _find_library(self, date: str, ch: str, exclude: Sequence[str]):
        only = self.skyflat if re.fullmatch(r"\d{8}", self.skyflat) else None
        return find_skyflat(date, ch, skyflat_dirs=self.skyflat_dirs, include_package=True,
                            local_dirs=[self.base_dir] if self.use_local_skyflat else [],
                            exclude=exclude, only_date=only)

    # ==================================================================================
    # helpers
    # ==================================================================================
    def _say(self, msg: str, ctx: Optional[_Ctx] = None, level: int = 0) -> None:
        if self.verbose >= level:
            print(msg)
        if ctx is not None:
            with open(ctx.logfile, "a") as fh:
                fh.write(msg + "\n")

    def _warn(self, ctx: _Ctx, msg: str) -> None:
        ctx.result.setdefault("warnings", []).append(msg)
        self._say(f"  [WARN] {msg}", ctx)

    def _run(self, ctx: _Ctx, prog: str, args: Sequence[str], outputs: Sequence[str] = (),
             stdout_file: Optional[str] = None) -> None:
        """Run a C program in the work directory and check that it produced ``outputs``.

        The programs often exit with status 0 after an error, so the outputs are deleted
        beforehand and their existence is checked afterwards.
        """
        for o in outputs:
            if os.path.lexists(ctx.path(o)):
                os.remove(ctx.path(o))
        shown = " ".join([prog] + [shlex.quote(str(a)) for a in args])
        if stdout_file:
            shown += f" > {stdout_file}"
        self._say(f"  $ {shown}", ctx, level=1)
        env = dict(os.environ, LC_NUMERIC="C")
        tail: deque = deque(maxlen=40)
        with open(ctx.logfile, "a") as lf:
            out_fh = open(ctx.path(stdout_file), "w") if stdout_file else None
            try:
                proc = subprocess.Popen(
                    [ctx.rt.prog(prog)] + [str(a) for a in args], cwd=ctx.wd, env=env,
                    stdout=out_fh if out_fh else subprocess.PIPE,
                    stderr=subprocess.PIPE if out_fh else subprocess.STDOUT,
                    universal_newlines=True, errors="replace")
                stream = proc.stderr if out_fh else proc.stdout
                for line in stream:
                    lf.write(line)
                    tail.append(line)
                    if self.verbose >= 2:
                        print(line, end="")
                rc = proc.wait()
            finally:
                if out_fh:
                    out_fh.close()
        missing = [o for o in outputs if not os.path.isfile(ctx.path(o))
                   or (o == stdout_file and os.path.getsize(ctx.path(o)) == 0)]
        if rc != 0 or missing:
            why = f"exit status {rc}" if rc != 0 else f"did not produce {', '.join(missing)}"
            text = "".join(tail).rstrip()
            if self.verbose < 2:
                print(f"  ---- last output of {prog} ----\n{text}\n  ----")
            raise StepError(f"{prog} {why} (see {ctx.logfile})")

    def _frames(self, ctx: _Ctx, entries: Sequence[LogEntry], what: str,
                limit: int = MAX_SIGCLIP) -> List[LogEntry]:
        ok, missing = existing(entries, ctx.wd)
        if missing:
            self._warn(ctx, f"{len(missing)} {what} frame(s) listed in the log are missing "
                            f"(e.g. {missing[0].filename}); they are skipped")
        if len(ok) > limit:
            self._warn(ctx, f"{len(ok)} {what} frames; only the first {limit} are used")
            ok = ok[:limit]
        return ok

    def _rm(self, ctx: _Ctx, *patterns: str, regex: Optional[str] = None) -> None:
        for pat in patterns:
            for p in glob.glob(os.path.join(glob.escape(ctx.wd), pat)):
                if os.path.isfile(p) or os.path.islink(p):
                    os.remove(p)
        if regex:
            rx = re.compile(regex)
            for name in os.listdir(ctx.wd):
                if rx.fullmatch(name) and os.path.isfile(ctx.path(name)):
                    os.remove(ctx.path(name))

    def _require(self, ctx: _Ctx, *names: str, hint: str = "") -> None:
        miss = [n for n in names if not os.path.isfile(ctx.path(n))]
        if miss:
            raise StepError(f"missing {', '.join(miss)}" + (f" ({hint})" if hint else ""))

    def _make_gif(self, ctx: _Ctx, out_name: str) -> Optional[str]:
        frames = sorted(os.path.basename(p) for p in
                        glob.glob(os.path.join(glob.escape(ctx.wd), "spec_[0-9][0-9][0-9]*.png")))
        if not frames or not self.make_gif:
            return None
        exe = shutil.which("magick") or shutil.which("convert")
        try:
            if exe:
                subprocess.run([exe, "-delay", "50", "-loop", "0"] + frames + [out_name],
                               cwd=ctx.wd, check=True, capture_output=True)
            else:
                from PIL import Image  # optional
                imgs = [Image.open(ctx.path(f)).convert("RGB") for f in frames]
                imgs[0].save(ctx.path(out_name), save_all=True, append_images=imgs[1:],
                             duration=500, loop=0)
        except Exception as exc:  # noqa: BLE001
            self._warn(ctx, f"GIF {out_name} not created ({exc})")
            return None
        self._say(f"  -> {out_name} ({len(frames)} frames)", ctx, level=1)
        return out_name

    # ==================================================================================
    # per channel
    # ==================================================================================
    def _reduce_channel(self, date: str, ch: str, wd: str, rt: Runtime, steps: Sequence[str]) -> None:
        res: dict = {"work_dir": wd, "status": "running", "errors": [], "targets": {}}
        self.results[date][ch] = res
        log_path = self.find_log(wd, date, ch)
        if log_path is None:
            res.update(status="failed", errors=["no observation log in work directory"])
            return
        ctx = _Ctx(date, ch, wd, ObsLog.read(log_path), rt, res)
        with open(ctx.logfile, "a") as fh:
            fh.write(f"\n===== mzr {__version__} {_dt.datetime.now():%Y-%m-%d %H:%M:%S} "
                     f"steps={','.join(steps)} =====\n")
        self._say(f"\n{'=' * 70}\n[{date}{ch}] {wd}\n  log: {os.path.basename(log_path)} "
                  f"({len(ctx.log)} frames, night {ctx.log.night})\n{'=' * 70}", ctx)
        if ctx.log.skipped:
            self._warn(ctx, f"{len(ctx.log.skipped)} unparsable line(s) in the log ignored")
        for step in steps:
            self._say(f"--- {step.upper()} ---", ctx)
            try:
                getattr(self, f"_step_{step}")(ctx)
            except StepError as exc:
                res["errors"].append(f"{step}: {exc}")
                self._say(f"  [ERROR] {step}: {exc}", ctx)
                if not self.keep_going:
                    raise
                if step in ("bias", "flat", "sky"):
                    self._say("  later steps depend on this one; skipping the rest of this channel", ctx)
                    break
        n_ok = sum(1 for t in res["targets"].values() if t.get("status") == "ok")
        if not res["errors"] and n_ok == len(res["targets"]):
            res["status"] = "ok"
        else:
            res["status"] = "partial" if n_ok else "failed"

    # ---------------------------------------------------------------------- BIAS ------
    def _complete(self, ctx: _Ctx, kind: str, what: str):
        """Complete sets of ``kind`` (cancelled sets are reported and skipped)."""
        good, bad = self._sets(ctx.log.kind(kind), kind)
        for b in bad:
            self._warn(ctx, f"cancelled {what} set skipped ({len(b)} frames, not a multiple of "
                            f"{self.set_size[kind]}): {describe(b)}")
        return good

    def _step_bias(self, ctx: _Ctx) -> None:
        frames = self._frames(ctx, [e for s in self._complete(ctx, "bias", "BIAS") for e in s], "BIAS")
        if not frames:
            raise StepError("no complete BIAS set" + self._incomplete_hint())
        write_list(ctx.path("bias"), frames)
        self._say(f"  bias: {len(frames)} frames", ctx)
        self._run(ctx, "sigclip", ["bias", "bias.fits"], ["bias.fits"])

    # ---------------------------------------------------------------------- FLAT ------
    def _step_flat(self, ctx: _Ctx) -> None:
        flats = self._frames(ctx, [e for s in self._complete(ctx, "instflat", "INSTFLAT") for e in s],
                             "INSTFLAT")
        darks = self._frames(ctx, [e for s in self._complete(ctx, "flat_dark", "flat DARK") for e in s],
                             "flat DARK (DARK+Cont)")
        f1, f2 = split_instflat(flats)
        if not f1 or not f2:
            raise StepError("need complete INSTFLAT sets at two slit positions "
                            f"(found {len(flats)} frames)" + self._incomplete_hint())
        if not darks:
            raise StepError("no complete set of DARK frames with the LED on (DARK ... Cont)"
                            + self._incomplete_hint())
        write_list(ctx.path("flat1"), f1)
        write_list(ctx.path("flat2"), f2)
        write_list(ctx.path("flatd"), darks)
        self._say(f"  flat1: {len(f1)} frames (slit {f1[0].slit:g}), flat2: {len(f2)} frames "
                  f"(slit {f2[0].slit:g}), flatd: {len(darks)} frames", ctx)
        self._run(ctx, "sigclip", ["flatd", "flatd.fits"], ["flatd.fits"])
        self._run(ctx, "sigclip", ["flat1", "flat1.fits", "flatd.fits"], ["flat1.fits"])
        self._run(ctx, "sigclip", ["flat2", "flat2.fits", "flatd.fits"], ["flat2.fits"])
        self._run(ctx, "ave", ["flat1.fits", "flat2.fits", "flat0.fits"], ["flat0.fits"])
        self._run(ctx, "mkflat", ["flat0"], ["flat0_xy.fits"])
        os.replace(ctx.path("flat0_xy.fits"), ctx.path("flat.fits"))

    # ----------------------------------------------------------------------- SKY ------
    def _step_sky(self, ctx: _Ctx) -> None:
        self._require(ctx, "flat.fits", hint="run the flat step first")
        seqs = [s for s in (self._frames(ctx, g, "SKYFLAT")
                            for g in self._complete(ctx, "skyflat", "SKYFLAT")) if s]
        if self.skyflat in ("auto", "own") and seqs:
            try:
                self._sky_own(ctx, seqs)
                return
            except StepError as exc:
                if self.skyflat == "own":
                    raise
                self._warn(ctx, f"reduction of this night's SKYFLAT failed ({exc}); "
                                "falling back to the skyflat library")
                self._sky_library(ctx, allow_existing=False)
                return
        elif self.skyflat == "own":
            raise StepError("no complete SKYFLAT set on this night (skyflat='own')")
        self._sky_library(ctx, allow_existing=(self.skyflat == "auto"))

    def _sky_own(self, ctx: _Ctx, seqs: List[List[LogEntry]]) -> None:
        self._rm(ctx, INFO_FILE)
        idx, why = select_sky_sets(seqs, self.sky_set)
        sky = [e for i in idx for e in seqs[i]]
        dseqs = [s for s in (self._frames(ctx, g, "sky DARK")
                             for g in self._complete(ctx, "sky_dark", "sky DARK")) if s]
        darks: List[LogEntry] = []
        for i in idx:
            d, note = pair_preceding(seqs[i], dseqs, max_sep=1800)
            if d:
                darks += [e for e in d if e not in darks]
                self._say(f"  sky darks: {describe(d)} [{note}]", ctx)
        self._say(f"  SKYFLAT: {len(seqs)} set(s) {[len(s) for s in seqs]}, using {why}: "
                  f"{describe(sky)}", ctx)
        write_list(ctx.path("sky"), sky)
        if darks:
            write_list(ctx.path("skyd"), darks)
            self._run(ctx, "sigclip", ["skyd", "skyd.fits"], ["skyd.fits"])
            dark = "skyd.fits"
        else:
            self._require(ctx, "bias.fits", hint="no sky darks: bias.fits is used instead")
            self._warn(ctx, "no DARK frames for the SKYFLAT set; bias.fits is used as the dark")
            dark = "bias.fits"
        self._run(ctx, "sigclip", ["sky", "sky.fits", dark, "flat.fits"], ["sky.fits"])
        self._run(ctx, "mzwarp", ["sky.fits"], ["mzwarp_dxdy.fits"])
        # start the spectral/fiber flat iteration from scratch
        self._rm(ctx, "flats.fits", "flat.dat")
        dbl = ["sky.fits", "SKY.fits", "mzwarp_dxdy.fits"]
        dbl_out = ["double_rf.fits", "double_y.dat", "SKY.fits"]
        self._run(ctx, "double", dbl, dbl_out)
        for _ in range(self.n_sky_iter):
            shutil.copyfile(ctx.path("double_rf.fits"), ctx.path("flats.fits"))
            shutil.copyfile(ctx.path("double_y.dat"), ctx.path("flat.dat"))
            self._run(ctx, "double", dbl, dbl_out)
        shutil.copyfile(ctx.rt.cal_file(ctx.ch), ctx.path(f"cal_{ctx.ch}.dat"))  # icen from mzwarp
        info = {"source": "own", "date": ctx.date, "channel": ctx.ch, "sky_set": why,
                "sky_frames": [e.filename for e in sky], "dark_frames": [e.filename for e in darks],
                "n_sky_iter": self.n_sky_iter, "mzr_version": __version__,
                "created": _dt.datetime.now().isoformat(timespec="seconds")}
        with open(ctx.path(INFO_FILE), "w") as fh:
            json.dump(info, fh, indent=2)
        ctx.result["skyflat"] = f"own ({why})"
        if self.save_skyflat:
            dest_root = SKYFLAT_DIR if self.save_skyflat is True else str(self.save_skyflat)
            try:
                dest = save_skyflat(ctx.wd, ctx.date, ctx.ch, dest_root=dest_root, overwrite=True)
                self._say(f"  saved sky products to {dest}", ctx)
            except OSError as exc:
                self._warn(ctx, f"could not save sky products to {dest_root}: {exc}")

    def _sky_library(self, ctx: _Ctx, allow_existing: bool = True) -> None:
        have = all(os.path.isfile(ctx.path(n)) for n in SKY_FILES)
        if allow_existing and have and not os.path.isfile(ctx.path(INFO_FILE)):
            # e.g. copied by hand as in the Colab notebook
            self._say("  no SKYFLAT frames; using mzwarp_dxdy.fits / flats.fits / flat.dat "
                      "already present in the work directory", ctx)
            ctx.result["skyflat"] = "files already in work directory"
            return
        entry = self._find_library(ctx.date, ctx.ch, exclude=[ctx.wd])
        if entry is None:
            where = self.skyflat_dirs + [SKYFLAT_DIR] + ([self.base_dir] if self.use_local_skyflat else [])
            raise StepError(
                f"no SKYFLAT frames for {ctx.date}{ctx.ch} and no reduced skyflat found in {where}. "
                f"Put a directory <YYYYMMDD>{ctx.ch}/ with {', '.join(SKY_FILES)} into mzr/skyflat "
                "(see mzr.save_skyflat) or pass skyflat_dirs=...")
        try:
            info = install_skyflat(entry, ctx.wd)
        except (OSError, ValueError) as exc:
            raise StepError(f"could not install skyflat {entry}: {exc}")
        if info.get("cal_icen") is not None:
            ctx.rt.set_cal_icen(ctx.ch, int(info["cal_icen"]))
        days = entry.days_from(ctx.date)
        self._say(f"  copied sky products of {entry.date}{entry.channel} ({days:+d} d) "
                  f"from {entry.location}", ctx)
        if abs(days) > 30:
            self._warn(ctx, f"the nearest skyflat is {abs(days)} days away ({entry.date})")
        ctx.result["skyflat"] = f"{entry.date} ({entry.kind}, {days:+d} d)"

    # -------------------------------------------------------------------- ANCHOR ------
    def _step_anchor(self, ctx: _Ctx) -> None:
        self._require(ctx, "flat.fits", hint="run the flat step first")
        self._rm(ctx, regex=r"ancd?(_\d{3})?(\.fits)?")
        unit = self.set_size["anchor"] if self.exclude_incomplete else 0
        aseqs = []
        for g in self._complete(ctx, "anchor", "ANCHOR"):
            for i in range(0, len(g), unit or len(g)):  # sets of 10 -> one anchor image each
                aseqs.append(g[i:i + (unit or len(g))])
        aseqs = [s for s in (self._frames(ctx, a, "ANCHOR", limit=10 ** 6) for a in aseqs) if s]
        if not aseqs:
            self._warn(ctx, "no complete ANCHOR set; targets are reduced without anchor correction")
            ctx.result["anchors"] = 0
            return
        dseqs = [s for s in (self._frames(ctx, g, "anchor DARK (DARK+FeNe)", limit=10 ** 6)
                             for g in self._complete(ctx, "anchor_dark", "anchor DARK")) if s]
        used_a: List[LogEntry] = []
        used_d: List[LogEntry] = []
        k = 0
        for s in aseqs:
            d, note = pair_preceding(s, dseqs, max_sep=900)
            if d is None:
                self._warn(ctx, f"no DARK (FeNe) frames for ANCHOR set {describe(s)}; skipped")
                continue
            if note != "preceding set":
                self._warn(ctx, f"ANCHOR set {s[0].filename}: dark = {note}")
            a_name, d_name = f"anc_{k:03d}", f"ancd_{k:03d}"
            write_list(ctx.path(a_name), s)
            write_list(ctx.path(d_name), d)
            self._say(f"  {a_name}: {describe(s)}", ctx, level=1)
            self._run(ctx, "sigclip", [d_name, f"{d_name}.fits"], [f"{d_name}.fits"])
            self._run(ctx, "sigclip", [a_name, f"{a_name}.fits", f"{d_name}.fits", "flat.fits"],
                      [f"{a_name}.fits"])
            used_a += s
            used_d += [e for e in d if e not in used_d]
            k += 1
        write_list(ctx.path("anc"), used_a)
        write_list(ctx.path("ancd"), used_d)
        ctx.result["anchors"] = k
        self._say(f"  {k} anchor image(s): anc_000.fits .. anc_{max(k - 1, 0):03d}.fits", ctx)

    # -------------------------------------------------------------------- TARGET ------
    def _step_target(self, ctx: _Ctx) -> None:
        self._require(ctx, "bias.fits", "flat.fits", hint="run the bias and flat steps first")
        self._require(ctx, *SKY_FILES, hint="run the sky step first")
        n_anc = 0
        while os.path.isfile(ctx.path(f"anc_{n_anc:03d}.fits")):
            n_anc += 1
        if n_anc == 0:
            self._warn(ctx, "no anc_000.fits: double runs without anchor correction")
        groups = self._selected_targets(ctx.log)
        if self.target_selection is not None:
            for name in self.target_selection:
                if not any(k == name or target_prefix(k) == name for k in groups):
                    self._warn(ctx, f"target {name!r} not found in this log")
        if not groups:
            self._warn(ctx, "no target frames in this log")
            return
        used = set()
        for name, entries in groups.items():
            prefix = target_prefix(name)
            base, i = prefix, 2
            while prefix in used:
                prefix, i = f"{base}{i}", i + 1
            used.add(prefix)
            tres = ctx.result["targets"].setdefault(name, {})
            try:
                tres.update(self._reduce_target(ctx, name, prefix, entries, n_anc))
                tres["status"] = "ok"
            except StepError as exc:
                tres.update(status="failed", error=str(exc))
                self._say(f"  [ERROR] {name}: {exc}", ctx)
                if not self.keep_going:
                    raise

    def _reduce_target(self, ctx: _Ctx, name: str, prefix: str, entries: List[LogEntry],
                       n_anc: int) -> dict:
        ch = ctx.ch
        frames = self._frames(ctx, entries, name, limit=10 ** 6)
        if not frames:
            raise StepError("no FITS files")
        lst, red, dbl = f"{prefix}_{ch}", f"{prefix}_r{ch}", f"{prefix}_d{ch}"
        self._say(f"  {name}: {len(frames)} frames -> {dbl}_x.dat", ctx)
        # remove results of earlier runs: double/merge read <prefix>_001, _002, ... until a gap
        self._rm(ctx, f"{red}_[0-9][0-9][0-9]*.fits", f"{dbl}_[0-9][0-9][0-9]*",
                 f"{dbl}_x.dat", f"{dbl}_xf.dat", "spec_[0-9][0-9][0-9]*.png",
                 f"{prefix}_{ch}.gif", f"{prefix}_{ch}r.gif")
        if os.sep not in name and name not in (".", ".."):
            self._rm(ctx, glob.escape(f"{name}_{ch}.log"))  # EW log appended by double
        write_list(ctx.path(lst), frames)
        self._run(ctx, "reduc", [lst, red, "bias.fits", "flat.fits"], [f"{red}_001.fits"])
        n_red = len(glob.glob(os.path.join(glob.escape(ctx.wd), glob.escape(red) + "_[0-9][0-9][0-9].fits")))
        if n_red != len(frames):
            self._warn(ctx, f"{name}: reduc wrote {n_red} of {len(frames)} frames")
        # double interpolates between anc_NNN.fits when given the prefix "anc", but exits if
        # anc_001.fits does not exist -> a single anchor image has to be given explicitly
        anc = [] if n_anc == 0 else ["anc_000.fits"] if n_anc == 1 else ["anc"]
        self._run(ctx, "double", [red, dbl, "mzwarp_dxdy.fits"] + anc, [f"{dbl}_001_x.dat"])
        n_x = len(glob.glob(os.path.join(glob.escape(ctx.wd), glob.escape(dbl) + "_[0-9][0-9][0-9]_x.dat")))
        out = {"prefix": prefix, "frames": len(frames), "reduced": n_x,
               "gif": self._make_gif(ctx, f"{prefix}_{ch}.gif")}
        self._rm(ctx, "spec_[0-9][0-9][0-9]*.png")
        if n_x < 2:
            self._warn(ctx, f"{name}: only {n_x} frame -> merge skipped; spectrum is {dbl}_001_x.dat")
            out["spectrum"] = ctx.path(f"{dbl}_001_x.dat")
            return out
        margs = [dbl] if n_x <= MAX_MERGE else [dbl, "1", str(MAX_MERGE)]
        if n_x > MAX_MERGE:
            self._warn(ctx, f"{name}: {n_x} frames; merge.c handles {MAX_MERGE} -> frames 1-{MAX_MERGE} merged")
        self._run(ctx, "merge", margs, [f"{dbl}_x.dat"])
        out["gif_merge"] = self._make_gif(ctx, f"{prefix}_{ch}r.gif")
        self._rm(ctx, "spec_[0-9][0-9][0-9]*.png")
        out["spectrum"] = ctx.path(f"{dbl}_x.dat")
        if ch == "H" and self.fringe_correction:
            try:
                self._run(ctx, "frcor", [f"{dbl}_x.dat"], [f"{dbl}_xf.dat"], stdout_file=f"{dbl}_xf.dat")
                out["spectrum_fringe_corrected"] = ctx.path(f"{dbl}_xf.dat")
            except StepError as exc:
                self._warn(ctx, f"{name}: fringe correction failed ({exc})")
        return out

    # ==================================================================================
    def print_summary(self) -> None:
        if not self.results:
            return
        print(f"\n{'=' * 70}\nMIDSSAR reduction summary\n{'=' * 70}")
        for date, chans in self.results.items():
            for ch, r in chans.items():
                extra = []
                if r.get("skyflat"):
                    extra.append(f"sky: {r['skyflat']}")
                if "anchors" in r:
                    extra.append(f"anchors: {r['anchors']}")
                print(f"{date}{ch}  {r.get('status', '?'):8s} {'  '.join(extra)}")
                for name, t in r.get("targets", {}).items():
                    if t.get("status") == "ok":
                        rel = os.path.relpath(t["spectrum"], self.base_dir)
                        print(f"    {name:22s} {t['frames']:4d} frames -> {rel}")
                    else:
                        print(f"    {name:22s} FAILED: {t.get('error', '')}")
                for e in r.get("errors", []):
                    print(f"    ERROR {e}")
