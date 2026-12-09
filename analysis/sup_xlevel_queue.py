#!/usr/bin/env python3
"""Run queue for the sup3 remote validation (plan R1/R2): one job per GPU at a time, model guard, manifest.

Suites
  m1   SUPval_XLevel --case m1: levels 1|2 with the shipped model (l_p harmonic), the same with --lpair 0
       (261207 A-side l, positive control: L* must drift), and pure 1|1 and 2|2 references.
  m2   SUPval_XLevel --case m2: settled column 1|2, plus pure 1|1 and 2|2 columns of the same height
       (references for `sup_xlevel_analyze.py m2 RUN --ref-a .. --ref-b ..`).
  m3   SUPval_XLevel --case m3: annular bottom-driven shear 1|2, plus pure 1|1 and 2|2.
  r1   single-level regression of the existing demos with the new model, for comparison with the old remote
       data (`sup_xlevel_analyze.py compare OLD NEW`): SUPdemo_BulkDensity, SUPdemo_Repose, and
       SUPdemo_Mixer_Part2 if --mixer-in points at an existing input clump CSV. --l values are passed only
       when given (otherwise each demo keeps its built-in scale).

Every job runs  <build>/bin/<exe> --out <out-root>/<suite>/<tag> [args]  with CUDA_VISIBLE_DEVICES set to one
device; parallelism = number of devices; jobs are taken from one shared queue (no static round robin).
manifest.csv in <out-root> records every attempt; a tag with a 'success' row is skipped on re-runs.
A job is 'success' only if the exit code is 0 and run_meta.json says status 'done'.
Watchdog: no file in the output directory modified for --stall-minutes -> killed, 'failed(stall)'.

Model guard (before anything runs): sha12 of <build>/kernel/DEMUserScripts/ForceModelSUP.cu (the file the
binaries JIT at run time) must be in EXPECTED_MODEL_SHA12 and equal to the repository copy
(src/kernel/DEMUserScripts/ForceModelSUP.cu); otherwise the build is stale -> re-run ninja. The manifest
stores the sha12 each run actually used (from its run_meta.json; --lpair 0 jobs record their patched model).

Examples (on the remote machine):
  python3 analysis/sup_xlevel_queue.py --build ../_build_sup3 --suite m1 m2 m3 --devices 0,1 --dry-run
  python3 analysis/sup_xlevel_queue.py --build ../_build_sup3 --suite m1 m2 m3 --devices 0,1
  python3 analysis/sup_xlevel_queue.py --build ../_build_sup3 --suite r1 --mixer-in DEM-Data/normal/SUPMixer_f4se000.csv
"""

import argparse
import csv
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MODEL_REL = Path("kernel") / "DEMUserScripts" / "ForceModelSUP.cu"

# Keep in sync with analysis/sta_mixer_f2_batch.py.
EXPECTED_MODEL_SHA12 = {
    "304a0d224ff5": "VERSION_261208 roll B, l_p harm (default)",
    "18e0617f7ebc": "VERSION_261208 roll C, l_p harm (comparison; set SUP_ROLL_MODE = 2 by hand)",
}

MANIFEST_HEADER = ["timestamp", "suite", "tag", "status", "wall_s", "device", "outdir", "exe_sha12",
                   "model_sha12", "model_source", "cmd", "note"]

_lock = threading.Lock()


def log(msg):
    with _lock:
        print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}", flush=True)


def sha12(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:12]


# ---------------------------------------------------------------------------------------------- jobs
def build_jobs(a):
    """Return a list of dicts: suite, tag, exe, args (list of str)."""
    jobs = []
    seeds = [str(s) for s in a.seeds]

    def xl(suite, case, tag, extra):
        for s in seeds:
            jobs.append({"suite": suite, "tag": f"{tag}_s{s}", "exe": "SUPval_XLevel",
                         "args": ["--case", case, "--seed", s, "--verbosity", "ERROR"] + extra + a.xl_args})

    if "m1" in a.suite:
        xl("m1", "m1", "m1_l12", ["--levels", "1,2"])
        xl("m1", "m1", "m1_l12_lp0", ["--levels", "1,2", "--lpair", "0"])
        xl("m1", "m1", "m1_l11", ["--levels", "1,1"])
        xl("m1", "m1", "m1_l22", ["--levels", "2,2"])
    if "m2" in a.suite:
        xl("m2", "m2", "m2_l12", ["--levels", "1,2"])
        xl("m2", "m2", "m2_l11", ["--levels", "1,1"])
        xl("m2", "m2", "m2_l22", ["--levels", "2,2"])
    if "m3" in a.suite:
        xl("m3", "m3", "m3_l12", ["--levels", "1,2"])
        xl("m3", "m3", "m3_l11", ["--levels", "1,1"])
        xl("m3", "m3", "m3_l22", ["--levels", "2,2"])
    if "r1" in a.suite:
        ls = [f"{v:g}" for v in a.l] if a.l else [None]
        for l in ls:
            lt = f"_l{l}" if l else ""
            la = ["--l", l] if l else []
            for s in seeds:
                jobs.append({"suite": "r1", "tag": f"bulkdensity{lt}_s{s}", "exe": "SUPdemo_BulkDensity",
                             "args": la + ["--seed", s]})
                jobs.append({"suite": "r1", "tag": f"repose{lt}_s{s}", "exe": "SUPdemo_Repose",
                             "args": la + ["--seed", s]})
            if a.mixer_in:
                # Part2 starts from a fixed input CSV; one run per l (seed only affects nothing deterministic)
                jobs.append({"suite": "r1", "tag": f"mixer{lt}", "exe": "SUPdemo_Mixer_Part2",
                             "args": la + ["--in", str(Path(a.mixer_in).resolve())]})
    return jobs


# ---------------------------------------------------------------------------------------------- manifest
def load_manifest(path):
    if not path.exists():
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def append_manifest(path, row):
    with _lock:
        new = not path.exists()
        with open(path, "a", newline="") as f:
            w = csv.DictWriter(f, fieldnames=MANIFEST_HEADER)
            if new:
                w.writeheader()
            w.writerow(row)


def newest_mtime(d):
    t = 0.0
    if d.exists():
        for p in d.iterdir():
            try:
                t = max(t, p.stat().st_mtime)
            except OSError:
                pass
    return t


# ---------------------------------------------------------------------------------------------- run
def run_job(job, device, a, exe_sha):
    outdir = a.out_root / job["suite"] / job["tag"]
    exe = a.build / "bin" / job["exe"]
    cmd = [str(exe), "--out", str(outdir)] + job["args"]
    cmd_s = " ".join(shlex.quote(c) for c in cmd)
    if a.dry_run:
        log(f"[dry-run] GPU{device} {job['tag']}: {cmd_s}")
        return
    outdir.parent.mkdir(parents=True, exist_ok=True)
    # The demo clears an existing --out only if it holds a run_meta.json. A previous attempt of this queue that
    # was killed before writing one leaves a directory the demo would refuse; it is ours (manifest row), drop it.
    if outdir.exists() and not (outdir / "run_meta.json").exists() and job["tag"] in a.attempted:
        shutil.rmtree(outdir)
    logf = a.out_root / job["suite"] / f"{job['tag']}.log"
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(device))
    log(f"start GPU{device} {job['tag']}")
    t0 = time.time()
    status, note = "success", ""
    with open(logf, "w") as lf:
        proc = subprocess.Popen(cmd, cwd=str(a.out_root), env=env, stdout=lf, stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                time.sleep(a.poll_s)
                now = time.time()
                last = max(newest_mtime(outdir), t0 + a.grace_s)
                if now > t0 + a.timeout:
                    status, note = "failed", f"timeout({a.timeout}s)"
                    break
                if now - last > a.stall_minutes * 60:
                    status, note = "failed", f"stall({a.stall_minutes}min)"
                    break
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()
    wall = int(time.time() - t0)
    if status == "success" and proc.returncode != 0:
        status, note = "failed", f"exit={proc.returncode}"
    meta = {}
    mp = outdir / "run_meta.json"
    if mp.exists():
        try:
            meta = json.loads(mp.read_text())
        except ValueError as e:
            note = (note + f"; bad run_meta.json: {e}").lstrip("; ")
    if status == "success" and meta.get("status") != "done":
        status, note = "failed", f"run_meta status={meta.get('status')!r}"
    model = meta.get("model", {})
    append_manifest(a.out_root / "manifest.csv", {
        "timestamp": datetime.now().isoformat(timespec="seconds"), "suite": job["suite"], "tag": job["tag"],
        "status": status, "wall_s": wall, "device": device, "outdir": str(outdir), "exe_sha12": exe_sha[job["exe"]],
        "model_sha12": model.get("sha12", ""), "model_source": model.get("source", ""), "cmd": cmd_s, "note": note})
    log(f"{status} GPU{device} {job['tag']} ({wall}s) {note}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--suite", nargs="+", choices=["m1", "m2", "m3", "r1"], default=["m1", "m2", "m3"])
    ap.add_argument("--build", type=Path, default=REPO / "build", help="CMake build dir (contains bin/ and kernel/)")
    ap.add_argument("--out-root", type=Path, help="default: <build>/xlevel_runs")
    ap.add_argument("--devices", default="0,1", help="comma-separated GPU ids; one job per device at a time")
    ap.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    ap.add_argument("--l", nargs="+", type=float, help="r1 only: scale(s) to pass as --l (default: demo built-in)")
    ap.add_argument("--mixer-in", help="r1 only: input clump CSV for SUPdemo_Mixer_Part2 (skip mixer if absent)")
    ap.add_argument("--xl-args", default="", help="extra arguments appended to every SUPval_XLevel job, "
                    "e.g. \"--n 4000\" (quote as one string)")
    ap.add_argument("--only", nargs="+", help="run only tags containing one of these substrings")
    ap.add_argument("--timeout", type=int, default=21600, help="per-job wall limit in seconds (default 6 h)")
    ap.add_argument("--stall-minutes", type=int, default=30)
    ap.add_argument("--grace-s", type=int, default=900, help="start-up grace before the stall watchdog (JIT)")
    ap.add_argument("--poll-s", type=int, default=30)
    ap.add_argument("--skip-model-check", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    a.build = a.build.resolve()
    a.out_root = (a.out_root or a.build / "xlevel_runs").resolve()
    a.xl_args = shlex.split(a.xl_args)
    devices = [d.strip() for d in a.devices.split(",") if d.strip()]
    if not devices:
        sys.exit("no devices")

    # ---- model guard
    built = a.build / MODEL_REL
    src = REPO / "src" / MODEL_REL
    if not built.exists():
        sys.exit(f"abort: {built} not found (wrong --build, or the build tree was never configured)")
    sb, ss = sha12(built), sha12(src)
    log(f"model: build {sb} ({EXPECTED_MODEL_SHA12.get(sb, 'UNKNOWN')}), repo {ss}")
    if not a.skip_model_check:
        if sb not in EXPECTED_MODEL_SHA12:
            sys.exit(f"abort: build model sha12 {sb} not in {list(EXPECTED_MODEL_SHA12)} (--skip-model-check to force)")
        if sb != ss:
            sys.exit(f"abort: build copy {sb} != repo copy {ss}; re-run ninja in {a.build}")

    # ---- jobs
    jobs = build_jobs(a)
    if a.only:
        jobs = [j for j in jobs if any(o in j["tag"] for o in a.only)]
    if "r1" in a.suite and not a.mixer_in:
        log("r1: no --mixer-in, SUPdemo_Mixer_Part2 not queued")
    if "r1" in a.suite and a.mixer_in and not Path(a.mixer_in).is_file():
        sys.exit(f"abort: --mixer-in {a.mixer_in} is not a file")
    exe_sha = {}
    for e in sorted({j["exe"] for j in jobs}):
        p = a.build / "bin" / e
        if not p.exists():
            sys.exit(f"abort: {p} missing (ninja {e})")
        exe_sha[e] = sha12(p)
    prev = load_manifest(a.out_root / "manifest.csv")
    done = {r["tag"] for r in prev if r["status"] == "success"}
    a.attempted = {r["tag"] for r in prev}
    todo = [j for j in jobs if j["tag"] not in done]
    log(f"{len(jobs)} jobs, {len(jobs) - len(todo)} already successful, {len(todo)} to run on GPUs {devices}; "
        f"out {a.out_root}")
    if not a.dry_run:
        a.out_root.mkdir(parents=True, exist_ok=True)

    queue = list(todo)

    def worker(dev):
        while True:
            with _lock:
                if not queue:
                    return
                j = queue.pop(0)
            run_job(j, dev, a, exe_sha)

    with ThreadPoolExecutor(max_workers=len(devices)) as pool:
        list(pool.map(worker, devices))

    if a.dry_run:
        return
    rows = load_manifest(a.out_root / "manifest.csv")
    last = {}
    for r in rows:
        last[r["tag"]] = r
    tags = [j["tag"] for j in jobs]
    ok = sum(1 for t in tags if last.get(t, {}).get("status") == "success")
    log(f"done: {ok}/{len(tags)} successful; manifest {a.out_root / 'manifest.csv'}")
    for s in ("m1", "m2", "m3"):
        if s in a.suite:
            d = a.out_root / s
            if s == "m1":
                log(f"  python3 analysis/sup_xlevel_analyze.py m1 {d}/*/")
            else:
                log(f"  python3 analysis/sup_xlevel_analyze.py {s} {d}/{s}_l12_s1"
                    + (f" --ref-a {d}/m2_l11_s1 --ref-b {d}/m2_l22_s1" if s == "m2" else ""))


if __name__ == "__main__":
    main()
