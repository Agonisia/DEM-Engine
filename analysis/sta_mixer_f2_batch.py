#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sta_mixer_f2_batch.py — F2 批次：三类型 × f2 × se{000,005,010,015,020} = 15 条 mix + 3 条 gen

类型覆盖（用户 2026-09-17 裁定：standard 必须入列）：
  standard    Part1/Part2 = SUPdemo_Mixer_Part{1,2}.cpp        (DEM-Data/normal)
  SizeDiff    Part1/Part2 = SUPdemo_Mixer_Dual_Part{1,2}.cpp   (DEM-Data/dualSize)
  DualDensity Part1/Part2 = SUPdemo_Mixer_DualDensity_Part{1,2}.cpp (DEM-Data/dualDensity)

阶段：
  gen  — sed 补丁 Part1(仅 scale) → 编译 → 运行生成器 → 末帧 clump csv 归位为
         DEM-Data/<dir>/SUPMixer_<prefix>_f{scale}se000.csv（每类型 1 条）
  mix  — sed 补丁 Part2(scale+cohesion+输入路径) → 编译 → 存 bin/f2exe/<tag> →
         GPU 并行运行 Part2（每设备同时 1 条，显式 CUDA_VISIBLE_DEVICES）
  all  = gen + mix

设计要点（继承 l² 战役 42/42 的全部教训，见
L2_WORK_RECORD_AND_LOSS_INVENTORY_20260916.md）：
  * 幂等：manifest.csv 记账，success 行直接跳过，中断重跑无副作用
  * 无静态轮转：并行度 = 设备数，任务从队列取设备，杜绝 4-worker 挤单卡导致 3h 超时
  * 补丁-编译-存档-还原 串行进行（源码零残留），二进制按组合存档后 GPU 阶段不再碰源码
  * 看门狗：输出帧数停滞 --stall-minutes 判死锁，击杀并标记 failed(stall)
  * 前置校验：ForceModelSUP.cu 哈希必须是预期版本，否则拒绝开跑
    （genesis/DEME 2.1：l² 修复版 8bd3068c99d8；sup3/DEME 3.2：直接力矩接口移植版 5c8d1ecc74bf，
     其后按论文修正为 VERSION_261205 6aafa268e7db、VERSION_261207，现为 VERSION_261208：
     滚阻 B 304a0d224ff5，对照 C 18e0617f7ebc）
  * 硬编码路径修正：Part2 源内 /home/huyuze/DEM-Engine 一律补丁为本仓库绝对路径

用法（目标机，非本机）：
  python3 analysis/sta_mixer_f2_batch.py --dry-run          # 干跑：打印计划不执行
  python3 analysis/sta_mixer_f2_batch.py --stage all        # 全流程
  python3 analysis/sta_mixer_f2_batch.py --stage gen        # 只生成输入
  python3 analysis/sta_mixer_f2_batch.py --stage mix --ses 000 005  # 补跑指定 se
"""

import argparse
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent   # 脚本在 analysis/，仓库根为上一级
BUILD = REPO / "build"
ROOT = BUILD / "f2_batch"                        # manifest / f2exe / gen 工作区
MANIFEST = ROOT / "manifest.csv"
LOGDIR = REPO / "mixer_logs" / "f2"

# ForceModelSUP.cu 预期版本。genesis（DEME 2.1）为 l² 修复版 "8bd3068c99d8"（36dcf8b 后）；
# sup3（DEME 3.2）先为同一物理模型改用 A/B_only_torque 接口的移植版 "5c8d1ecc74bf"，
# 2026-12-05 为 VERSION_261205（SJKR-F、去 0.1R 截断、D4/D5、CDT 滚阻直接力矩）"6aafa268e7db"，已停用。
# 2026-12-07 为 VERSION_261207（滚阻去扭转分量、壁侧不做力臂修正、delta_time 按 O 系计时）。
# 2026-12-08 起为 VERSION_261208（跨级接触：力矩按侧 l_i、黏附用对称 l_p，SUP_LPAIR_MODE = 2 调和平均）。
#   同级接触（l_A == l_B）与 261207 逐字节相同，跨级接触改变；261207 的 B 2d95170a17e4 / C b0cbf9fb5156 已撤下。
# 仓库默认 SUP_ROLL_MODE = 1（B）；把该常量改为 2 得到对照用 C。A（=261205 字面写法）不放行；
# SUP_LPAIR_MODE 的其他取值（0 = 261207 的 A 侧 l，1/3/4/5）只用于单接触测试，不放行。
# 改动力模型后须同步更新此表；manifest 的 model_sha256 列记录实际所用变体。
EXPECTED_MODEL_SHA12 = {
    "304a0d224ff5": "VERSION_261208 roll B, l_p harm (default)",
    "18e0617f7ebc": "VERSION_261208 roll C, l_p harm (comparison; set SUP_ROLL_MODE = 2 by hand)",
}

# 三类型注册表：源文件、输入目录/文件前缀、Part1 输出目录 glob、Part1 输出文件前缀
TYPES = {
    "standard": {
        "part1": "SUPdemo_Mixer_Part1.cpp",
        "part2": "SUPdemo_Mixer_Part2.cpp",
        "data_dir": "normal",
        "input_prefix": "SUPMixer",
        "part1_out_glob": "SUPMixerOutput_f*_se*",   # 注意下划线 se，与 Part2 输出区分
        "part1_file_prefix": "compression_output_",
    },
    "SizeDiff": {
        "part1": "SUPdemo_Mixer_Dual_Part1.cpp",
        "part2": "SUPdemo_Mixer_Dual_Part2.cpp",
        "data_dir": "dualSize",
        "input_prefix": "SUPMixer_dualsize",
        "part1_out_glob": "SUPMixer_SizeDiff_f*_se*",
        "part1_file_prefix": "size_diff_output_",
    },
    "DualDensity": {
        "part1": "SUPdemo_Mixer_DualDensity_Part1.cpp",
        "part2": "SUPdemo_Mixer_DualDensity_Part2.cpp",
        "data_dir": "dualDensity",
        "input_prefix": "SUPMixer_dualdensity",
        "part1_out_glob": "SUPMixer_DualDensity_f*_se*",
        "part1_file_prefix": "dual_density_output_",
    },
}

MANIFEST_HEADER = ["timestamp", "stage", "type", "scale", "se", "status",
                   "wall_s", "outdir", "input_sha256", "exe_sha256",
                   "model_sha256", "note"]


def se_real(se_encoded):
    """'005' → 0.05（se 编码 = 粘附×100 三位）。严禁直接 float('005')=5.0！"""
    return int(se_encoded) / 100.0


def log(msg):
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}", flush=True)


def sha12(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:12]


# ---------------------------------------------------------------- manifest --
def load_manifest():
    rows = []
    if MANIFEST.exists():
        with open(MANIFEST, newline="", encoding="utf-8") as f:
            rows = list(csv.reader(f))
    return rows


def already_success(stage, type_, scale, se):
    se_v = float(se) if "." in str(se) else se_real(str(se))
    for r in load_manifest()[1:]:
        if (len(r) >= 6 and r[1] == stage and r[2] == type_
                and r[3] == str(scale) and float(r[4]) == se_v
                and r[5] == "success"):
            return True
    return False


def append_manifest(stage, type_, scale, se, status, wall_s, outdir,
                    input_sha, exe_sha, model_sha, note=""):
    new = not MANIFEST.exists()
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST, "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if new:
            w.writerow(MANIFEST_HEADER)
        w.writerow([datetime.now().strftime("%Y-%m-%d %H:%M:%S"), stage, type_,
                    scale, f"{float(se):.3f}", status, wall_s, outdir,
                    input_sha, exe_sha, model_sha, note])


# ------------------------------------------------------------------ patch/build --
def sed_patch(src_path, scale=None, cohesion=None, fix_paths=False):
    """in-place 补丁 Part1/Part2 源文件；调用方负责之后 git checkout 还原。"""
    text = src_path.read_text(encoding="utf-8")
    orig = text
    if scale is not None:
        text, n = re.subn(r"(const float my_scale_factor = )[0-9.]+f;",
                          rf"\g<1>{scale:.1f}f;", text)
        assert n == 1, f"scale 补丁命中 {n} 处（应为 1）：{src_path.name}"
    if cohesion is not None:
        text, n = re.subn(r"(const float particle_cohesion = )[0-9.]+f;",
                          rf"\g<1>{cohesion:.2f}f;", text)
        assert n == 1, f"cohesion 补丁命中 {n} 处（应为 1）：{src_path.name}"
    if fix_paths:
        text, n = re.subn(r'"/home/huyuze/DEM-Engine/DEM-Data/',
                          f'"{REPO}/DEM-Data/'.replace("\\", "/"), text)
        # 命中数 0 也允许（源已无硬编码路径），>0 即修正
    if text != orig:
        src_path.write_text(text, encoding="utf-8")
    return text != orig


def git_restore(path):
    subprocess.run(["git", "checkout", "--", str(path)],
                   cwd=REPO, check=False)


def build_target(target):
    """构建单个 demo 目标，返回二进制路径。"""
    r = subprocess.run(["ninja", "-C", str(BUILD), target],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"构建 {target} 失败:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    # 定位产物：build/<DEME_INSTALL_DEMO>/<target>
    for cand in (BUILD / "bin" / "demos" / target,
                 BUILD / "bin" / target,
                 BUILD / "demos" / target):
        if cand.exists():
            return cand
    hits = list(BUILD.rglob(target))
    assert hits, f"找不到构建产物 {target}"
    return hits[0]


def compile_combo(type_, scale, se, save_name):
    """补丁→编译→存档→还原。返回存档二进制路径与 sha。"""
    spec = TYPES[type_]
    src = REPO / "src" / "demo" / spec["part2"]
    try:
        sed_patch(src, scale=scale, cohesion=float(se), fix_paths=True)
        exe = build_target(spec["part2"].replace(".cpp", ""))
        dest = ROOT / "bin" / "f2exe" / save_name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(exe, dest)
        return dest, sha12(dest)
    finally:
        git_restore(src)


def compile_gen(type_, scale):
    spec = TYPES[type_]
    src = REPO / "src" / "demo" / spec["part1"]
    try:
        sed_patch(src, scale=scale)          # Part1 不碰 cohesion（生成阶段恒 0）
        exe = build_target(spec["part1"].replace(".cpp", ""))
        dest = ROOT / "bin" / "f2exe" / f"{type_}_Part1_f{scale}"
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(exe, dest)
        return dest, sha12(dest)
    finally:
        git_restore(src)


# --------------------------------------------------------------------- gen --
def run_gen(type_, scale, device, timeout, dry=False):
    input_csv = (REPO / "DEM-Data" / TYPES[type_]["data_dir"]
                 / f"{TYPES[type_]['input_prefix']}_f{scale}se000.csv")
    if input_csv.exists() and already_success("gen", type_, scale, 0):
        log(f"gen {type_}: 输入已存在且已记账，跳过")
        return input_csv
    if dry:
        log(f"[干跑] gen {type_}: 编译 Part1(f{scale}) → 运行 → 归位 {input_csv.name}")
        return None

    exe, exe_sha = compile_gen(type_, scale)
    model_sha = sha12(REPO / "src" / "kernel" / "DEMUserScripts" / "ForceModelSUP.cu")
    gen_cwd = ROOT / "gen" / type_
    if gen_cwd.exists():
        shutil.rmtree(gen_cwd)
    gen_cwd.mkdir(parents=True, exist_ok=True)

    log(f"gen {type_}: 运行 {exe.name} @ GPU{device}")
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(device))
    t0 = time.time()
    logf = LOGDIR / f"gen_{type_}_f{scale}.log"
    logf.parent.mkdir(parents=True, exist_ok=True)
    try:
        with open(logf, "w") as lf:
            subprocess.run([str(exe)], cwd=gen_cwd, env=env, timeout=timeout,
                           stdout=lf, stderr=subprocess.STDOUT)
    except subprocess.TimeoutExpired:
        append_manifest("gen", type_, scale, 0, "failed", int(time.time()-t0),
                        "", "", exe_sha, model_sha, note=f"timeout({timeout}s)")
        raise RuntimeError(f"gen {type_} 超时（{timeout}s）")

    # 收割：Part1 输出目录下编号最大的 clump csv
    spec = TYPES[type_]
    outdirs = sorted(gen_cwd.glob(spec["part1_out_glob"]))
    assert outdirs, f"gen {type_}: 找不到 Part1 输出目录 {spec['part1_out_glob']}"
    last_dir = outdirs[-1]
    frames = sorted(last_dir.glob(spec["part1_file_prefix"] + "*.csv"))
    assert frames, f"gen {type_}: {last_dir} 内无 {spec['part1_file_prefix']}*.csv"
    input_csv.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(frames[-1], input_csv)

    wall = int(time.time() - t0)
    append_manifest("gen", type_, scale, 0, "success", wall,
                    last_dir.name, sha12(input_csv), exe_sha, model_sha)
    log(f"gen {type_}: 完成，输入 {input_csv.name}（{wall}s）")
    return input_csv


# --------------------------------------------------------------------- mix --
def latest_frame(outdir):
    frames = sorted(outdir.glob("mixer_output_*.csv"))
    return (len(frames), frames[-1].stat().st_mtime) if frames else (0, 0)


def run_mix(type_, scale, se, device, timeout, stall_min, dry=False):
    tag = f"{type_}_f{scale}se{se}"
    outdir_name = f"SUPMixerOutput_{'' if type_ == 'standard' else type_ + '_'}f{scale}se{se}"
    outdir = ROOT / outdir_name
    if already_success("mix", type_, scale, se):
        log(f"mix {tag}: 已记账 success，跳过")
        return
    if dry:
        log(f"[干跑] mix {tag} @ GPU{device}（超时 {timeout}s）")
        return

    exe, exe_sha = compile_combo(type_, scale, se_real(se), tag)
    model_sha = sha12(REPO / "src" / "kernel" / "DEMUserScripts" / "ForceModelSUP.cu")
    input_csv = (REPO / "DEM-Data" / TYPES[type_]["data_dir"]
                 / f"{TYPES[type_]['input_prefix']}_f{scale}se000.csv")
    input_sha = sha12(input_csv) if input_csv.exists() else "MISSING"

    if outdir.exists():
        shutil.rmtree(outdir)               # 清残留半截输出（l² 战役教训）
    ROOT.mkdir(parents=True, exist_ok=True)

    log(f"mix {tag}: 启动 @ GPU{device}，日志 {LOGDIR/(outdir_name+'.log').name}")
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(device))
    logf = LOGDIR / f"{outdir_name}.log"
    logf.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    proc = subprocess.Popen([str(exe)], cwd=ROOT, env=env,
                            stdout=open(logf, "w"),
                            stderr=subprocess.STDOUT)
    note = ""
    status = "success"
    try:
        stall_deadline = time.time() + 120   # 启动宽限
        while proc.poll() is None:
            time.sleep(60)
            n, mt = latest_frame(outdir)
            now = time.time()
            if n > 0:
                stall_deadline = max(stall_deadline, mt + stall_min * 60)
            if now > t0 + timeout:
                proc.kill()
                status, note = "failed", f"timeout({timeout}s)"
                break
            if n > 0 and now > stall_deadline:
                proc.kill()
                status, note = "failed", f"stall({n}帧/{stall_min}min)"
                break
        if status == "success" and proc.returncode not in (0, None):
            status, note = "failed", f"exit={proc.returncode}"
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()

    wall = int(time.time() - t0)
    if status == "success":
        n, _ = latest_frame(outdir)
        if n < 3000:                          # f2 预期 3135 帧（3.1s/1ms）
            status, note = "failed", f"incomplete({n}帧)"
    append_manifest("mix", type_, scale, se_real(se), status, wall,
                    outdir_name, input_sha, exe_sha, model_sha, note)
    log(f"mix {tag}: {status} {note}（{wall}s，{latest_frame(outdir)[0]}帧）")


# ------------------------------------------------------------------- main --
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=["gen", "mix", "all"], default="all")
    ap.add_argument("--types", nargs="+", default=list(TYPES),
                    choices=list(TYPES))
    ap.add_argument("--ses", nargs="+", default=["000", "005", "010", "015", "020"])
    ap.add_argument("--scale", type=int, default=2)
    ap.add_argument("--devices", default="0,1",
                    help="GPU 设备号逗号分隔；并行度=设备数（每设备同时仅 1 条）")
    ap.add_argument("--timeout-gen", type=int, default=21600, help="gen 超时秒（默认 6h）")
    ap.add_argument("--timeout-mix", type=int, default=86400,
                    help="mix 超时秒（默认 24h；f2≈6.6万粒子，远慢于 f4/f8）")
    ap.add_argument("--stall-minutes", type=int, default=120,
                    help="看门狗：帧数停滞该分钟数判死锁")
    ap.add_argument("--skip-model-check", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    devices = [d.strip() for d in args.devices.split(",") if d.strip()]

    def norm_se(s):
        return f"{int(float(s) * 100):03d}" if "." in s else f"{int(s):03d}"

    ses = [norm_se(s) for s in args.ses]
    ROOT.mkdir(parents=True, exist_ok=True)
    LOGDIR.mkdir(parents=True, exist_ok=True)

    # 前置校验：力模型必须是 l² 修复版
    model_sha = sha12(REPO / "src" / "kernel" / "DEMUserScripts" / "ForceModelSUP.cu")
    if model_sha not in EXPECTED_MODEL_SHA12 and not args.skip_model_check:
        sys.exit(f"中止：ForceModelSUP.cu sha12={model_sha}，预期之一 {EXPECTED_MODEL_SHA12}"
                 f"（sup3 移植版，见 EXPECTED_MODEL_SHA12 注释）。如确要继续用 --skip-model-check")

    # 构建树就绪
    if not (BUILD / "build.ninja").exists():
        if args.dry_run:
            log("[干跑] 将执行 cmake -G Ninja 配置 build/")
        else:
            subprocess.run(["cmake", "-G", "Ninja", "-DCMAKE_BUILD_TYPE=Release",
                            "-S", str(REPO), "-B", str(BUILD)], check=True)

    # ---- gen 阶段（串行，逐类型）----
    if args.stage in ("gen", "all"):
        for i, t in enumerate(args.types):
            run_gen(t, args.scale, devices[i % len(devices)],
                    args.timeout_gen, dry=args.dry_run)

    # ---- mix 阶段（并行 = 设备数，无静态轮转）----
    if args.stage in ("mix", "all"):
        jobs = [(t, s) for t in args.types for s in ses]
        # 设备队列：worker 领任务时取自己的设备号，天然每卡单任务
        def worker(dev):
            while jobs:
                t, s = jobs.pop(0)
                run_mix(t, args.scale, s, dev, args.timeout_mix,
                        args.stall_minutes, dry=args.dry_run)
        with ThreadPoolExecutor(max_workers=len(devices)) as pool:
            list(pool.map(worker, devices))

    # ---- 汇总 ----
    rows = load_manifest()[1:]
    mix_rows = [r for r in rows if r[1] == "mix" and r[3] == str(args.scale)]
    ok = sum(1 for r in mix_rows if r[5] == "success")
    log(f"完成：mix success {ok}/{len(args.types) * len(ses)}（scale={args.scale}）"
        f" | 产物 {ROOT} | 清单 {MANIFEST}")


if __name__ == "__main__":
    main()
