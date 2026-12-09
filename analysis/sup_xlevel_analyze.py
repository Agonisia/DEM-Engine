#!/usr/bin/env python3
"""Post-processing for SUPval_XLevel runs (remote plan R2) and simple old-vs-new comparisons.

Only numpy and the standard library are needed.

  python3 analysis/sup_xlevel_analyze.py summary RUN [RUN ...]       one line per run (any case)
  python3 analysis/sup_xlevel_analyze.py m1 RUN [RUN ...]            conservation table (P, L*, E*_kin)
  python3 analysis/sup_xlevel_analyze.py m2 RUN [--ref-a R1 --ref-b R2] [--bin-d0 1] [--csv out.csv]
  python3 analysis/sup_xlevel_analyze.py m3 RUN [--t-from T] [--bin-d0 1] [--csv out.csv]
  python3 analysis/sup_xlevel_analyze.py compare OLD_DIR NEW_DIR [--t0 0.1 --t1 T]

Definitions (VERSION_261208, ForceModelSUP.cu): l_i = r_i / r0. Conserved angular momentum
L* = sum(x x m v + l_i I_i w); dissipated energy E* = sum(1/2 m v^2 + 1/2 l_i I_i w^2) + U.
The demo writes both L* (Ls*) and the plain L (L*) into globals.csv.

m1 verdict (per run): contact-free at start and end; |dP|/sum|mv| and |dL*|/scale small; E*_kin
non-increasing over contact-free frames. Across runs: rows are labelled by model (sha12 / lpair) so
that the lp0 positive control can be read against 261208 and the pure-level references.

m2: layer profiles from the last dump frame: phi (exact sphere/slab volumes), Z (bed-bed contacts
per sphere), Love-Weber stress sigma = 1/V sum_p f_p (x) (x_p - CP) (compression positive, both sphere
halves of each contact), K0 = (s_xx + s_yy) / (2 s_zz). With --ref-a/--ref-b (pure-level columns of the
same total height) the reference is spliced at the interface and deviations are reported.

m3: time-averaged u_theta(z)/(Omega R_mid), w_z(z)/Omega over dump frames after --t-from, and
mu_eff = |T_z| / (R_eff |F_z|) on the driven floor with R_eff = 2/3 (Ro^3 - Ri^3) / (Ro^2 - Ri^2).

compare: old remote data vs new runs of the single-level demos. Mixer: window statistics of
kinetic_energy_history.csv. BulkDensity / Repose: last clump CSV (X,Y,Z,r[,v_x..]) -> N, z_top,
core solid fraction, mean speed. Relative differences are printed; no pass/fail is implied.
"""

import argparse
import csv
import glob
import json
import math
import os
import re
import sys

import numpy as np

KNOWN_MODELS = {
    "304a0d224ff5": "261208 B lp2",
    "18e0617f7ebc": "261208 C lp2",
    "2d95170a17e4": "261207 B",
    "1ae4535a758a": "261207 B (5eca188b)",
    "6aafa268e7db": "261205",
    "5c8d1ecc74bf": "261204 port",
}


# ----------------------------------------------------------------------------- I/O helpers
def read_csv(path):
    """Return (header list, dict of column -> np.ndarray(float or str))."""
    with open(path, newline="") as f:
        rd = csv.reader(f)
        hdr = [h.strip() for h in next(rd)]
        rows = [r for r in rd if r]
    cols = {}
    for j, h in enumerate(hdr):
        vals = [r[j] for r in rows]
        try:
            cols[h] = np.array([float(v) for v in vals])
        except ValueError:
            cols[h] = np.array(vals)
    return hdr, cols


def load_run(d):
    meta_p = os.path.join(d, "run_meta.json")
    if not os.path.exists(meta_p):
        sys.exit(f"{d}: no run_meta.json (not a SUPval_XLevel output directory)")
    with open(meta_p) as f:
        txt = f.read()
    try:
        meta = json.loads(txt)
    except json.JSONDecodeError:  # early builds printed bare inf/nan
        meta = json.loads(re.sub(r"(?<=[:\[,\s])-?(?:inf|nan)(?=[,\]\s}])", "null", txt))
    if meta.get("program") != "SUPval_XLevel":
        sys.exit(f"{d}: run_meta.json program is {meta.get('program')!r}, expected SUPval_XLevel")
    run = {"dir": d, "meta": meta, "params": meta.get("params", {}), "extra": meta.get("extra", {})}
    gp = os.path.join(d, "globals.csv")
    run["g"] = read_csv(gp)[1] if os.path.exists(gp) else {}
    return run


def model_label(run):
    m = run["meta"].get("model", {})
    sha = m.get("sha12", "?")
    lab = KNOWN_MODELS.get(sha, "")
    if m.get("source") == "custom":  # roll / lpair = -1 means "left as in the file"
        lab = "custom" + (f" roll{m['roll']}" if m.get("roll", -1) >= 0 else "") \
              + (f" lp{m['lpair']}" if m.get("lpair", -1) >= 0 else "")
    return f"{sha} {lab}".strip()


def levels_label(run):
    pops = [p for p in run["extra"].get("populations", []) if p.get("role") == "bed" and p.get("n", 0) > 0]
    return "|".join(f"{p['l']:g}" for p in pops) or "?"


def frames(d, stem):
    out = []
    for p in glob.glob(os.path.join(d, f"{stem}_*.csv")):
        m = re.search(r"_(\d+)\.csv$", p)
        if m:
            out.append((int(m.group(1)), p))
    return sorted(out)


def owners_table(d):
    _, c = read_csv(os.path.join(d, "owners.csv"))
    return c


# ----------------------------------------------------------------------------- summary
def cmd_summary(a):
    print(f"{'run':40s} {'case':4s} {'levels':7s} {'model':28s} {'status':8s} {'n_bed':>7s} {'t_end':>7s} "
          f"{'wall_s':>8s} {'max_dr':>7s}")
    for d in a.runs:
        r = load_run(d)
        e, p = r["extra"], r["params"]
        print(f"{os.path.basename(os.path.normpath(d))[:40]:40s} {p.get('case', '?'):4s} {levels_label(r):7s} "
              f"{model_label(r)[:28]:28s} {r['meta'].get('status', '?'):8s} {int(e.get('n_bed', 0)):7d} "
              f"{e.get('sim_time_final', float('nan')) or float('nan'):7.3f} {r['meta'].get('wall_s', 0):8.0f} "
              f"{(e.get('max_dr') or float('nan')):7.4f}")


# ----------------------------------------------------------------------------- m1
def m1_metrics(r):
    g = r["g"]
    if not g:
        return None
    P = np.stack([g["Px"], g["Py"], g["Pz"]], 1)
    Ls = np.stack([g["Lsx"], g["Lsy"], g["Lsz"]], 1)
    L = np.stack([g["Lx"], g["Ly"], g["Lz"]], 1)
    Ek = g["Ek_s"]
    n = g["n_cnt"]
    e = r["extra"]
    # scales: from the meta (sum |m v|, sum |x x mv| + l|I w| at t=0) via the relative errors the demo wrote
    dP_rel = e.get("dP_rel")
    dLs_rel = e.get("dLs_rel")
    # plain-L drift relative to the same L* scale (scale = |dL*| / dLs_rel)
    dLs_abs = float(np.linalg.norm(Ls[-1] - Ls[0]))
    scaleL = dLs_abs / dLs_rel if dLs_rel else float("nan")
    dL_rel = float(np.linalg.norm(L[-1] - L[0])) / scaleL if scaleL == scaleL and scaleL > 0 else float("nan")
    free = n == 0
    Ek_free = Ek[free]
    # E*_kin must not grow between contact-free frames (U = 0 there, no cohesion); allow float noise
    incr = np.diff(Ek_free) / max(Ek[0], 1e-300)
    n_up = int(np.sum(incr > 1e-6))
    max_up = float(incr.max()) if incr.size else 0.0
    return dict(
        start_free=bool(n[0] == 0), end_free=bool(n[-1] == 0), dP_rel=dP_rel, dLs_rel=dLs_rel, dL_rel=dL_rel,
        Ek_ratio=float(Ek[-1] / Ek[0]) if Ek[0] > 0 else float("nan"), n_up=n_up, max_up=max_up,
        n_cnt_x_sum=e.get("n_cnt_x_sum"), max_dr=e.get("max_dr"), n_cnt_max=int(n.max()),
    )


def cmd_m1(a):
    print("M1 conservation (implosion). dP = |P_end-P_0|/sum|m v|; dL* = |L*_end-L*_0|/sum(|x x mv|+l|I w|); "
          "dL = same for the plain L (should NOT be conserved across levels).")
    print(f"{'run':32s} {'levels':7s} {'model':34s} {'free0/1':7s} {'dP':>9s} {'dL*':>9s} {'dL':>9s} "
          f"{'E*end/0':>8s} {'E*up':>5s} {'n_x':>6s} {'nmax':>5s} {'maxdr':>6s} verdict")
    rows = []
    for d in a.runs:
        r = load_run(d)
        if r["params"].get("case") != "m1":
            print(f"{d}: not an m1 run, skipped")
            continue
        m = m1_metrics(r)
        if m is None:
            print(f"{d}: no globals.csv")
            continue
        ok = m["start_free"] and m["end_free"] and m["n_up"] == 0 and m["Ek_ratio"] <= 1.0
        tol = a.tol_l
        verdict = "ok" if ok and (m["dLs_rel"] or 0) < tol and (m["dP_rel"] or 0) < tol else "CHECK"
        rows.append((r, m, verdict))
        print(f"{os.path.basename(os.path.normpath(d))[:32]:32s} {levels_label(r):7s} {model_label(r)[:34]:34s} "
              f"{int(m['start_free'])}/{int(m['end_free']):<5d} {m['dP_rel']:9.2e} {m['dLs_rel']:9.2e} "
              f"{m['dL_rel']:9.2e} {m['Ek_ratio']:8.4f} {m['n_up']:5d} {int(m['n_cnt_x_sum'] or 0):6d} "
              f"{m['n_cnt_max']:5d} {m['max_dr'] or 0:6.3f} {verdict}")
    if not rows:
        return
    print(f"\nverdict 'ok' = contact-free at both ends, E*_kin non-increasing over contact-free frames, "
          f"dP and dL* < {tol:g}. Compare dL* of mixed-level 261208 runs with the pure-level references "
          f"(levels 1|1 and 2|2 ... single population) and with the lp0 control; lp0 should be clearly larger.")
    if any(not m["end_free"] for _, m, _ in rows):
        print("note: some runs still have contacts at the end -> increase --t-end or lower --phi0.")


# ----------------------------------------------------------------------------- m2 / m3 shared
def slab_volume(zc, r, z0, z1):
    """Volume of spheres (zc, r: arrays) inside the slab z0 <= z <= z1 (vectorised over spheres)."""
    a = np.clip(z0, zc - r, zc + r)
    b = np.clip(z1, zc - r, zc + r)
    return np.pi * (r * r * (b - a) - ((b - zc) ** 3 - (a - zc) ** 3) / 3.0)


def bed_frame(d, f_idx, owners):
    fr = dict(frames(d, "particles"))
    _, p = read_csv(fr[f_idx])
    own = p["owner"].astype(np.int64)
    r_of = dict(zip(owners["owner"].astype(np.int64), owners["r"]))
    p["r"] = np.array([r_of[o] for o in own])
    p["owner"] = own
    return p


def stress_terms(d, f_idx, part):
    """Per sphere-half contact term: (z of CP, 3x3 tensor f (x) (x_p - CP)), bed-bed contact list."""
    fr = dict(frames(d, "contacts"))
    if f_idx not in fr:
        return np.zeros(0), np.zeros((0, 3, 3)), np.zeros((0, 2), dtype=np.int64)
    _, c = read_csv(fr[f_idx])
    if len(c.get("A", [])) == 0:
        return np.zeros(0), np.zeros((0, 3, 3)), np.zeros((0, 2), dtype=np.int64)
    idx = {o: i for i, o in enumerate(part["owner"])}
    X = np.stack([part["x"], part["y"], part["z"]], 1)
    A = c["A"].astype(np.int64)
    B = c["B"].astype(np.int64)
    CP = np.stack([c["px"], c["py"], c["pz"]], 1)
    FA = np.stack([c["fAx"], c["fAy"], c["fAz"]], 1)
    FB = np.stack([c["fBx"], c["fBy"], c["fBz"]], 1)
    zs, Ts, bb = [], [], []
    for k in range(len(A)):
        ia, ib = idx.get(int(A[k])), idx.get(int(B[k]))
        if ia is not None:
            zs.append(CP[k, 2])
            Ts.append(np.outer(FA[k], X[ia] - CP[k]))
        if ib is not None:
            zs.append(CP[k, 2])
            Ts.append(np.outer(FB[k], X[ib] - CP[k]))
        if ia is not None and ib is not None:
            bb.append((ia, ib))
    return np.array(zs), np.array(Ts).reshape(-1, 3, 3), np.array(bb, dtype=np.int64).reshape(-1, 2)


def layer_profile(run, f_idx, area, bin_w):
    d = run["dir"]
    owners = owners_table(d)
    part = bed_frame(d, f_idx, owners)
    z, r, lev = part["z"], part["r"], part["level"]
    ztop = float((z + r).max())
    edges = np.arange(0.0, ztop + bin_w, bin_w)
    nb = len(edges) - 1
    zs, Ts, bb = stress_terms(d, f_idx, part)
    levels = sorted(set(lev.tolist()))
    prof = {"z_lo": edges[:-1], "z_hi": edges[1:], "z_mid": 0.5 * (edges[:-1] + edges[1:])}
    phi = np.zeros(nb)
    phi_l = {l: np.zeros(nb) for l in levels}
    for k in range(nb):
        v = slab_volume(z, r, edges[k], edges[k + 1])
        phi[k] = v.sum() / (area * bin_w)
        for l in levels:
            phi_l[l][k] = v[lev == l].sum() / (area * bin_w)
    prof["phi"] = phi
    for l in levels:
        prof[f"phi_l{l:g}"] = phi_l[l]
    deg = np.zeros(len(z))
    if len(bb):
        np.add.at(deg, bb[:, 0], 1)
        np.add.at(deg, bb[:, 1], 1)
    kb = np.clip(np.searchsorted(edges, z, side="right") - 1, 0, nb - 1)
    cnt = np.bincount(kb, minlength=nb).astype(float)
    prof["n"] = cnt
    prof["Z"] = np.where(cnt > 0, np.bincount(kb, weights=deg, minlength=nb) / np.maximum(cnt, 1), np.nan)
    sig = np.zeros((nb, 3, 3))
    if len(zs):
        kc = np.clip(np.searchsorted(edges, zs, side="right") - 1, 0, nb - 1)
        for i in range(3):
            for j in range(3):
                sig[:, i, j] = np.bincount(kc, weights=Ts[:, i, j], minlength=nb)
    sig /= area * bin_w
    prof["s_xx"], prof["s_yy"], prof["s_zz"] = sig[:, 0, 0], sig[:, 1, 1], sig[:, 2, 2]
    with np.errstate(invalid="ignore", divide="ignore"):
        prof["K0"] = 0.5 * (sig[:, 0, 0] + sig[:, 1, 1]) / sig[:, 2, 2]
    # interface: between the 95th percentile of the bottom level and the 5th percentile of the top level
    z_int = float("nan")
    pops = [p for p in run["extra"].get("populations", []) if p.get("role") == "bed" and p.get("n", 0) > 0]
    if len(pops) == 2 and pops[0]["l"] != pops[1]["l"]:
        zb = z[lev == pops[0]["l"]]
        zt = z[lev == pops[1]["l"]]
        if len(zb) and len(zt):
            z_int = 0.5 * (np.percentile(zb + r[lev == pops[0]["l"]], 95) +
                           np.percentile(zt - r[lev == pops[1]["l"]], 5))
    return prof, part, z_int, ztop


def write_profile_csv(path, prof, keys):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(keys)
        for i in range(len(prof["z_mid"])):
            w.writerow([f"{prof[k][i]:.6g}" for k in keys])
    print(f"profile written: {path}")


# ----------------------------------------------------------------------------- m2
def cmd_m2(a):
    r = load_run(a.run)
    e, p = r["extra"], r["params"]
    if p.get("case") != "m2":
        sys.exit("not an m2 run")
    d0 = e["d0"]
    W = e["box_width"]
    fr = frames(a.run, "particles")
    f_idx = fr[-1][0] if a.frame is None else a.frame
    prof, part, z_int, ztop = layer_profile(r, f_idx, W * W, a.bin_d0 * d0)
    g = r["g"]
    vmax = g["v_max"][-1] if g else float("nan")
    print(f"M2 {a.run}: levels {levels_label(r)}, model {model_label(r)}, frame {f_idx}, n_bed {len(part['z'])}, "
          f"top {ztop / d0:.1f} d0, interface {z_int / d0:.2f} d0, v_max(end) {vmax:.3g} m/s")
    if g and "F_bottom_z" in g:
        wt = float(np.sum(4.0 / 3.0 * np.pi * part["r"] ** 3)) * float(p.get("rho", 2500.0)) * 9.81
        # F_<wall> is the contact force acting ON the wall; the bed pushes the floor in -z
        print(f"  bottom wall load / bed weight = {-g['F_bottom_z'][-1] / wt:.3f} (Janssen: < 1 because of wall "
              f"friction)")
        for wn, ax in (("xm", 0), ("xp", 0), ("ym", 1), ("yp", 1)):
            if f"F_{wn}_x" in g:
                F = np.array([g[f"F_{wn}_x"][-1], g[f"F_{wn}_y"][-1], g[f"F_{wn}_z"][-1]])
                fn = abs(F[ax])
                ft = math.hypot(*[F[i] for i in range(3) if i != ax])
                mu_w = float(p.get("mu-wall", p.get("mu", 0.5)))
                print(f"  wall {wn}: |F_t|/(mu_w |F_n|) = {ft / max(mu_w * fn, 1e-300):.3f}")
    keys = ["z_mid", "phi"] + [k for k in prof if k.startswith("phi_l")] + ["n", "Z", "s_zz", "s_xx", "s_yy", "K0"]
    print(f"  {'z/d0':>6s} {'phi':>6s} {'Z':>5s} {'s_zz[Pa]':>10s} {'K0':>6s}")
    for i in range(len(prof["z_mid"])):
        if prof["n"][i] == 0 and prof["phi"][i] < 1e-3:
            continue
        print(f"  {prof['z_mid'][i] / d0:6.2f} {prof['phi'][i]:6.3f} {prof['Z'][i]:5.2f} {prof['s_zz'][i]:10.4g} "
              f"{prof['K0'][i]:6.3f}")
    if a.csv:
        write_profile_csv(a.csv, prof, keys)
    if a.ref_a and a.ref_b:
        m2_compare(r, prof, z_int, a)


def m2_compare(r, prof, z_int, a):
    """Splice pure-level references at the interface; report deviations near and far from it."""
    d0 = r["extra"]["d0"]
    refs = []
    for rd in (a.ref_a, a.ref_b):
        rr = load_run(rd)
        f_idx = frames(rd, "particles")[-1][0]
        pr, _, _, _ = layer_profile(rr, f_idx, rr["extra"]["box_width"] ** 2, a.bin_d0 * d0)
        refs.append(pr)
    zm = prof["z_mid"]
    pops = [p for p in r["extra"]["populations"] if p.get("role") == "bed"]
    dc = 2.0 * max(p["r"] for p in pops)
    out = {}
    for key in ("phi", "s_zz", "Z"):
        ref = np.where(zm < z_int, np.interp(zm, refs[0]["z_mid"], refs[0][key]),
                       np.interp(zm, refs[1]["z_mid"], refs[1][key]))
        dev = prof[key] - ref
        near = np.abs(zm - z_int) <= 2.0 * dc
        far = (np.abs(zm - z_int) > 4.0 * dc) & (prof["n"] > 0)
        scale = np.nanmax(np.abs(ref)) if key == "s_zz" else 1.0
        out[key] = (np.nanmax(np.abs(dev[near])) / scale if near.any() else float("nan"),
                    np.nanmax(np.abs(dev[far])) / scale if far.any() else float("nan"))
    print(f"  spliced-reference deviation (|run - ref|; s_zz relative to max s_zz): within 2 d_c of the "
          f"interface / farther than 4 d_c")
    for key, (n_, f_) in out.items():
        print(f"    {key:5s} near {n_:.4g}   far {f_:.4g}")
    print("  judge against 2x the seed-to-seed scatter of the same quantity (run >= 3 seeds).")


# ----------------------------------------------------------------------------- m3
def cmd_m3(a):
    r = load_run(a.run)
    e, p = r["extra"], r["params"]
    if p.get("case") != "m3":
        sys.exit("not an m3 run")
    d0, Ri, Ro, Om = e["d0"], e["ri"], e["ro"], e["omega"]
    t_on = e["t_settle"] + e["t_ramp"]
    t_end = e.get("sim_time_final") or float(p.get("t-end", 0))
    t_from = a.t_from if a.t_from is not None else t_on + 0.25 * max(t_end - t_on, 0.0)
    fdt = e["frame_dt"]
    owners = owners_table(a.run)
    area = np.pi * (Ro * Ro - Ri * Ri)
    bin_w = a.bin_d0 * d0
    Rm = 0.5 * (Ri + Ro)
    acc = None
    nfr = 0
    for f_idx, _ in frames(a.run, "particles"):
        if f_idx * fdt + 1e-12 < t_from:
            continue
        part = bed_frame(a.run, f_idx, owners)
        x, y, z = part["x"], part["y"], part["z"]
        rho = np.hypot(x, y)
        ut = (-y * part["vx"] + x * part["vy"]) / np.maximum(rho, 1e-300)
        ztop = float((z + part["r"]).max())
        if acc is None:
            edges = np.arange(0.0, ztop + 2 * bin_w, bin_w)
            nb = len(edges) - 1
            acc = {k: np.zeros(nb) for k in ("n", "ut", "wz")}
            acc_lev = {}
        kb = np.clip(np.searchsorted(edges, z, side="right") - 1, 0, nb - 1)
        acc["n"] += np.bincount(kb, minlength=nb)
        acc["ut"] += np.bincount(kb, weights=ut, minlength=nb)
        acc["wz"] += np.bincount(kb, weights=part["wz"], minlength=nb)
        for l in set(part["level"].tolist()):
            sel = part["level"] == l
            acc_lev.setdefault(l, np.zeros(nb))
            acc_lev[l] += np.bincount(kb[sel], minlength=nb)
        nfr += 1
    if acc is None:
        sys.exit(f"no particle dump after t = {t_from:.3f} s (t_end {t_end:.3f}); lower --t-from")
    n = acc["n"]
    with np.errstate(invalid="ignore", divide="ignore"):
        ut_m = acc["ut"] / n / (Om * Rm)
        wz_m = acc["wz"] / n / Om
    zm = 0.5 * (edges[:-1] + edges[1:])
    g = r["g"]
    R_eff = 2.0 / 3.0 * (Ro ** 3 - Ri ** 3) / (Ro ** 2 - Ri ** 2)
    mu_line = ""
    if g and "glue_Tz" in g:
        sel = g["t"] >= t_from
        if sel.any():
            mu = np.abs(g["glue_Tz"][sel]) / (R_eff * np.maximum(np.abs(g["glue_Fz"][sel]), 1e-300))
            mu_line = f"mu_eff = {mu.mean():.4f} +- {mu.std():.4f} (n={sel.sum()}, R_eff={R_eff / d0:.2f} d0)"
    print(f"M3 {a.run}: levels {levels_label(r)}, model {model_label(r)}, Omega {Om:g} rad/s, averaged over "
          f"{nfr} dump frames with t >= {t_from:.3f} s. {mu_line}")
    print(f"  {'z/d0':>6s} {'n/frame':>8s} {'u_t/(W Rm)':>11s} {'w_z/W':>7s}  level mix")
    prof = {"z_mid": zm, "n": n / nfr, "ut_norm": ut_m, "wz_norm": wz_m}
    for l, v in acc_lev.items():
        prof[f"n_l{l:g}"] = v / nfr
    for i in range(len(zm)):
        if n[i] == 0:
            continue
        mix = " ".join(f"l{l:g}:{acc_lev[l][i] / n[i]:.2f}" for l in sorted(acc_lev))
        print(f"  {zm[i] / d0:6.2f} {n[i] / nfr:8.1f} {ut_m[i]:11.4f} {wz_m[i]:7.3f}  {mix}")
    # velocity jump at the interface: compare the two bins on either side of the 50 % level-mix crossing
    lv = sorted(acc_lev)
    if len(lv) == 2:
        fa = np.where(n > 0, acc_lev[lv[0]] / np.maximum(n, 1), np.nan)
        cross = [i for i in range(len(fa) - 1) if fa[i] >= 0.5 > fa[i + 1]]
        if cross:
            i = cross[0]
            lo, hi = max(i - 1, 0), min(i + 2, len(fa) - 1)
            grad_out = np.nanmean(np.abs(np.diff(ut_m[max(lo - 3, 0):lo + 1]))) if lo > 0 else float("nan")
            print(f"  interface near z = {edges[i + 1] / d0:.2f} d0: u_t/(W Rm) {ut_m[lo]:.4f} -> {ut_m[hi]:.4f} "
                  f"over 3 bins; mean |du| per bin just below = {grad_out:.4f}. A slip plane shows as a jump "
                  f"much larger than the neighbouring gradient.")
    if a.csv:
        write_profile_csv(a.csv, prof, list(prof.keys()))


# ----------------------------------------------------------------------------- compare (old vs new)
def mixer_stats(d, t0, t1):
    _, c = read_csv(os.path.join(d, "kinetic_energy_history.csv"))
    if "TotalKE(J)" in c and "KineticEnergy(J)" not in c:
        c["KineticEnergy(J)"] = c["TotalKE(J)"]
    t = c["Time(s)"]
    t1 = t[-1] if t1 is None else t1
    sel = (t >= t0) & (t <= t1)
    out = {"t_end": float(t[-1]), "frames": int(sel.sum())}
    for k in ("KineticEnergy(J)", "MixerTorque(Nm)", "AvgContacts", "MaxVelocity(m/s)"):
        if k in c and sel.any():
            v = c[k][sel]
            out[f"mean {k}"] = float(np.mean(np.abs(v)) if "Torque" in k else np.mean(v))
            if "Torque" in k:
                out[f"rms {k}"] = float(np.sqrt(np.mean(v * v)))
    return out


def clump_stats(d):
    cands = []
    for p in glob.glob(os.path.join(d, "*.csv")):
        if "contact" in os.path.basename(p).lower():
            continue
        with open(p) as f:
            hdr = f.readline().strip().split(",")
        if {"X", "Y", "Z"} <= set(h.strip() for h in hdr):
            cands.append(p)
    if not cands:
        return None
    last = sorted(cands)[-1]
    _, c = read_csv(last)
    X, Y, Z = c["X"], c["Y"], c["Z"]
    r = c["r"] if "r" in c else None
    out = {"file": os.path.basename(last), "N": int(len(X))}
    if r is None and len(X):  # WriteClumpFile output has clump_type but no radius column
        out["z_center99 [m]"] = float(np.percentile(Z, 99))
        out["z_mean [m]"] = float(np.mean(Z))
    if r is not None and len(X):
        top = Z + r
        out["z_top99 [m]"] = float(np.percentile(top, 99))
        out["z_mean [m]"] = float(np.mean(Z))
        # core solid fraction: central 60 % of the horizontal extent, 10 %..70 % of z_top99 (above the floor)
        x0, x1 = np.percentile(X, [20, 80])
        y0, y1 = np.percentile(Y, [20, 80])
        zb = float(np.min(Z - r))
        z0, z1 = zb + 0.1 * (out["z_top99 [m]"] - zb), zb + 0.7 * (out["z_top99 [m]"] - zb)
        selh = (X > x0) & (X < x1) & (Y > y0) & (Y < y1)
        v = slab_volume(Z[selh], r[selh], z0, z1).sum()
        out["core solid fraction"] = float(v / ((x1 - x0) * (y1 - y0) * (z1 - z0))) if z1 > z0 else float("nan")
    if {"v_x", "v_y", "v_z"} <= set(c):
        out["mean |v| [m/s]"] = float(np.mean(np.sqrt(c["v_x"] ** 2 + c["v_y"] ** 2 + c["v_z"] ** 2)))
    return out


def cmd_compare(a):
    res = []
    for d in (a.old, a.new):
        if os.path.exists(os.path.join(d, "kinetic_energy_history.csv")):
            res.append(("mixer", mixer_stats(d, a.t0, a.t1)))
        else:
            s = clump_stats(d)
            if s is None:
                sys.exit(f"{d}: neither kinetic_energy_history.csv nor a clump CSV with X,Y,Z columns")
            res.append(("clump", s))
    if res[0][0] != res[1][0]:
        sys.exit(f"different kinds: {res[0][0]} vs {res[1][0]}")
    for d in (a.old, a.new):
        mp = os.path.join(d, "run_meta.json")
        if os.path.exists(mp):
            with open(mp) as f:
                m = json.load(f)
            print(f"{d}: {m.get('program')} model {m.get('model', {}).get('sha12', '?')} params {m.get('params')}")
        else:
            print(f"{d}: no run_meta.json (legacy run)")
    o, n = res[0][1], res[1][1]
    if res[0][0] == "mixer" and (o["frames"] == 0 or n["frames"] == 0):
        sys.exit(f"empty window [{a.t0}, {a.t1 if a.t1 is not None else 't_end'}] s (t_end old {o['t_end']:.4g}, "
                 f"new {n['t_end']:.4g}); set --t0/--t1")
    print(f"\n{'quantity':28s} {'old':>14s} {'new':>14s} {'rel diff':>9s}")
    for k in o:
        if k not in n:
            continue
        if isinstance(o[k], str):
            print(f"{k:28s} {o[k]:>14s} {n[k]:>14s}")
            continue
        rel = (n[k] - o[k]) / abs(o[k]) if o[k] else float("nan")
        print(f"{k:28s} {o[k]:14.6g} {n[k]:14.6g} {rel:+9.3f}")
    print("\nOld data are VERSION_261204 physics unless stated otherwise; differences mix the model revision "
          "(no 0.1R cap, rolling resistance, wall torque) with seed scatter. Read them, do not pass/fail them.")


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    s = sp.add_parser("summary")
    s.add_argument("runs", nargs="+")
    s = sp.add_parser("m1")
    s.add_argument("runs", nargs="+")
    s.add_argument("--tol-l", type=float, default=1e-4, help="threshold for dP and dL* in the 'ok' verdict")
    s = sp.add_parser("m2")
    s.add_argument("run")
    s.add_argument("--frame", type=int)
    s.add_argument("--bin-d0", type=float, default=1.0)
    s.add_argument("--ref-a", help="pure bottom-level column run (same total height)")
    s.add_argument("--ref-b", help="pure top-level column run (same total height)")
    s.add_argument("--csv")
    s = sp.add_parser("m3")
    s.add_argument("run")
    s.add_argument("--t-from", type=float)
    s.add_argument("--bin-d0", type=float, default=1.0)
    s.add_argument("--csv")
    s = sp.add_parser("compare")
    s.add_argument("old")
    s.add_argument("new")
    s.add_argument("--t0", type=float, default=0.1)
    s.add_argument("--t1", type=float)
    a = ap.parse_args()
    {"summary": cmd_summary, "m1": cmd_m1, "m2": cmd_m2, "m3": cmd_m3, "compare": cmd_compare}[a.cmd](a)


if __name__ == "__main__":
    main()
