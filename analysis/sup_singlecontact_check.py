"""Offline expectations + differential checks for SUPtest_SingleContact CSV (v4, 2026-12-08).

Usage: python sup_singlecontact_check.py file.csv --model old|new [--roll-mode A|B|C] [--lpair 0..5]

  old = ForceModelSUP.cu @ b353412b (sha12 5c8d1ecc74bf): f32 Cardano JKR, overlap capped at 0.1R,
        rolling as pseudo-force parallel to local omega_rel, |F| incl. damping in friction cap.
  new = VERSION_261205 and later: SJKR-F (Coetzee eq.48), no cap, Sn/kt on sqrt(R*d), cap mu|Fn+2Fpo|,
        rolling = direct torque -mu_r r* |Fn+2Fpo| e_hat (global omega), M_S = l^2 M_O.

Model variant (v3): the harness writes the effective model text to <csv>.model.cu. Its sha12 is looked up
in KNOWN_MODELS (sha12 -> version, rolling mode); the rolling-torque expectations use ONLY that mode, and
the parsed "constexpr int SUP_ROLL_MODE = N;" must agree with the table. Rolling modes (VERSION_261207):
  A: e_hat = w_rel/|w_rel|                       (261205; Hu 2024 eq.21 literal; contains torsion)
  B: e_hat = w_rel/|w_rel| minus its n-part     (LIGGGHTS cdt, torsionTorque off; default)
  C: e_hat = w_roll/max(|w_roll,O|, 1e-3)       (upstream DEME 3.2 contactResistanceTorque, no Cspin)
They coincide when w_rel is perpendicular to n (E4 rows); E6/E7 rows have theta = 0 / 45 deg and
discriminate them (the set of modes matching the GPU must be exactly the declared one).

All laws are evaluated in the original (O) system and mapped to S by F_S = l^2 F_O, which for the
normal law equals the native law with gamma -> l*gamma at the S geometry.
Geometry (overlap, lever arms) is taken from the reported positions, not from the nominal dfrac.

Cross-level contacts (v4, VERSION_261208): the pair value l_p (code variable l) converts every contact
quantity; SUP_LPAIR_MODE selects it (0 = A-side l as in <= 261207, 1 min, 2 harm, 3 geo, 4 arith, 5 max).
Torques are per side: T_i = [(CP - x_i) x F_i + M_nat,i] / s_i, with s_i = l_i (own l) for lpair >= 1 and
s_i = l_A for lpair 0 / <= 261207. This is native DEM with I_i -> s_i I_i, so L* = sum(x x m v + s_i I_i w)
is conserved and E* = sum(m v^2/2 + s_i I_i w^2/2) does not increase. Walls take the sphere's l.
Variants of the 261208 text are identified by the sha12 of the text with both mode digits replaced by 'N'
(KNOWN_CANON); older texts by their raw sha12 (KNOWN_MODELS).

Every check is tagged:  [REG] must hold for the declared model variant (harness/regression),
                        [NEW] physics target of VERSION_261205 / 261207 / 261208 (expected FAIL on older code
                              and on SUP_LPAIR_MODE = 0),
                        [OLD] reproduces a known old-code defect (expected PASS on old only),
                        [INFO] printed only.
"""
import argparse
import csv
import hashlib
import math
import os
import re

import numpy as np

# sha12 of the effective model text -> (version, rolling mode). A/C entries are the 261207 file with only the
# SUP_ROLL_MODE digit rewritten by the harness (roll_mode argument).
KNOWN_MODELS = {
    "6aafa268e7db": (261205, "A"),
    # 5eca188b text; differs from the current file only in comments (archive v261207_1ae4535a758a)
    "1ae4535a758a": (261207, "B"),
    "31b6f18d3c20": (261207, "A"),
    "92b02c3f5626": (261207, "C"),
    # def0a65c text (comment on switching to C added), physics identical to 5eca188b
    "2d95170a17e4": (261207, "B"),
    "be0d2933a61b": (261207, "A"),
    "b0cbf9fb5156": (261207, "C"),
}
# (261208) sha12 of the model text with "SUP_ROLL_MODE = N;" and "SUP_LPAIR_MODE = N;" digits replaced by 'N'
# -> version. The rolling mode and the l_p rule are then parsed from the text.
# Raw sha12 of the 261208 variants (archive v261208_304a0d224ff5): B/lp2 304a0d224ff5 (repository default),
# A/lp2 de4aa892e526, C/lp2 18e0617f7ebc; B/lp0 d710719bfd00, lp1 ef0abcaf89da, lp3 c6a658ebcd5b,
# lp4 144c6802f02b, lp5 8f7fb9c1e3a5.
KNOWN_CANON = {
    "b8b707436795": 261208,  # VERSION_261208 (repository default: SUP_ROLL_MODE = 1, SUP_LPAIR_MODE = 2)
}
MODES = ("A", "B", "C")
LPAIR_NAMES = {None: "A-side (<=261207)", 0: "A-side", 1: "min", 2: "harm", 3: "geo", 4: "arith", 5: "max"}
OMEGA_REG = 1e-3  # mode C regularisation threshold, rad/s in the O system


def pair_l(rule, l0, l1, a_is_0=True):
    """l_p as computed by ForceModelSUP for a sphere-sphere contact (rule None/0: the contact's A-side l)."""
    l0 = l0 if l0 >= 1e-5 else 1.0
    l1 = l1 if l1 >= 1e-5 else 1.0
    if rule in (None, 0):
        return l0 if a_is_0 else l1
    if l0 == l1:
        return l0
    lo, hi = min(l0, l1), max(l0, l1)
    return {1: lo, 2: 2 * lo * hi / (lo + hi), 3: math.sqrt(lo * hi), 4: 0.5 * (lo + hi), 5: hi}[rule]

E, NU, RHO, COR, DT = 1e7, 0.3, 1000.0, 0.5, 1e-7
ES = E / (2 * (1 - NU * NU))
GS = E / (4 * (2 - NU) * (1 + NU))
LNE = math.log(COR)
BETA = LNE / math.sqrt(LNE * LNE + math.pi * math.pi)
C56 = 2 * math.sqrt(5 / 6)  # TWO_TIMES_SQRT_FIVE_OVER_SIX as used in ForceModelSUP


def hertz(R, d):
    return 4 / 3 * ES * math.sqrt(R) * d ** 1.5


def sjkrf(R, d, g):
    return hertz(R, d) - math.sqrt(16 * math.pi * g * ES) * (R * d) ** 0.75


def fpo(R, g):
    return 3 * math.pi * g * R


def jkr_root(R, d, g):
    if g <= 0:
        return hertz(R, d), math.sqrt(R * d)
    r = np.roots([1, 0, -2 * R * d, -4 * math.pi * g * R * R / ES, R * R * d * d])
    re = r[np.abs(r.imag) < 1e-6 * np.abs(r).max()].real
    a = re.max() if re.size else r.real.max()
    return 4 / 3 * ES * a ** 3 / R - 4 * math.sqrt(math.pi * g * ES * a ** 3), a


def cuda_like(R, d, g, T=np.float32):
    """Line-by-line transcription of the old f32 Cardano branch (ForceModelSUP.cu @ b353412b)."""
    if g <= 0:
        return hertz(R, d), math.sqrt(R * d)
    R, d, g, Es, PI = T(R), T(d), T(g), T(ES), T(math.pi)
    c0 = R * R * d * d
    c1 = T(-4) * PI * g * R * R / (Es + T(1e-10))
    c2 = T(-2) * R * d
    P = -c2 * c2 / T(12) - c0
    Q = -c2 * c2 * c2 / T(108) + c0 * c2 / T(3) - c1 * c1 / T(8)
    U2 = np.sqrt(max(Q * Q / T(4) + P * P * P / T(27), T(0)))
    arg = -Q / T(2) + U2
    U = (T(1) if arg >= 0 else T(-1)) * np.power(abs(arg) + T(1e-30), T(0.333333))
    Pn = T(1) if abs(P) > T(1e-10) else T(0)
    sP = -T(5) * c2 / T(6) + U - P / (T(3) * U + T(1e-30))
    sN = -T(5) * c2 / T(6) - (T(1) if Q >= 0 else T(-1)) * np.power(abs(Q) + T(1e-30), T(0.333333))
    s = Pn * sP + (T(1) - Pn) * sN
    w = np.sqrt(max(c2 + T(2) * s, T(0)))
    lam = c1 / (T(2) * w + T(1e-30))
    a = T(0.5) * (w + np.sqrt(max(w * w - T(4) * (c2 + s + lam), T(0))))
    a = max(a, np.sqrt(R * d))
    F = T(4) / T(3) * Es * a ** 3 / R - T(4) * np.sqrt(PI * g * Es * a ** 3)
    return float(F), float(a)


def v3(row, p):
    return np.array([float(row[p + "x"]), float(row[p + "y"]), float(row[p + "z"])])


def kind(row):
    return int(row.get("kind", "0") or 0)


def roll_pred(mode, crr, Rs, l, FN, w_rel_S, n):
    """Direct rolling couple on the body whose relative angular velocity is w_rel_S (S units, global).
    Returns (M_S, |M| scale). Mirrors ForceModelSUP VERSION_261207 (mode A == VERSION_261205)."""
    Mmag = crr * Rs / l * FN
    w = np.asarray(w_rel_S, float) * l  # omega_O = l * omega_S
    n = np.asarray(n, float) / np.linalg.norm(n)
    if mode == "C":
        wr = w - np.dot(w, n) * n
        return -Mmag * wr / max(np.linalg.norm(wr), OMEGA_REG), Mmag
    wn = np.linalg.norm(w)
    if wn < 1e-30:
        return np.zeros(3), Mmag
    e = w / wn
    if mode == "B":
        e = e - np.dot(e, n) * n
    return -Mmag * e, Mmag


def canon_sha12(text):
    t = re.sub(rb"(constexpr int SUP_(?:ROLL|LPAIR)_MODE = )\d;", rb"\1N;", text)
    return hashlib.sha256(t).hexdigest()[:12]


def detect_variant(csv_path):
    """Variant of <csv>.model.cu: dict(sha12, canon, roll, lpair, version) or None if the file is absent.
    roll / lpair are parsed from the text ('?' if malformed; lpair None if the constant does not exist)."""
    mpath = csv_path + ".model.cu"
    if not os.path.exists(mpath):
        return None
    text = open(mpath, "rb").read()
    sha12 = hashlib.sha256(text).hexdigest()[:12]
    m = re.findall(rb"constexpr int SUP_ROLL_MODE = (\d);", text)
    roll = MODES[int(m[0])] if len(m) == 1 and int(m[0]) < 3 else ("A" if not m else "?")
    p = re.findall(rb"constexpr int SUP_LPAIR_MODE = (\d);", text)
    lpair = int(p[0]) if len(p) == 1 and int(p[0]) <= 5 else (None if not p else "?")
    canon = canon_sha12(text)
    version = None
    if sha12 in KNOWN_MODELS:
        version = KNOWN_MODELS[sha12][0]
        if KNOWN_MODELS[sha12][1] != roll:
            roll = "?"
    elif canon in KNOWN_CANON:
        version = KNOWN_CANON[canon]
    return dict(sha12=sha12, canon=canon, roll=roll, lpair=lpair, version=version)


def a_is_body0(r):
    """True if body 0 is contact side A. Without a sampled contact (free rows), DEME's A is the lower owner id."""
    a = int(r["aOwner"])
    return a == int(r["id0"]) if a >= 0 else int(r["id0"]) < int(r["id1"])


class Ctx:
    def __init__(self, path, model):
        self.rows = {r["name"]: r for r in csv.DictReader(open(path))}
        self.model = model
        self.lpair = None  # None: <= 261207 (A-side l); 0..5: SUP_LPAIR_MODE
        self.out = []

    # ---------- per-row geometry (S system) ----------
    # l = l_p (contact-law conversion), s0 / s1 = per-side torque divisors (body 0 / body 1)
    def geo(self, n):
        r = self.rows[n]
        R0, R1 = float(r["R0"]), float(r["R1"])
        if kind(r) in (1, 2):  # sphere (always A) against plane / mesh: R* = R0, overlap from the harness
            l = float(r["l0"])  # the wall takes the sphere's l (lpair >= 1), or A = sphere (lpair 0)
            return dict(R0=R0, R1=float("inf"), Rs=R0, d=float(r["dgeo"]), g=float(r["gamma"]), l=l, s0=l, s1=l,
                        mu=float(r["mu"]), crr=float(r["crr"]), vt=float(r["vt1"]), row=r)
        dist = np.linalg.norm(v3(r, "P1") - v3(r, "P0"))
        d = R0 + R1 - dist
        l0, l1 = float(r["l0"]), float(r["l1"])
        l = pair_l(self.lpair, l0, l1, a_is_body0(r))
        s0, s1 = (l, l) if self.lpair in (None, 0) else (l0, l1)
        return dict(R0=R0, R1=R1, Rs=R0 * R1 / (R0 + R1), d=d, g=float(r["gamma"]), l=l, s0=s0, s1=s1,
                    mu=float(r["mu"]), crr=float(r["crr"]), vt=float(r["vt1"]), row=r)

    def wall_normal(self, n):
        """Reported contact normal, oriented from the wall towards the sphere centre."""
        r = self.rows[n]
        nn = v3(r, "N")
        nn = nn / np.linalg.norm(nn)
        return nn if np.dot(nn, v3(r, "P0") - v3(r, "CP")) > 0 else -nn

    # ---------- model normal force in S units (repulsive > 0) ----------
    def fn_model(self, G):
        l, Rs, d, g = G["l"], G["Rs"], G["d"], G["g"]
        if self.model == "new":
            return l * l * sjkrf(Rs / l, d / l, g)
        dcap = min(d, 0.1 * G["R0"], 0.1 * G["R1"])
        return l * l * cuda_like(Rs / l, dcap / l, g)[0]

    def fpo_S(self, G):
        return G["l"] ** 2 * fpo(G["Rs"] / G["l"], G["g"])

    def nvec(self, n):
        r = self.rows[n]
        d = v3(r, "P1") - v3(r, "P0")
        return d / np.linalg.norm(d)  # p0 -> p1

    def gpu_fn(self, n):
        # p1 sits at +x; repulsion pushes p0 along -n. Project onto the actual (slightly tilted) normal.
        return -float(np.dot(v3(self.rows[n], "F0"), self.nvec(n)))

    def gpu_ft(self, n):
        F0, nn = v3(self.rows[n], "F0"), self.nvec(n)
        Ft = F0 - np.dot(F0, nn) * nn
        return float(np.copysign(np.linalg.norm(Ft), Ft[1]))  # tangential part, signed by its y component

    def check(self, tag, label, ok, detail=""):
        self.out.append((tag, label, bool(ok)))
        print(f"  {'PASS' if ok else 'FAIL'} [{tag}] {label} {detail}")

    def cmp(self, tag, label, a, b, tol=2e-3, scale=0.0):
        ref = max(abs(a), abs(b), scale, 1e-30)
        rel = abs(a - b) / ref
        self.check(tag, label, rel <= tol, f": {a:+.6e} vs {b:+.6e} (rel {rel:.2e})")


def nrm(v):
    return float(np.linalg.norm(v))


def e6_to_e9(C, mode):
    rows = C.rows
    TOL = 2e-2  # relative to the rolling-torque scale mu_r r* F_N / l (S units)

    print(f"\n== E6: rolling couple with omega not perpendicular to n = +x (mode {mode}) ==")
    match = {m: True for m in MODES}
    n_e6 = 0
    for n in [k for k in ("R_tor", "R_45", "R_45_l2", "R_45_swap", "R_tiny") if k in rows]:
        n_e6 += 1
        G = C.geo(n)
        r, l = G["row"], G["l"]
        FN = abs(C.gpu_fn(n) + 2 * C.fpo_S(G))
        W0, nn = v3(r, "W0"), C.nvec(n)
        T0, T1 = v3(r, "T0"), v3(r, "T1")
        preds = {m: roll_pred(m, G["crr"], G["Rs"], l, FN, W0, nn) for m in MODES}
        Mmag = preds["A"][1]
        errs = {m: nrm(T0 - preds[m][0]) / Mmag for m in MODES}
        for m in MODES:
            match[m] &= errs[m] < TOL
        th = math.degrees(math.acos(min(1.0, abs(np.dot(W0, nn)) / nrm(W0))))
        print(f"  {n}: theta={th:.1f} deg  |M|max={Mmag:.4e}  T0={T0}\n"
              + "".join(f"     pred {m}={preds[m][0]}  err={errs[m]:.2e}\n" for m in MODES), end="")
        C.check("REG", f"E6 {n} T0 == mode-{mode} prediction", errs[mode] < TOL, f"(rel {errs[mode]:.2e})")
        C.check("REG", f"E6 {n} T1 == -T0", nrm(T1 + T0) <= TOL * Mmag, f"(|T1+T0|/|M| {nrm(T1 + T0) / Mmag:.2e})")
        if mode in ("B", "C"):
            C.check("NEW", f"E6 {n} |T0.n| ~ 0 (no torsion part)", abs(np.dot(T0, nn)) <= 1e-3 * Mmag,
                    f"(T0.n/|M| {np.dot(T0, nn) / Mmag:+.2e})")
    if n_e6:
        matched = [m for m in MODES if match[m]]
        C.check("REG", f"E6 the GPU matches exactly mode {mode} (A/B/C discriminated)", matched == [mode],
                f"(matching modes {matched})")

    print(f"\n== E7: sphere-wall (kind 1 plane n = +-z, kind 2 mesh n = -x; sphere is A) ==")
    for n in [k for k in rows if kind(rows[k]) in (1, 2)]:
        G = C.geo(n)
        r, l = G["row"], G["l"]
        nw = C.wall_normal(n)  # wall -> sphere
        F0, F1, T0, T1 = v3(r, "F0"), v3(r, "F1"), v3(r, "T0"), v3(r, "T1")
        TA, TB, CP, P0, P1, W0 = v3(r, "TA"), v3(r, "TB"), v3(r, "CP"), v3(r, "P0"), v3(r, "P1"), v3(r, "W0")
        C.check("REG", f"E7 {n} sphere is contact side A", int(r["aOwner"]) == int(r["id0"]))
        Fn = float(np.dot(F0, nw))
        print(f"  {n}: n={nw} d/R={G['d'] / G['R0']:.5f} Fn={Fn:+.6e} Ft={nrm(F0 - Fn * nw):.4e} "
              f"CP-P0={CP - P0} CP-P1={CP - P1}")
        C.cmp("REG", f"E7 {n} Fn == {C.model}-model law (R* = R_sphere)", Fn, C.fn_model(G), scale=C.fpo_S(G))
        FN = abs(Fn + 2 * C.fpo_S(G))
        M, Mmag = roll_pred(mode, G["crr"], G["Rs"], l, FN, W0, nw)
        arm0 = np.cross(CP - P0, F0)
        TA_pred = (1 / l - 1) * arm0 + M  # sphere side keeps the l^3 -> l^2 lever-arm correction
        print(f"     W0={W0} M({mode})={M} |M|max={Mmag:.4e}\n     TA={TA} pred={TA_pred}\n     TB={TB} pred={-M}")
        C.check("REG", f"E7 {n} sphere TA == (1/l-1)(CP-P0)xF0 + M_{mode}",
                nrm(TA - TA_pred) <= TOL * Mmag + 1e-3 * nrm((1 / l - 1) * arm0),
                f"(|dTA|/|M| {nrm(TA - TA_pred) / Mmag:.2e})")
        C.check("REG", f"E7 {n} sphere T0 == (CP-P0)xF0 + TA (reduction)",
                nrm(T0 - arm0 - TA) <= 1e-3 * (nrm(arm0) + nrm(TA)) + 1e-12)
        C.check("NEW", f"E7 {n} wall TB == -M_{mode} (no lever-arm correction on the wall side)",
                nrm(TB + M) <= TOL * Mmag, f"(|TB+M|/|M| {nrm(TB + M) / Mmag:.2e})")
        tbn = float(np.dot(TB, nw))
        if mode in ("B", "C"):
            C.check("NEW", f"E7 {n} |TB.n| ~ 0 (no torsion part on the wall)", abs(tbn) <= 1e-3 * Mmag,
                    f"(TB.n/|M| {tbn / Mmag:+.2e})")
        else:
            C.check("INFO", f"E7 {n} TB.n/|M| = {tbn / Mmag:+.3f} (mode A keeps the torsion part)", True)
        arm1 = np.cross(CP - P1, F1)
        T1_pred = arm1 - M
        C.check("NEW", f"E7 {n} wall owner torque T1 == (CP-P1)xF1 - M (full lever arm)",
                nrm(T1 - T1_pred) <= TOL * Mmag + 1e-3 * nrm(arm1),
                f": T1={T1} pred={T1_pred} 261205-pred={arm1 / l - M}")
        C.check("REG", f"E7 {n} wall T1 == (CP-P1)xF1 + TB (reduction)",
                nrm(T1 - arm1 - TB) <= 1e-3 * (nrm(arm1) + nrm(TB)) + 1e-12)

    print("\n== E8: free head-on collision (gamma = mu = Crr = 0): restitution invariant to l (and to l0 != l1) ==")
    cors = {}
    for n in [k for k in rows if kind(rows[k]) == 3 and float(rows[k]["mu"]) == 0 and float(rows[k]["vt1"]) == 0]:
        r = rows[n]
        V0b, V1b, V0a, V1a = (float(r[k]) for k in ("V0b", "V1b", "V0a", "V1a"))
        vin = float(r["vin"])
        m0, m1 = RHO * 4 / 3 * math.pi * float(r["R0"]) ** 3, RHO * 4 / 3 * math.pi * float(r["R1"]) ** 3
        e = -(V1a - V0a) / (V1b - V0b)
        cors[n] = e
        print(f"  {n}: l={r['l0']}|{r['l1']} R={r['R0']}|{r['R1']} v_before=({V0b:+.6f},{V1b:+.6f}) "
              f"v_after=({V0a:+.6f},{V1a:+.6f}) e={e:.5f} gap_after={-float(r['dgeo']):.3e} m")
        C.check("REG", f"E8 {n} approach speed before impact == vin", abs((V0b - V1b) - vin) <= 1e-3 * vin)
        C.check("REG", f"E8 {n} separated after phase 2", float(r["dgeo"]) < 0, f"(dgeo {float(r['dgeo']):.3e})")
        C.check("REG", f"E8 {n} momentum conserved",
                abs((m0 * V0a + m1 * V1a) - (m0 * V0b + m1 * V1b)) <= 1e-4 * vin * max(m0, m1))
        C.check("INFO", f"E8 {n} e = {e:.4f} (material CoR {COR})", True)
    if "C_l1" in cors:
        for n in cors:
            if n != "C_l1":
                C.cmp("REG", f"E8 e({n}) == e(C_l1)", cors[n], cors["C_l1"], tol=1e-2)

    print("\n== E9: tangential history clock delta_time (stored in S units) ==")
    if all(k in rows for k in ("T_l1", "T_l2")) and "dtime" in rows["T_l1"]:
        d1, d2 = float(rows["T_l1"]["dtime"]), float(rows["T_l2"]["dtime"])
        dt, steps = float(rows["T_l1"]["dt"]), int(rows["T_l1"]["steps"])
        print(f"  dtime: T_l1={d1:.6e} ({d1 / dt:.2f} dt)  T_l2={d2:.6e} ({d2 / dt:.2f} dt)  phase-1 steps={steps}")
        C.cmp("NEW", "E9 dtime(T_l2) == dtime(T_l1) (S clock advances by dt per step for every l)", d2, d1, tol=1e-3)
        C.check("INFO", f"E9 dtime(T_l1) = {d1 / dt:.2f} dt over {steps} steps", True)


def w1_of(r, after=False):
    k = "Wa1" if after else "W1"
    return v3(r, k) if k + "x" in r else np.zeros(3)


def e10_e11(C, mode):
    """(261208) per-side torques for every prescribed pair row; cross-level invariances; free oblique impact."""
    rows = C.rows
    print(f"\n== E10: T_i == [(CP - x_i) x F_i + M_nat,i] / s_i (prescribed pair rows; l_p rule "
          f"{LPAIR_NAMES[C.lpair]}) ==")
    for n in [k for k in rows if kind(rows[k]) == 0]:
        G = C.geo(n)
        r, lp, s0, s1 = G["row"], G["l"], G["s0"], G["s1"]
        F0, T0, T1 = v3(r, "F0"), v3(r, "T0"), v3(r, "T1")
        P0, P1, CP = v3(r, "P0"), v3(r, "P1"), v3(r, "CP")
        W0, W1 = v3(r, "W0"), w1_of(r)
        nn = C.nvec(n)
        arm0, arm1 = np.cross(CP - P0, F0), np.cross(CP - P1, -F0)
        scaleF = (nrm(CP - P0) + nrm(CP - P1)) * nrm(F0)
        # (a) torque balance with per-side weights: rolling couples and lever arms cancel exactly
        resid = nrm(s0 * T0 + s1 * T1 - np.cross(P1 - P0, F0))
        C.check("REG", f"E10 {n} s0*T0 + s1*T1 == (P1-P0) x F0  (s = {s0:g}|{s1:g})",
                resid <= 1e-4 * scaleF + 1e-18, f"(resid/(|r||F|) {resid / scaleF:.2e})")
        # (b) each side separately, including the rolling couple M_S * l_p / s_i
        MS, Mmag = np.zeros(3), 0.0
        if G["crr"] > 0:
            FN = abs(C.gpu_fn(n) + 2 * C.fpo_S(G))
            MS, Mmag = roll_pred(mode, G["crr"], G["Rs"], lp, FN, W0 - W1, nn)
        T0p, T1p = (arm0 + MS * lp) / s0, (arm1 - MS * lp) / s1
        e0, e1 = nrm(T0 - T0p), nrm(T1 - T1p)
        C.check("REG", f"E10 {n} T0 == [(CP-P0)xF0 + l_p M_S]/s0",
                e0 <= (1e-3 * scaleF + 2e-2 * Mmag * lp) / s0 + 1e-18,
                f"(|dT0|/|M| {e0 / max(Mmag, 1e-30):.2e}, |dT0|/(|r||F|) {e0 / scaleF:.2e})")
        C.check("REG", f"E10 {n} T1 == [(CP-P1)xF1 - l_p M_S]/s1",
                e1 <= (1e-3 * scaleF + 2e-2 * Mmag * lp) / s1 + 1e-18,
                f"(|dT1|/|M| {e1 / max(Mmag, 1e-30):.2e}, |dT1|/(|r||F|) {e1 / scaleF:.2e})")
        if Mmag > 0 and s0 != s1:  # the rejected design: one pair couple +-M_S on both sides
            a0, a1 = nrm(T0 - (arm0 / s0 + MS)), nrm(T1 - (arm1 / s1 - MS))
            C.check("INFO", f"E10 {n} pair-couple (+-M_S) design would miss by |dT0|/|M|={a0 / Mmag:.3f} "
                            f"|dT1|/|M|={a1 / Mmag:.3f}", True)

    if "XD_ref" in rows:
        print("\n== E10x: cross-level dry contact == native (1|1) force, l_i T_i == native torque (own l_i) ==")
        ref = rows["XD_ref"]
        Fr, T0r, T1r = v3(ref, "F0"), v3(ref, "T0"), v3(ref, "T1")
        Tsc = max(nrm(T0r), nrm(T1r))
        for n in [k for k in ("XD_c", "XD_f", "XD_42", "XD_12") if k in rows]:
            r = rows[n]
            l0, l1 = float(r["l0"]), float(r["l1"])
            F0, T0, T1 = v3(r, "F0"), v3(r, "T0"), v3(r, "T1")
            dF = nrm(F0 - Fr) / nrm(Fr)
            d0, d1 = nrm(l0 * T0 - T0r) / Tsc, nrm(l1 * T1 - T1r) / Tsc
            print(f"  {n}: l={l0:g}|{l1:g} A={r['aOwner']} id0={r['id0']} F0={F0} dF={dF:.2e}\n"
                  f"     l0*T0={l0 * T0} ref={T0r} (rel {d0:.2e})\n     l1*T1={l1 * T1} ref={T1r} (rel {d1:.2e})")
            C.check("REG", f"E10x {n} F0 == F0(XD_ref) (dry force law independent of l)", dF <= 1e-3,
                    f"(rel {dF:.2e})")
            C.check("NEW", f"E10x {n} l0*T0 == T0(XD_ref)", d0 <= 2e-3, f"(rel {d0:.2e})")
            C.check("NEW", f"E10x {n} l1*T1 == T1(XD_ref)", d1 <= 2e-3, f"(rel {d1:.2e})")
        if "XD_c" in rows and "XD_f" in rows:
            a, b = rows["XD_c"], rows["XD_f"]
            for q, tag in (("F0", "REG"), ("T0", "NEW"), ("T1", "NEW")):
                va, vb = v3(a, q), v3(b, q)
                rel = nrm(va - vb) / max(nrm(va), 1e-30)
                C.check(tag, f"E10x XD_f {q} == XD_c {q} (A/B order)", rel <= 2e-3, f"(rel {rel:.2e})")
    if "XR_corot" in rows:
        G = C.geo("XR_corot")
        r = G["row"]
        FN = abs(C.gpu_fn("XR_corot") + 2 * C.fpo_S(G))
        Mmag = G["crr"] * G["Rs"] * FN / G["l"]
        T0, T1 = v3(r, "T0"), v3(r, "T1")
        print(f"  XR_corot: W0={v3(r, 'W0')} W1={w1_of(r)} T0={T0} T1={T1} |M_S| scale={Mmag:.3e}")
        C.check("REG", "E10x XR_corot w0 == w1 -> no rolling couple (|T0|, |T1| << |M|)",
                max(nrm(T0), nrm(T1)) <= 1e-3 * Mmag, f"(max|T|/|M| {max(nrm(T0), nrm(T1)) / Mmag:.2e})")

    obl = [k for k in rows if kind(rows[k]) == 3 and float(rows[k]["vt1"]) != 0 and "Va0x" in rows[k]]
    if not obl:
        return
    print("\n== E11: free oblique impact (mu, Crr > 0): L* conserved, E* not increasing, SUP == native(I -> s I) ==")

    def state(r, s0, s1, after):
        """L* about the (moving) centre of mass, its scale, E*, linear momentum and its scale."""
        m0, m1, I0, I1 = (float(r[k]) for k in ("m0", "m1", "I0", "I1"))
        if after:
            P0, P1, V0, V1, W0, W1 = (v3(r, k) for k in ("Pa0", "Pa1", "Va0", "Va1", "Wa0", "Wa1"))
        else:
            P0, P1, V0, V1, W0, W1 = v3(r, "P0"), v3(r, "P1"), v3(r, "Vb0"), v3(r, "Vb1"), v3(r, "W0"), w1_of(r)
        M = m0 + m1
        Xc, Vc = (m0 * P0 + m1 * P1) / M, (m0 * V0 + m1 * V1) / M
        orb = np.cross(P0 - Xc, m0 * (V0 - Vc)) + np.cross(P1 - Xc, m1 * (V1 - Vc))
        spin = s0 * I0 * W0 + s1 * I1 * W1
        Lsc = nrm(orb) + s0 * I0 * nrm(W0) + s1 * I1 * nrm(W1)
        K = 0.5 * (m0 * V0 @ V0 + m1 * V1 @ V1 + s0 * I0 * W0 @ W0 + s1 * I1 * W1 @ W1)
        p = m0 * V0 + m1 * V1
        return orb + spin, Lsc, K, p, m0 * nrm(V0) + m1 * nrm(V1)

    for n in obl:
        G = C.geo(n)
        r, s0, s1 = G["row"], G["s0"], G["s1"]
        Lb, Lsb, Kb, pb, psb = state(r, s0, s1, False)
        La, Lsa, Ka, pa, psa = state(r, s0, s1, True)
        dL = nrm(La - Lb) / max(Lsb, Lsa)
        print(f"  {n}: l={r['l0']}|{r['l1']} Ifac={r['I0fac']}|{r['I1fac']} s={s0:g}|{s1:g} A-is-0={a_is_body0(r)}\n"
              f"     L*b={Lb} L*a={La} (rel {dL:.2e})  E*b={Kb:.6e} E*a={Ka:.6e} (E*a/E*b {Ka / Kb:.5f})\n"
              f"     Wa0={v3(r, 'Wa0')} Wa1={v3(r, 'Wa1')} Va0={v3(r, 'Va0')} Va1={v3(r, 'Va1')}")
        C.check("REG", f"E11 {n} separated after phase 2", float(r["dgeo"]) < 0, f"(dgeo {float(r['dgeo']):.3e})")
        C.check("REG", f"E11 {n} linear momentum conserved", nrm(pa - pb) <= 1e-4 * psb, f"(rel {nrm(pa - pb) / psb:.2e})")
        C.check("REG", f"E11 {n} L* = sum(x x mv + s_i I_i w) conserved", dL <= 1e-3, f"(rel {dL:.2e})")
        C.check("REG", f"E11 {n} E* = sum(mv^2/2 + s_i I_i w^2/2) not increasing", Ka <= Kb * (1 + 1e-5),
                f"(E*a/E*b {Ka / Kb:.6f})")
        C.check("REG", f"E11 {n} spins non-trivial after impact", nrm(v3(r, "Wa0")) > 0.3,
                f"(|Wa0| {nrm(v3(r, 'Wa0')):.3e} rad/s)")

    def same_final(a, b):
        ra, rb = rows[a], rows[b]
        Va = np.concatenate([v3(ra, "Va0"), v3(ra, "Va1")])
        Vb = np.concatenate([v3(rb, "Va0"), v3(rb, "Va1")])
        Wa = np.concatenate([v3(ra, "Wa0"), v3(ra, "Wa1")])
        Wb = np.concatenate([v3(rb, "Wa0"), v3(rb, "Wa1")])
        Pa = np.concatenate([v3(ra, "Pa0"), v3(ra, "Pa1")])
        Pb = np.concatenate([v3(rb, "Pa0"), v3(rb, "Pa1")])
        dv, dw, dp = nrm(Va - Vb) / nrm(Vb), nrm(Wa - Wb) / nrm(Wb), nrm(Pa - Pb)
        return dv <= 1e-3 and dw <= 1e-3 and dp <= 1e-7, f"(dV {dv:.2e}, dW {dw:.2e}, dP {dp:.2e} m)"

    natives = [k for k in obl if float(rows[k]["l0"]) == 1 and float(rows[k]["l1"]) == 1
               and (float(rows[k]["I0fac"]) != 1 or float(rows[k]["I1fac"]) != 1)]
    keyf = lambda r: tuple(r[k] for k in ("R0", "R1", "mu", "crr", "vt1", "vin"))
    for n in [k for k in obl if k not in natives]:
        G = C.geo(n)
        match = [k for k in natives if keyf(rows[k]) == keyf(rows[n]) and float(rows[k]["I0fac"]) == G["s0"]
                 and float(rows[k]["I1fac"]) == G["s1"]]
        if match:
            ok, det = same_final(n, match[0])
            C.check("REG", f"E11 {n} final state == {match[0]} (native, I_i -> s_i I_i, s = {G['s0']:g}|{G['s1']:g})",
                    ok, det)
        else:
            C.check("INFO", f"E11 {n}: no native row with I-factors {G['s0']:g}|{G['s1']:g}", True)
    for a, b in (("C_obl_x21", "C_obl_n21"), ("C_obl_x21s", "C_obl_x21")):
        if a in rows and b in rows:
            ok, det = same_final(a, b)
            C.check("NEW", f"E11 {a} final state == {b}", ok, det)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--model", choices=["old", "new"], required=True)
    ap.add_argument("--roll-mode", choices=MODES, default=None,
                    help="expected rolling mode; required to match the detected variant if given")
    ap.add_argument("--lpair", type=int, choices=range(6), default=None,
                    help="expected SUP_LPAIR_MODE (261208); required to match the detected variant if given")
    args = ap.parse_args()
    C = Ctx(args.csv, args.model)
    rows = C.rows
    has = lambda *ns: all(n in rows for n in ns)

    print(f"== model={args.model}  file={args.csv}  ({len(rows)} rows) ==")
    var = detect_variant(args.csv)
    mode = None
    if args.model == "new":
        if var is None:
            mode = args.roll_mode or "A"
            C.lpair = args.lpair
            C.check("INFO", f"no {args.csv}.model.cu next to the CSV: rolling mode assumed {mode}, "
                            f"l_p rule {LPAIR_NAMES[C.lpair]}", True)
        else:
            print(f"== effective model sha12={var['sha12']} canon={var['canon']} version={var['version']} "
                  f"SUP_ROLL_MODE -> {var['roll']}  SUP_LPAIR_MODE -> {var['lpair']}")
            C.check("REG", "effective model is listed (KNOWN_MODELS by sha12 / KNOWN_CANON by canonical sha12)",
                    var["version"] is not None, f"(sha12 {var['sha12']}, canon {var['canon']})")
            C.check("REG", "SUP_ROLL_MODE parsed and consistent with the table", var["roll"] in MODES,
                    f"(parsed {var['roll']})")
            ok_lp = var["lpair"] in (0, 1, 2, 3, 4, 5) if (var["version"] or 0) >= 261208 else var["lpair"] is None
            C.check("REG", "SUP_LPAIR_MODE parsed (present iff version >= 261208)", ok_lp, f"(parsed {var['lpair']})")
            mode = var["roll"]
            C.lpair = var["lpair"] if var["lpair"] != "?" else None
            if args.roll_mode:
                C.check("REG", "--roll-mode agrees with the detected variant", args.roll_mode == mode,
                        f"(--roll-mode {args.roll_mode}, detected {mode})")
            if args.lpair is not None:
                C.check("REG", "--lpair agrees with the detected variant", args.lpair == C.lpair,
                        f"(--lpair {args.lpair}, detected {C.lpair})")
    print(f"== rolling mode used for expectations: {mode};  l_p rule: {LPAIR_NAMES[C.lpair]}")
    for n, r in rows.items():
        F0, T0, T1 = v3(r, "F0"), v3(r, "T0"), v3(r, "T1")
        print(f"{n:18s} nm={r['ncnt']} A={r['aOwner']:>2s} id0={r['id0']:>2s} "
              f"F0=({F0[0]:+.5e},{F0[1]:+.4e},{F0[2]:+.1e}) T0=({T0[0]:+.3e},{T0[1]:+.3e},{T0[2]:+.4e}) "
              f"T1=({T1[0]:+.3e},{T1[1]:+.3e},{T1[2]:+.4e})")
    # free-collision rows (kind 3) are still 1 um apart when contacts are sampled
    C.check("REG", "every prescribed case reports exactly one contact",
            all(int(r["ncnt"]) == 1 for r in rows.values() if kind(r) != 3),
            str([n for n, r in rows.items() if kind(r) != 3 and int(r["ncnt"]) != 1]))
    C.check("REG", "action = reaction (F0 + F1 = 0)",
            all(np.linalg.norm(v3(r, "F0") + v3(r, "F1")) <= 1e-6 * np.linalg.norm(v3(r, "F0")) + 1e-12
                for r in rows.values()))

    print("\n== N: normal force vs laws (S units; native rows have l=1) ==")
    for n in [k for k in rows if k.startswith(("N_", "S2_", "S4_"))]:
        G = C.geo(n)
        F = C.gpu_fn(n)
        l, Rs, d, g = G["l"], G["Rs"], G["d"], G["g"]
        lg = l * g
        Fh, Fsj = hertz(Rs, d), sjkrf(Rs, d, lg)
        Fj = jkr_root(Rs, d, lg)[0]
        dcap = min(d, 0.1 * G["R0"], 0.1 * G["R1"])
        Fc = l * l * cuda_like(Rs / l, dcap / l, g)[0]
        print(f"  {n:18s} d/R={d/min(G['R0'],G['R1']):.5f} GPU={F:+.5e} Hertz={Fh:+.5e} SJKR-F={Fsj:+.5e} "
              f"JKR={Fj:+.5e} oldCUDA-sim={Fc:+.5e} Fpo={C.fpo_S(G):.4e}")
        C.cmp("REG", f"{n} GPU == {args.model}-model law", F, C.fn_model(G), scale=C.fpo_S(G))
        if g > 0:
            C.cmp("NEW", f"{n} GPU == SJKR-F", F, Fsj, scale=C.fpo_S(G))

    print("\n== E1/E2: SUP(l, g) == native(l*g) at the same S geometry ==")
    for a, b in [("S2_hertz", "N_hertz"), ("S2_g0.075", "N_g0.15"), ("S4_g0.0375", "N_g0.15"),
                 ("S2_g0.075_d0.0042", "N_g0.15_d0.0042")]:
        if has(a, b):
            C.cmp("REG" if args.model == "new" or "hertz" in a else "INFO", f"E {a} == {b}",
                  C.gpu_fn(a), C.gpu_fn(b), scale=C.fpo_S(C.geo(b)))

    print("\n== E3: tangential ==")
    if has("T_l1", "T_l2"):
        a, b = rows["T_l1"], rows["T_l2"]
        # tangential force = F0 minus its projection on the actual normal (p1 has drifted ~5e-8 m in +y,
        # tilting n by ~5e-5 rad, so raw F0y carries Fn*n_y ~ 5e-7 N of normal force)
        C.cmp("REG", "E3 Ft(l=2) == Ft(l=1)", C.gpu_ft("T_l2"), C.gpu_ft("T_l1"))
        C.cmp("REG", "E3 Tz0(l=2)*2 == Tz0(l=1)", v3(b, "T0")[2] * 2, v3(a, "T0")[2])
        C.cmp("REG", "E3 Tz1(l=2)*2 == Tz1(l=1)", v3(b, "T1")[2] * 2, v3(a, "T1")[2])
        # infer the number of accumulated history steps from T_l1 (gamma=0: kt identical in both models)
        G = C.geo("T_l1")
        a_c = math.sqrt(G["Rs"] * G["d"])
        m = RHO * 4 / 3 * math.pi * G["R0"] ** 3
        kt = 8 * GS * a_c
        gt = C56 * (-BETA) * math.sqrt(m / 2 * kt)
        Ft1 = C.gpu_ft("T_l1")
        Nh = (Ft1 - gt * G["vt"]) / (kt * DT * G["vt"])
        print(f"  T_l1: Ft={Ft1:+.6e} kt={kt:.4e} gt={gt:.4e} -> inferred history steps N={Nh:.3f}")
        C.check("INFO", "E3 T_l1 history steps integral-ish", abs(Nh - round(Nh)) < 0.05, f"N={Nh:.4f}")
        if has("T_g0.15"):
            Ft = C.gpu_ft("T_g0.15")
            Gg = C.geo("T_g0.15")
            a_old = cuda_like(Gg["Rs"], min(Gg["d"], 0.1 * Gg["R0"]), Gg["g"])[1]
            kt_o = 8 * GS * a_old
            Ft_old = (kt_o / kt) * (Ft1 - gt * G["vt"]) + C56 * (-BETA) * math.sqrt(m / 2 * kt_o) * Gg["vt"]
            print(f"  T_g0.15: GPU Ft={Ft:+.6e}  new-pred(=T_l1)={Ft1:+.6e}  old-pred(kt on a_jkr)={Ft_old:+.6e}")
            C.cmp("NEW", "D5 T_g0.15 Ft == T_l1 Ft (kt on sqrt(R*d), gamma-independent)", Ft, Ft1)
            C.cmp("OLD", "D5 T_g0.15 Ft == old prediction (kt on a_jkr)", Ft, Ft_old)
    if has("T_slip_g0.15", "T_g0.15"):
        G = C.geo("T_slip_g0.15")
        Fn = C.gpu_fn("T_slip_g0.15")
        Ft = C.gpu_ft("T_slip_g0.15")
        cap = G["mu"] * abs(Fn + 2 * C.fpo_S(G))
        stick = abs(C.gpu_ft("T_g0.15"))  # same geometry, mu=0.5 (never slides)
        print(f"  T_slip_g0.15: GPU Fn={Fn:+.6e} Ft={Ft:+.6e} cap mu|Fn+2Fpo|={cap:.6e} stick-Ft={stick:.6e} "
              f"stick/cap={stick / cap:.2f}")
        if stick > 1.05 * cap:
            C.cmp("REG", "D4 T_slip Ft == mu|Fn+2Fpo| (sliding; no normal damping)", Ft, cap)
        else:
            C.cmp("REG", "D4 T_slip not sliding under this model -> Ft == stick Ft", Ft, stick)

    print("\n== E4: rolling resistance (mu=0, p0 spins about its local +z) ==")
    for n in ("R_l1", "R_l2", "R_g0.15", "R_rot"):
        if n not in rows:
            continue
        G = C.geo(n)
        r = G["row"]
        l = G["l"]
        Fn = C.gpu_fn(n)
        W0 = v3(r, "W0")
        WL = v3(r, "WL0") if "WL0x" in r else W0
        T0, T1, TA = v3(r, "T0"), v3(r, "T1"), v3(r, "TA")
        FN_new = abs(Fn + 2 * C.fpo_S(G))
        exp_new = -G["crr"] * G["Rs"] / l * FN_new * W0 / np.linalg.norm(W0)  # mode A; = B = C here (w _|_ n)
        if mode is not None:
            exp_new = roll_pred(mode, G["crr"], G["Rs"], l, FN_new, W0, C.nvec(n))[0]
        # old: pseudo force sup_tof = -Crr |F_S|/l * w_hat(local, used as global); torque = arm x sup_tof
        arm = v3(r, "CP") - (v3(r, "P0") + np.array([0, float(r["CPy"]) - float(r["P0y"]) - 0, 0]) * 0)
        arm = np.array([float(r["CPx"]) - float(r["P0x"]), 0.0, float(r["CPz"]) - float(r["P0z"])])
        sup_tof = -G["crr"] * abs(Fn) / l * WL / np.linalg.norm(WL)
        exp_old = np.cross(arm, sup_tof)
        exp = exp_new if args.model == "new" else exp_old
        err = np.linalg.norm(T0 - exp) / np.linalg.norm(exp)
        print(f"  {n}: W0(global)={W0} WL0(local)={WL}\n     T0={T0}\n     new-pred={exp_new}\n     old-pred={exp_old}")
        C.check("REG", f"E4 {n} T0 == {args.model}-model prediction", err < 2e-2, f"(rel {err:.2e})")
        errn = np.linalg.norm(T0 - exp_new) / np.linalg.norm(exp_new)
        C.check("NEW", f"E4 {n} T0 == -mu_r r* |Fn+2Fpo| w_hat_global / l", errn < 2e-2, f"(rel {errn:.2e})")
        if args.model == "new":
            C.check("NEW", f"E4 {n} T1 == -T0 (equal & opposite couple)",
                    np.linalg.norm(T1 + T0) < 2e-2 * np.linalg.norm(T0), f"T1={T1}")

    if args.model == "new":
        e6_to_e9(C, mode)
        e10_e11(C, mode)

    print(f"\n== E5: mixed l with adhesion (coarse R=1mm l=2, fine R=0.5mm l=1), A/B order swapped; "
          f"declared l_p rule {LPAIR_NAMES[C.lpair]} ==")
    if has("X_coarseFirst", "X_fineFirst"):
        rules = (0, 1, 2, 3, 4, 5)
        matching = set(rules)
        for n in ("X_coarseFirst", "X_fineFirst"):
            G = C.geo(n)
            r = G["row"]
            F = C.gpu_fn(n)
            preds = {}
            for k in rules:
                Gk = dict(G, l=pair_l(k, float(r["l0"]), float(r["l1"]), a_is_body0(r)))
                preds[k] = C.fn_model(Gk)
                if abs(F - preds[k]) > 2e-3 * max(abs(F), abs(preds[k]), C.fpo_S(Gk)):
                    matching.discard(k)
            print(f"  {n}: A={r['aOwner']} id0={r['id0']} l_p(declared)={G['l']:.6g} GPU Fn={F:+.6e} Ft={C.gpu_ft(n):+.5e}\n"
                  + "".join(f"     rule {LPAIR_NAMES[k]:7s} l_p={pair_l(k, float(r['l0']), float(r['l1']), a_is_body0(r)):.4f}"
                            f" Fn={preds[k]:+.6e} rel {abs(F - preds[k]) / abs(F):.2e}\n" for k in rules), end="")
            C.cmp("REG", f"E5 {n} GPU == model with l_p = {LPAIR_NAMES[C.lpair]} ({G['l']:.4g})", F, C.fn_model(G),
                  scale=C.fpo_S(G))
        declared = 0 if C.lpair is None else C.lpair
        C.check("REG", "E5 the GPU matches exactly the declared l_p rule (6 rules discriminated)",
                matching == {declared}, f"(matching {[LPAIR_NAMES[k] for k in sorted(matching)]})")
        a, b = rows["X_coarseFirst"], rows["X_fineFirst"]
        # symmetric rules only: rule 0 / <= 261207 uses the A-side l (2 vs 1 here), so Fn differs by design
        C.cmp("NEW" if C.lpair not in (None, 0) else "INFO", "E5 Fn invariant to A/B order (symmetric l_p rule)",
              -v3(a, "F0")[0], -v3(b, "F0")[0], tol=1e-4)
        if C.lpair not in (None, 0):
            for q in ("T0", "T1"):
                va, vb = v3(a, q), v3(b, q)
                rel = nrm(va - vb) / max(nrm(va), 1e-30)
                C.check("NEW", f"E5 {q} invariant to A/B order", rel <= 1e-4, f"(rel {rel:.2e})")
        C.cmp("REG", "E5 Ft invariant to A/B order (tangential law independent of l)", C.gpu_ft("X_coarseFirst"),
              C.gpu_ft("X_fineFirst"), tol=1e-4)

    print("\n== summary ==")
    for tag in ("REG", "NEW", "OLD", "INFO"):
        items = [(lab, ok) for t, lab, ok in C.out if t == tag]
        if items:
            print(f"  [{tag}] {sum(ok for _, ok in items)}/{len(items)} PASS")
            for lab, ok in items:
                if not ok:
                    print(f"      FAIL {lab}")


if __name__ == "__main__":
    main()
