"""Offline expectations + differential checks for SUPtest_SingleContact CSV (v3, 2026-12-07).

Usage: python sup_singlecontact_check.py file.csv --model old|new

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
Every check is tagged:  [REG] must hold for both models (harness/regression),
                        [NEW] physics target of VERSION_261205 / 261207 (expected FAIL on older code),
                        [OLD] reproduces a known old-code defect (expected PASS on old only),
                        [INFO] printed only (l_pair rule is pending).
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
    # current text (comment on switching to C added), physics identical to 5eca188b
    "2d95170a17e4": (261207, "B"),  # = repository file (SUP_ROLL_MODE = 1)
    "be0d2933a61b": (261207, "A"),
    "b0cbf9fb5156": (261207, "C"),
}
MODES = ("A", "B", "C")
OMEGA_REG = 1e-3  # mode C regularisation threshold, rad/s in the O system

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


def detect_variant(csv_path):
    """(sha12, mode parsed from text, KNOWN_MODELS entry or None) of <csv>.model.cu; Nones if absent."""
    mpath = csv_path + ".model.cu"
    if not os.path.exists(mpath):
        return None, None, None
    text = open(mpath, "rb").read()
    sha12 = hashlib.sha256(text).hexdigest()[:12]
    m = re.findall(rb"constexpr int SUP_ROLL_MODE = (\d);", text)
    parsed = MODES[int(m[0])] if len(m) == 1 and int(m[0]) < 3 else ("A" if not m else "?")
    return sha12, parsed, KNOWN_MODELS.get(sha12)


class Ctx:
    def __init__(self, path, model):
        self.rows = {r["name"]: r for r in csv.DictReader(open(path))}
        self.model = model
        self.out = []

    # ---------- per-row geometry (S system) ----------
    def geo(self, n):
        r = self.rows[n]
        R0, R1 = float(r["R0"]), float(r["R1"])
        if kind(r) in (1, 2):  # sphere (always A) against plane / mesh: R* = R0, overlap from the harness
            return dict(R0=R0, R1=float("inf"), Rs=R0, d=float(r["dgeo"]), g=float(r["gamma"]), l=float(r["l0"]),
                        mu=float(r["mu"]), crr=float(r["crr"]), vt=float(r["vt1"]), row=r)
        dist = np.linalg.norm(v3(r, "P1") - v3(r, "P0"))
        d = R0 + R1 - dist
        l = float(r["l0"]) if int(r["aOwner"]) == int(r["id0"]) else float(r["l1"])  # code uses A-side l
        return dict(R0=R0, R1=R1, Rs=R0 * R1 / (R0 + R1), d=d, g=float(r["gamma"]), l=l,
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

    print("\n== E8: free head-on collision (gamma = mu = Crr = 0): restitution invariant to l ==")
    cors = {}
    for n in [k for k in rows if kind(rows[k]) == 3]:
        r = rows[n]
        V0b, V1b, V0a, V1a = (float(r[k]) for k in ("V0b", "V1b", "V0a", "V1a"))
        vin = float(r["vin"])
        e = -(V1a - V0a) / (V1b - V0b)
        cors[n] = e
        print(f"  {n}: l={r['l0']} v_before=({V0b:+.6f},{V1b:+.6f}) v_after=({V0a:+.6f},{V1a:+.6f}) "
              f"e={e:.5f} gap_after={-float(r['dgeo']):.3e} m")
        C.check("REG", f"E8 {n} approach speed before impact == vin", abs((V0b - V1b) - vin) <= 1e-3 * vin)
        C.check("REG", f"E8 {n} separated after phase 2", float(r["dgeo"]) < 0, f"(dgeo {float(r['dgeo']):.3e})")
        C.check("REG", f"E8 {n} momentum conserved", abs((V0a + V1a) - (V0b + V1b)) <= 1e-4 * vin)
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--model", choices=["old", "new"], required=True)
    ap.add_argument("--roll-mode", choices=MODES, default=None,
                    help="expected rolling mode; required to match the detected variant if given")
    args = ap.parse_args()
    C = Ctx(args.csv, args.model)
    rows = C.rows
    has = lambda *ns: all(n in rows for n in ns)

    print(f"== model={args.model}  file={args.csv}  ({len(rows)} rows) ==")
    sha12, parsed, entry = detect_variant(args.csv)
    mode = None
    if args.model == "new":
        if sha12 is None:
            mode = args.roll_mode or "A"
            C.check("INFO", f"no {args.csv}.model.cu next to the CSV: rolling mode assumed {mode}", True)
        else:
            print(f"== effective model sha12={sha12}  parsed SUP_ROLL_MODE -> {parsed}  KNOWN_MODELS -> {entry}")
            C.check("REG", "effective model sha12 is listed in KNOWN_MODELS", entry is not None, f"(sha12 {sha12})")
            mode = entry[1] if entry else parsed
            C.check("REG", "parsed SUP_ROLL_MODE agrees with KNOWN_MODELS", entry is None or entry[1] == parsed,
                    f"(parsed {parsed}, table {entry})")
            if args.roll_mode:
                C.check("REG", "--roll-mode agrees with the detected variant", args.roll_mode == mode,
                        f"(--roll-mode {args.roll_mode}, detected {mode})")
    print(f"== rolling mode used for expectations: {mode}")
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

    print("\n== E5 [INFO]: mixed l (coarse R=1mm l=2, fine R=0.5mm l=1), A/B order swapped ==")
    if has("X_coarseFirst", "X_fineFirst"):
        for n in ("X_coarseFirst", "X_fineFirst"):
            G = C.geo(n)
            print(f"  {n}: A={G['row']['aOwner']} id0={G['row']['id0']} l(A-side)={G['l']} GPU Fn={C.gpu_fn(n):+.5e} "
                  f"model(A-side l)={C.fn_model(G):+.5e} Ft={v3(G['row'],'F0')[1]:+.4e} Tz0={v3(G['row'],'T0')[2]:+.4e}")
            C.cmp("REG", f"E5 {n} GPU == model with A-side l", C.gpu_fn(n), C.fn_model(G), scale=C.fpo_S(G))
        a, b = rows["X_coarseFirst"], rows["X_fineFirst"]
        C.cmp("INFO", "E5 Fn invariant to A/B order (l_pair pending)", -v3(a, "F0")[0], -v3(b, "F0")[0])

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
