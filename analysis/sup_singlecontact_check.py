"""Offline expectations + differential checks for SUPtest_SingleContact CSV (v2, 2026-12-05).

Usage: python sup_singlecontact_check.py file.csv --model old|new

  old = ForceModelSUP.cu @ b353412b (sha12 5c8d1ecc74bf): f32 Cardano JKR, overlap capped at 0.1R,
        rolling as pseudo-force parallel to local omega_rel, |F| incl. damping in friction cap.
  new = VERSION_261205: SJKR-F (Coetzee eq.48), no cap, Sn/kt on sqrt(R*d), cap mu|Fn+2Fpo|,
        rolling = direct torque -mu_r r* |Fn+2Fpo| w_hat (global omega), M_S = l^2 M_O.

All laws are evaluated in the original (O) system and mapped to S by F_S = l^2 F_O, which for the
normal law equals the native law with gamma -> l*gamma at the S geometry.
Geometry (overlap, lever arms) is taken from the reported positions, not from the nominal dfrac.
Every check is tagged:  [REG] must hold for both models (harness/regression),
                        [NEW] physics target of VERSION_261205 (expected FAIL on old),
                        [OLD] reproduces a known old-code defect (expected PASS on old only),
                        [INFO] printed only (l_pair rule is pending).
"""
import argparse
import csv
import math

import numpy as np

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


class Ctx:
    def __init__(self, path, model):
        self.rows = {r["name"]: r for r in csv.DictReader(open(path))}
        self.model = model
        self.out = []

    # ---------- per-row geometry (S system) ----------
    def geo(self, n):
        r = self.rows[n]
        R0, R1 = float(r["R0"]), float(r["R1"])
        dist = np.linalg.norm(v3(r, "P1") - v3(r, "P0"))
        d = R0 + R1 - dist
        l = float(r["l0"]) if int(r["aOwner"]) == int(r["id0"]) else float(r["l1"])  # code uses A-side l
        return dict(R0=R0, R1=R1, Rs=R0 * R1 / (R0 + R1), d=d, g=float(r["gamma"]), l=l,
                    mu=float(r["mu"]), crr=float(r["crr"]), vt=float(r["vt1"]), row=r)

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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--model", choices=["old", "new"], required=True)
    args = ap.parse_args()
    C = Ctx(args.csv, args.model)
    rows = C.rows
    has = lambda *ns: all(n in rows for n in ns)

    print(f"== model={args.model}  file={args.csv}  ({len(rows)} rows) ==")
    for n, r in rows.items():
        F0, T0, T1 = v3(r, "F0"), v3(r, "T0"), v3(r, "T1")
        print(f"{n:18s} nm={r['ncnt']} A={r['aOwner']:>2s} id0={r['id0']:>2s} "
              f"F0=({F0[0]:+.5e},{F0[1]:+.4e},{F0[2]:+.1e}) T0=({T0[0]:+.3e},{T0[1]:+.3e},{T0[2]:+.4e}) "
              f"T1=({T1[0]:+.3e},{T1[1]:+.3e},{T1[2]:+.4e})")
    C.check("REG", "every pair reports exactly one contact",
            all(int(r["ncnt"]) == 1 for r in rows.values()),
            str([n for n, r in rows.items() if int(r["ncnt"]) != 1]))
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
        exp_new = -G["crr"] * G["Rs"] / l * FN_new * W0 / np.linalg.norm(W0)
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
