//  SUP single-contact discriminating test (Agonisia fork, sup3).
//
//  Many independent contacts in ONE solver (one JIT compile), zero gravity. Every body of kinds 0-2 is
//  in its own fully prescribed family (contact forces never move anything). After a short run (phase 1),
//  one CSV row per case reports the contact force and the per-owner resultant contact wrench.
//  Expectations are computed offline (analysis/sup_singlecontact_check.py).
//
//  kind 0 (pair):  p0 at the slot origin, prescribed angular velocity (wx0, 0, wz0);
//                  p1 on +x of p0, may slide along +y (vt1).
//                  swap=1 adds p1 before p0 so the solver's A/B (owner id) order is reversed while the physical
//                  configuration is identical. rotx=1 gives p0 an initial 90-degree rotation about global +x, so
//                  its local frame differs from the global frame (local-vs-global angular velocity bugs).
//  kind 1 (plane): p0 against an analytical plane (normal along z), p0 slides +y (vt1), spins (wx0, 0, wz0).
//  kind 2 (mesh):  p0 against a fixed 2-triangle plate (plane x = R - delta) whose owner origin sits 3 mm off
//                  the contact point, so the mesh owner torque is non-trivial. p0 slides +y, spins (wx0,0,wz0).
//  kind 3 (CoR):   two FREE spheres in head-on approach (relative speed vin, initial gap 2 um), mu = Crr = 0.
//                  Velocities are read after phase 2 (n_cor additional steps) -> coefficient of restitution.
//
//                  (261208) with vt1 != 0, p1 also moves along +y (oblique impact), and free collisions
//                  report full before/after states (positions, velocities, angular velocities, m, I).
//
//  (261208) Cases 0..33 keep their slots (column x = 0) and produce the same physics values as 261207.
//  Later cases go to a second column at x = -6 mm. p1 of kind 0 may spin about +z (wz1). I0fac / I1fac
//  scale the moment of inertia (native comparison runs for the SUP <-> "native with I_i -> l_i I_i" equivalence).
//
//  CSV: all y coordinates (P0y, P1y, CPy, Pa0y, Pa1y) are relative to the case's slot origin, and all x
//  coordinates are relative to the case's column x offset (before 261207 CPy was absolute). P1 of kinds 1/2
//  is the wall owner position. Columns up to dt are unchanged from 261207; 261208 appends columns after dt.
//
//  Usage: SUPtest_SingleContact [out.csv] [nsteps=50] [force_model_file=ForceModelSUP.cu] [roll_mode=A|B|C|-]
//                               [lpair=0..5]
//  The model file is resolved as given (absolute/relative path) first, then in kernel/DEMUserScripts.
//  roll_mode (optional; "-" = keep) rewrites the literal "constexpr int SUP_ROLL_MODE = N;" of the model text
//  before JIT (A=0, B=1, C=2). lpair (optional) rewrites "constexpr int SUP_LPAIR_MODE = N;" (261208 model).
//  The effective model text is written next to the CSV as <out.csv>.model.cu, so the checker can identify
//  the exact build by its sha256.

#include <DEM/API.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using namespace deme;

struct Case {
    const char* name;
    float R0, R1;   // radii in the simulated (S) system
    float l0, l1;   // scale_factor_l of p0 / p1 (or wall) material
    float gamma;    // Cohesion (surface energy) of the pair
    float dfrac;    // overlap / min(R0, R1)
    float mu, crr;  // pair friction / rolling coefficients
    float vt1;      // prescribed +y velocity of p1 (kind 0) or of p0 (kinds 1, 2)
    float wz0;      // prescribed +z angular velocity of p0
    int swap;
    int rotx;       // 1: p0 starts rotated 90 deg about global +x
    int kind = 0;   // 0 pair, 1 sphere-plane, 2 sphere-mesh, 3 free head-on collision
    float wx0 = 0;  // prescribed +x angular velocity of p0
    float vin = 0;  // kind 3: initial approach speed
    float wz1 = 0;  // (261208) prescribed +z angular velocity of p1 (kind 0)
    float I0fac = 1, I1fac = 1;  // (261208) moment of inertia = Ifac * 2/5 m r^2
};

// Single-sphere clump template; Ifac == 1 uses the default 2/5 m r^2 (bitwise as before)
static std::shared_ptr<DEMClumpTemplate> sphere_type(DEMSolver& sim,
                                                     float m,
                                                     float r,
                                                     float Ifac,
                                                     const std::shared_ptr<DEMMaterial>& mat) {
    if (Ifac == 1.f)
        return sim.LoadSphereType(m, r, mat);
    return sim.LoadSphereType(m, (float)(Ifac * (2.0 / 5.0 * m * r * r)), r, mat);
}

static float sphere_moi(float m, float r, float Ifac) {
    return Ifac == 1.f ? (float)(2.0 / 5.0 * m * r * r) : (float)(Ifac * (2.0 / 5.0 * m * r * r));
}

static std::string read_text(const std::filesystem::path& p) {
    std::ifstream f(p, std::ios::binary);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

int main(int argc, char** argv) {
    const float R = 0.5e-3f;
    const float S45 = 7.0710678f;  // 10 / sqrt(2)
    // name, R0, R1, l0, l1, gamma, dfrac, mu, crr, vt1, wz0, swap, rotx, kind, wx0, vin, wz1, I0fac, I1fac
    std::vector<Case> cases = {
        // --- normal force, native (l=1): Hertz / JKR / truncation
        {"N_hertz", R, R, 1, 1, 0.f, 0.05f, 0, 0, 0, 0, 0},
        {"N_g1e-6", R, R, 1, 1, 1e-6f, 0.05f, 0, 0, 0, 0, 0},
        {"N_g0.15", R, R, 1, 1, 0.15f, 0.05f, 0, 0, 0, 0, 0},
        {"N_d0.10", R, R, 1, 1, 0.f, 0.10f, 0, 0, 0, 0, 0},
        {"N_d0.15", R, R, 1, 1, 0.f, 0.15f, 0, 0, 0, 0, 0},
        // --- l scan: SUP(l, gamma) must equal native(l*gamma) at the same S geometry
        {"S2_hertz", R, R, 2, 2, 0.f, 0.05f, 0, 0, 0, 0, 0},
        {"S2_g0.075", R, R, 2, 2, 0.075f, 0.05f, 0, 0, 0, 0, 0},
        {"S4_g0.0375", R, R, 4, 4, 0.0375f, 0.05f, 0, 0, 0, 0, 0},
        // --- tangential: force l-invariant, torque = native / l
        {"T_l1", R, R, 1, 1, 0.f, 0.05f, 0.5f, 0, 0.01f, 0, 0},
        {"T_l2", R, R, 2, 2, 0.f, 0.05f, 0.5f, 0, 0.01f, 0, 0},
        // --- rolling resistance (mu=0): expected M = -Crr r* Fn w_hat / l
        {"R_l1", R, R, 1, 1, 0.f, 0.05f, 0, 0.03f, 0, 10.f, 0},
        {"R_l2", R, R, 2, 2, 0.f, 0.05f, 0, 0.03f, 0, 10.f, 0},
        // --- mixed l (coarse p0: R=1mm l=2, fine p1: R=0.5mm l=1), A/B order swapped
        {"X_coarseFirst", 2 * R, R, 2, 1, 0.15f, 0.05f, 0.5f, 0, 0.01f, 0, 0},
        {"X_fineFirst", 2 * R, R, 2, 1, 0.15f, 0.05f, 0.5f, 0, 0.01f, 0, 1},
        // --- (added 261205) SJKR-F low-overlap branch: delta_po ~ 0.0042R (F=-F_po), delta_0 ~ 0.0106R (F=0)
        {"N_g0.15_d0.002", R, R, 1, 1, 0.15f, 0.002f, 0, 0, 0, 0, 0},
        {"N_g0.15_d0.0042", R, R, 1, 1, 0.15f, 0.0042f, 0, 0, 0, 0, 0},
        {"N_g0.15_d0.0106", R, R, 1, 1, 0.15f, 0.0106f, 0, 0, 0, 0, 0},
        {"S2_g0.075_d0.0042", R, R, 2, 2, 0.075f, 0.0042f, 0, 0, 0, 0, 0},
        // --- tangential with adhesion: stick (kt must not depend on gamma) and slip (limit mu|Fn+2Fpo|)
        {"T_g0.15", R, R, 1, 1, 0.15f, 0.05f, 0.5f, 0, 0.01f, 0, 0},
        {"T_slip_g0.15", R, R, 1, 1, 0.15f, 0.05f, 0.005f, 0, 0.01f, 0, 0},  // slides under SJKR-F only
        // --- rolling with adhesion (F_N = |Fn+2Fpo|) and with p0 pre-rotated (omega frame)
        {"R_g0.15", R, R, 1, 1, 0.15f, 0.05f, 0, 0.03f, 0, 10.f, 0},
        {"R_rot", R, R, 1, 1, 0.f, 0.05f, 0, 0.03f, 0, 10.f, 0, 1},
        // --- (added 261207) rolling with omega not perpendicular to n = +x: discriminates A / B / C
        {"R_tor", R, R, 1, 1, 0.f, 0.05f, 0, 0.03f, 0, 0.f, 0, 0, 0, 10.f},       // pure torsion, theta = 0
        {"R_45", R, R, 1, 1, 0.f, 0.05f, 0, 0.03f, 0, S45, 0, 0, 0, S45},         // theta = 45 deg
        {"R_45_l2", R, R, 2, 2, 0.f, 0.05f, 0, 0.03f, 0, S45, 0, 0, 0, S45},      // theta = 45 deg, l = 2
        {"R_45_swap", R, R, 1, 1, 0.f, 0.05f, 0, 0.03f, 0, S45, 1, 0, 0, S45},    // A/B order reversed
        {"R_tiny", R, R, 1, 1, 0.f, 0.05f, 0, 0.03f, 0, 5e-4f, 0, 0, 0, 10.f},    // |w_roll| < 1e-3 (C regul.)
        // --- (added 261207) sphere-plane (n = z) / sphere-mesh (n = x), l = 1 and 2 (wall material l = 1).
        //     omega = (1, 0, 1) * 10/sqrt2: theta = 45 deg to n in both, so the torsion part is non-zero.
        {"P_l1", R, R, 1, 1, 0.15f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 1, S45},
        {"P_l2", R, R, 2, 1, 0.15f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 1, S45},
        {"M_l1", R, R, 1, 1, 0.15f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 2, S45},
        {"M_l2", R, R, 2, 1, 0.15f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 2, S45},
        // --- (added 261207) free head-on collision, gamma = mu = Crr = 0: CoR must be l-invariant
        {"C_l1", R, R, 1, 1, 0.f, 0.f, 0, 0, 0, 0, 0, 0, 3, 0.f, 0.2f},
        {"C_l2", R, R, 2, 2, 0.f, 0.f, 0, 0, 0, 0, 0, 0, 3, 0.f, 0.2f},
        {"C_l4", R, R, 4, 4, 0.f, 0.f, 0, 0, 0, 0, 0, 0, 3, 0.f, 0.2f},
        // ===== (added 261208, second column) cross-level contacts l0 != l1 =====
        // --- dry contact (gamma = 0) with sliding, friction and rolling: the force must equal the native (1|1)
        //     force, and l_i * T_i must equal the native torque on body i. p0 (2R) spins about (1,0,1)/sqrt2
        //     (45 deg to n, so rolling modes A/B/C differ), p1 (R) slides +y and spins about -z.
        {"XD_ref", 2 * R, R, 1, 1, 0.f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 0, S45, 0, -5.f},
        {"XD_c", 2 * R, R, 2, 1, 0.f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 0, S45, 0, -5.f},
        {"XD_f", 2 * R, R, 2, 1, 0.f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 1, 0, 0, S45, 0, -5.f},
        {"XD_42", 2 * R, R, 4, 2, 0.f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 0, S45, 0, -5.f},
        {"XD_12", 2 * R, R, 1, 2, 0.f, 0.05f, 0.5f, 0.03f, 0.01f, S45, 0, 0, 0, S45, 0, -5.f},
        // --- co-rotation (omega_0 = omega_1): omega_rel = 0 must give no rolling couple when l0 != l1
        {"XR_corot", 2 * R, R, 2, 1, 0.f, 0.05f, 0, 0.03f, 0, 10.f, 0, 0, 0, 0.f, 0, 10.f},
        // --- free head-on collision with unequal sizes and l: restitution must equal C_l1
        {"C_x21", 2 * R, R, 2, 1, 0.f, 0.f, 0, 0, 0, 0, 0, 0, 3, 0.f, 0.2f},
        // --- free oblique collision (mu, Crr > 0, p1 moves +y): SUP(l0|l1) must give the same final state as
        //     native (1|1) with I_i -> l_i I_i; L* = sum(x x m v + l_i I_i w) conserved.
        {"C_obl_l2", 2 * R, R, 2, 2, 0.f, 0.f, 0.3f, 0.03f, 0.1f, 0, 0, 0, 3, 0.f, 0.2f},
        {"C_obl_n22", 2 * R, R, 1, 1, 0.f, 0.f, 0.3f, 0.03f, 0.1f, 0, 0, 0, 3, 0.f, 0.2f, 0.f, 2.f, 2.f},
        {"C_obl_x21", 2 * R, R, 2, 1, 0.f, 0.f, 0.3f, 0.03f, 0.1f, 0, 0, 0, 3, 0.f, 0.2f},
        {"C_obl_x21s", 2 * R, R, 2, 1, 0.f, 0.f, 0.3f, 0.03f, 0.1f, 0, 1, 0, 3, 0.f, 0.2f},
        {"C_obl_n21", 2 * R, R, 1, 1, 0.f, 0.f, 0.3f, 0.03f, 0.1f, 0, 0, 0, 3, 0.f, 0.2f, 0.f, 2.f, 1.f},
    };
    if (const char* ks = std::getenv("SUPTEST_KINDS")) {  // debugging aid: "01" keeps kinds 0 and 1 only
        const std::string keep(ks);
        cases.erase(std::remove_if(cases.begin(), cases.end(),
                                   [&](const Case& c) { return keep.find(char('0' + c.kind)) == std::string::npos; }),
                    cases.end());
    }

    const double dt = 1e-7;
    const int nsteps = (argc > 2) ? std::atoi(argv[2]) : 50;
    // phase 2 (collision rows only): approach 100 steps + contact ~ l * 1000 steps (t_c,S = l * t_c,O)
    const int n_cor = 12000;
    const float E = 1e7f, nu = 0.3f, CoR = 0.5f, rho = 1000.f;
    const float PI_F = 3.14159265358979f;
    const float pitch = 4e-3f;  // slot spacing along y
    const float y_first = -0.03f;
    const float cor_gap = 2e-6f;
    const float plane_z = 8e-3f;   // plane rows: sphere centre at z = +-plane_z
    const float mesh_zc = 3e-3f;   // mesh owner origin offset (+z) from the contact point
    const std::string out_path = (argc > 1) ? argv[1] : "";

    DEMSolver sim(1);
    sim.SetVerbosity("ERROR");
    sim.InstructBoxDomainDimension({-0.01f, 0.01f}, {-0.04f, 0.12f}, {-0.012f, 0.012f});
    sim.SetGravitationalAcceleration(make_float3(0, 0, 0));
    sim.SetInitTimeStep(dt);
    sim.SetCDUpdateFreq(1);
    sim.SetContactOutputContent({"OWNER", "FORCE", "POINT", "TORQUE", "NORMAL", "CNT_WILDCARD"});

    // ---- force model text (optionally with SUP_ROLL_MODE rewritten)
    const std::string model_file = (argc > 3) ? argv[3] : "ForceModelSUP.cu";
    std::filesystem::path mpath(model_file);
    if (!std::filesystem::exists(mpath))
        mpath = USER_SCRIPT_PATH / model_file;
    if (!std::filesystem::exists(mpath)) {
        std::fprintf(stderr, "force model %s not found\n", model_file.c_str());
        return 1;
    }
    std::string model_text = read_text(mpath);
    std::string roll_mode = (argc > 4) ? argv[4] : "";
    if (roll_mode == "-")
        roll_mode.clear();
    if (!roll_mode.empty()) {
        const std::string key = "constexpr int SUP_ROLL_MODE = ";
        const size_t p = model_text.find(key);
        if (p == std::string::npos || model_text.find(key, p + 1) != std::string::npos) {
            std::fprintf(stderr, "roll_mode given but '%s' not found exactly once in %s\n", key.c_str(),
                         mpath.c_str());
            return 1;
        }
        const char d = roll_mode == "A" ? '0' : roll_mode == "B" ? '1' : roll_mode == "C" ? '2' : 'x';
        if (d == 'x') {
            std::fprintf(stderr, "roll_mode must be A, B or C\n");
            return 1;
        }
        model_text[p + key.size()] = d;
    }
    const std::string lpair = (argc > 5) ? argv[5] : "";
    if (!lpair.empty()) {
        const std::string key = "constexpr int SUP_LPAIR_MODE = ";
        const size_t p = model_text.find(key);
        if (p == std::string::npos || model_text.find(key, p + 1) != std::string::npos) {
            std::fprintf(stderr, "lpair given but '%s' not found exactly once in %s\n", key.c_str(), mpath.c_str());
            return 1;
        }
        if (lpair.size() != 1 || lpair[0] < '0' || lpair[0] > '5') {
            std::fprintf(stderr, "lpair must be a single digit 0..5\n");
            return 1;
        }
        model_text[p + key.size()] = lpair[0];
    }
    if (!out_path.empty()) {
        std::ofstream mf(out_path + ".model.cu", std::ios::binary);
        mf << model_text;
    }
    std::fprintf(stderr, "[SUPtest] force model: %s  roll_mode override: %s  lpair override: %s\n", mpath.c_str(),
                 roll_mode.empty() ? "(none)" : roll_mode.c_str(), lpair.empty() ? "(none)" : lpair.c_str());
    auto model = sim.DefineContactForceModel(model_text);
    model->SetMustHaveMatProp({"E", "nu", "CoR", "mu", "Crr", "Cohesion", "scale_factor_l"});
    model->SetMustPairwiseMatProp({"CoR", "mu", "Crr", "Cohesion"});
    model->SetPerContactWildcards({"delta_time", "delta_tan_x", "delta_tan_y", "delta_tan_z"});

    // ---- plate mesh (mesh frame: plane x = 0, owner origin mesh_zc above the contact point).
    // The diagonal of the 2-triangle plate does not pass through the contact point. Sphere-triangle contact is
    // one-sided (checkTriSphereOverlap: depth = R - h, h measured along the RHR face normal), so the winding makes
    // the face normal point to -x, towards the sphere.
    const std::filesystem::path obj_path = std::filesystem::temp_directory_path() / "suptest_plate_261207.obj";
    {
        const float ya = -1.0e-3f, yb = 2.0e-3f, za = -1.5e-3f - mesh_zc, zb = 1.5e-3f - mesh_zc;
        std::ofstream o(obj_path);
        o << "v 0 " << ya << " " << za << "\nv 0 " << yb << " " << za << "\nv 0 " << yb << " " << zb
          << "\nv 0 " << ya << " " << zb << "\nf 1 3 2\nf 1 4 3\n";
    }

    auto mass = [&](float r) { return rho * 4.f / 3.f * PI_F * r * r * r; };
    // (261208) slot layout: SLOTS_PER_COL cases per column along y; column c sits at x = -6 mm * c.
    // The first 34 cases keep their 261207 positions (x = 0, y = y_first + pitch * i).
    const size_t SLOTS_PER_COL = 34;
    auto slot_y = [&](size_t i) { return y_first + pitch * (i % SLOTS_PER_COL); };
    auto slot_x = [&](size_t i) { return (i / SLOTS_PER_COL) ? -6e-3f * (float)(i / SLOTS_PER_COL) : 0.f; };

    std::vector<std::shared_ptr<DEMClumpTemplate>> types;
    std::vector<float3> pos, vel;
    std::vector<unsigned int> fam;
    std::vector<float4> ori;
    const size_t NC = cases.size();
    std::vector<size_t> idx0(NC), idx1(NC);
    std::vector<std::shared_ptr<DEMTracker>> wall_trk(NC);
    std::vector<float> wall_x(NC, 0.f), wall_z(NC, 0.f);
    int n_plane = 0;

    // Materials are shared between cases with identical (mu, Crr, Cohesion, l). The JIT emits every pairwise
    // property as a __constant__ float[n_mat * n_mat] (APIPrivate.cpp ~L2181); with 4 pairwise properties,
    // 2 private materials per case overflow the 64 KB constant bank at 32 cases (CUDA_ERROR_INVALID_PTX).
    // Sharing is safe: slots are 4 mm apart and pair values only depend on the shared key.
    std::map<std::tuple<float, float, float, float>, std::shared_ptr<DEMMaterial>> mat_cache;
    auto material = [&](float mu_, float crr_, float g_, float l_) {
        const auto key = std::make_tuple(mu_, crr_, g_, l_);
        auto it = mat_cache.find(key);
        if (it != mat_cache.end())
            return it->second;
        auto m = sim.LoadMaterial({{"E", E},
                                   {"nu", nu},
                                   {"CoR", CoR},
                                   {"mu", mu_},
                                   {"Crr", crr_},
                                   {"Cohesion", g_},
                                   {"scale_factor_l", l_}});
        mat_cache.emplace(key, m);
        return m;
    };

    for (size_t i = 0; i < NC; i++) {
        const Case& c = cases[i];
        auto m0 = material(c.mu, c.crr, c.gamma, c.l0);
        auto m1 = material(c.mu, c.crr, c.gamma, c.l1);
        sim.SetMaterialPropertyPair("CoR", m0, m1, CoR);
        sim.SetMaterialPropertyPair("mu", m0, m1, c.mu);
        sim.SetMaterialPropertyPair("Crr", m0, m1, c.crr);
        sim.SetMaterialPropertyPair("Cohesion", m0, m1, c.gamma);
        auto t0 = sphere_type(sim, mass(c.R0), c.R0, c.I0fac, m0);
        auto t1 = sphere_type(sim, mass(c.R1), c.R1, c.I1fac, m1);

        const float y = slot_y(i);
        const float xoff = slot_x(i);
        const float delta = c.dfrac * std::min(c.R0, c.R1);
        const unsigned int f0 = 10 + 2 * i, f1 = 11 + 2 * i;
        const std::string wx = std::to_string(c.wx0), wz = std::to_string(c.wz0), vt = std::to_string(c.vt1);
        const std::string wz1 = (c.wz1 == 0.f) ? std::string("0") : std::to_string(c.wz1);
        float3 p0 = make_float3(xoff, y, 0), p1 = make_float3(xoff + (c.R0 + c.R1 - delta), y, 0);
        float3 v0 = make_float3(0, 0, 0), v1 = v0;

        if (c.kind == 0) {
            sim.SetFamilyPrescribedLinVel(f0, "0", "0", "0");
            sim.SetFamilyPrescribedAngVel(f0, wx, "0", wz);
            sim.SetFamilyPrescribedLinVel(f1, "0", vt, "0");
            sim.SetFamilyPrescribedAngVel(f1, "0", "0", wz1);
        } else if (c.kind == 1 || c.kind == 2) {
            sim.SetFamilyPrescribedLinVel(f0, "0", vt, "0");
            sim.SetFamilyPrescribedAngVel(f0, wx, "0", wz);
            sim.SetFamilyFixed(f1);
            if (c.kind == 1) {
                // alternate below / above so that each sphere sees exactly one (infinite) plane
                const float s = (n_plane++ % 2 == 0) ? -1.f : 1.f;
                p0 = make_float3(xoff, y, s * plane_z);
                wall_z[i] = s * (plane_z + c.R0 - delta);
                auto pl = sim.AddBCPlane(make_float3(xoff, y, wall_z[i]), make_float3(0, 0, -s), m1);
                pl->SetFamily(f1);
                wall_trk[i] = sim.Track(pl);
            } else {
                wall_x[i] = xoff + (c.R0 - delta);
                auto mesh = sim.AddWavefrontMeshObject(obj_path.string(), m1, false, false);
                mesh->SetFamily(f1);
                mesh->SetMass(1.f);
                mesh->SetMOI(make_float3(1e-3f, 1e-3f, 1e-3f));
                mesh->SetInitPos(make_float3(wall_x[i], y, mesh_zc));
                wall_trk[i] = sim.Track(mesh);
            }
        } else {  // kind 3: free spheres, no prescription
            p0 = make_float3(xoff + (-c.R0 - 0.5f * cor_gap), y, 0);
            p1 = make_float3(xoff + (c.R1 + 0.5f * cor_gap), y, 0);
            v0 = make_float3(0.5f * c.vin, 0, 0);
            v1 = make_float3(-0.5f * c.vin, c.vt1, 0);  // (261208) vt1 != 0: oblique impact
        }

        // DEME oriQ is (x, y, z, w); identity = (0, 0, 0, 1)
        const float s45 = std::sqrt(0.5f);
        const float4 q0 = c.rotx ? make_float4(s45, 0, 0, s45) : make_float4(0, 0, 0, 1);
        const float4 q1 = make_float4(0, 0, 0, 1);
        auto push = [&](std::shared_ptr<DEMClumpTemplate> t, float3 p, float3 v, unsigned int f, float4 q) {
            types.push_back(t);
            pos.push_back(p);
            vel.push_back(v);
            fam.push_back(f);
            ori.push_back(q);
            return types.size() - 1;
        };
        if (c.kind == 1 || c.kind == 2) {
            idx0[i] = push(t0, p0, v0, f0, q0);
            idx1[i] = (size_t)-1;
        } else if (c.swap) {
            idx1[i] = push(t1, p1, v1, f1, q1);
            idx0[i] = push(t0, p0, v0, f0, q0);
        } else {
            idx0[i] = push(t0, p0, v0, f0, q0);
            idx1[i] = push(t1, p1, v1, f1, q1);
        }
    }

    DEMClumpBatch batch(types.size());
    batch.SetOriQ(ori);
    batch.SetTypes(types);
    batch.SetPos(pos);
    batch.SetVel(vel);
    batch.SetFamilies(fam);
    auto added = sim.AddClumps(batch);
    auto trk = sim.Track(added);

    sim.Initialize();

    // ================= phase 1 =================
    sim.DoDynamicsThenSync(nsteps * dt);

    const size_t nOwn = types.size();
    std::vector<bodyID_t> ids(nOwn);
    for (size_t k = 0; k < nOwn; k++)
        ids[k] = trk->GetOwnerID(k);
    const bodyID_t first = *std::min_element(ids.begin(), ids.end());
    const bodyID_t last = *std::max_element(ids.begin(), ids.end());
    std::vector<float3> wf, wt;
    sim.GetOwnerContactWrench(wf, wt, first, last - first + 1);

    auto info = sim.GetContactDetailedInfo();
    const size_t ncnt = info->Size();
    auto& cA = info->GetAOwner();
    auto& cB = info->GetBOwner();
    auto& cFA = info->GetForceA();
    auto& cTA = info->GetTorqueA();
    auto& cTB = info->GetTorqueB();
    auto& cP = info->GetPoint();
    auto& cN = info->GetNormal();
    auto& cDT = info->Get<float>("delta_time");

    struct Row {
        long aOwner = -1, bOwner = -1;
        int nmatch = 0;
        bodyID_t id0 = 0, id1 = 0;
        float3 FA{}, TA{}, TB{}, CP{}, NN{}, F0{}, T0{}, F1{}, T1{}, P0{}, P1{}, W0{}, WL0{};
        float4 Q0{};
        float dtime = 0, dgeo = 0;
        float V0b = 0, V1b = 0, V0a = 0, V1a = 0;
        // (261208) p1 angular velocity after phase 1; full kind-3 states after phase 1 (b) and phase 2 (a)
        float3 W1{}, Vb0{}, Vb1{}, Pa0{}, Pa1{}, Va0{}, Va1{}, Wa0{}, Wa1{};
    };
    std::vector<Row> rows(NC);
    for (size_t i = 0; i < NC; i++) {
        const Case& c = cases[i];
        Row& r = rows[i];
        r.id0 = ids[idx0[i]];
        std::vector<float3> wf1, wt1;
        if (c.kind == 1 || c.kind == 2) {
            r.id1 = wall_trk[i]->GetOwnerID();
            sim.GetOwnerContactWrench(wf1, wt1, r.id1, 1);
            r.F1 = wf1[0];
            r.T1 = wt1[0];
            r.P1 = wall_trk[i]->Pos();
        } else {
            r.id1 = ids[idx1[i]];
            r.F1 = wf[r.id1 - first];
            r.T1 = wt[r.id1 - first];
            r.P1 = trk->Pos(idx1[i]);
        }
        for (size_t k = 0; k < ncnt; k++) {
            if ((cA[k] == r.id0 && cB[k] == r.id1) || (cA[k] == r.id1 && cB[k] == r.id0)) {
                r.nmatch++;
                r.aOwner = (long)cA[k];
                r.bOwner = (long)cB[k];
                r.FA = cFA[k];
                r.TA = cTA[k];
                r.TB = cTB[k];
                r.CP = cP[k];
                r.NN = cN[k];
                r.dtime = cDT[k];
            }
        }
        r.F0 = wf[r.id0 - first];
        r.T0 = wt[r.id0 - first];
        r.P0 = trk->Pos(idx0[i]);
        r.W0 = trk->AngVelGlobal(idx0[i]);
        r.WL0 = trk->AngVelLocal(idx0[i]);
        r.Q0 = trk->OriQ(idx0[i]);
        if (c.kind == 0 || c.kind == 3) {
            const float3 d = r.P1 - r.P0;
            r.dgeo = c.R0 + c.R1 - std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
        } else if (c.kind == 1) {
            r.dgeo = c.R0 - std::fabs(r.P0.z - wall_z[i]);
        } else {
            r.dgeo = c.R0 - (wall_x[i] - r.P0.x);
        }
        if (c.kind == 0 || c.kind == 3)
            r.W1 = trk->AngVelGlobal(idx1[i]);
        if (c.kind == 3) {
            r.V0b = trk->Vel(idx0[i]).x;
            r.V1b = trk->Vel(idx1[i]).x;
            r.Vb0 = trk->Vel(idx0[i]);
            r.Vb1 = trk->Vel(idx1[i]);
        }
    }

    // ================= phase 2 (collision rows) =================
    sim.DoDynamicsThenSync(n_cor * dt);
    for (size_t i = 0; i < NC; i++) {
        if (cases[i].kind != 3)
            continue;
        Row& r = rows[i];
        r.V0a = trk->Vel(idx0[i]).x;
        r.V1a = trk->Vel(idx1[i]).x;
        const float3 d = trk->Pos(idx1[i]) - trk->Pos(idx0[i]);
        r.dgeo = cases[i].R0 + cases[i].R1 - std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
        r.Pa0 = trk->Pos(idx0[i]);
        r.Pa1 = trk->Pos(idx1[i]);
        r.Va0 = trk->Vel(idx0[i]);
        r.Va1 = trk->Vel(idx1[i]);
        r.Wa0 = trk->AngVelGlobal(idx0[i]);
        r.Wa1 = trk->AngVelGlobal(idx1[i]);
    }

    FILE* out = stdout;
    if (!out_path.empty()) {
        out = std::fopen(out_path.c_str(), "w");
        if (!out) {
            std::fprintf(stderr, "cannot open %s\n", out_path.c_str());
            return 1;
        }
    }
    std::fprintf(out,
                 "name,R0,R1,l0,l1,gamma,dfrac,mu,crr,vt1,wz0,steps,swap,ncnt,aOwner,bOwner,id0,id1,"
                 "FAx,FAy,FAz,TAx,TAy,TAz,TBx,TBy,TBz,CPx,CPy,CPz,"
                 "F0x,F0y,F0z,T0x,T0y,T0z,F1x,F1y,F1z,T1x,T1y,T1z,"
                 "P0x,P0y,P0z,P1x,P1y,P1z,W0x,W0y,W0z,rotx,WL0x,WL0y,WL0z,Q0x,Q0y,Q0z,Q0w,"
                 "kind,wx0,vin,dgeo,Nx,Ny,Nz,dtime,V0b,V1b,V0a,V1a,n_cor,dt,"
                 "wz1,I0fac,I1fac,xslot,m0,m1,I0,I1,W1x,W1y,W1z,Vb0x,Vb0y,Vb0z,Vb1x,Vb1y,Vb1z,"
                 "Pa0x,Pa0y,Pa0z,Pa1x,Pa1y,Pa1z,Va0x,Va0y,Va0z,Va1x,Va1y,Va1z,Wa0x,Wa0y,Wa0z,Wa1x,Wa1y,Wa1z\n");
    for (size_t i = 0; i < NC; i++) {
        const Case& c = cases[i];
        const Row& r = rows[i];
        const float yslot = slot_y(i);
        const float xslot = slot_x(i);
        std::fprintf(out,
                     "%s,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%d,%d,%d,%ld,%ld,%u,%u,"
                     "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%d,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%d,%g,%g,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%d,%g,",
                     c.name, c.R0, c.R1, c.l0, c.l1, c.gamma, c.dfrac, c.mu, c.crr, c.vt1, c.wz0, nsteps, c.swap,
                     r.nmatch, r.aOwner, r.bOwner, (unsigned)r.id0, (unsigned)r.id1,  //
                     r.FA.x, r.FA.y, r.FA.z, r.TA.x, r.TA.y, r.TA.z, r.TB.x, r.TB.y, r.TB.z, r.CP.x - xslot,
                     r.CP.y - yslot, r.CP.z,  //
                     r.F0.x, r.F0.y, r.F0.z, r.T0.x, r.T0.y, r.T0.z, r.F1.x, r.F1.y, r.F1.z, r.T1.x, r.T1.y, r.T1.z,  //
                     r.P0.x - xslot, r.P0.y - yslot, r.P0.z, r.P1.x - xslot, r.P1.y - yslot, r.P1.z,  //
                     r.W0.x, r.W0.y, r.W0.z,  //
                     c.rotx, r.WL0.x, r.WL0.y, r.WL0.z, r.Q0.x, r.Q0.y, r.Q0.z, r.Q0.w,  //
                     c.kind, c.wx0, c.vin, r.dgeo, r.NN.x, r.NN.y, r.NN.z, r.dtime, r.V0b, r.V1b, r.V0a, r.V1a,
                     n_cor, dt);
        const float m0 = mass(c.R0), m1 = mass(c.R1);
        std::fprintf(out,
                     "%g,%g,%g,%g,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e\n",
                     c.wz1, c.I0fac, c.I1fac, xslot, m0, m1, sphere_moi(m0, c.R0, c.I0fac),
                     sphere_moi(m1, c.R1, c.I1fac), r.W1.x, r.W1.y, r.W1.z, r.Vb0.x, r.Vb0.y, r.Vb0.z, r.Vb1.x,
                     r.Vb1.y, r.Vb1.z,  //
                     r.Pa0.x - xslot, r.Pa0.y - yslot, r.Pa0.z, r.Pa1.x - xslot, r.Pa1.y - yslot, r.Pa1.z,  //
                     r.Va0.x, r.Va0.y, r.Va0.z, r.Va1.x, r.Va1.y, r.Va1.z,  //
                     r.Wa0.x, r.Wa0.y, r.Wa0.z, r.Wa1.x, r.Wa1.y, r.Wa1.z);
    }
    std::fprintf(stderr, "[SUPtest] %zu cases, %zu contacts reported, %d + %d steps of %g s\n", NC, ncnt, nsteps,
                 n_cor, dt);
    if (out != stdout)
        std::fclose(out);
    return 0;
}
