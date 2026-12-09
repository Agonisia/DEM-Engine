//  SPDX-License-Identifier: BSD-3-Clause
//
// =============================================================================
// SUPval_XLevel: cross-level (two-ℓ) multi-particle validation cases (VERSION_261208, remote plan R2).
//
//   --case m1  Conservation. Sparse cluster imploding homologously (v = -v0 x/Rc + noise, random spins);
//              no gravity, no walls; the two levels are mixed at random (--frac-b by count). There are no
//              contacts at the start; after the collapse the particles fly apart. Reads P, L*, E*_kin.
//   --case m2  Settled column. Square box (5 frictional planes); bottom layer ℓ=levels[0], top layer
//              ℓ=levels[1], heights --h-d0; poured from a loose lattice under gravity, settles to rest.
//   --case m3  Annular bottom-driven shear. Static inner/outer cylinders, a ring of glued spheres
//              (ℓ=--l-glue) on the floor turning at --omega after --t-settle; layers as in m2; free top.
//
// Conventions: ℓ_i = r_i / r0 (r0 = radius of an ℓ=1 sphere, --r0); material scale_factor_l = ℓ_i; each
// sphere is loaded as an S-system sphere (m = ρ·4/3·π·r³, I = 2/5·m·r²). Lengths named *_d0 are in units of
// d0 = 2·r0. With SUP, the conserved angular momentum is L* = Σ(x×m v + ℓ_i I_i ω) and the dissipated energy is
// E* = Σ(½ m v² + ½ ℓ_i I_i ω²) + U (see ForceModelSUP.cu, VERSION_261208). The plain L and E are also written.
//
// Outputs (in --out, default ./SUPval_XLevel_<case>):
//   run_meta.json          parameters, model sha, counts, wall owner IDs, summary (see SUPdemoCli.hpp)
//   owners.csv             owner,role,level,family,r,m,I        role: bed | glue | wall:<name>
//   globals.csv            one row per frame (conserved quantities, kinetic energies, contacts, wall loads)
//   particles_<frame>.csv  every --dump-every frames: owner,level,family,x,y,z,vx,vy,vz,wx,wy,wz (bed only)
//   contacts_<frame>.csv   same frames: type,A,B,px,py,pz,fAx..fBz,tAx..tBz,nx,ny,nz (|F_A| > 0 only)
// Analysis: analysis/sup_xlevel_analyze.py
// =============================================================================

#include <core/ApiVersion.h>
#include <core/utils/ThreadManager.h>
#include <DEM/API.h>
#include <DEM/utils/HostSideHelpers.hpp>
#include <DEM/utils/Samplers.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "SUPdemoCli.hpp"

using namespace deme;
namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;

constexpr unsigned int FAM_A = 1;     // bed, levels[0]
constexpr unsigned int FAM_B = 2;     // bed, levels[1]
constexpr unsigned int FAM_GLUE = 3;  // m3 driven floor
constexpr unsigned int FAM_WALL = 4;  // all analytical walls (fixed)

struct Pop {
    std::string role;  // bed | glue
    float l = 1.f;
    unsigned int fam = 0;
    double r = 0, m = 0, I = 0;
    std::vector<float3> x, v, w;  // initial state
    std::shared_ptr<DEMTracker> trk;
    std::vector<bodyID_t> owners;
};

struct Wall {
    std::string name;
    std::shared_ptr<DEMExternObj> obj;
    std::shared_ptr<DEMTracker> trk;
    bodyID_t owner = 0;
};

struct D3 {
    double x = 0, y = 0, z = 0;
    D3() = default;
    D3(double a, double b, double c) : x(a), y(b), z(c) {}
    explicit D3(const float3& f) : x(f.x), y(f.y), z(f.z) {}
    D3 operator+(const D3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    D3 operator-(const D3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    D3 operator*(double s) const { return {x * s, y * s, z * s}; }
    D3& operator+=(const D3& o) {
        x += o.x;
        y += o.y;
        z += o.z;
        return *this;
    }
    double dot(const D3& o) const { return x * o.x + y * o.y + z * o.z; }
    double norm() const { return std::sqrt(dot(*this)); }
};
inline D3 cross(const D3& a, const D3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

std::string flit(double v) {  // CUDA float literal
    char b[64];
    std::snprintf(b, sizeof b, "%.8ef", v);
    return b;
}

std::string frame_name(const char* stem, int f) {
    char b[64];
    std::snprintf(b, sizeof b, "%s_%05d.csv", stem, f);
    return b;
}

}  // namespace

int main(int argc, char** argv) {
    supcli::Cli cli(argc, argv, "SUPval_XLevel",
                    {"case",     "out",       "seed",      "model",    "roll",     "lpair",   "levels",  "r0",
                     "rho",      "E",         "nu",        "cor",      "mu",       "crr",     "cohesion", "mu-wall",
                     "dt",       "frame",     "t-end",     "dump-every", "cnt-every", "n",    "frac-b",  "phi0",
                     "v0",       "vrand",     "w0",        "width-d0", "h-d0",     "phi-est", "ri-d0",   "ro-d0",
                     "omega",    "t-settle",  "t-ramp",    "l-glue",   "verbosity"});
    supcli::RunMeta meta(cli);

    // ------------------------------------------------------------------ parameters
    const std::string kase = cli.s("case", "m1");
    if (kase != "m1" && kase != "m2" && kase != "m3")
        supcli::die("--case must be m1, m2 or m3");
    const bool M1 = kase == "m1", M2 = kase == "m2", M3 = kase == "m3";

    const std::vector<float> levels = cli.fv("levels", {1.f, 2.f});
    if (levels.size() != 2 || levels[0] <= 0.f || levels[1] <= 0.f)
        supcli::die("--levels expects two positive values, e.g. --levels 1,2");
    const float la = levels[0], lb = levels[1];

    const double r0 = cli.d("r0", 0.5e-3);
    const double d0 = 2.0 * r0;
    const double rho = cli.d("rho", 2500.0);
    const float E = cli.f("E", 1e7f), nu = cli.f("nu", 0.3f), cor = cli.f("cor", 0.5f), mu = cli.f("mu", 0.5f),
                crr = cli.f("crr", 0.03f), coh = cli.f("cohesion", 0.f);
    const float mu_wall = cli.f("mu-wall", mu);

    const double dt = cli.d("dt", 2e-6);
    const double frame = cli.d("frame", M1 ? 2e-3 : 1e-2);
    const double t_end = cli.d("t-end", M1 ? 0.2 : (M2 ? 1.0 : 2.5));
    const int nframes = (int)std::lround(t_end / frame);
    const int dump_every = std::max(1, cli.i("dump-every", 10));
    const int cnt_every = cli.i("cnt-every", M1 ? 1 : dump_every);  // <= 0: only on dump frames
    const unsigned int seed = (unsigned int)cli.i("seed", 1);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    auto ball = [&]() {  // uniform in the unit ball
        for (;;) {
            D3 p(U(rng), U(rng), U(rng));
            if (p.dot(p) <= 1.0)
                return p;
        }
    };

    auto radius_of = [&](float l) { return (double)l * r0; };
    auto mass_of = [&](float l) {
        const double r = radius_of(l);
        return rho * 4.0 / 3.0 * kPi * r * r * r;
    };
    auto vol_of = [&](float l) {
        const double r = radius_of(l);
        return 4.0 / 3.0 * kPi * r * r * r;
    };

    // ------------------------------------------------------------------ output directory
    const fs::path out_dir = cli.s("out", (fs::current_path() / ("SUPval_XLevel_" + kase)).string());
    supcli::prepare_out_dir(out_dir, true, false);  // new program: never wipe a directory we did not write
    meta.set_out_dir(out_dir);

    // ------------------------------------------------------------------ solver
    DEMSolver sim(1);
    sim.SetVerbosity(cli.s("verbosity", "INFO"));
    sim.SetOutputFormat(OUTPUT_FORMAT::CSV);
    sim.SetContactOutputContent({"OWNER", "FORCE", "POINT", "TORQUE", "NORMAL"});
    sim.SetErrorOutVelocity(50.0);
    sim.SetErrorOutAvgContacts(100);

    // materials: one per level (they differ only in scale_factor_l) + one wall material
    std::vector<float> lv = {la};
    if (lb != la)
        lv.push_back(lb);
    const float l_glue = M3 ? cli.f("l-glue", la) : la;
    if (M3 && std::find(lv.begin(), lv.end(), l_glue) == lv.end())
        lv.push_back(l_glue);
    auto make_mat = [&](float l, float mu_) {
        return sim.LoadMaterial({{"E", E},
                                 {"nu", nu},
                                 {"CoR", cor},
                                 {"mu", mu_},
                                 {"Crr", crr},
                                 {"Cohesion", coh},
                                 {"scale_factor_l", l}});
    };
    std::map<float, std::shared_ptr<DEMMaterial>> mat;
    for (float l : lv)
        mat[l] = make_mat(l, mu);
    auto mat_wall = make_mat(1.f, mu_wall);  // wall side uses the sphere's ℓ (ForceModelSUP.cu); this value is unused
    auto set_pair = [&](const std::shared_ptr<DEMMaterial>& a, const std::shared_ptr<DEMMaterial>& b, float mu_) {
        sim.SetMaterialPropertyPair("CoR", a, b, cor);
        sim.SetMaterialPropertyPair("mu", a, b, mu_);
        sim.SetMaterialPropertyPair("Crr", a, b, crr);
        sim.SetMaterialPropertyPair("Cohesion", a, b, coh);
    };
    for (size_t i = 0; i < lv.size(); i++) {
        for (size_t j = i + 1; j < lv.size(); j++)
            set_pair(mat[lv[i]], mat[lv[j]], mu);
        set_pair(mat[lv[i]], mat_wall, mu_wall);
    }

    supcli::ModelInfo model_info;
    auto model = supcli::load_sup_model(sim, cli, model_info);
    model->SetMustHaveMatProp({"E", "nu", "CoR", "mu", "Crr", "Cohesion", "scale_factor_l"});
    model->SetMustPairwiseMatProp({"CoR", "mu", "Crr", "Cohesion"});
    model->SetPerContactWildcards({"delta_time", "delta_tan_x", "delta_tan_y", "delta_tan_z"});
    meta.set_model(model_info);

    auto new_pop = [&](const std::string& role, float l, unsigned int fam) {
        Pop p;
        p.role = role;
        p.l = l;
        p.fam = fam;
        p.r = radius_of(l);
        p.m = mass_of(l);
        p.I = 0.4 * p.m * p.r * p.r;
        return p;
    };

    std::vector<Pop> pops;
    std::vector<Wall> walls;
    const double r_max = radius_of(std::max(std::max(la, lb), l_glue));
    double box_lo[3], box_hi[3];

    // Loose cubic lattice inside a square [-Xh, Xh]^2 starting above z0; keeps cells accepted by `inside`;
    // fills complete layers, the last one at random. Returns the top of the highest sphere.
    auto fill_layers = [&](Pop& p, int n, double Xh, double z0, auto inside) {
        const double r = p.r, gap = 0.05, s = 2.0 * r * (1.0 + gap), jit = 0.02 * r, margin = 1.05 * r;
        const int nx = (int)std::floor((2.0 * Xh - 2.0 * margin) / s) + 1;
        const double off = -Xh + 0.5 * (2.0 * Xh - (nx - 1) * s);
        std::vector<std::pair<double, double>> cells;
        for (int i = 0; i < nx; i++)
            for (int j = 0; j < nx; j++) {
                const double x = off + i * s, y = off + j * s;
                if (inside(x, y, r))
                    cells.emplace_back(x, y);
            }
        if (cells.empty())
            supcli::die("fill_layers: no lattice cell fits (domain too small for ℓ=" + std::to_string(p.l) + ")");
        double z_top = z0;
        int left = n, k = 0;
        while (left > 0) {
            const double z = z0 + r * (1.0 + gap) + k * s;
            std::vector<std::pair<double, double>> use = cells;
            if ((size_t)left < use.size()) {
                std::shuffle(use.begin(), use.end(), rng);
                use.resize(left);
            }
            for (const auto& c : use)
                p.x.push_back(make_float3((float)(c.first + jit * U(rng)), (float)(c.second + jit * U(rng)),
                                          (float)(z + jit * U(rng))));
            left -= (int)use.size();
            z_top = z + r;
            k++;
        }
        p.v.assign(p.x.size(), make_float3(0, 0, 0));
        p.w.assign(p.x.size(), make_float3(0, 0, 0));
        return z_top;
    };

    // ------------------------------------------------------------------ geometry per case
    double Rc = 0, W = 0, Ri = 0, Ro = 0, omega = 0, t_settle = 0, t_ramp = 0;
    if (M1) {
        const int n_tot = cli.i("n", 2000);
        const double frac_b = cli.d("frac-b", 0.5);
        const double phi0 = cli.d("phi0", 0.1);
        const double v0 = cli.d("v0", 0.5);
        const double vrand = cli.d("vrand", 0.2);
        const double w0 = cli.d("w0", v0 / r0);
        int nB = (lb == la) ? 0 : (int)std::lround(n_tot * frac_b);
        int nA = n_tot - nB;
        if (nA < 0 || nB < 0 || n_tot <= 0)
            supcli::die("--n/--frac-b give a negative count");
        pops.push_back(new_pop("bed", la, FAM_A));
        pops.back().x.reserve(nA);
        if (nB > 0)
            pops.push_back(new_pop("bed", lb, FAM_B));
        const double V_solid = nA * vol_of(la) + nB * vol_of(lb);
        Rc = std::cbrt(3.0 * V_solid / (4.0 * kPi * phi0));
        // random sequential placement, larger spheres first, minimum gap 0.1 r0
        std::vector<int> order(pops.size());
        for (size_t i = 0; i < pops.size(); i++)
            order[i] = (int)i;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return pops[a].r > pops[b].r; });
        std::vector<D3> placed;
        std::vector<double> placed_r;
        for (int pi : order) {
            Pop& p = pops[pi];
            const int want = (pi == 0) ? nA : nB;
            for (int k = 0; k < want; k++) {
                bool ok = false;
                for (int attempt = 0; attempt < 200000 && !ok; attempt++) {
                    const D3 c = ball() * (Rc - p.r);
                    ok = true;
                    for (size_t q = 0; q < placed.size() && ok; q++) {
                        const double dmin = p.r + placed_r[q] + 0.1 * r0;
                        const D3 dd = c - placed[q];
                        ok = dd.dot(dd) > dmin * dmin;
                    }
                    if (ok) {
                        placed.push_back(c);
                        placed_r.push_back(p.r);
                        const D3 v = c * (-v0 / Rc) + ball() * vrand;
                        const D3 w = ball() * (w0 / p.l);
                        p.x.push_back(make_float3((float)c.x, (float)c.y, (float)c.z));
                        p.v.push_back(make_float3((float)v.x, (float)v.y, (float)v.z));
                        p.w.push_back(make_float3((float)w.x, (float)w.y, (float)w.z));
                    }
                }
                if (!ok)
                    supcli::die("m1: could not place sphere " + std::to_string(k) + " (lower --phi0)");
            }
        }
        const double half = Rc + 2.0 * (v0 + vrand) * t_end + 10.0 * r_max;  // spheres must stay inside the voxel world
        for (int a = 0; a < 3; a++) {
            box_lo[a] = -half;
            box_hi[a] = half;
        }
        sim.SetGravitationalAcceleration(make_float3(0, 0, 0));
        meta.put_num("cluster_radius", Rc);
        meta.put_num("n_a", nA);
        meta.put_num("n_b", nB);
    } else {
        const std::vector<float> h = cli.fv("h-d0", M2 ? std::vector<float>{20.f, 40.f} : std::vector<float>{8.f, 16.f});
        if (h.size() != 2 || h[0] < 0.f || h[1] < 0.f)
            supcli::die("--h-d0 expects two non-negative heights (bottom,top) in units of d0");
        const double phi_est = cli.d("phi-est", 0.6);
        double area = 0, Xh = 0, z0 = 0;
        std::function<bool(double, double, double)> inside;
        if (M2) {
            W = cli.d("width-d0", 32.0) * d0;
            Xh = 0.5 * W;
            area = W * W;
            inside = [](double, double, double) { return true; };
        } else {
            Ri = cli.d("ri-d0", 24.0) * d0;
            Ro = cli.d("ro-d0", 40.0) * d0;
            if (!(Ro > Ri && Ri > 0))
                supcli::die("m3 needs 0 < --ri-d0 < --ro-d0");
            Xh = Ro;
            area = kPi * (Ro * Ro - Ri * Ri);
            inside = [Ri, Ro](double x, double y, double r) {
                const double q = std::hypot(x, y);
                return q - r >= Ri + 0.05 * r && q + r <= Ro - 0.05 * r;
            };
            omega = cli.d("omega", 3.0);
            t_settle = cli.d("t-settle", 0.5);
            t_ramp = std::max(1e-4, cli.d("t-ramp", 0.1));
            // glued floor: touching hexagonal layer at z = r_g (a same-size sphere cannot reach z = 0 through it).
            // Glue centres may lie up to r_g beyond either wall (glue-wall contact is disabled): a floor that stops
            // short of the walls leaves a ring gap where bed spheres drop in and get wedged between the moving glue
            // and the static wall (first smoke run: delta/r = 0.64 there).
            Pop g = new_pop("glue", l_glue, FAM_GLUE);
            const double a = 2.0 * g.r, hy = a * std::sqrt(3.0) / 2.0;
            const int I = (int)std::ceil((Ro + g.r) / a) + 1, J = (int)std::ceil((Ro + g.r) / hy) + 1;
            for (int j = -J; j <= J; j++)
                for (int i = -I; i <= I; i++) {
                    const double x = i * a + ((j & 1) ? 0.5 * a : 0.0), y = j * hy, q = std::hypot(x, y);
                    if (q >= Ri - g.r && q <= Ro + g.r)
                        g.x.push_back(make_float3((float)x, (float)y, (float)g.r));
                }
            g.v.assign(g.x.size(), make_float3(0, 0, 0));
            g.w.assign(g.x.size(), make_float3(0, 0, 0));
            z0 = 2.0 * g.r;
            pops.push_back(std::move(g));
        }
        double z_top = z0;
        const float lay_l[2] = {la, lb};
        const unsigned int lay_f[2] = {FAM_A, FAM_B};
        for (int k = 0; k < 2; k++) {
            const int n = (int)std::lround(phi_est * area * h[k] * d0 / vol_of(lay_l[k]));
            if (n <= 0)
                continue;
            Pop p = new_pop("bed", lay_l[k], lay_f[k]);
            z_top = fill_layers(p, n, Xh, z_top + (k ? 0.05 * r_max : 0.0), inside);
            meta.put_num(k == 0 ? "n_bottom" : "n_top", n);
            pops.push_back(std::move(p));
        }
        for (int a = 0; a < 2; a++) {
            box_lo[a] = -Xh - 4.0 * r_max;
            box_hi[a] = Xh + 4.0 * r_max;
        }
        box_lo[2] = -4.0 * r_max;
        box_hi[2] = z_top + 20.0 * r_max;
        sim.SetGravitationalAcceleration(make_float3(0, 0, -9.81f));
        meta.put_num("fill_top_z", z_top);

        auto add_wall = [&](const std::string& name) {
            Wall w;
            w.name = name;
            w.obj = sim.AddExternalObject();
            w.obj->SetFamily(FAM_WALL);
            walls.push_back(w);
            return walls.back().obj;
        };
        add_wall("bottom")->AddPlane(make_float3(0, 0, 0), make_float3(0, 0, 1), mat_wall);
        if (M2) {
            add_wall("xm")->AddPlane(make_float3(-(float)Xh, 0, 0), make_float3(1, 0, 0), mat_wall);
            add_wall("xp")->AddPlane(make_float3((float)Xh, 0, 0), make_float3(-1, 0, 0), mat_wall);
            add_wall("ym")->AddPlane(make_float3(0, -(float)Xh, 0), make_float3(0, 1, 0), mat_wall);
            add_wall("yp")->AddPlane(make_float3(0, (float)Xh, 0), make_float3(0, -1, 0), mat_wall);
        } else {
            add_wall("inner")->AddZCylinder(make_float3(0, 0, 0), (float)Ri, mat_wall, ENTITY_NORMAL_OUTWARD);
            add_wall("outer")->AddZCylinder(make_float3(0, 0, 0), (float)Ro, mat_wall, ENTITY_NORMAL_INWARD);
        }
        for (auto& w : walls)
            w.trk = sim.Track(w.obj);
        sim.SetFamilyFixed(FAM_WALL);
        if (M3) {
            const std::string ws = "(" + flit(omega) + "*fminf(1.0f, fmaxf(0.0f, (t - " + flit(t_settle) + ") / " +
                                   flit(t_ramp) + ")))";
            sim.SetFamilyPrescribedLinVel(FAM_GLUE, "-" + ws + "*Y", ws + "*X", "0");
            sim.SetFamilyPrescribedAngVel(FAM_GLUE, "0", "0", ws);
            sim.DisableContactBetweenFamilies(FAM_GLUE, FAM_GLUE);
            sim.DisableContactBetweenFamilies(FAM_GLUE, FAM_WALL);
            meta.put_str("glue_omega_expr", ws);
        }
    }

    // ------------------------------------------------------------------ clumps
    std::map<float, std::shared_ptr<DEMClumpTemplate>> tmpl;
    for (float l : lv)
        tmpl[l] = sim.LoadSphereType((float)mass_of(l), (float)radius_of(l), mat[l]);
    size_t n_bed = 0;
    for (auto& p : pops) {
        if (p.x.empty())
            continue;
        DEMClumpBatch b(p.x.size());
        b.SetTypes(std::vector<std::shared_ptr<DEMClumpTemplate>>(p.x.size(), tmpl[p.l]));
        b.SetPos(p.x);
        b.SetVel(p.v);
        b.SetAngVel(p.w);
        b.SetFamily(p.fam);
        auto ptr = sim.AddClumps(b);
        p.trk = sim.Track(ptr);
        if (p.role == "bed")
            n_bed += p.x.size();
    }

    sim.InstructBoxDomainDimension({(float)box_lo[0], (float)box_hi[0]}, {(float)box_lo[1], (float)box_hi[1]},
                                   {(float)box_lo[2], (float)box_hi[2]});
    sim.SetInitTimeStep(dt);
    sim.SetInitBinSize(4.0 * r_max);

    {
        std::string js = "[";
        for (size_t i = 0; i < pops.size(); i++)
            js += std::string(i ? "," : "") + "{\"role\":" + supcli::jstr(pops[i].role) +
                  ",\"l\":" + supcli::fmt_num(pops[i].l) + ",\"family\":" + std::to_string(pops[i].fam) +
                  ",\"n\":" + std::to_string(pops[i].x.size()) + ",\"r\":" + supcli::fmt_num(pops[i].r) +
                  ",\"m\":" + supcli::fmt_num(pops[i].m) + ",\"I\":" + supcli::fmt_num(pops[i].I) + "}";
        meta.put("populations", js + "]");
    }
    meta.put_num("n_bed", (double)n_bed);
    meta.put_num("d0", d0);
    meta.put_num("frames", nframes);
    meta.put_num("frame_dt", frame);
    meta.put("domain", "[" + supcli::fmt_num(box_lo[0]) + "," + supcli::fmt_num(box_hi[0]) + "," +
                           supcli::fmt_num(box_lo[1]) + "," + supcli::fmt_num(box_hi[1]) + "," +
                           supcli::fmt_num(box_lo[2]) + "," + supcli::fmt_num(box_hi[2]) + "]");
    if (M2)
        meta.put_num("box_width", W);
    if (M3) {
        meta.put_num("ri", Ri);
        meta.put_num("ro", Ro);
        meta.put_num("omega", omega);
        meta.put_num("t_settle", t_settle);
        meta.put_num("t_ramp", t_ramp);
    }
    meta.write("running");
    std::printf("[SUPval_XLevel] case %s, levels %g|%g, %zu bed spheres, %d frames of %g s, out %s\n", kase.c_str(),
                la, lb, n_bed, nframes, frame, out_dir.string().c_str());

    sim.Initialize();

    // ------------------------------------------------------------------ owner bookkeeping
    bodyID_t max_owner = 0;
    for (auto& p : pops)
        if (p.trk) {
            p.owners = p.trk->GetOwnerIDs();
            for (auto o : p.owners)
                max_owner = std::max(max_owner, o);
        }
    for (auto& w : walls) {
        w.owner = w.trk->GetOwnerID();
        max_owner = std::max(max_owner, w.owner);
    }
    std::vector<float> level_of(max_owner + 1, 0.f);  // 0 = not a sphere
    std::vector<double> radius_of_owner(max_owner + 1, 0.0);
    std::vector<char> is_bed(max_owner + 1, 0);
    {
        FILE* fo = std::fopen((out_dir / "owners.csv").string().c_str(), "w");
        std::fprintf(fo, "owner,role,level,family,r,m,I\n");
        for (auto& p : pops)
            for (auto o : p.owners) {
                level_of[o] = p.l;
                is_bed[o] = p.role == "bed";
                radius_of_owner[o] = p.r;
                std::fprintf(fo, "%u,%s,%g,%u,%.9g,%.9g,%.9g\n", (unsigned)o, p.role.c_str(), p.l, p.fam, p.r, p.m,
                             p.I);
            }
        std::string js = "{";
        for (size_t i = 0; i < walls.size(); i++) {
            std::fprintf(fo, "%u,wall:%s,0,%u,0,0,0\n", (unsigned)walls[i].owner, walls[i].name.c_str(), FAM_WALL);
            js += std::string(i ? "," : "") + supcli::jstr(walls[i].name) + ":" + std::to_string(walls[i].owner);
        }
        std::fclose(fo);
        meta.put("wall_owner", js + "}");
    }

    // ------------------------------------------------------------------ frame loop
    FILE* fg = std::fopen((out_dir / "globals.csv").string().c_str(), "w");
    std::fprintf(fg,
                 "t,frame,n_cnt,n_cnt_x,n_cnt_wall,max_dr,Px,Py,Pz,Lsx,Lsy,Lsz,Lx,Ly,Lz,Ek_tr,Ek_rot_s,Ek_rot,Ek_s,"
                 "v_max");
    for (auto& w : walls)
        std::fprintf(fg, ",F_%s_x,F_%s_y,F_%s_z", w.name.c_str(), w.name.c_str(), w.name.c_str());
    if (M3)
        std::fprintf(fg, ",glue_Fx,glue_Fy,glue_Fz,glue_Tz");
    std::fprintf(fg, "\n");

    std::vector<float3> pos_of(max_owner + 1, make_float3(0, 0, 0));
    D3 P0, Ls0;
    double Ps0 = 0, Lss0 = 0, Eks0 = 0;
    D3 P_last, Ls_last;
    double Eks_last = 0, v_max_last = 0;
    long n_cnt_last = -1, n_cnt_x_total = 0;
    double max_dr_all = 0;
    auto wall_t0 = std::chrono::steady_clock::now();

    for (int f = 0; f <= nframes; f++) {
        if (f > 0)
            sim.DoDynamicsThenSync(frame);
        const double t = sim.GetSimTime();
        const bool dump = (f % dump_every == 0) || f == nframes;
        const bool cnt = dump || (cnt_every > 0 && f % cnt_every == 0);

        // conserved quantities over the bed (glue is prescribed)
        D3 P, Ls, L;
        double Ek_tr = 0, Ek_rot_s = 0, Ek_rot = 0, v_max = 0, Pscale = 0, Lscale = 0;
        FILE* fp = nullptr;
        if (dump) {
            fp = std::fopen((out_dir / frame_name("particles", f)).string().c_str(), "w");
            std::fprintf(fp, "owner,level,family,x,y,z,vx,vy,vz,wx,wy,wz\n");
        }
        for (auto& p : pops) {
            if (!p.trk)
                continue;
            const auto X = p.trk->Positions();
            for (size_t i = 0; i < X.size(); i++)
                pos_of[p.owners[i]] = X[i];
            if (p.role != "bed")
                continue;
            const auto V = p.trk->Velocities();
            const auto Wg = p.trk->AngularVelocitiesGlobal();
            for (size_t i = 0; i < X.size(); i++) {
                const D3 x(X[i]), v(V[i]), w(Wg[i]);
                const D3 mv = v * p.m;
                const D3 spin = w * (p.I);
                P += mv;
                const D3 orb = cross(x, mv);
                Ls += orb + spin * p.l;
                L += orb + spin;
                Ek_tr += 0.5 * p.m * v.dot(v);
                Ek_rot += 0.5 * p.I * w.dot(w);
                Ek_rot_s += 0.5 * p.l * p.I * w.dot(w);
                v_max = std::max(v_max, v.norm());
                Pscale += mv.norm();
                Lscale += orb.norm() + p.l * spin.norm();
                if (fp)
                    std::fprintf(fp, "%u,%g,%u,%.8g,%.8g,%.8g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g\n", (unsigned)p.owners[i],
                                 p.l, p.fam, x.x, x.y, x.z, v.x, v.y, v.z, w.x, w.y, w.z);
            }
        }
        if (fp)
            std::fclose(fp);
        const double Ek_s = Ek_tr + Ek_rot_s;
        if (f == 0) {
            P0 = P;
            Ls0 = Ls;
            Ps0 = Pscale;
            Lss0 = Lscale;
            Eks0 = Ek_s;
        }

        long n_cnt = -1, n_cnt_x = -1, n_cnt_wall = -1;
        double max_dr = std::nan("");
        if (cnt) {
            auto ci = sim.GetContactDetailedInfo();
            auto& A = ci->GetAOwner();
            auto& B = ci->GetBOwner();
            auto& Fa = ci->GetForceA();
            n_cnt = n_cnt_x = n_cnt_wall = 0;
            max_dr = 0;
            FILE* fc = nullptr;
            if (dump) {
                fc = std::fopen((out_dir / frame_name("contacts", f)).string().c_str(), "w");
                std::fprintf(fc, "type,A,B,px,py,pz,fAx,fAy,fAz,fBx,fBy,fBz,tAx,tAy,tAz,tBx,tBy,tBz,nx,ny,nz\n");
            }
            auto& Ty = ci->GetContactType();
            auto& Pt = ci->GetPoint();
            auto& Fb = ci->GetForceB();
            auto& Ta = ci->GetTorqueA();
            auto& Tb = ci->GetTorqueB();
            auto& Nn = ci->GetNormal();
            for (size_t c = 0; c < A.size(); c++) {
                const float fa2 = Fa[c].x * Fa[c].x + Fa[c].y * Fa[c].y + Fa[c].z * Fa[c].z;
                if (!(fa2 > 0.f))
                    continue;
                const bodyID_t a = A[c], b = B[c];
                const bool sa = a <= max_owner && level_of[a] > 0.f, sb = b <= max_owner && level_of[b] > 0.f;
                n_cnt++;
                if (sa && sb) {
                    if (is_bed[a] && is_bed[b] && level_of[a] != level_of[b])
                        n_cnt_x++;
                    const D3 dd = D3(pos_of[a]) - D3(pos_of[b]);
                    const double ra = radius_of_owner[a], rb = radius_of_owner[b];
                    max_dr = std::max(max_dr, (ra + rb - dd.norm()) / std::min(ra, rb));
                } else {
                    n_cnt_wall++;
                }
                if (fc)
                    std::fprintf(fc,
                                 "%s,%u,%u,%.8g,%.8g,%.8g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g,%.7g,"
                                 "%.6g,%.6g,%.6g\n",
                                 Ty[c].c_str(), (unsigned)a, (unsigned)b, Pt[c].x, Pt[c].y, Pt[c].z, Fa[c].x, Fa[c].y,
                                 Fa[c].z, Fb[c].x, Fb[c].y, Fb[c].z, Ta[c].x, Ta[c].y, Ta[c].z, Tb[c].x, Tb[c].y,
                                 Tb[c].z, Nn[c].x, Nn[c].y, Nn[c].z);
            }
            if (fc)
                std::fclose(fc);
            n_cnt_last = n_cnt;
            n_cnt_x_total += n_cnt_x;
            max_dr_all = std::max(max_dr_all, max_dr);
        }

        std::fprintf(fg, "%.9g,%d,%ld,%ld,%ld,%.6g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,"
                         "%.12g,%.7g",
                     t, f, n_cnt, n_cnt_x, n_cnt_wall, max_dr, P.x, P.y, P.z, Ls.x, Ls.y, Ls.z, L.x, L.y, L.z, Ek_tr,
                     Ek_rot_s, Ek_rot, Ek_s, v_max);
        for (auto& w : walls) {
            std::vector<float3> F, T;
            w.trk->ContactWrenches(F, T);
            std::fprintf(fg, ",%.9g,%.9g,%.9g", F[0].x, F[0].y, F[0].z);
        }
        if (M3) {
            for (auto& p : pops)
                if (p.role == "glue") {
                    std::vector<float3> F, T;
                    p.trk->ContactWrenches(F, T);
                    D3 Fs, Tz;
                    double tz = 0;
                    for (size_t i = 0; i < F.size(); i++) {
                        const D3 Fi(F[i]);
                        Fs += Fi;
                        tz += cross(D3(pos_of[p.owners[i]]), Fi).z + T[i].z;
                    }
                    std::fprintf(fg, ",%.9g,%.9g,%.9g,%.9g", Fs.x, Fs.y, Fs.z, tz);
                }
        }
        std::fprintf(fg, "\n");
        std::fflush(fg);

        P_last = P;
        Ls_last = Ls;
        Eks_last = Ek_s;
        v_max_last = v_max;
        if (f % std::max(1, nframes / 10) == 0 || f == nframes) {
            const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_t0).count();
            std::printf("[SUPval_XLevel] frame %d/%d t=%.4f n_cnt=%ld x=%ld Ek*=%.4g v_max=%.3g max_dr=%.3g wall=%.1fs\n",
                        f, nframes, t, n_cnt, n_cnt_x, Ek_s, v_max, max_dr, wall);
            std::fflush(stdout);
        }
    }
    std::fclose(fg);
    const double sim_wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_t0).count();

    // ------------------------------------------------------------------ summary
    // Conservation numbers only mean something for the isolated m1 system (m2/m3 start at rest and have walls).
    const double nan = std::nan("");
    const double dP = (M1 && Ps0 > 0) ? (P_last - P0).norm() / Ps0 : nan;
    const double dLs = (M1 && Lss0 > 0) ? (Ls_last - Ls0).norm() / Lss0 : nan;
    meta.put_num("sim_wall_s", sim_wall);
    meta.put_num("sim_time_final", sim.GetSimTime());
    meta.put_num("dP_rel", dP);
    meta.put_num("dLs_rel", dLs);
    meta.put_num("Ek_s_ratio", (M1 && Eks0 > 0) ? Eks_last / Eks0 : nan);
    meta.put_num("Ek_s_final", Eks_last);
    meta.put_num("n_cnt_final", (double)n_cnt_last);
    meta.put_num("n_cnt_x_sum", (double)n_cnt_x_total);
    meta.put_num("max_dr", max_dr_all);
    meta.write("done");
    if (M1)
        std::printf("[SUPval_XLevel] done: |dP|/sum|mv| = %.3e, |dL*|/scale = %.3e, Ek*_end/Ek*_0 = %.4f, ",
                    dP, dLs, Eks0 > 0 ? Eks_last / Eks0 : 0.0);
    else
        std::printf("[SUPval_XLevel] done: Ek*_end = %.4g J, v_max_end = %.4g m/s, ", Eks_last, v_max_last);
    std::printf("contacts at end = %ld, max delta/r = %.4f, wall %.1f s\n", n_cnt_last, max_dr_all, sim_wall);
    sim.ShowTimingStats();
    return 0;
}
