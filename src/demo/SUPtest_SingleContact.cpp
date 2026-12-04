//  SUP single-contact discriminating test (Agonisia fork, sup3).
//
//  Many independent two-sphere pairs in ONE solver (one JIT compile), zero gravity, every sphere
//  in its own fully prescribed family (contact forces never move anything). After a short run,
//  one CSV row per pair reports the contact force and the per-owner resultant contact wrench.
//  ForceModelSUP.cu is NOT modified; expectations are computed offline (sup_singlecontact_check.py).
//
//  Physical labels inside a pair: p0 at the pair origin, may spin about +z (wz0);
//                                 p1 on +x of p0, may slide along +y (vt1).
//  swap=1 adds p1 before p0 so the solver's A/B (owner id) order is reversed while the physical
//  configuration is identical. rotx=1 gives p0 an initial 90-degree rotation about global +x, so its
//  local frame differs from the global frame (discriminates local-vs-global angular velocity bugs).
//
//  Usage: SUPtest_SingleContact [out.csv] [nsteps=50] [force_model_file=ForceModelSUP.cu]
//  The model file is resolved by DEME as given (absolute/relative path) first, then in kernel/DEMUserScripts.

#include <DEM/API.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace deme;

struct Case {
    const char* name;
    float R0, R1;   // radii in the simulated (S) system
    float l0, l1;   // scale_factor_l of p0 / p1 material
    float gamma;    // Cohesion (surface energy) of the pair
    float dfrac;    // overlap / min(R0, R1)
    float mu, crr;  // pair friction / rolling coefficients
    float vt1;      // prescribed +y velocity of p1
    float wz0;      // prescribed +z angular velocity of p0
    int swap;
    int rotx;       // 1: p0 starts rotated 90 deg about global +x
};

int main(int argc, char** argv) {
    const float R = 0.5e-3f;
    // name, R0, R1, l0, l1, gamma, dfrac, mu, crr, vt1, wz0, swap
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
    };

    const double dt = 1e-7;
    const int nsteps = (argc > 2) ? std::atoi(argv[2]) : 50;
    const float E = 1e7f, nu = 0.3f, CoR = 0.5f, rho = 1000.f;
    const float PI_F = 3.14159265358979f;
    const float pitch = 4e-3f;  // pair spacing along y
    const float y_first = -0.03f;

    DEMSolver sim(1);
    sim.SetVerbosity("ERROR");
    sim.InstructBoxDomainDimension({-0.01f, 0.01f}, {-0.04f, 0.08f}, {-0.01f, 0.01f});
    sim.SetGravitationalAcceleration(make_float3(0, 0, 0));
    sim.SetInitTimeStep(dt);
    sim.SetCDUpdateFreq(1);
    sim.SetContactOutputContent({"OWNER", "FORCE", "POINT", "TORQUE", "NORMAL"});

    const std::string model_file = (argc > 3) ? argv[3] : "ForceModelSUP.cu";
    std::fprintf(stderr, "[SUPtest] force model: %s\n", model_file.c_str());
    auto model = sim.ReadContactForceModel(model_file);
    model->SetMustHaveMatProp({"E", "nu", "CoR", "mu", "Crr", "Cohesion", "scale_factor_l"});
    model->SetMustPairwiseMatProp({"CoR", "mu", "Crr", "Cohesion"});
    model->SetPerContactWildcards({"delta_time", "delta_tan_x", "delta_tan_y", "delta_tan_z"});

    auto mass = [&](float r) { return rho * 4.f / 3.f * PI_F * r * r * r; };

    std::vector<std::shared_ptr<DEMClumpTemplate>> types;
    std::vector<float3> pos;
    std::vector<unsigned int> fam;
    std::vector<float4> ori;
    std::vector<size_t> idx0(cases.size()), idx1(cases.size());

    for (size_t i = 0; i < cases.size(); i++) {
        const Case& c = cases[i];
        auto m0 = sim.LoadMaterial({{"E", E},
                                    {"nu", nu},
                                    {"CoR", CoR},
                                    {"mu", c.mu},
                                    {"Crr", c.crr},
                                    {"Cohesion", c.gamma},
                                    {"scale_factor_l", c.l0}});
        auto m1 = sim.LoadMaterial({{"E", E},
                                    {"nu", nu},
                                    {"CoR", CoR},
                                    {"mu", c.mu},
                                    {"Crr", c.crr},
                                    {"Cohesion", c.gamma},
                                    {"scale_factor_l", c.l1}});
        sim.SetMaterialPropertyPair("CoR", m0, m1, CoR);
        sim.SetMaterialPropertyPair("mu", m0, m1, c.mu);
        sim.SetMaterialPropertyPair("Crr", m0, m1, c.crr);
        sim.SetMaterialPropertyPair("Cohesion", m0, m1, c.gamma);
        auto t0 = sim.LoadSphereType(mass(c.R0), c.R0, m0);
        auto t1 = sim.LoadSphereType(mass(c.R1), c.R1, m1);

        const float y = y_first + pitch * i;
        const float delta = c.dfrac * std::min(c.R0, c.R1);
        const float3 p0 = make_float3(0, y, 0);
        const float3 p1 = make_float3(c.R0 + c.R1 - delta, y, 0);
        const unsigned int f0 = 10 + 2 * i, f1 = 11 + 2 * i;
        sim.SetFamilyPrescribedLinVel(f0, "0", "0", "0");
        sim.SetFamilyPrescribedAngVel(f0, "0", "0", std::to_string(c.wz0));
        sim.SetFamilyPrescribedLinVel(f1, "0", std::to_string(c.vt1), "0");
        sim.SetFamilyPrescribedAngVel(f1, "0", "0", "0");

        // DEME oriQ is (x, y, z, w); identity = (0, 0, 0, 1)
        const float s45 = std::sqrt(0.5f);
        const float4 q0 = c.rotx ? make_float4(s45, 0, 0, s45) : make_float4(0, 0, 0, 1);
        const float4 q1 = make_float4(0, 0, 0, 1);
        auto push = [&](std::shared_ptr<DEMClumpTemplate> t, float3 p, unsigned int f, float4 q) {
            types.push_back(t);
            pos.push_back(p);
            fam.push_back(f);
            ori.push_back(q);
            return types.size() - 1;
        };
        if (c.swap) {
            idx1[i] = push(t1, p1, f1, q1);
            idx0[i] = push(t0, p0, f0, q0);
        } else {
            idx0[i] = push(t0, p0, f0, q0);
            idx1[i] = push(t1, p1, f1, q1);
        }
    }

    DEMClumpBatch batch(types.size());
    batch.SetOriQ(ori);
    batch.SetTypes(types);
    batch.SetPos(pos);
    batch.SetFamilies(fam);
    auto added = sim.AddClumps(batch);
    auto trk = sim.Track(added);

    sim.Initialize();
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

    FILE* out = stdout;
    if (argc > 1) {
        out = std::fopen(argv[1], "w");
        if (!out) {
            std::fprintf(stderr, "cannot open %s\n", argv[1]);
            return 1;
        }
    }
    std::fprintf(out,
                 "name,R0,R1,l0,l1,gamma,dfrac,mu,crr,vt1,wz0,steps,swap,ncnt,aOwner,bOwner,id0,id1,"
                 "FAx,FAy,FAz,TAx,TAy,TAz,TBx,TBy,TBz,CPx,CPy,CPz,"
                 "F0x,F0y,F0z,T0x,T0y,T0z,F1x,F1y,F1z,T1x,T1y,T1z,"
                 "P0x,P0y,P0z,P1x,P1y,P1z,W0x,W0y,W0z,rotx,WL0x,WL0y,WL0z,Q0x,Q0y,Q0z,Q0w\n");
    for (size_t i = 0; i < cases.size(); i++) {
        const Case& c = cases[i];
        const bodyID_t id0 = ids[idx0[i]], id1 = ids[idx1[i]];
        long aOwner = -1, bOwner = -1;
        int nmatch = 0;
        float3 FA = make_float3(0, 0, 0), TA = FA, TB = FA, CP = FA;
        for (size_t k = 0; k < ncnt; k++) {
            if ((cA[k] == id0 && cB[k] == id1) || (cA[k] == id1 && cB[k] == id0)) {
                nmatch++;
                aOwner = (long)cA[k];
                bOwner = (long)cB[k];
                FA = cFA[k];
                TA = cTA[k];
                TB = cTB[k];
                CP = cP[k];
            }
        }
        const float3 F0 = wf[id0 - first], T0 = wt[id0 - first];
        const float3 F1 = wf[id1 - first], T1 = wt[id1 - first];
        const float3 P0 = trk->Pos(idx0[i]), P1 = trk->Pos(idx1[i]);
        const float3 W0 = trk->AngVelGlobal(idx0[i]);
        const float3 WL0 = trk->AngVelLocal(idx0[i]);
        const float4 Q0 = trk->OriQ(idx0[i]);
        std::fprintf(out,
                     "%s,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%d,%d,%d,%ld,%ld,%u,%u,"
                     "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,"
                     "%d,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e\n",
                     c.name, c.R0, c.R1, c.l0, c.l1, c.gamma, c.dfrac, c.mu, c.crr, c.vt1, c.wz0, nsteps, c.swap,
                     nmatch, aOwner, bOwner, (unsigned)id0, (unsigned)id1,  //
                     FA.x, FA.y, FA.z, TA.x, TA.y, TA.z, TB.x, TB.y, TB.z, CP.x, CP.y, CP.z,  //
                     F0.x, F0.y, F0.z, T0.x, T0.y, T0.z, F1.x, F1.y, F1.z, T1.x, T1.y, T1.z,  //
                     P0.x, P0.y - (y_first + pitch * i), P0.z, P1.x, P1.y - (y_first + pitch * i), P1.z,  //
                     W0.x, W0.y, W0.z,  //
                     c.rotx, WL0.x, WL0.y, WL0.z, Q0.x, Q0.y, Q0.z, Q0.w);
    }
    std::fprintf(stderr, "[SUPtest] %zu pairs, %zu contacts reported, %d steps of %g s\n", cases.size(), ncnt,
                 nsteps, dt);
    if (out != stdout)
        std::fclose(out);
    return 0;
}
