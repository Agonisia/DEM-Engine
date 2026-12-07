// 基于 FullHertzianForceModel.cu 修改，使用SUP模型 + CDT滚动阻力 + 论文切向力模型
// 参考文献：Hu et al., Powder Technology 438 (2024)
//           Coetzee, Simplified JKR (SJKR) Contact Model - Implementation in PFC, Stellenbosch Univ. (2020) §6.5

// VERSION_250603: 移除了内部时间步缩放
// VERSION_250604: 添加了JKR粘附力模型
// VERSION_250630：修改JKR模型为SJKR-F
// VERSION_250701：修改JKR模型为更简单的计算
// VERSION_250825：力的缩放指数可调节
// VERSION_250826: 修改了滚动阻力和切向力的计算公式
// VERSION_260914: 接触力矩缩放修正 l³→l²（力臂伪力法 + 滚动阻力等效力 ω×1/l）
//   原 commit af21b39（远端 playground）随 2026-09-16 系统重装损失，本文件为
//   2026-09-17 依 L2_WORK_RECORD_AND_LOSS_INVENTORY_20260916.md §2 于本地 Z 盘重应用。
// VERSION_261204: 移植到 DEME 3.2.0（upstream 0f159620）。3.2 删除了只产生力矩的伪力通道
//   （旧名见 reference/README.md），改为全局系直接力矩 A_only_torque / B_only_torque。
//   本文件仍先算出同一个伪力 sup_tof，末尾按旧引擎的汇总方式精确换算：
//     旧：A 的角加速度 = cross(locCPA, R_A^T·(force + sup_tof)) / MOI_A，B 侧伪力取 -sup_tof
//     新：A_only_torque = cross(R_A·locCPA, sup_tof)，B_only_torque = cross(R_B·locCPB, -sup_tof)
//   两者在数学上相同（旋转保持叉积），只差浮点舍入；平动力 force 与 genesis 逐式一致。
//   物理公式（含滚阻方向）未做任何修改，便于与 tag sup-2.1-final-20261204 做数值回归。
// VERSION_261205: 按论文修正物理（用户 2026-12-05 裁决），与 VERSION_261204 不再逐位可比：
//   - 法向律由 f32 Cardano 全 JKR 改回 SJKR-F（Coetzee 式48，a² = R*δ），闭式无求根；γ=0 时即 Hertz。
//     同时删除 “F<0 且 δ<1e-8 → 0” 的钳位（会削掉刚接触时的黏附段）。
//   - 删除 overlap ≤ 0.1·min(R_A,R_B) 的截断（8e0f54ca 引入，非论文内容）。
//   - 法向阻尼刚度与切向刚度用 √(R*δ)：Sn = 2E*√(R*δ)，kt = 8G*√(R*δ)（Hu 2024 式5/10，Coetzee 式57）。
//   - 切向 Coulomb 上限 μ·|F_n + 2F_po|，F_n 为不含阻尼的 SJKR-F 力（Hu 2024 式14，Coetzee 式58）。
//   - 滚阻改为直接力矩（Hu 2024 式21 CDT）：M_O = −μ_r·r*_O·|F_n + 2F_po|·ω̂_rel，ω_rel = ω_A − ω_B
//     先各自转到全局系再相减；M_S = ℓ²·M_O（式25）；A_only_torque += M_S，B_only_torque −= M_S。
//     不再经伪力 r×F 施加。
//   - 保留 l³→l² 力臂修正 (1/ℓ − 1)·force（VERSION_260914）。
//   - ℓ 仍只取 A 侧（跨级 ℓ_pair 规则待定）。
// VERSION_261207（用户 2026-12-07 裁决滚阻取 B、留 C 开关）：
//   - 滚阻扭转分量：SUP_ROLL_MODE 选择写法，默认 1 = B。
//       0 = A：M = −μ_r r* F_N ω̂_rel（261205 写法，Hu 2024 式21 字面，力矩含沿 n 的扭转分量）
//       1 = B：先按 ω̂_rel 算 M，再去掉沿 n 的分量（LIGGGHTS rolling_model cdt，torsionTorque 默认 off；
//              Hu 2024 所用实现）。|M| = μ_r r* F_N sinθ，纯扭转时为 0
//       2 = C：只对 ω_roll = ω_rel − (ω_rel·n)n 归一化（上游 DEME 3.2 contactResistanceTorque，
//              不含 Cspin 项），|ω_roll,O| < 1e-3 rad/s 时线性正则化。|M| = μ_r r* F_N
//     三者在 θ = 90°（ω_rel ⊥ n）时完全相同。
//   - l³→l² 力臂修正只加在球一侧：网格/解析面的力臂是实际尺寸，不做 1/ℓ 修正
//     （261205 对网格一侧也加了修正，网格受到的接触力矩被缩小为 1/ℓ）。
//   - delta_time 的原尺度增量改为 ts/ℓ（与 delta_tan 相同）。s 系每步增加 ts；261205 每步增加 ℓ·ts。
// VERSION_261208：跨级接触（ℓ_A ≠ ℓ_B）。261207 只用 A 侧的 ℓ，B 侧力矩因此差 ℓ_A/ℓ_B 倍，
//   结果还随 A/B 顺序变化。改法：
//   - 每侧读取 ℓ_A = scale_factor_l[bodyAMatType] 和 ℓ_B = scale_factor_l[bodyBMatType]，小于 1e-5 时取 1。
//     非球一侧（网格或解析面）用球一侧的 ℓ；两侧都不是球时沿用 261207（两侧都取 ℓ_A）。
//   - 接触律的 O 系换算统一用对称的成对值 ℓ_p（代码中的变量 l），涉及 δ、R、locCP、ω、m、切向与时间历史，
//     以及 l_force = ℓ²。ℓ_p 的取法见 SUP_LPAIR_MODE。ℓ_A = ℓ_B 时 ℓ_p 精确等于该值。
//     在 S 几何下，SUP 的 ℓ² 缩放后的 Hertz、阻尼、Mindlin 切向与摩擦上限都等于原生律，与 ℓ_p 无关。
//     ℓ_p 只通过黏附（等效 γ_S = ℓ_p·γ）和 C 模式的 1e-3 rad/s 阈值进入结果。
//   - 力矩按侧计算：T_i = [(CP − x_i)×F_i + M_nat,i] / ℓ_i，M_nat 为 S 系的原生滚阻。代码中对应为：
//       A 侧伪力 (1/ℓ_A − 1)·force，滚阻 +M_S·ℓ_p/ℓ_A；
//       B 侧伪力 (1/ℓ_B − 1)·force，滚阻 −M_S·ℓ_p/ℓ_B。M_S = M_nat/ℓ_p。
//     这等价于把颗粒 i 的转动惯量换成 ℓ_i·I_i 的原生 DEM：精确守恒 L* = Σ(x×mv + ℓ_i·I_i·ω)，
//     接触功率仍是原生的 F·v_rel + M·ω_rel，只耗散不注能。
//     不能用成对 ℓ_p 统一除力矩：ℓ_A ≠ ℓ_B 时会破坏 L* 守恒，并且可能注入能量。
//   - 同级接触以及网格/解析面接触的计算与 261207 逐位相同。墙视为外部物体：力臂不做修正，滚阻为 −M_nat/ℓ_球。

//==========================================================================================================
// 滚阻扭转分量写法：0 = A，1 = B（默认），2 = C。
//   切到 C 要手动把下一行的常量改成 2：正式算例（analysis/sta_mixer_f2_batch.py 等）直接 JIT 本文件，
//   不会改写这个值。只有单接触测试 SUPtest_SingleContact 按 roll_mode 参数改写下一行文本，生成 A/C 对比构建。
//   C 目前没有扭转摩擦项：上游 contactResistanceTorque（DEMHelperKernels.cuh）里由 Cspin 控制的
//   spinning 力矩 3π/16·Cspin·F_N·a 没有移植，纯扭转时 M = 0（B 也是 0）。
//   本文件任何改动（包括注释）都会改变 sha12，须同步 analysis/sta_mixer_f2_batch.py 的 EXPECTED_MODEL_SHA12
//   和 analysis/sup_singlecontact_check.py 的 KNOWN_MODELS。
constexpr int SUP_ROLL_MODE = 1;
// 跨级接触的成对 ℓ_p（VERSION_261208）：
//   0 = 261207 旧行为（ℓ_B := ℓ_A，只用 A 侧，仅供回归对照）
//   1 = min，2 = 调和平均 2ℓ_Aℓ_B/(ℓ_A+ℓ_B)（默认），3 = 几何平均，4 = 算术平均，5 = max
//   只影响 ℓ_A ≠ ℓ_B 的粒间接触：干接触时只改变 C 模式的正则阈值，有黏附时 γ_S = ℓ_p·γ。
//   SUPtest_SingleContact 的 lpair 参数会改写下一行文本；正式算例使用文件里的值。
constexpr int SUP_LPAIR_MODE = 2;

// 获取缩放因子：每侧 ℓ_A、ℓ_B；接触律用成对 ℓ_p（变量 l），见文件头 VERSION_261208
float l_A = scale_factor_l[bodyAMatType];
float l_B = scale_factor_l[bodyBMatType];
float index = 2; // 力的缩放指数，通常为2

if (l_A < 1e-5f) {
    l_A = 1.0f;
}
if (l_B < 1e-5f) {
    l_B = 1.0f;
}
float l;  // 成对 ℓ_p
if constexpr (SUP_LPAIR_MODE == 0) {
    l_B = l_A;
    l = l_A;
} else {
    if constexpr (AType != deme::GEO_T_SPHERE && BType != deme::GEO_T_SPHERE) {
        l_B = l_A;  // 两侧都不是球：保持 261207 行为（只用 A 侧）
    } else if constexpr (AType != deme::GEO_T_SPHERE) {
        l_A = l_B;
    } else if constexpr (BType != deme::GEO_T_SPHERE) {
        l_B = l_A;
    }
    if (l_A == l_B) {
        l = l_A;
    } else {
        // 先按大小排序再计算，保证结果与 A/B 顺序逐位无关
        const float l_lo = fminf(l_A, l_B);
        const float l_hi = fmaxf(l_A, l_B);
        if constexpr (SUP_LPAIR_MODE == 1) {
            l = l_lo;
        } else if constexpr (SUP_LPAIR_MODE == 2) {
            l = 2.0f * l_lo * l_hi / (l_lo + l_hi);
        } else if constexpr (SUP_LPAIR_MODE == 3) {
            l = sqrtf(l_lo * l_hi);
        } else if constexpr (SUP_LPAIR_MODE == 4) {
            l = 0.5f * (l_lo + l_hi);
        } else {
            l = l_hi;
        }
    }
}

// VERSION_261205：不再截断重叠量（原 overlap ≤ 0.1·min(R_A,R_B)）
float overlap_s = overlapDepth;

if (overlap_s > 0) {
    // ========================================================================
    // SUP 步骤 1：输入缩放（将缩放后的变量转换为原始变量）
    // ========================================================================
    
    // 重叠量缩放：δ_O = δ_S / l
    float overlap_o = overlap_s / l;

    if (overlap_o > 0.f) {
        // 获取材料属性
        float E_cnt, G_cnt, CoR_cnt, mu_cnt, Crr_cnt, gamma_surf;
        {
            float E_A_orig = E[bodyAMatType]; 
            float nu_A_orig = nu[bodyAMatType];
            float E_B_orig = E[bodyBMatType];
            float nu_B_orig = nu[bodyBMatType];
            matProxy2ContactParam<float>(E_cnt, G_cnt, E_A_orig, nu_A_orig, E_B_orig, nu_B_orig);
            CoR_cnt = CoR[bodyAMatType][bodyBMatType];
            mu_cnt = mu[bodyAMatType][bodyBMatType];
            Crr_cnt = Crr[bodyAMatType][bodyBMatType];
            gamma_surf = Cohesion[bodyAMatType][bodyBMatType];
        }

        // 半径缩放：R_O = R_S / l
        float R_s_A = ARadius;
        float R_s_B = BRadius;
        float R_o_A = R_s_A / l;
        float R_o_B = R_s_B / l;

        // 接触点缩放：position_O = position_S / l
        float3 locCPA_s = locCPA;
        float3 locCPB_s = locCPB;
        float3 locCPA_o = locCPA_s / l;
        float3 locCPB_o = locCPB_s / l;

        // 旋转速度缩放：ω_O = ω_S * l
        float3 ARotVel_s = ARotVel;
        float3 BRotVel_s = BRotVel;
        float3 ARotVel_o = ARotVel_s * l;
        float3 BRotVel_o = BRotVel_s * l;

        // 计算原始尺度下接触点的旋转速度
        float3 rotVelCPA_o_local = cross(ARotVel_o, locCPA_o);
        float3 rotVelCPB_o_local = cross(BRotVel_o, locCPB_o);
        applyOriQToVector3<float, deme::oriQ_t>(rotVelCPA_o_local.x, rotVelCPA_o_local.y, rotVelCPA_o_local.z, 
                                                AOriQ.w, AOriQ.x, AOriQ.y, AOriQ.z);
        applyOriQToVector3<float, deme::oriQ_t>(rotVelCPB_o_local.x, rotVelCPB_o_local.y, rotVelCPB_o_local.z, 
                                                BOriQ.w, BOriQ.x, BOriQ.y, BOriQ.z);

        // 质量缩放：m_O = m_S / l³
        float mass_s_A = AOwnerMass;
        float mass_s_B = BOwnerMass;
        float mass_o_A = mass_s_A / (l * l * l);
        float mass_o_B = mass_s_B / (l * l * l);

        if (mass_o_A <= 0.f) {
            mass_o_A = 1e-12f;
        }
        if (mass_o_B <= 0.f) {
            mass_o_B = 1e-12f;
        }

        // 切向位移历史缩放
        float3 delta_tan_s = make_float3(delta_tan_x, delta_tan_y, delta_tan_z);
        float3 delta_tan_o = delta_tan_s / l;

        float delta_time_s = delta_time;
        float delta_time_o = delta_time_s / l;

        // 有效质量计算
        float mass_eff_o = (mass_o_A * mass_o_B) / (mass_o_A + mass_o_B);
        if (mass_o_A <= 1e-12f && mass_o_B <= 1e-12f) {
            mass_eff_o = 1e-6f;
        } else if (mass_o_A <= 1e-12f) {
            mass_eff_o = mass_o_B;
        } else if (mass_o_B <= 1e-12f) {
            mass_eff_o = mass_o_A;
        }
        
        // 有效半径计算
        float R_star_o;
        if (R_o_A <= 1.0e-12f && R_o_B <= 1.0e-12f) {
            R_star_o = 1.0e-6f;
        } else if (R_o_A <= 1.0e-12f) {
            R_star_o = R_o_B;
        } else if (R_o_B <= 1.0e-12f) {
            R_star_o = R_o_A;
        } else {
            R_star_o = (R_o_A * R_o_B) / (R_o_A + R_o_B);
        }

        float sqrt_Rd_o = sqrtf(overlap_o * R_star_o);  // SJKR-F 接触半径 a = √(R*δ)
        const float loge_o = (CoR_cnt < DEME_TINY_FLOAT) ? logf(DEME_TINY_FLOAT) : logf(CoR_cnt);
        float beta_o = loge_o / sqrtf(loge_o * loge_o + deme::PI_SQUARED);

        // 初始化力
        float3 F_normal_o_vec = make_float3(0.f, 0.f, 0.f);
        // 只产生力矩的伪力（全局系，s 系量纲），末尾换算为 A/B_only_torque；
        // VERSION_261205 起只承载 l³→l² 力臂修正，滚阻不再走这里
        float3 sup_tof = make_float3(0.f, 0.f, 0.f);    // A 侧（VERSION_261208 起按侧）
        float3 sup_tof_B = make_float3(0.f, 0.f, 0.f);  // B 侧，换算时取负
        
        // 提前计算力的缩放因子
        float l_force = powf(l, (float)index);

        // ========================================================================
        // SUP 步骤 2：在原始尺度下计算力（使用论文中的模型）
        // ========================================================================
        
        // 计算相对速度
        const float3 velB2A_o = (ALinVel + rotVelCPA_o_local) - (BLinVel + rotVelCPB_o_local);
        const float projection_o = dot(velB2A_o, B2A);
        float3 vrel_tan_o = velB2A_o - projection_o * B2A;

        // ============ SJKR-F 法向力（Coetzee 2020 式48，Del Cid 2015）============
        // F = 4/3·E*·√R*·δ^1.5 − √(16πγE*)·(R*δ)^0.75 = 4/3·E*·a³/R* − 4·√(πγE*·a³)，a = √(R*δ)
        // 最小值 −F_po，F_po = 3πγR*（与弹性参数无关）；γ=0 时即 Hertz。
        const float a3_o = sqrt_Rd_o * sqrt_Rd_o * sqrt_Rd_o;
        const float F_hertz_o = (4.0f / 3.0f) * E_cnt * a3_o / R_star_o;
        float F_adh_o = 0.0f;
        float F_po_o = 0.0f;
        if (gamma_surf > 0.0f) {
            F_adh_o = 4.0f * sqrtf(deme::PI * gamma_surf * E_cnt * a3_o);
            F_po_o = 3.0f * deme::PI * gamma_surf * R_star_o;
        }
        const float F_normal_mag = F_hertz_o - F_adh_o;  // 弹性 + 黏附，不含阻尼，可为负

        // 有效法向载荷：|F_n + 2F_po|，不含阻尼（Hu 2024 式14；Coetzee 式58/62）
        const float F_N_eff_o = fabsf(F_normal_mag + 2.0f * F_po_o);

        // 法向阻尼：Tsuji 形式，刚度 Sn = 2E*√(R*δ)（Hu 2024 式10）
        const float Sn_o = 2.0f * E_cnt * sqrt_Rd_o;
        const float gamma_n_o = deme::TWO_TIMES_SQRT_FIVE_OVER_SIX * beta_o * sqrtf(Sn_o * mass_eff_o);
        
        F_normal_o_vec = (F_normal_mag + gamma_n_o * projection_o) * B2A;
        force += F_normal_o_vec * l_force;

        // ============ 切向力计算（使用论文中的修正Cundall-Strack模型）============
        if (mu_cnt > 0.0f && sqrt_Rd_o > 0.0f) {
            // 更新切向位移历史（论文方程11中的积分）
            delta_tan_o += (ts * vrel_tan_o)/l;
            
            // 移除法向分量
            const float disp_proj_o = dot(delta_tan_o, B2A);
            delta_tan_o -= disp_proj_o * B2A;
            
            // 切向刚度 kt = 8G*√(R*δ)（Hu 2024 式5；Coetzee 式57）
            const float kt_o = 8.0f * G_cnt * sqrt_Rd_o;
            
            const float gt_o = -deme::TWO_TIMES_SQRT_FIVE_OVER_SIX * beta_o * sqrtf(mass_eff_o * kt_o);
            
            // 计算切向力（论文方程11）
            float3 tangent_force_o = -kt_o * delta_tan_o - gt_o * vrel_tan_o;
            const float ft_o = length(tangent_force_o);
            
            if (ft_o > DEME_TINY_FLOAT) {
                // 库仑摩擦上限 μ·|F_n + 2F_po|，不含阻尼（Hu 2024 式5/14；Coetzee 式58）
                const float ft_max_o = F_N_eff_o * mu_cnt;
                
                if (ft_o > ft_max_o) {
                    // 达到滑动状态，调整切向力和位移
                    tangent_force_o = (ft_max_o / ft_o) * tangent_force_o;
                    // 反向计算切向位移以满足摩擦限制
                    delta_tan_o = (tangent_force_o + gt_o * vrel_tan_o) / (-kt_o);
                }
            } else {
                tangent_force_o = make_float3(0.f, 0.f, 0.f);
            }
            
            force += tangent_force_o * l_force;
            delta_time_o += ts / l;  // 原尺度时间步 Δt_O = Δt_S/ℓ（Hu 2024 式27），同 delta_tan
        }

        // ============ CDT 滚动阻力（Hu 2024 式21），全局系直接力矩 ============
        // M_O = −μ_r·r*_O·F_N·ê，ω_rel = ω_A − ω_B（原尺度、全局系）；M_S = ℓ²·M_O（式25）
        // ê 由 SUP_ROLL_MODE 决定（见文件头 VERSION_261207）
        // 约定同上游 FullHertzianForceModel：A_only_torque += M，B_only_torque −= M
        // VERSION_261208：M_S = M_nat/ℓ_p，按侧换成 M_nat/ℓ_i，即乘以 ℓ_p/ℓ_i（同级时该因子精确为 1）
        if (Crr_cnt > 0.0f) {
            float3 omegaA_o_g = ARotVel_o;  // owner 局部系 → 全局系
            float3 omegaB_o_g = BRotVel_o;
            applyOriQToVector3(omegaA_o_g, AOriQ);
            applyOriQToVector3(omegaB_o_g, BOriQ);
            const float3 omega_rel_o = omegaA_o_g - omegaB_o_g;
            const float M_mag_s = Crr_cnt * R_star_o * F_N_eff_o * l_force;  // μ_r·r*_O·F_N,O·ℓ²

            float3 M_roll_s = make_float3(0.f, 0.f, 0.f);
            if constexpr (SUP_ROLL_MODE == 2) {
                // C：只对滚动分量归一化，低于 1e-3 rad/s（原尺度）线性正则化
                const float3 omega_roll_o = omega_rel_o - dot(omega_rel_o, B2A) * B2A;
                M_roll_s = (-M_mag_s / fmaxf(length(omega_roll_o), 1e-3f)) * omega_roll_o;
            } else {
                const float omega_rel_mag_o = length(omega_rel_o);
                if (omega_rel_mag_o > DEME_TINY_FLOAT) {
                    float3 e_hat = omega_rel_o / omega_rel_mag_o;
                    if constexpr (SUP_ROLL_MODE == 1) {
                        e_hat -= dot(e_hat, B2A) * B2A;  // B：去掉沿 n 的扭转分量
                    }
                    M_roll_s = -M_mag_s * e_hat;
                }
            }
            A_only_torque += M_roll_s * (l / l_A);
            B_only_torque -= M_roll_s * (l / l_B);
        }

        // l³→l² 修复（260914）：力臂伪力法。引擎力矩汇总用 s 系实际力臂 r_s，力分量给出
        // r_s×F_s = (l·r_o)×(l²·F_o) = l³·M_o，超出 SUP 口径（式 25：M_s = l²·M_o）一个 l 因子。
        // 对纯扭矩通道 tof 追加 (1/l−1)·force 伪力，使通道总和为 force/l + tof：
        //   r_s×(force/l) = l²·M_o^F；平动 force 逐位不变（tof 不进入平动路径）。
        // l=1 时此项恒为零。
        // VERSION_261208：力臂修正按侧取 ℓ_A、ℓ_B（力臂 r_s,i 属于各自颗粒）
        sup_tof += (1.0f / l_A - 1.0f) * force;
        sup_tof_B += (1.0f / l_B - 1.0f) * force;

        // DEME 3.2：把伪力 sup_tof 换算成全局系直接力矩（见文件头 VERSION_261204）
        // VERSION_261207：只对球一侧换算；网格/解析面的力臂是实际尺寸，力矩应为 r×F_S
        // （AType/BType 为力核内的编译期常量）
        {
            if constexpr (AType == deme::GEO_T_SPHERE) {
                float3 armA = locCPA;  // locCPA/locCPB 为各自 owner 局部系下的接触点相对位置
                applyOriQToVector3(armA, AOriQ);
                A_only_torque += cross(armA, sup_tof);
            }
            if constexpr (BType == deme::GEO_T_SPHERE) {
                float3 armB = locCPB;
                applyOriQToVector3(armB, BOriQ);
                B_only_torque += cross(armB, -sup_tof_B);
            }
        }

        // ========================================================================
        // SUP 步骤 4：更新缩放后系统中的历史变量
        // ========================================================================
        delta_tan_s = delta_tan_o * l;
        delta_tan_x = delta_tan_s.x;
        delta_tan_y = delta_tan_s.y;
        delta_tan_z = delta_tan_s.z;
        
        delta_time_s = delta_time_o * l;
        delta_time = delta_time_s;
    } else {
        delta_time = 0;
        delta_tan_x = 0;
        delta_tan_y = 0;
        delta_tan_z = 0;
    }
} else {
    delta_time = 0;
    delta_tan_x = 0;
    delta_tan_y = 0;
    delta_tan_z = 0;
}
