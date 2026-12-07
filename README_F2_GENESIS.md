> **sup3 分支注记（2026-12-04）**：本文记录的是 genesis 分支（DEME 2.1）上的 F2 批次。
> sup3 已改为基于上游 DEME 3.2.0，ForceModelSUP.cu 按 3.2 的 `A/B_only_torque` 接口移植，
> sha12 由 `8bd3068c99d8` 变为 `5c8d1ecc74bf`（`analysis/sta_mixer_f2_batch.py` 已同步）。
> 2026-12-05 起 sup3 的 ForceModelSUP.cu 为 VERSION_261205（SJKR-F、去 0.1R 截断、按论文修正切向/滚阻），
> sha12 为 `6aafa268e7db`，物理结果与 genesis 不再可比；单接触验证见 `src/demo/SUPtest_SingleContact.cpp` + `analysis/sup_singlecontact_check.py`。
> 2026-12-07 为 VERSION_261207（CDT 滚阻去扭转分量；壁侧不做力臂修正；delta_time 按 O 系计时），261205 的结果同样不可与之逐位比较。
> 2026-12-08 起为 VERSION_261208（跨级接触：力矩按各自 ℓ_i，黏附用对称 ℓ_p，`SUP_LPAIR_MODE = 2` 调和平均），
> 默认 B `304a0d224ff5`，对照 C `18e0617f7ebc`，C 需手动把 `SUP_ROLL_MODE` 改为 2；同级接触与 261207 逐字节相同。
> 下文的分支布局和部署命令仍是 genesis 时期的；sup3 的数值回归完成前，F2 正式结果仍以 genesis 为准。

# F2 批次就绪包（genesis 分支）

> 2026-09-17 重建。背景：旧远端 F2 全部作废（系统重装），本包在新机器上复活 F2 战役。
> 本机（WSL Z 盘）只做代码准备，**不在此机器运行**。

## 分支布局

| 分支 | 指向 | 内容 |
|---|---|---|
| `genesis` | 本包 | l² 修复重应用（36dcf8b）+ DualDensity 重建（021b376）+ F2 批处理脚本 |
| `playground` | 2421350 | 用户原分支，分毫未动 |

ForceModelSUP.cu sha12 = `8bd3068c99d8`（l² 修复版，与原 eeb0b95abb63 仅注释差异）。
批处理脚本开跑前会强制校验此哈希。

## F2 批次范围（用户 2026-09-17 裁定：standard 必须入列）

**3 类型 × f2 × se{000,005,010,015,020} = 15 条 mix + 3 条 gen（输入生成）**

| 类型 | Part1/Part2 源 | 输入目录 | mix 输出目录 |
|---|---|---|---|
| standard | SUPdemo_Mixer_Part{1,2}.cpp | DEM-Data/normal | SUPMixerOutput_f2se{CCC} |
| SizeDiff | SUPdemo_Mixer_Dual_Part{1,2}.cpp | DEM-Data/dualSize | SUPMixerOutput_SizeDiff_f2se{CCC} |
| DualDensity | SUPdemo_Mixer_DualDensity_Part{1,2}.cpp（重建） | DEM-Data/dualDensity | SUPMixerOutput_DualDensity_f2se{CCC} |

## DualDensity 重建规格（f8 交叉验证：524817/512≈1025 ≈ 实跑 ~1024 粒子 ✓）

- 统一直径基准 0.5mm（×l 缩放）；密度 轻 1000 / 重 2000 kg/m³
- 数比 轻:重 = 2:1 → 质量比 1:1；总质量 0.0458 kg
- f2 粒子数 ≈ 65,600（43,7xx 轻 + 21,8xx 重）
- Part1：16 批动态高度插入 + 50 帧静置（E=1e7 软材料协议），输出 dual_density_output_%04d.csv
- Part2：阶梯步长（f1 5e-7 / f2 1e-6 / f4+ 2e-6），3.1s，帧 1ms（f1 5ms）→ f2 预期 3135 帧，
  E=1e8，扭矩 GetContactForcesForAll 叉积，粘附颗粒间 Cohesion（搅拌器恒 0）

## 目标机部署（新远端）

```bash
git clone <repo> && cd DEM-Engine && git switch genesis
cmake -G Ninja -DCMAKE_BUILD_TYPE=Release -S . -B build && ninja -C build   # 首次全量构建
python3 analysis/sta_mixer_f2_batch.py --dry-run        # 检查计划
tmux new -s f2 'python3 analysis/sta_mixer_f2_batch.py --stage all 2>&1 | tee mix_f2.log'
```

- 并行度 = GPU 数（`--devices 0,1`），每卡同时仅 1 条任务（显式 CUDA_VISIBLE_DEVICES，
  根治 l² 战役 5 条 3h 超时的 4-worker 挤单卡问题）
- 幂等：manifest.csv 记账（12 列 schema 同 l² 时代），中断后重跑自动跳过 success 行
- 看门狗：帧数停滞 `--stall-minutes`（默认 120）判死锁击杀；mix 超时默认 24h（f2≈6.6 万
  粒子，f4 基准 2.6h 的 5~6 倍量级）；预期每条 10~20h（V100 级）
- gen 产物自动归位 DEM-Data/{normal,dualSize,dualDensity}/SUPMixer_{,dualsize,dualdensity}_f2se000.csv
- 脚本会 sed 补丁 Part2 源内硬编码的 /home/huyuze/ 路径 → 本仓库绝对路径
  （补丁-编译-存档-还原串行，源码零残留）

## 验收标准

- manifest：gen 3 success + mix 15 success
- 每条 mix：SUPMixerOutput_*/ 内 mixer_output_*.csv 共 3135 帧 + kinetic_energy_history.csv
  （3101 行）+ simulation_statistics.txt（Simulation Time: 3.1 s，Real-time Factor 非零）
- 归档惯例：manifest 尾列 note 记补跑来源；exe/input/model sha 三列齐全

## 相关档案（本机 D 盘）

- `D:\Research\DEM-Engine\analysis\L2_WORK_RECORD_AND_LOSS_INVENTORY_20260916.md`
  （F2 作废损失清单 + l² 修复规格 §2 + 批处理教训）
- `D:\Research\DEM-Engine\analysis\l2_fix_relocalization_20260917\`（四闸验证证据）
