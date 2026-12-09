# analysis/：SUP 仿真批处理与后处理脚本

这些 Python 脚本是本 fork 自己加的，上游 DEM-Engine 没有。2026-12 整理时从仓库根目录统一移到这里，脚本内容基本未改。

## 运行方式

在仓库根目录运行：

```bash
python3 analysis/<脚本名>.py [参数]
```

- 批处理脚本按自身位置推算仓库根（`Path(__file__).resolve().parent.parent`），在哪个目录运行都可以。
- 后处理和 ML 脚本按当前工作目录读写 `sta_results/`、`extended_features_results/` 等目录。它们原来在仓库根运行，现在仍应在仓库根运行。
- 有些脚本写死了旧机器的绝对路径，例如 `/root/...` 和 DEM-Data 的位置。换机器运行前要先检查。

## 脚本分组

**仿真批处理**：改参数、编译并运行 `src/demo/SUPdemo_*`

| 脚本 | 作用 |
|---|---|
| `run_bulk_density_batch.py` | 批量运行 SUPdemo_BulkDensity（scale × cohesion × force_index） |
| `run_compress_batch.py` | 批量运行 SUPdemo_BulkCompress |
| `sta_mixer_batch.py` | 批量运行 SUPdemo_Mixer_Part2；编译串行执行，仿真可选并行 |
| `sta_mixer_f2_batch.py` | F2 批次：3 种类型 × f2 × 5 档 se，带 manifest 记账、看门狗和力模型哈希校验，详见 `README_F2_GENESIS.md` |

**Mixer 后处理**：读取 `SUPMixerOutput_*/mixer_output_*.csv`

| 脚本 | 作用 |
|---|---|
| `sta_mixer_velocity_value.py` | 预处理：给输出 CSV 补 velocity 列，支持 GPU/CPU |
| `sta_mixer_energy&torque.py` | 提取并比较动能、扭矩、配位数，结果写到 `sta_results/` |
| `sta_mixer_energy&torque_chart.py` | 画动能和扭矩对比图 |
| `sta_mixer_lacey_index.py` | 计算 Lacey 混合指数，并做多目录对比 |
| `sta_mixer_velocity_distribute.py` | 速度分布分析 |
| `sta_other_info.py` | 扩展动力学特征，结果写到 `extended_features_results/` |
| `verify_postprocessed_ke.py` | 核对两份动能是否一致：总动能应等于平动动能加转动动能 |

**ML 预测器**：基于后处理特征

| 脚本 | 作用 |
|---|---|
| `gt_predictor_v13.py` / `run_gt_v13.py` | V13 GT 预测器及其运行脚本；`--compare_v12` 依赖 `unified_predictor_v12`、`run_predictor_v12`，这两个文件不在仓库里 |
| `seed_sweep_se020_v14.py` | V14 SE020 种子搜索；依赖 `run_predictor_v14`、`unified_predictor_v14`，这两个文件不在仓库里 |
| `visualizer_v14.py` | V14 结果可视化 |

**分类数据集与模型**：表面能和材料类型分类，含 INFO6105 期中数据集

| 脚本 | 作用 |
|---|---|
| `sta_xx.py` / `sta_xx_multi.py` | 原始 CSV 经逐帧速度 PDF 生成分类数据集，后者支持多目录 |
| `sta_xxxx.py` | 数据集 2：Standard 对 SizeDiff |
| `sta_xxx.py` | 5 种监督学习算法对比 |
| `03_run_ann_only.py` | MLP 架构与超参数分析 |
| `generate_midterm_dataset.py` | 生成期中数据集，用于跨材料的表面能分类 |
| `sta_x.py` | 生成 Assignment2 困难模式数据集 |

**跨级验证**：sup3 新增，配合 `src/demo/SUPval_XLevel.cpp`

| 脚本 | 作用 |
|---|---|
| `sup_xlevel_queue.py` | 远端运行队列：suite m1/m2/m3（跨级 1\|2，另跑 lp0 对照和纯级 1\|1、2\|2 参考）和 r1（BulkDensity、Repose、Mixer_Part2 单级回归）；每卡同时只跑 1 条，带 sha12 守卫、manifest 和看门狗 |
| `sup_xlevel_analyze.py` | 后处理：`summary`、`m1`（P、L*、E* 守恒表）、`m2`（φ、Z、σ、K0 分层剖面，可拼接纯级参考）、`m3`（u_θ(z)、ω(z)、μ_eff）、`compare OLD NEW`（新旧单级 demo 输出对比）；只依赖 numpy |

## sup3 远端部署与验证（VERSION_261208）

V100 是 sm_70，必须用 **CUDA 12.x**：CUDA 13 的架构表不含 70（见 `cmake/CudaSupportedArchitectures.cmake`）。

```bash
git clone <repo> DEM-Engine-sup3 && cd DEM-Engine-sup3 && git switch sup3
cmake -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=70 \
      -DCMAKE_CUDA_COMPILER=/usr/local/cuda-12.x/bin/nvcc -S . -B ../_build_sup3
ninja -C ../_build_sup3
sha256sum src/kernel/DEMUserScripts/ForceModelSUP.cu ../_build_sup3/kernel/DEMUserScripts/ForceModelSUP.cu
# 两个 sha12 都应为 304a0d224ff5；二进制运行时 JIT 的是 build 目录里那份
```

1. **R0 单接触复现**：
   ```bash
   ../_build_sup3/bin/SUPtest_SingleContact B.csv 50 src/kernel/DEMUserScripts/ForceModelSUP.cu B 2
   python3 analysis/sup_singlecontact_check.py B.csv --model new --roll-mode B --lpair 2
   ```
   预期 REG 214/214、NEW 50/50。CSV 与本机归档 `~/research/suptest_archive/v261208_304a0d224ff5/B/B.csv` 比较，
   相对差应 ≤1e-6。该归档不在仓库内，需要手动拷到远端。
2. **R1 单级回归**：只和远端保留的旧数据比，不重建旧数据。
   ```bash
   python3 analysis/sup_xlevel_queue.py --build ../_build_sup3 --suite r1 --seeds 1 --devices 0,1 \
       [--l 4] [--mixer-in DEM-Data/normal/SUPMixer_f4se000.csv]
   python3 analysis/sup_xlevel_analyze.py compare <旧输出目录> ../_build_sup3/xlevel_runs/r1/<tag>
   ```
   旧数据是 261204 物理：没有滚阻、有 0.1R 截断、墙侧力矩也不同。所以差异只用于说明变化，不作为判据。
3. **R2 跨级验证**：
   ```bash
   python3 analysis/sup_xlevel_queue.py --build ../_build_sup3 --suite m1 m2 m3 --devices 0,1 --dry-run
   tmux new -s xl 'python3 analysis/sup_xlevel_queue.py --build ../_build_sup3 --suite m1 m2 m3 --devices 0,1 2>&1 | tee xl.log'
   python3 analysis/sup_xlevel_analyze.py m1 ../_build_sup3/xlevel_runs/m1/*/
   python3 analysis/sup_xlevel_analyze.py m2 .../m2/m2_l12_s1 --ref-a .../m2/m2_l11_s1 --ref-b .../m2/m2_l22_s1
   python3 analysis/sup_xlevel_analyze.py m3 .../m3/m3_l12_s1
   ```
   - M1 判据：dP 和 dL* 应与纯级参考处在同一噪声量级，lp0 对照的 dL* 应明显更大。普通 L 跨级时本来就不守恒，这一项不作判据。
   - M2/M3 判据：界面附近与拼接参考的偏差，不超过 3 个种子间离散的 2 倍。
   - 规模用 SUPval_XLevel 默认值（M1 2000 颗，M2 32×32×60 d0，M3 环宽 16 d0）；可用 `--xl-args "..."` 覆盖。
4. 本机 RTX 4060 smoke 参考（几百颗，2026-12-09）：每条约 130–200 s，其中 JIT 约 80 s。
   M1 dP 5e-8、dL* 6e-6；M3 μ_eff ≈ 0.35。
