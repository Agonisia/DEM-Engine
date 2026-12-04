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
