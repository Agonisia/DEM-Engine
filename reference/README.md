# reference/ — 只读参考源码（不参与编译）

本目录的文件不会被 CMake、jitify 或任何 demo 读取，仅供对照 SUP 力模型的推导与历史版本。

| 文件 | 来源 | 说明 |
|---|---|---|
| `ForceModelSUP_0826.cu` | genesis 根目录（`dccad7b9`） | SUP 力模型 VERSION_250826 快照，早于 260914 的 l³→l² 力矩修正。现行版本在 `src/kernel/DEMUserScripts/ForceModelSUP.cu` |
| `liggghts/normal_model_simplifiedJKR_scaling.h` | genesis `data/`（`dccad7b9`） | LIGGGHTS 带 SUP 缩放的简化 JKR 法向模型 |
| `liggghts/tangential_model_history_simplifiedJKR_scaling.h` | 同上 | LIGGGHTS 带 SUP 缩放的切向历史模型 |
| `liggghts/rolling_model_cdt_scaling.h` | 同上 | LIGGGHTS 带 SUP 缩放的 CDT 滚动阻力模型 |

## 许可

`liggghts/*.h` 来自 LIGGGHTS®（DCS Computing GmbH / JKU Linz），按 **GNU GPL v2 或更高版本** 发布，文件头保留了原版权与许可声明。
它们与 DEME（BSD-3-Clause）的代码没有任何编译或链接关系，只作为阅读参考保存在仓库里。若将来要公开发布本 fork，请先确认是否保留这些文件。

## 与 DEME 3.2 的接口差异（迁移备忘）

DEME 2.1 的力模型有一个“只产生力矩的伪力”输出变量（`torque_` + `only_force`，3.2 起该标识符一出现在力模型源码中即报错）。
3.2 改为全局系直接力矩 `A_only_torque` / `B_only_torque`（N·m），并另有 `A_only_force` / `B_only_force`。
`ForceModelSUP_0826.cu` 仍按 2.1 接口书写，**不能**直接在 3.2 上运行；换算方法见现行 `ForceModelSUP.cu` 文件头 VERSION_261204。
