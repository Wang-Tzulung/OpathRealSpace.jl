# 实空间计算 {#realspace-1}

在核间距为 1.4 bohr 的 H₂ 中，最小轨道模型有 4 个行列式，最低一级高斯云有 196 个。让两个电子在更大的空间里运动，能量会改变多少？

先用[同一个分子比较两种表象](getting_started/)，再分别查看[高斯基与热迹](guide/cloud/)、[短程桥与有符号转移](guide/bridges/)和[力估计](guide/forces/)。

## 按物理量选择入口 {#realspace-2}

| 目标 | 入口 | 结果 |
|:--|:--|:--|
| 投影空间的能级 | `cloud_spectrum(mol)` | `energies` 含核间排斥能，单位 Ha |
| 基态能或有限温内能 | `lrfep_solve(problem)` | `LRFEPSolution` |
| 两种表象的能量差 | `opath_solve(problem; strategy=:both)` | `solution.details.energy_difference` |
| 给定转移矩阵的迹 | `run_lrfep_cloud_loop_sampler(K, P)` | `Z_est` 与 `Z_exact` |

[数值验证](reference/validation/)比较不同基组的结果，[API 参考](reference/api/)列出输入参数与返回值。
