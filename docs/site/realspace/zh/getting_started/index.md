# 氢分子的两种表象 {#getting_started-1}

## 准备计算 {#getting_started-2}

将 Opath.jl、OpathFrontend.jl 和 OpathRealSpace.jl 放在同一父目录，使用 Julia 1.10 或更高的 1.x 版本。安装脚本核对两个依赖的包标识，并把本地路径写入 Manifest。

<<< ../../../../shared/realspace/setup.sh

## 固定几何与自旋 {#getting_started-3}

取核间距 1.4 bohr，上下自旋各一个电子。前端构造分子并定义 `LRFEPProblem`。加载实空间包后，分子问题可以调用高斯云求解器。三个包共用根包的 `opath_solve` 函数。

<<< ../../../../shared/realspace/h2.jl

第 0 级的轨道能量估计为 −1.061224379 Ha，高斯投影能量为 −1.151816790 Ha。前者减后者，得到 +0.090592411 Ha。两者都包含相同的核间排斥能，使用的有限基组不同。判断差异来源时，先对照[两种表象的能级](../guide/cloud/)。

## 选择表象 {#getting_started-4}

- `:orbital` 使用轨道模型。`:realspace` 接受裸核和局域有效芯势。
- `:both` 在 `solution.details` 中保留两个结果。零温局域赝势体系以实空间结果为主，其他情形以轨道结果为主。
- 取 `rep=:auto` 时，零温局域赝势体系若满足规模限制，可自动选择实空间。正温、裸核、非局域赝势以及只提供 ISDF 积分的输入默认走轨道路线。

对 `opath_solve(problem)` 传入 `strategy` 可显式指定表象。直接给分子引擎选择求解方法时使用 `tier`。
