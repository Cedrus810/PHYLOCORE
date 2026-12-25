# PHYLOCORE 当前研究状态

**更新日期：** 2026-12-25  
**代码版本：** 0.2.0 候选版本  
**阶段判断：** 0.2.0 候选版本已完成并验证；CPU 正确性、工程化、流式树系综、基础指标和首批性能优化已落地，强基线对比与后续算法研究仍待建设。

## 1. 当前结论

PHYLOCORE 已从设计阶段进入可运行实现阶段，具备一条端到端主线：

```text
Alignment → SitePatternTable → DistanceMatrix → NJ/UPGMA
                                 ↓
                         Bootstrap → Tree ensemble → Consensus
                                 ↓
                         Fixed-topology LS/WLS/NNLS
```

当前版本适合作为独立 CPU 数值内核和 PHYLIP 差分基线，不适合直接宣称以下能力：

- 高性能或可扩展到大规模 taxa；
- CUDA/SIMD 加速；
- quartet/triplet 指标和 TreeDist/tqDist 自动差分；
- 分子钟或连续性状推断；
- 稳定的公开 C++ API/ABI；
- 相对现代竞争软件的性能优势。

## 2. 已实现内容

| 模块 | 当前实现 | 主要证据 |
|---|---|---|
| 基础数据对象 | `TaxonTable`、`Alignment`、`SitePatternTable`、packed `DistanceMatrix`、`Tree` | `include/phylocore/types.hpp`、`src/types.cpp` |
| 序列与树 I/O | FASTA、顺序/交错 PHYLIP、带引号标签的 Newick、距离矩阵文本 I/O | `src/io.cpp`、`tests/io_tests.cpp` |
| 位点模式 | 分区感知的列模式压缩、权重、原始位点映射 | `src/patterns.cpp` |
| DNA/RNA 距离 | p、JC69、经典 K80、PHYLIP Kimura、F84、TN93、LogDet | `src/distance.cpp` |
| 蛋白质距离 | JTT、DCMut/Dayhoff PAM；歧义与缺失状态处理 | `src/protein_distance.cpp`、`src/protein_models.cpp` |
| 建树 | 确定性 canonical NJ、可选 exact dynamic NJ、BIONJ、加权簇 UPGMA | `src/tree.cpp` |
| 重采样 | 压缩模式权重上的 IID site bootstrap、独立 replicate 随机流、metadata 输出 | `src/patterns.cpp`、`src/main.cpp` |
| 树系综 | split 提取、在线加权 accumulator、split support、strict/majority consensus、RF/weighted RF、`treedist` CLI | `src/ensemble.cpp`、`src/metrics.cpp`、`include/phylocore/metrics.hpp` |
| 枝长拟合 | 固定拓扑 LS/WLS、稀疏观测、matrix-free LSQR、active-set NNLS、KKT 诊断、对距离的隐式微分（JVP/VJP） | `src/operators.cpp`、`src/optimize.cpp` |
| 拓扑搜索 | 精确/增量 NNI；无根二叉树精确/增量 SPR、split 去重、低秩更新、下界剪枝和 CLI | `include/phylocore/search.hpp`、`src/search.cpp`、`src/spr.cpp`、`tests/search_tests.cpp` |
| CLI | `distance`、`build`、`fit`、`bootstrap`、`consensus`、`treedist` | `src/main.cpp` |
| 公共 API | 统一总头文件、编译期版本信息、`--version`、静态库与头文件安装 | `include/phylocore/phylocore.hpp`、`include/phylocore/version.hpp.in`、`CMakeLists.txt` |
| API 文档与示例 | 所有权、异常、标签、缺失值、数值语义和可编译最小示例 | `docs/API.md`、`examples/` |
| 工程与测试 | GitHub Actions、模块化测试、随机树/标签/缺失/Bootstrap property tests | `.github/workflows/ci.yml`、`tests/` |
| Benchmark | 可选 benchmark target、确定性合成数据、JSON/CSV、SHA256、阶段计时和峰值 RSS | `benchmarks/`、`docs/validation/BENCHMARKS.md` |
| 性能优化 | DNA 距离最高 22.9×；NJ/UPGMA 2.3–3.2×；拟合 15–26×；TN93 1.70×；NNI 2.58–2.88×；SPR 1.30×（N=12） | `src/distance.cpp`、`src/tree.cpp`、`src/operators.cpp`、`src/search.cpp`、`src/spr.cpp`、`docs/validation/PROFILING_DECISION.md` |
| 发布 | 0.2.0 静态 CPU CLI、版本化 tar.gz、API/Release Notes、校验和、安装/卸载脚本 | `CMakeLists.txt`、`cmake/Release.cmake`、`packaging/`、`docs/RELEASE_NOTES.md` |

## 3. 验证状态

2026-12-25 在当前工作区重新执行：

### 3.1 Release 构建与测试

```text
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DPHYLOCORE_STATIC_LINK=ON -DPHYLOCORE_BUILD_TESTS=ON \
  -DPHYLOCORE_BUILD_BENCHMARKS=ON -DPHYLOCORE_BUILD_EXAMPLES=ON
cmake --build build -j2
ctest --test-dir build --output-on-failure
```

结果：

```text
1/5 core_tests          Passed
2/5 cli_smoke           Passed
3/5 phylip_differential Passed
4/5 benchmark_smoke     Passed
5/5 example_smoke       Passed
100% tests passed
```

### 3.2 Sanitizer 测试

```text
ctest --test-dir build-sanitize --output-on-failure
```

结果：4/4 通过（core、CLI、PHYLIP differential、example）。

### 3.3 PHYLIP 3.697 差分

```text
f84: max_abs_delta=4.844e-07
phylip-k80: max_abs_delta=3.985e-07
jc69: max_abs_delta=3.673e-07
logdet: max_abs_delta=2.77e-07
jtt: max_abs_delta=3.6044e-07
pam: max_abs_delta=2.372e-07
NJ: max_path_delta=1e-05
UPGMA: max_path_delta=4e-06
FITCH: max_path_delta=6.9e-05
FITCH: normalized_ssq_delta=2e-06
PHYLIP differential checks passed
```

### 3.4 静态发布形态

```text
build/phylocore: ELF 64-bit LSB executable, x86-64, statically linked, stripped
ldd: not a dynamic executable
```

`ldd` 对静态二进制返回退出码 1 是预期行为，不是链接失败。

### 3.5 初步性能观察

使用合成的同源序列（共同祖先序列上约 5% 替换）、`L=1000`、K80、单进程 Release CLI：

| taxa N | distance | NJ |
|---:|---:|---:|
| 128 | 0.055 s | 0.012 s |
| 256 | 0.167 s | 0.040 s |
| 512 | 0.673 s | 0.230 s |
| 1024 | 2.657 s | 1.477 s |

`N=128`、10 个 NJ Bootstrap replicate 的端到端时间约 0.425 s。

这些数字只是当前机器上的探索性单次测量，不是正式 benchmark，也不能用于性能主张。正式结论需要固定硬件、编译器、线程、输入 hash、重复次数、峰值内存和阶段计时。

### 3.6 针对性边界检查

```text
未知 CLI 选项：现在返回 exit 1，并报告 unknown option for <command>。
重复距离标签：现在由距离矩阵解析层直接拒绝。
统一 API 头文件：include/phylocore/phylocore.hpp 已存在并通过测试编译。
CI 配置：.github/workflows/ci.yml 已存在，覆盖 Release、Sanitizer、差分、静态链接和安装验证。
benchmark 目录：benchmarks/ 已存在，Release CTest 包含 benchmark_smoke。
测试结构：core_tests.cpp 已拆分为模块，并加入 4 组 property tests。
API 文档与示例：docs/API.md 和 examples/minimal.cpp 已存在并通过 example_smoke。
Bootstrap 内存路径：src/main.cpp 逐树写入并更新 TreeEnsembleAccumulator，不再保存 vector<Tree>。
```

这些结果直接对应 `NEXT_STEPS.md` 的 P0/P1 优先级。

### 3.7 安装与公共 API 验证

执行 `cmake --install build --prefix <tmp>` 后，使用仅安装路径中的头文件和
`libphylocore_core.a` 独立编译并运行了 API smoke program，输出：

```text
PHYLOCORE 0.2.0
0.2.0 4 3 0 2 0
```

API smoke 同时调用 `spr_moves` 和 `spr_search_incremental`。同时重新生成 0.2.0 版本化发布包，归档
SHA256 校验和包内 `verify.sh` 均通过；静态包安装/卸载、API/Release Notes 安装和 CMake
安装后 API smoke program 均通过。

### 3.8 Benchmark 基线

启用 `PHYLOCORE_BUILD_BENCHMARKS=ON` 和 `PHYLOCORE_BUILD_EXAMPLES=ON` 后，Release
CTest 为 5/5 通过，Sanitizer CTest 为 4/4 通过。完整合成数据 suite 共 30 个用例，Quick suite 共 20 个用例，连续两次运行的
输入和结果 SHA256 完全一致。

代表性单次结果：

| 用例 | 中位耗时 |
|---|---:|
| DNA N=128 TN93 | 14.640 s |
| DNA N=512 LSQR | 27.741 s |
| DNA N=512 NNLS | 43.655 s |
| DNA N=2048 K80 | 15.668 s |
| DNA N=2048 NJ | 18.002 s |
| DNA N=2048 UPGMA | 16.251 s |

详细环境、用例和解释见 [`validation/BENCHMARKS.md`](validation/BENCHMARKS.md)。
当前结果只用于确定 profiling 优先级，不作为性能主张。

Step 7C 已预计算 pair/LCA：N=128/512 的 LSQR/NNLS 中位耗时下降约 15–26×，
所有 benchmark 输入/结果 SHA256 与优化前一致。详见
[`validation/PROFILING_DECISION.md`](validation/PROFILING_DECISION.md)。

Step 7D 将 TN93 概率计算改为 scaling-and-squaring 矩阵指数，N=128 中位耗时从
12.820 秒降至 7.531 秒（1.70×），5 组独立 uniformization 回归通过。

Step 7A 为 DNA 简单距离增加 bit-packed 快速路径，N=2048 K80 从 12.218 秒降至
0.534 秒（22.89×），所有 benchmark 结果 SHA256 保持一致。

Step 7B 将 NJ 改为增量 row sums，并移除 UPGMA 的无用行和计算；N=2048 NJ/UPGMA
分别从 10.606/10.236 秒降至 4.185/3.188 秒。随机标量参考拓扑和路径差分通过。

Step 8 增加稀疏观测构造和有限差分研究测试；N=512、80% 缺失稀疏 NNLS 比稠密快 5.52×，
原有 benchmark 结果 SHA256 全部不变。

NNI 增量评分已接入：活跃集不变时用中心边路径系数的低秩更新，活跃集变化或数值异常时
回退精确拟合；无约束最小二乘下界用于剪枝不可能改进的候选。N=64/128 上相对精确 NNI
分别约 2.58×/2.88×，结果 SHA256 一致。详见 [`validation/NNI.md`](validation/NNI.md)。

SPR 精确/增量搜索已接入：无根二叉树的不同邻居数为 `2(n-3)(2n-7)`，包含 NNI 邻域并按
split 去重；增量路径对变化 split 使用 Woodbury 低秩正规方程更新，并用无约束下界剪枝。
N=12 Quick benchmark 精确/增量约 0.045/0.035 s（1.30×），结果 SHA256 一致。详见
[`validation/SPR.md`](validation/SPR.md)。

BIONJ 已按 Gascuel/ape 公式实现，随机标量参考的拓扑和路径差分通过；N=2048 BIONJ
约 9.766 秒，相对 NJ 约 3.24×。详见 [`validation/BIONJ.md`](validation/BIONJ.md)。

Dynamic NJ 已改为 bin-pair 最小堆精确剪枝，并在退化矩阵上自适应回退到 canonical
稠密扫描。固定 CPU 交替基准显示，N=128/512/2048 相对旧 Dynamic NJ 分别约
1.84×/2.01×/1.62×，结果 SHA256 一致；N=128/512 仍略慢于 canonical NJ，N=2048
处于同一量级但无稳定胜出，因此保留为可选研究模式。详见
[`validation/DYNAMIC_NJ.md`](validation/DYNAMIC_NJ.md)。

### 3.9 树系综指标验证

- 4-taxon 显式 RF/weighted RF oracle 通过。
- 多分叉、标签置换、terminal branch、对称性和随机树性质测试通过。
- `treedist` RF/normalized/weighted-rf CLI smoke 通过。
- consensus `--support-output` TSV 导出通过。
- 精确定义见 [`validation/TREE_METRICS.md`](validation/TREE_METRICS.md)。

### 3.10 Dynamic NJ bin-pair 精确剪枝验证

- 4–64 taxa 随机矩阵、65/80 taxa 堆路径随机矩阵与 canonical NJ 差分通过；
- 6/10/20/65 taxa 全零矩阵覆盖 tie-breaking 和自适应回退；
- 固定 CPU 20、每个程序内部重复 5 次、交替运行 3 轮的结果 SHA256 全部一致；
- Release CTest 5/5、Sanitizer CTest 4/4、PHYLIP differential 通过；
- 新实现相对旧 Dynamic NJ 加速，但尚未证明稳定快于 canonical NJ。

### 3.11 流式树系综验证

- 随机树系综、加权、标签重排、零权和空系综测试通过。
- accumulator 与批量 consensus 在 majority/strict 下结果一致。
- Bootstrap 相同 seed 的 `trees.nwk`、`consensus.nwk` 和 `metadata.json` 完全一致。
- 4-taxon 合成输入上，B=10 与 B=5000 的子进程峰值 RSS 均为 14368 KiB；
  该结果说明当前小规模用例没有随 replicate 数线性增长，但不代表唯一 split 很多时的最坏情况。

### 3.12 正确性修复与求解器更换

2026-12-24 审查后修复 7 处结果错误，每处都有先失败、后通过的回归测试；清单见
[`RELEASE_NOTES.md`](RELEASE_NOTES.md) 第 4 节。涉及 interleaved PHYLIP 读取、无约束
Fitch-Margoliash 拟合、degree-2 根的 adjoint 与枝长、`U` 的处理、DNA 模型的字母表检查和
Bootstrap metadata。

同日第二轮：

- LSQR 停止条件、重复序列下的 NNLS、F84 极端频率、Newick 精度、不对称矩阵和不缩进的
  interleaved PHYLIP 均已修复。
- NNLS 改为 active-set，与 6 taxa 全枚举 oracle 一致；N=512 从 12 s 未收敛降到 0.19 s，
  N=2048 约 13 s。
- 新增 NNI 拓扑搜索；8 组 N=20 数据的最终 SSQ 与 PHYLIP `fitch` 自带搜索一致，见
  [`validation/NNI.md`](validation/NNI.md)。
- 新增 `FitSensitivity`，JVP 与 `fit_branches` 的有限差分一致，VJP 与 JVP 内积一致。
- 第三轮自查新代码：缺失距离导致枝长不可识别时改由 active-set 直接求解；修正梯度舍入误差界；
  修复 `unroot` 在没有无标签内部节点时的越界。
- 模糊测试（临时程序，未入库）：13.7 万次随机 PHYLIP 排版往返零错误；11.6 万次损坏输入只产生
  `phylocore::Error`；26 万次含缺失、重复 taxa 和错误拓扑的拟合全部收敛。
- 合并 `metrics.cpp`/`ensemble.cpp` 的重复 split 函数和 `distance.cpp` 的三份 pair 计数循环。
- 临时目录验证：Release CTest 5/5、Sanitizer CTest 4/4、PHYLIP differential、发布包
  `verify.sh` 通过。NNI 增量评分和精确/增量 SPR 加入后已重新执行上述验证。

### 3.13 NNI 增量评分验证

- N=6/9/14 随机距离、缺失距离、LS/FM 目标和多起点与精确 NNI 差分通过；
- 强制覆盖低秩评分、无约束下界剪枝、精确回退和候选计数；
- 无约束拟合保留 LSQR 精确路径；
- Release CTest 5/5、Sanitizer CTest 4/4、PHYLIP differential 通过；
- N=64/128 benchmark 结果 SHA256 与精确 NNI 完全一致。

### 3.14 SPR 精确搜索验证

- N=4/5/9 邻居数、拓扑唯一性、NNI 子集和总枝长保持通过；
- 非法边、错误分量目标和多分叉树拒绝测试通过；
- N=10 可加距离上 LS/FM 均一步恢复真树；
- N=6 全部 105 个拓扑枚举和 N=8 缺失距离局部最优检查通过；
- CLI `--search spr` smoke 通过。

### 3.15 SPR 增量评分验证

- N=6/8/10 随机距离、缺失距离、LS/FM 目标和多起点与精确 SPR 差分通过；
- 强制覆盖低秩评分、无约束下界剪枝、精确回退和候选计数；
- 无约束拟合保留 LSQR 精确路径；
- N=12 Quick benchmark 结果 SHA256 与精确 SPR 完全一致，约 1.30×。

## 4. 主要限制与风险

1. **文档漂移**：原始设计文档的头部状态已落后于实现；现已由本文档和文档导航统一说明。
2. **流式处理仍有边界**：Bootstrap 已逐树在线累计；`consensus` 子命令仍批量读取树文件，accumulator 最坏内存随唯一 split 数增长。
3. **Benchmark 强基线尚未接入**：已有独立 target、JSON/CSV、SHA256 和峰值 RSS，但还没有真实数据、FastME、DecentTree/anjl、TreeDist/tqDist 的自动对比。
4. **性能优化仍有限**：已完成 DNA bit-packed、NJ 增量行和、UPGMA 热路径、pair/LCA 缓存、TN93 矩阵指数、稀疏观测和 Dynamic NJ bin-pair 剪枝；Dynamic NJ 尚未稳定快于 canonical NJ，SIMD dispatch 和 CUDA 尚未实现，详见 [`validation/PROFILING_DECISION.md`](validation/PROFILING_DECISION.md)。
5. **公开 API 尚未稳定**：已有统一总头文件、版本查询、API 文档和最小示例，但仍缺少 ABI 策略和跨版本兼容承诺。
6. **输入边界仍需扩充测试**：未知 CLI 选项和重复距离标签已修复，并加入 property tests；极端数值、复杂 Newick、非整数 site weight 的 bootstrap 语义等仍缺少系统测试。
7. **树系综能力仍有限**：已有在线 split support、consensus、RF 和 weighted RF，但没有 quartet/triplet，也尚未接入 TreeDist/tqDist 自动差分。
8. **拟合仍主要面向稠密距离**：已支持稀疏观测、NNI 增量评分和精确/增量 SPR，但面向真实稀疏距离的工作流仍待研究。
9. **可微优化只覆盖固定拓扑**：已有 `FitSensitivity` 的 JVP/VJP；活跃集切换处只有单侧导数，尚无批量接口和下游应用验证。
10. **算法范围仍有限**：BIONJ、dynamic NJ 精确剪枝、精确/增量 NNI 和精确/增量 SPR 已实现；clock、PIC/BM/OU、gendist 尚未实现，dynamic NJ 相对旧实现有收益但尚未稳定胜过 canonical NJ。

## 5. 文档与代码的对应关系

- 用户可见功能以 `README.md` 为准。
- 当前完成度、验证结果和限制以本文档为准。
- 长期算法方向以 `PHYLOCORE_Project_Design.md` 为准，但其中未标注“已实现”的内容均视为设计目标。
- 后续执行顺序以 `NEXT_STEPS.md` 为准。
- 当前多步实施计划、依赖和决策门以 `EXECUTION_PLAN.md` 为准。
