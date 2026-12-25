# PHYLOCORE 后续多步执行计划

**更新日期：** 2026-12-25  
**适用阶段：** 0.2.0 候选版本发布与后续研究路线  
**依据：** [`RESEARCH_STATUS.md`](RESEARCH_STATUS.md) 与 [`NEXT_STEPS.md`](NEXT_STEPS.md)

## 0. 当前基线

已经完成：

- CPU 距离、NJ/UPGMA、Bootstrap、consensus、固定拓扑 LS/WLS/NNLS；
- PHYLIP 3.697 差分基线；
- 统一公共头文件 `phylocore/phylocore.hpp` 和版本信息；
- CLI 未知选项拒绝、距离矩阵重复标签拒绝；
- Release、Sanitizer、静态发布包和安装后 API smoke 验证。
- 可选 Benchmark target、确定性合成数据、JSON/CSV 输出、30 个 full suite 和 20 个 quick suite 用例。
- GitHub Actions、模块化测试、4 组 property tests、API 文档和可编译示例。
- `TreeEnsembleAccumulator`、在线 split support、流式 Bootstrap 和 metadata 输出。
- RF、normalized RF、weighted RF、`treedist` CLI 和 split support 导出。
- 重复 Benchmark 与 profiling 决策：先优化拟合算子，再处理 TN93、距离和 NJ。
- Dynamic NJ bin-pair 精确剪枝与自适应回退；相对旧实现加速，但默认仍为 canonical NJ。

尚未完成：

- 真实数据与强基线 benchmark；
- `consensus` CLI 的流式读取；
- TreeDist/tqDist 等树系综强基线；
- SIMD、CUDA、分子钟和连续性状；NNI 精确/增量评分和 SPR 精确/增量评分已完成；
- Dynamic NJ 相对 canonical NJ 的稳定性能胜出。

## 1. 执行规则

1. 每次只推进一个主要步骤，保持 Release、Sanitizer、PHYLIP differential 全绿。
2. 每个步骤完成后更新 `RESEARCH_STATUS.md`，并记录实际验收结果。
3. 性能优化必须先有 baseline、误差容限和回退开关。
4. 在 Step 6 决策门之前，不启动 SIMD、动态 NJ 或 CUDA 实现。
5. 在 Step 3/4 完成前，不宣称 Bootstrap 是 streaming。
6. 在强基线对比完成前，不宣称性能优势或方法创新。

## 2. 多步计划

### Step 1：建立 Benchmark 与 Profiling 基线（已完成 2026-12-24）

**依赖：** 无  
**目标：** 让后续优化可测量、可复现、可比较。

主要工作：

- 新增 `benchmarks/` 和独立 CMake benchmark target。
- 覆盖 distance、NJ、UPGMA、LSQR、NNLS、Bootstrap 端到端。
- 生成可复现合成数据：共同祖先序列、固定突变率、缺失率和随机种子。
- 记录 N/L/P、模型、输入 SHA256、编译器、CPU、线程数和构建配置。
- 分阶段输出 wall-clock、pairs/s、replicates/s、峰值 RSS 和结果 checksum。
- 结果写入 CSV 或 JSON。
- 先接入 PHYLIP 作为参考；FastME、DecentTree/anjl 作为后续强基线。

交付物：

- benchmark 可执行文件和一条命令可运行的 runner；
- 至少一组 N=128/512/2048 的稳定基线结果；
- `docs/validation/BENCHMARKS.md`，说明口径和限制。

验收：

- 同一输入重复运行可复现；
- 能分别报告 distance、NJ、fit、bootstrap 阶段耗时；
- 记录峰值内存和结果 checksum；
- 不以单次运行数字作性能结论。

**暂停条件：** 如果 benchmark 结果无法复现，先修复数据生成、计时和输出口径，不进入优化。

---

### Step 2：工程与测试加固（已完成 2026-12-24）

**依赖：** Step 1  
**目标：** 形成稳定的开发门槛，降低后续重构风险。

主要工作：

- 增加 CI：Release 构建、CTest、Sanitizer、静态链接检查。
- 将 `tests/core_tests.cpp` 按模块拆分，保留统一 CTest 入口。
- 增加 property tests：
  - 随机小树与显式路径矩阵对照；
  - 随机标签置换；
  - 随机缺失模式；
  - 随机距离矩阵的 NJ/UPGMA 不变量。
- 增加 CLI golden tests 和错误路径 tests。
- 明确非整数 `site_weights` 的 Bootstrap 语义。
- 编写 `docs/API.md`：所有权、异常、标签顺序、缺失值、数值语义。
- 增加 `examples/`，并让最小 C++ 示例进入构建或测试。

交付物：

- CI 配置；
- 模块化测试与 property tests；
- API 文档和可编译示例。

验收：

- CI 全绿；
- 每个公开头文件至少有一个编译示例；
- 非法输入在最近边界被拒绝；
- 文档中的“已实现”条目均有测试证据。

---

### Step 3：实现 Online Split Accumulator（已完成 2026-12-24）

**依赖：** Step 2  
**目标：** 在不保存全部树对象的情况下累计 split 支持率和枝长。

主要工作：

- 设计 `TreeEnsembleAccumulator` 或等价类型。
- 支持逐树添加、加权添加、标签重排和 taxon universe 校验。
- 在线维护 split 权重、支持率、平均枝长和 terminal branch 统计。
- 从 accumulator 生成 strict/majority consensus。
- 保持现有 `consensus_tree(vector<Tree>)` 作为 reference 和差分 oracle。
- 增加流式与批量结果的一致性测试。

交付物：

- 公共 accumulator API；
- consensus 核心重构；
- 随机树系综差分测试。

验收：

- 流式与批量 consensus 的 split、支持率、枝长在容差内一致；
- 支持加权树和标签重排；
- 内存随唯一 split 数增长，而不是随全部树对象线性增长；
- 现有 CLI 行为保持兼容。

---

### Step 4：改造 Bootstrap 为流式管线（已完成 2026-12-24）

**依赖：** Step 3  
**目标：** 消除 `std::vector<Tree>` 全量保存。

主要工作：

- Bootstrap 每生成一棵树后立即写入文件并更新 accumulator。
- 定义 failed replicate 的分母策略，默认只统计有效树。
- 为每个 replicate 定义独立随机流，保证并行扩展时结果可复现。
- 输出 metadata：模型、方法、replicates、有效数、失败数、seed、版本、输入 hash。
- 保持 trees.nwk、consensus.nwk 和现有 CLI 参数兼容。
- 增加部分 replicate 失败和输出写入失败测试。

交付物：

- 流式 Bootstrap CLI；
- metadata 输出；
- 内存和一致性测试。

验收：

- 不再保存全部 `Tree` 对象；
- 固定输入下与旧批量实现结果一致；
- 失败 replicate 计数明确且可复现；
- 增加 B 时，树对象内存不线性增长。

---

### Step 5：增加树系综指标（基础完成 2026-12-24）

**依赖：** Step 3；可与 Step 4 并行  
**目标：** 形成基础树系综分析能力。

主要工作：

- 两树 RF distance；
- normalized RF，明确归一化分母；
- weighted RF / branch score；
- split support 导出；
- B×B 距离矩阵的分块或流式输出；
- 与 TreeDist/tqDist 的小规模差分测试。

交付物：

- `include/phylocore/metrics.hpp`、`src/metrics.cpp` 或等价模块；
- CLI `treedist` 命令；
- 差分测试和语义文档。

验收：

- 与 TreeDist/tqDist 在约定语义下一致；
- 明确缺失 split、多分叉、枝长和权重的处理；
- 不在第一版枚举全部 quartet/triplet。

---

### Step 6：Profiling 与优化决策门（已完成 2026-12-24）

**依赖：** Step 1、Step 4、Step 5  
**目标：** 用数据决定先优化拟合、距离还是 NJ。

主要工作：

- 在代表规模上重复运行 benchmark。
- 分别统计 distance、NJ、fit、consensus 的时间和内存占比。
- 分析 N/L/P、缺失率、模型和 Bootstrap B 对瓶颈的影响。
- 建立优化候选清单和预期收益区间。
- 形成书面决策：距离优先、NJ 优先或两者并行。

交付物：

-  profiling 报告；
- 优化顺序决策记录；
- 每个候选的验收指标。

决策规则：

- 若 distance 在多数目标场景占比最高，先执行 Step 7A。
- 若 NJ 随 N 增长明显主导，先执行 Step 7B。
- 若两者都重要，先完成较低风险的距离 tiling/增量行和，再选择激进算法。
当前重复 benchmark 显示 N=512 拟合是最大瓶颈，因此先执行 Step 7C；随后依次执行
Step 7D（TN93）、Step 7A（距离）和 Step 7B（NJ）。详细数据见
[`validation/PROFILING_DECISION.md`](validation/PROFILING_DECISION.md)。

**暂停条件：** 如果没有稳定瓶颈，不进行 speculative optimization。

---

### Step 7C：固定拓扑拟合算子优化（已完成 2026-12-24）

**依赖：** Step 6 决策  
**目标：** 降低 LSQR/NNLS 中重复 LCA 和分配开销。

主要工作：

- 构造 `TreePathOperator` 时预计算 pair 节点对和 LCA。
- forward/adjoint 直接使用预计算结果。
- 保持显式路径矩阵、adjoint inner-product 和 HVP oracle。
- 对 N=128/512 的 LSQR/NNLS 做优化前后对比。

验收：

- 所有 core、property、PHYLIP differential 测试通过；
- 结果树、SSQ、KKT 和迭代行为在容差内保持；
- N=128/512 拟合中位耗时明显下降；
- 保留标量回退路径。

---

### Step 7D：TN93 数值路径优化（已完成 2026-12-24）

**依赖：** Step 7C  
**目标：** 降低每个 pair 的重复矩阵构造和特征分解成本。

主要工作：

- 减少 `tn93_probabilities` 中的重复常数构造。
- 评估更稳定的 4×4 矩阵指数或解析 TN93 转移概率。
- 保持独立 uniformization oracle 和 PHYLIP 差分。

验收：

- TN93 期望计数恢复测试通过；
- 与优化前距离满足约定误差容限；
- N=128 TN93 中位耗时下降。

---

### Step 7A：距离引擎优化（bit-packed 已完成 2026-12-24）

**依赖：** Step 6 选择距离优先  
**目标：** 保持标量语义，获得可复现吞吐或内存收益。

主要工作：

- 先做 pair tile 和内存布局优化。
- 再评估 DNA 2-bit 编码、有效位掩码和 popcount。
- 对加权 pattern 计数做 SIMD capability dispatch。
- TN93、LogDet、蛋白质模型按实际 profile 决定是否单独优化。
- 所有路径保留标量 reference 和运行时回退。

验收：

- 与标量实现满足约定误差容限；
- 随机矩阵和 PHYLIP 差分通过；
- 至少一个代表场景有稳定收益；
- 无收益路径默认关闭。

---

### Step 7B：NJ 加速（增量行和、UPGMA 热路径和 BIONJ 已完成 2026-12-24）

**依赖：** Step 6 选择 NJ 优先  
**目标：** 降低 canonical NJ 的 O(N³) 常数和扫描成本。

主要工作：

- 增量维护 row sums，消除每轮重算。
- 研究 RapidNJ/dynamic NJ 的精确剪枝条件。
- 保持 tie-break、负枝长和拓扑语义。
- BIONJ 作为独立方法实现，不与 canonical NJ 混用。
- 与 DecentTree/anjl、FastME 和 PHYLIP 对比。

验收：

- 与标量 canonical NJ 的随机矩阵差分通过；
- 报告拓扑一致性、吞吐和最坏情况复杂度；
- 精确模式与 heuristic/approximate 模式明确分离。

---

### Step 7B-2：Dynamic NJ bin-pair 精确剪枝（已完成 2026-12-24）

**依赖：** Step 7B  
**目标：** 在保持 canonical NJ 拓扑、路径和 tie-break 的前提下降低 Dynamic NJ 开销。

主要工作：

- 用 bin-pair 最小堆替代每轮行下界排序；
- 维护行和 bin 上界，按距离顺序精确跳过不可能改进的堆分支；
- lazy deletion、定期重建、已检查 pair 重新入堆；
- 退化矩阵超过检查预算后自适应回退到 canonical 稠密扫描；
- 扩展 65/80 taxa 随机差分和 65 taxa 全零回退测试。

验收：

- 优化前后 Dynamic NJ benchmark 结果 SHA256 一致；
- 固定 CPU、交替运行下，N=128/512/2048 相对旧 Dynamic NJ 分别约
  1.84×/2.01×/1.62×；
- Release CTest 5/5、Sanitizer CTest 4/4、PHYLIP differential 通过；
- 默认方法仍为 canonical NJ；Dynamic NJ 尚未证明稳定快于 canonical NJ。

---

### Step 8：算法研究 Spike（稀疏算子、有限差分、NNI/SPR 增量评分已完成 2026-12-25）

**依赖：** Step 6；可与 Step 7 并行  
**目标：** 验证稀疏 matrix-free 拟合和可微优化是否值得成为主线。

主要工作：

- 将 `TreePathOperator` 扩展到稀疏 observation list。
- 保持显式小矩阵 oracle、adjoint inner-product 和 HVP 测试。
- 增加有限差分 JVP/VJP 验证。
- 研究 NNLS 稳定活跃集内的隐式微分。
- 已实现逐候选精确 NNI/SPR 评分，以及活跃集低秩增量评分、无约束下界剪枝和精确回退。

验收：

- 稀疏与稠密小问题结果一致；
- 有限差分梯度在容差内；
- 对不可识别参数和活跃集切换有明确行为；
- 只有出现强基线收益后才扩大研究范围。

---

### Step 9：0.2.0 候选发布（已完成 2026-12-24）

**依赖：** Step 2、Step 4、Step 5，以及 Step 6 的优化决策  
**目标：** 发布一个工程化、可复现、范围清晰的版本。

主要工作：

- 固化 API 语义和版本兼容策略。
- 完成 benchmark、流式 Bootstrap、树系综指标和至少一项优化。
- 更新 README、API 文档、研究状态和发布说明。
- 重新生成静态发布包并验证安装、卸载和 checksum。
- 记录已知限制和未实现功能。

验收：

- Release、Sanitizer、PHYLIP differential 全绿；
- benchmark 可一键复现；
- 发布包校验和安装验证通过；
- 文档与代码一致。

## 3. 里程碑总结

| 里程碑 | 完成标准 |
|---|---|
| M1：可测量 | 已完成：Step 1 benchmark 可复现，full suite 30 个用例 |
| M2：可信赖 | 已完成：CI、API 文档、模块化测试和 property tests 齐全 |
| M3：可流式 | 已完成：Bootstrap 不保存全部树，metadata 和独立随机流已落地 |
| M4：可分析 | 基础完成：RF/weighted RF/support 可用，TreeDist/tqDist 差分待接入 |
| M5：可优化 | Step 7A/7B/7C/7D、BIONJ、稀疏算子、有限差分、NNI/SPR 增量评分已落地 |
| M6：可发布 | 已完成：0.2.0 静态包、安装/卸载、API smoke 和 checksum 验证通过 |

## 4. 下一步立即执行

0.2.0 候选发布已完成。NNLS 活跃集隐式微分与公共 JVP/VJP 接口已于 2026-12-24 完成。
剩余方向：

1. TreeDist/tqDist 与 FastME/DecentTree 强基线接入；
2. Dynamic NJ candidate/q-filter 与真实矩阵调优（bin-pair 精确剪枝已完成）；
3. TN93 闭式估计，作为独立模型名（现有 ML 估计 N=128 约 7.5 s）；
4. 真实数据 benchmark 与 CUDA 收益验证。

在选定方向前，先明确目标数据、强基线和验收指标。
