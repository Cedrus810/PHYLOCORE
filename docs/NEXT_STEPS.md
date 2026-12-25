# PHYLOCORE 下一步执行与研究路线

**更新日期：** 2026-12-25  
**依据：** [`RESEARCH_STATUS.md`](RESEARCH_STATUS.md) 和当前代码/测试结果。

> 当前可执行的多步骤安排见 [`EXECUTION_PLAN.md`](EXECUTION_PLAN.md)。本文保留研究方向、优先级和验收原则。

## 1. 总体判断

当前最值得做的不是继续增加模型数量，也不是立即写 CUDA，而是先完成三件事：

1. **建立可复现的工程与 benchmark 基线**，让后续每次优化都有准确性和性能对照。
2. **把 Bootstrap/consensus 改成真正的流式树系综处理**，消除 replicate 数量带来的全量树对象内存。
3. **根据 profile 选择下一条性能主线**：距离计数、动态 NJ，或两者并行。

算法研究主线继续保留在“稀疏 matrix-free 拟合 + 固定拓扑隐式微分 + 拓扑邻域评分”，但应在上述基础稳定后推进。

## 2. 优先级总览

| 优先级 | 工作包 | 目标 | 状态 |
|---|---|---|---|
| P0 | 正确性与接口工程化 | 形成可信的公开内核和回归门槛 | 基础完成 |
| P0 | Benchmark 与 profiling | 找到真实瓶颈并建立强基线 | 基础完成，待接强基线 |
| P1 | 流式 Bootstrap 与 online consensus | 降低内存并支持大规模 replicate | 已完成 |
| P1 | 树系综指标 | RF、weighted RF、split support、流式两树比较 | 基础完成，待 TreeDist/tqDist |
| P2 | 拟合算子优化 | 预计算 pair LCA，降低 LSQR/NNLS 成本 | 已完成 |
| P2 | TN93 数值路径 | 快速 4×4 矩阵指数，减少重复特征分解 | 已完成 |
| P2 | 距离后端优化 | bit-packed/SIMD/tiling，保持标量语义 | bit-packed 已完成 |
| P2 | NJ 加速 | 增量行和、精确剪枝、BIONJ | 增量行和/BIONJ 已完成；Dynamic NJ bin-pair 已加速，但未稳定胜过 canonical NJ |
| P3 | 稀疏拟合与可微优化 | 稀疏观测、隐式微分、NNI/SPR | 稀疏观测、固定拓扑隐式微分、NNI/SPR 精确与增量评分均已完成 |
| P4 | CUDA/GPU | 仅在批量场景证明收益后实施 | 暂不启动 |

## 3. P0：正确性与接口工程化

### 3.1 公开 C++ API

- [x] 增加统一头文件 `include/phylocore/phylocore.hpp`，只做稳定入口，不复制实现。
- [x] 增加编译期版本信息和 `--version` 查询接口。
- [x] 明确命名空间、异常、所有权、标签顺序、缺失值和数值语义，见 `docs/API.md`。
- [x] 为公共入口补充最小示例，并通过 `example_smoke` 进入 CTest。

### 3.2 输入与 CLI 边界

优先修复和测试：

- [x] 未知 CLI 选项应报错，而不是静默忽略。
- [x] 距离矩阵重复标签应在解析层拒绝。
- Newick 极端数值、内部标签、多分叉、单 taxa、双 taxa、根Degree-2。
- 饱和、无共同位点、全缺失、全相同序列和负权重的错误路径。
- 非整数 `site_weights` 的 Bootstrap 抽样语义：定义取整/归一化/拒绝策略。
- 输出目录已存在、文件写入失败和部分 replicate 失败时的行为。

### 3.3 测试结构

- [x] 将当前单文件 `core_tests.cpp` 按模块拆分，但保留统一 CTest 入口。
- [x] 增加 property tests：随机小树显式路径矩阵、随机标签置换、随机缺失模式、Bootstrap 不变量。
- 增加 CLI golden tests 和错误路径 tests。
- 固定 Release/Sanitizer/PHYLIP differential 三类门槛。

### 3.4 验收

- 所有公开 API 都有编译示例和至少一个数值测试。
- 非法输入在最近边界被明确拒绝，不进入算法核心。
- Release、Sanitizer、PHYLIP differential 全部通过。
- 文档中的每个“已实现”条目都能对应到测试。

## 4. P0：Benchmark 与 profiling

### 4.1 Benchmark 目标

新增独立 `benchmarks/`，至少覆盖：

- 距离：p、JC69、K80、F84、TN93、LogDet、JTT、PAM。
- 建树：NJ、UPGMA。
- 拟合：LSQR、NNLS。
- Bootstrap：距离 + 建树 + consensus 端到端。

规模建议：

| 维度 | 取值 |
|---|---|
| taxa N | 128、512、2048、8192，按内存选择 |
| 长度 L | 500、2000、10000 |
| pattern 数 P | 记录实际值，不假定等于 L |
| Bootstrap B | 1、100、1000，非全笛卡尔组合 |
| 缺失率 | 0%、5%、20% |
| 数据 | 合成同源序列 + 至少一个公开真实数据 |

### 4.2 输出内容

每个用例记录：

- 输入 SHA256、N/L/P、模型、缺失率和随机种子；
- CPU、GPU、编译器、CMake 配置和线程数；
- 各阶段 wall-clock、总时延、replicates/s、pairs/s；
- peak RSS；GPU 阶段未来增加 device memory；
- 结果 checksum 或距离/树路径误差；
- 冷启动与热启动分开报告。

结果输出为 CSV/JSON，避免只能靠截图或控制台日志比较。

### 4.3 强基线

- 距离与 NJ：PHYLIP、FastME、DecentTree/anjl。
- 拟合：PHYLIP fitch、FastME 或独立小问题 QR/NNLS oracle。
- 树系综：TreeDist/tqDist。
- 所有比较必须对齐模型、缺失策略、线程和 I/O 口径。

### 4.4 验收

- 一条命令可复现完整 benchmark。
- 同一输入连续运行结果可比较，误差和失败率被记录。
- 每个优化方向都有优化前 baseline 和回退开关。

## 5. P1：流式 Bootstrap 与 online consensus

### 5.1 当前问题

`src/main.cpp` 当前将全部 replicate 树保存在 `std::vector<Tree>` 中，然后才计算 consensus。这不满足原设计的 streaming 目标。

### 5.1 实施内容

- 实现增量式 split accumulator：每读入或生成一棵树，更新 split 权重、支持率和平均枝长。
- CLI 和 C++ API 共用同一 accumulator。
- 内存目标为“唯一 split 集合 + 当前树”，而不是“全部树对象”。
- 明确 failed replicate 是否计入支持度分母；建议默认只计入有效树，并输出有效/失败计数。
- 为每个 replicate 定义独立随机流，避免并行调度改变结果。
- 输出 metadata：模型、方法、replicates、有效数、失败数、seed、版本和输入 hash。

### 5.2 验收

- 固定输入下，流式与批量 consensus 的 split、支持率和枝长在容差内一致。
- 增加 B 时，树对象内存不线性增长；记录唯一 split 数带来的最坏情况。
- 支持加权树和标签重排。
- 部分 replicate 失败时可复现且不会静默改变分母。

## 6. P1：树系综指标

在 online accumulator 上增加：

- 两树 RF distance；
- normalized RF，明确分母；
- weighted RF / branch score；
- split support 导出；
- B×B 距离矩阵的分块/流式输出；
- 与 TreeDist/tqDist 的小规模差分测试。

 quartet/triplet 不作为第一版主实现；如后续加入，必须采用成熟算法而不是枚举全部四元组。

## 7. P2：性能优化研究

### 7.1 距离引擎

候选路线：

1. DNA 2-bit 编码 + 有效位掩码 + popcount；
2. 按 pair tile 扫描 pattern，减少重复字符串访问；
3. 对需要替换表的模型使用加权 one-hot/GEMM 或融合计数；
4. SIMD capability dispatch，标量实现始终作为正确性 baseline。

核心研究问题：

- 在 N/L/P、缺失率、权重和模型维度下，bit-packed 与 GEMM 的交叉点在哪里？
- 模式压缩本身是否已消除主要瓶颈？
- TN93/LogDet/蛋白质模型是否应使用不同后端？

验收：相同统计语义和误差容限下，至少一个代表性场景取得可复现收益；无收益路径默认关闭。

### 7.2 NJ 加速

候选路线：

1. 增量维护 row sums，消除每轮 O(m²) 重算；
2. 研究 RapidNJ/dynamic NJ 的精确剪枝条件；bin-pair distance filter 已实现，下一步考虑 candidate/q-filter。
3. 保持 tie-break 和负枝长语义；
4. BIONJ 作为独立方法实现，不与 canonical NJ 混用。

核心研究问题：精确剪枝在真实距离矩阵上能减少多少 pair 评分，同时保持与 canonical NJ 相同的拓扑和 tie-break？

验收：与标量 canonical NJ 做随机矩阵差分；在强基线下报告吞吐、拓扑一致性和最坏情况复杂度。

## 8. P3：算法研究轨道

### 8.1 稀疏 matrix-free 拟合

- 将 `TreePathOperator` 从稠密 pair 列表扩展为稀疏 observation list。
- 只对实际有限距离执行 forward/adjoint。
- 保持显式小矩阵 oracle、inner-product adjoint test 和 HVP test。
- 研究稀疏观测是否足以保持拟合质量，以及如何报告不可识别参数。

### 8.2 固定拓扑隐式微分（已完成 2026-12-24，见 `FitSensitivity`）

- 先做有限差分 JVP/VJP 验证。
- 无约束光滑情形使用 Hessian-vector product。
- NNLS 在稳定活跃集内求导；活跃集切换处明确不可导行为。
- 不把离散拓扑选择包装成可微函数。

### 8.3 拓扑邻域

- 逐候选精确 NNI reference 和活跃集低秩增量评分已完成。
- 精确/增量 SPR 已完成；变化 split 使用低秩正规方程更新，活跃集变化时精确回退。
- 任何近似筛选都必须与精确评分对照，并明确误差。

### 8.4 研究产出判断

只有在以下证据出现后，才考虑方法论文主张：

- 相对 FastME/DecentTree/phylolm 等强基线有稳定收益；
- 收益来自新算法而非简单移植或硬件差异；
- 准确性、内存、可复现性和失败率完整；
- 能说明现有方法未覆盖的具体问题。

## 9. 建议的立即执行顺序

1. 接入真实数据和 FastME/DecentTree/TreeDist 强基线。
2. 推进 Dynamic NJ candidate/q-filter 与真实矩阵调优。
3. 评估 TN93 闭式估计作为独立模型名。
4. 只有在批量场景证明收益后启动 CUDA。

## 10. 下一阶段完成定义

在启动 SIMD/CUDA 之前，应满足：

- 公开 API 和错误语义有文档与测试；
- benchmark 可一键复现，并包含阶段计时、内存和误差；
- Bootstrap/consensus 不再保存全部树对象；
- 至少一个现代强基线已接入对比；
- 每个性能优化都保留标量回退和差分测试。
