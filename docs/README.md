# PHYLOCORE 文档导航

本目录区分“原始设计”、“当前实现状态”和“后续研究计划”，避免把设计目标误当成已完成功能。

| 文档 | 用途 | 更新方式 |
|---|---|---|
| [`../README.md`](../README.md) | 面向用户的功能、构建、CLI 和语义说明 | 随发布功能更新 |
| [`../PHYLOCORE_Project_Design.md`](../PHYLOCORE_Project_Design.md) | 原始项目定位、算法架构和长期路线图 | 保留历史设计；重大范围变化时补充说明 |
| [`RESEARCH_STATUS.md`](RESEARCH_STATUS.md) | 当前代码、测试、验证结果、限制和风险 | 每个阶段结束时更新 |
| [`NEXT_STEPS.md`](NEXT_STEPS.md) | 下一阶段的执行顺序、研究问题和验收标准 | 按阶段滚动更新 |
| [`EXECUTION_PLAN.md`](EXECUTION_PLAN.md) | 0.2.0 多步执行计划、依赖、决策门和后续方向 | 每完成一个 Step 更新状态 |
| [`API.md`](API.md) | C++ API 的所有权、异常、标签、缺失值和数值语义 | API 变化时更新 |
| [`RELEASE_NOTES.md`](RELEASE_NOTES.md) | 0.2.0 变更、兼容性说明、性能结果和已知限制 | 每次发布更新 |
| [`validation/BENCHMARKS.md`](validation/BENCHMARKS.md) | Benchmark 构建、用例、输出字段和解释 | 新增用例或口径时更新 |
| [`validation/TREE_METRICS.md`](validation/TREE_METRICS.md) | RF、normalized RF、weighted RF 和 support 导出语义 | 指标语义变化时更新 |
| [`validation/PROFILING_DECISION.md`](validation/PROFILING_DECISION.md) | Benchmark 热点、优化顺序和验收指标 | 每个优化决策门更新 |
| [`validation/BIONJ.md`](validation/BIONJ.md) | BIONJ 公式、tie 语义、验证和性能 | BIONJ 语义变化时更新 |
| [`validation/DYNAMIC_NJ.md`](validation/DYNAMIC_NJ.md) | Dynamic NJ bin-pair 精确剪枝、回退和性能 | Dynamic NJ 语义变化时更新 |
| [`validation/NNI.md`](validation/NNI.md) | NNI 拓扑搜索的验证、`fitch` 对照和耗时 | 搜索语义变化时更新 |
| [`validation/SPR.md`](validation/SPR.md) | SPR 拓扑搜索的邻域、验证和耗时 | 搜索语义变化时更新 |
| [`upstream/UPSTREAM_MANIFEST.md`](upstream/UPSTREAM_MANIFEST.md) | PHYLIP 上游版本、许可、构建和差分基线 | 上游版本变化时更新 |
| [`upstream/PROTEIN_MODELS.md`](upstream/PROTEIN_MODELS.md) | JTT/PAM 数值语义和来源审计 | 模型语义变化时更新 |
| [`upstream/BRANCH_FITTING.md`](upstream/BRANCH_FITTING.md) | 固定拓扑 LS/WLS/NNLS 的语义和验证 | 求解器语义变化时更新 |

## 推荐阅读顺序

1. 新用户：`README.md`。
2. 接手开发：`RESEARCH_STATUS.md` → `EXECUTION_PLAN.md` → `NEXT_STEPS.md`。
3. 做算法或性能研究：`PHYLOCORE_Project_Design.md` 对应章节 → `NEXT_STEPS.md`。
4. 做 PHYLIP 兼容验证：`upstream/` 下的审计文档。

## 当前一句话结论

PHYLOCORE 0.2.0 候选版本的 CPU 主线（距离、建树、Bootstrap、树系综、固定拓扑拟合及其导数）已完成；下一步见 `EXECUTION_PLAN.md` 第 4 节。
