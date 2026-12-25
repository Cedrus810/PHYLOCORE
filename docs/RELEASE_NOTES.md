# PHYLOCORE 0.2.0 Candidate Release Notes

**日期：** 2026-12-25  
**类型：** CPU 正确性、工程化与性能优化候选版本

## 1. 主要新增

- 统一 C++ API 总入口 `phylocore/phylocore.hpp` 和编译期版本信息。
- `--version`、严格 CLI 选项检查和距离矩阵重复标签拒绝。
- GitHub Actions：Release、Sanitizer、PHYLIP differential、静态链接和安装验证。
- 模块化测试与 property tests：
  - 随机树路径矩阵、adjoint、HVP；
  - NJ 标签置换和标量参考；
  - 缺失数据 p/K80 oracle；
  - Bootstrap 不变量；
  - 树系综加权、标签重排和空/零权；
  - RF/weighted RF 对称性和归一化；
  - 稀疏算子与有限差分方向导数/HVP。
- Benchmark 子系统：确定性合成数据、JSON/CSV、SHA256、阶段计时和峰值 RSS。
- 流式树系综：
  - `TreeEnsembleAccumulator`；
  - 在线 split support 和 consensus；
  - Bootstrap 不再保存全部 `Tree`；
  - `metadata.json` 和独立 replicate 随机流。
- 树系综指标：
  - RF、normalized RF、weighted RF；
  - B×B 距离矩阵；
  - `treedist` CLI；
  - consensus `--support-output`。
- 稀疏固定拓扑拟合：
  - 显式 taxon pair 列表；
  - `fit_branches` 跳过 `NaN` 并仅构造有限观测算子。
- 性能优化：
  - DNA 2-bit/popcount 距离快速路径；
  - NJ 增量 row sums；
  - UPGMA 移除无用 row sum；
  - `TreePathOperator` pair/LCA 预计算；
  - TN93 scaling-and-squaring 矩阵指数。
- 非负拟合改为 active-set 直接法；`FitSensitivity` 提供枝长对距离的 JVP/VJP。
- NNI 拓扑搜索：精确对照接口 `nni_search`、增量接口 `nni_search_incremental` 和
  `fit --search nni`；支持活跃集低秩更新、无约束下界剪枝和精确回退。
- SPR 拓扑搜索：`spr_moves`、`apply_spr`、`spr_search` 和 `fit --search spr`；当前为
  无根二叉树上的精确最陡下降搜索；`spr_search_incremental` 和 CLI 支持变化 split 的
  低秩正规方程更新、无约束下界剪枝和精确回退。
- Bootstrap 直接输出 `support.tsv`。
- BIONJ：方差加权 λ、距离/方差更新、独立标量参考和 CLI/benchmark 接入。
- Dynamic NJ：bin-pair 最小堆精确剪枝、定期重建和退化矩阵自适应回退；相对旧实现
  约 1.6–2.0×，但尚未稳定快于 canonical NJ，保留为可选 API/CLI。

## 2. 代表性性能结果

当前机器上的探索性 Release 数据，不作为跨机器性能承诺：

| 场景 | 优化前 | 优化后 | 加速 |
|---|---:|---:|---:|
| N=2048 K80 distance | 12.218 s | 0.534 s | 22.89× |
| N=2048 NJ | 10.606 s | 4.185 s | 2.53× |
| N=2048 UPGMA | 10.236 s | 3.188 s | 3.21× |
| N=512 LSQR | 40.160 s | 2.696 s | 14.90× |
| N=512 NNLS | 71.077 s | 2.771 s | 25.65× |
| N=128 TN93 | 12.820 s | 7.531 s | 1.70× |
| N=512、80% 缺失稀疏 NNLS | 2.831 s（稠密） | 0.513 s | 5.52× |
| N=64 NNI 搜索 | 3.200 s（精确） | 1.240 s（增量） | 2.58× |
| N=128 NNI 搜索 | 32.087 s（精确） | 11.127 s（增量） | 2.88× |
| N=12 SPR 搜索 | 0.045 s（精确） | 0.035 s（增量） | 1.30× |

详细口径见 `docs/validation/PROFILING_DECISION.md`。表中 LSQR/NNLS 三行是求解器更换前的
数据；更换后的结果见该文档第 11 节。

## 3. 兼容性变化

- Bootstrap 为每个 replicate 使用独立派生随机流；相同 seed 的 0.2.0 树序列
  可能与 0.1.0 不同，但 0.2.0 内部完全可复现。
- Bootstrap 输出新增 `metadata.json`。
- 未知 CLI 选项现在返回错误。
- 距离矩阵重复标签在解析层拒绝。
- 公共 API 尚未承诺 C ABI、共享库 ABI 或跨版本二进制兼容。

## 4. 正确性修复（2026-12-24）

以下问题会改变结果，修复前产生的相应输出需要重算：

- 三个及以上区块的 interleaved PHYLIP 会把续行接到错误的 taxon；长短不一换行的
  sequential PHYLIP 会被拒绝。
- `fit --allow-negative` 配合 Fitch-Margoliash 目标时，初值预测被重复加权，结果错误。
- degree-2 根（如 UPGMA 树）的 `TreePathOperator::adjoint` 在根参数上大 2 倍，影响
  LSQR 结果；NNLS 的解不受影响。
- 默认 `dna` 字母表下 `U` 被当作缺失，现映射为 `T`。
- F84、TN93、LogDet 接受蛋白质比对，现拒绝。
- degree-2 根只计入一条根边，影响 split 枝长、weighted RF 和一致树枝长。
- Bootstrap `metadata.json` 把 `bionj`、`dynamic-nj` 记为 `upgma`。
- 无约束 LSQR 在有噪声的距离上总是跑满迭代并报告未收敛。
- 存在零距离（重复序列）时 Fitch-Margoliash 非负拟合不收敛，目标值偏大。
- 碱基组成极偏、无法支持 ti/tv=2 时，F84 与 PHYLIP 不一致。
- Newick 枝长只写 6 位小数，小于 5e-7 的枝长变为 0。
- 不对称的距离矩阵被静默接受，现拒绝（容差与 PHYLIP 相同，1e-9）。
- 后续区块不缩进的 interleaved PHYLIP 现在可以读取。
- 距离矩阵文件现在接受 `nan` 作为缺失值；之前只有 C++ API 能表达缺失。
- F84/TN93 的 Bootstrap 遇到缺少某种碱基的 replicate 时计为失败，不再中断整个运行。
- 负数或过大的矩阵、taxa 维度以 `phylocore::Error` 拒绝。

## 5. 已知限制

- 非负拟合构造稠密正规矩阵，内存 `O(N²)`、时间 `O(N³)`；N=2048 约 13 s。
- 无 CUDA backend；CPU bit-packed 快速路径在适用输入上回退到标量实现。
- 精确 NNI 搜索每轮 `O(N⁴)`；增量接口在活跃集稳定时加速，但最坏情况仍回退到精确评分。
  精确 SPR 每轮最坏 `O(N⁵)`；增量 SPR 在变化 split 较少时加速，但最坏情况仍回退到精确评分。
  无分子钟、PIC/BM/OU、gendist。
- `consensus` CLI 仍批量读取 Newick 文件；Bootstrap 已是在线管线。
- accumulator 最坏内存随唯一 split 数增长。
- 非整数 `site_weights` 的 Bootstrap 抽样语义尚未固定。
- 尚未接入 TreeDist/tqDist、FastME、DecentTree/anjl 强基线自动差分。
- weighted RF 的当前定义是 PHYLOCORE 契约，尚未外部工具验证。
- 性能数字来自合成数据和单机探索性测量。

## 6. 验证门槛

- Release CTest：5/5。
- Sanitizer CTest：4/4。
- PHYLIP 3.697 differential：通过。
- 静态 CLI、发布包 SHA256、安装后 API smoke：通过。
- Benchmark 输入/结果 SHA256 在各优化阶段按文档记录核对。
- 增量 NNI 与精确 NNI 在随机/缺失距离、LS/FM 目标和多起点上结果一致；N=64/128
  benchmark 结果 SHA256 一致。
- SPR 邻居枚举、可加距离恢复、6-taxon 全拓扑枚举、缺失距离和非法移动测试通过。
- 增量 SPR 与精确 SPR 在随机/缺失距离、LS/FM 目标和多起点上结果一致；N=12 benchmark
  结果 SHA256 一致。
