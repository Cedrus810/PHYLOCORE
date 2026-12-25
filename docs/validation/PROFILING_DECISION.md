# PHYLOCORE Profiling 决策

**日期：** 2026-12-24  
**数据：** `build/benchmark-full-repeat2.json`  
**环境：** GCC 16.2.1、Release、Intel Xeon Gold 6138、单进程

## 1. 重复 Benchmark 结果

每个用例运行 2 次，下表为中位数：

| 用例 | 中位耗时 |
|---|---:|
| DNA N=512 NNLS | 71.077 s |
| DNA N=512 LSQR | 40.160 s |
| DNA N=128 TN93 | 25.016 s |
| DNA N=2048 K80 distance | 18.199 s |
| DNA N=2048 UPGMA | 14.772 s |
| DNA N=2048 NJ | 14.310 s |
| DNA N=128 NNLS | 4.483 s |
| Protein N=128 JTT | 4.144 s |
| Protein N=128 PAM | 3.366 s |
| DNA N=128 LSQR | 2.659 s |
| DNA N=512 K80 distance | 1.662 s |
| DNA N=128 Bootstrap B=10 | 1.091 s |
| DNA N=512 NJ | 0.323 s |
| DNA N=128 F84 | 0.210 s |

## 2. 代码热点判断

### 2.1 固定拓扑拟合：当前第一优先级

`TreePathOperator::forward` 和 `adjoint` 每次调用都对所有 taxon pair 重新执行 LCA
查询。拟合 solver 的每次迭代都会多次调用这两个算子，因此重复 LCA 成本被线性放大。

优化方向：

- 构造 operator 时预计算每个 pair 的节点对和 LCA；
- forward/adjoint 直接使用预计算结果；
- 保持显式路径矩阵 oracle、adjoint 和 HVP 测试不变；
- 先做低风险缓存优化，再考虑更激进的稀疏路径表示。

### 2.2 TN93：当前第二优先级

`tn93_probabilities` 在每次似然评估中重新构造 Q、执行 Jacobi 特征分解并计算矩阵指数；
Nelder-Mead 对每个 pair 多次调用该函数。

优化方向：

- 减少重复的常数构造和特征分解开销；
- 评估更稳定的 4×4 矩阵指数或解析 TN93 转移概率；
- 保持独立 uniformization oracle 和 PHYLIP 差分。

### 2.3 DNA 距离：第三优先级

K80/p/JC69 当前逐 pair/pattern 扫描，N=2048 时 K80 已需约 18 秒。

优化方向：

- 2-bit DNA 编码、有效位掩码和 popcount；
- pair tile 和模式布局优化；
- 保留标量 reference 和误差容限。

### 2.4 NJ/UPGMA：第四优先级

当前每轮重新计算 row sums，并完整扫描所有 active pair，时间增长接近 O(N³)。

优化方向：

- 增量维护 row sums；
- 研究 RapidNJ/dynamic NJ 精确剪枝；
- 保持 tie-break 和负枝长语义。

## 3. 决策

采用以下顺序：

1. **Step 7C：固定拓扑拟合算子优化**，先预计算 pair LCA；
2. **Step 7D：TN93 数值路径优化**；
3. **Step 7A：DNA 距离 bit-packed/SIMD**；
4. **Step 7B：NJ 增量行和与精确剪枝**。

理由：

- 拟合是当前测量到的最大瓶颈，且预计算 LCA 风险低、正确性 oracle 完整；
- TN93 是单模型异常热点，优化收益高但数值风险高于缓存优化；
- 大规模距离和建树都很重要，但在当前 N/L 组合下耗时低于拟合；
- 暂不启动 CUDA。

## 4. Step 7C 验收指标

- 所有现有 core、property、PHYLIP differential 测试通过；
- N=128/512 的 LSQR 和 NNLS 中位耗时下降；
- 结果树、SSQ、KKT 和迭代行为在容差内保持；
- 显式路径矩阵、adjoint inner-product、HVP 测试通过；
- 保留标量回退路径。

## 5. Step 7C 实施结果

`TreePathOperator` 已在构造时预计算 pair 节点对和 LCA，forward/adjoint 不再重复查询。

| 用例 | 优化前 | 优化后 | 加速 |
|---|---:|---:|---:|
| N=128 LSQR | 2.659 s | 0.146 s | 18.26× |
| N=128 NNLS | 4.483 s | 0.177 s | 25.36× |
| N=512 LSQR | 40.160 s | 2.696 s | 14.90× |
| N=512 NNLS | 71.077 s | 2.771 s | 25.65× |

所有 21 个用例的输入和结果 SHA256 在优化前后完全一致。Release 5/5、Sanitizer 4/4、
PHYLIP differential 均通过。非拟合用例的耗时也下降，但幅度不均匀，归因于运行环境波动，
不作为 LCA 优化的收益主张。

## 6. Step 7D 实施结果

TN93 概率计算已从 Jacobi 特征分解改为 scaling-and-squaring/Taylor 4×4 矩阵指数。
新增 5 组频率、κ 和距离组合的 uniformization 期望计数恢复测试。

| 用例 | 优化前 | 优化后 | 加速 |
|---|---:|---:|---:|
| N=128 TN93 | 12.820 s | 7.531 s | 1.70× |

Release 5/5、Sanitizer 4/4、PHYLIP differential 均通过。只有 TN93 用例的结果 SHA256
因浮点计算路径改变而变化，其余 20 个用例结果一致。

## 7. Step 7A 实施结果

DNA 简单距离模型新增 2-bit 编码、有效掩码和按整数权重分组 popcount 快速路径；
非整数权重、过多权重组或小规模输入保留标量回退。

| 用例 | 优化前 | 优化后 | 加速 |
|---|---:|---:|---:|
| N=128 p | 0.059 s | 0.004 s | 13.25× |
| N=128 JC69 | 0.059 s | 0.003 s | 17.27× |
| N=128 K80 | 0.060 s | 0.003 s | 18.55× |
| N=512 K80 | 0.623 s | 0.055 s | 11.36× |
| N=2048 K80 | 12.218 s | 0.534 s | 22.89× |
| N=128 Bootstrap B=10 | 0.449 s | 0.115 s | 3.90× |

所有 21 个用例的输入和结果 SHA256 与优化前完全一致。Release 5/5、Sanitizer 4/4、
PHYLIP differential 均通过。

## 8. Step 7B 实施结果

NJ 改为增量维护 row sums，UPGMA 移除未使用的 row sum 计算。

| 用例 | 优化前 | 优化后 | 加速 |
|---|---:|---:|---:|
| N=128 NJ | 0.003 s | 0.001 s | 2.32× |
| N=128 UPGMA | 0.002 s | 0.001 s | 3.07× |
| N=512 NJ | 0.157 s | 0.058 s | 2.71× |
| N=512 UPGMA | 0.154 s | 0.051 s | 3.03× |
| N=2048 NJ | 10.606 s | 4.185 s | 2.53× |
| N=2048 UPGMA | 10.236 s | 3.188 s | 3.21× |
| N=128 Bootstrap B=10 | 0.115 s | 0.084 s | 1.37× |

随机矩阵和全零矩阵的标量 NJ 参考差分通过，拓扑一致，pairwise path 在 1e-9 内一致。
拟合和 Bootstrap 用例的结果 SHA256 因枝长浮点累加顺序改变而变化；Release 5/5、
Sanitizer 4/4、PHYLIP differential 均通过。

## 9. Step 8 稀疏拟合结果

`TreePathOperator` 新增显式 taxon pair 列表构造，`fit_branches` 跳过 `NaN` 并仅对
有限观测建算子。新增稀疏 forward/adjoint/HVP oracle、随机子集 property 和 WLS
有限差分方向导数/HVP 测试。

| 用例 | 耗时 |
|---|---:|
| N=512 稠密 NNLS | 2.831 s |
| N=512、80% 缺失稀疏 NNLS | 0.513 s |

稀疏场景约快 5.52×；原有 21 个 benchmark 用例的结果 SHA256 全部不变。

## 10. Step 7B-2 Dynamic NJ 精确剪枝结果

Dynamic NJ 从每轮行下界排序改为 bin-pair 最小堆 distance filter，并增加严格
检查预算；超过预算后回退到 canonical 稠密扫描。该回退不改变数值语义。

固定 CPU 20、每个程序内部重复 5 次、修改前后交替运行 3 轮，取各轮中位数的中位数：

| taxa | 旧 Dynamic NJ | 新 Dynamic NJ | 加速 |
|---:|---:|---:|---:|
| 128 | 0.002912 s | 0.001586 s | 1.84× |
| 512 | 0.119722 s | 0.059433 s | 2.01× |
| 2048 | 6.096590 s | 3.769490 s | 1.62× |

Dynamic NJ 结果 SHA256 在修改前后完全一致。Release CTest 5/5、Sanitizer CTest 4/4、
PHYLIP differential 均通过。N=128/512 仍略慢于 canonical NJ，N=2048 与 canonical NJ
处于同一量级但无稳定胜出，因此不更改默认建树方法。详细算法和限制见
[`DYNAMIC_NJ.md`](DYNAMIC_NJ.md)。

## 11. 拟合求解器更换（2026-12-24）

NNLS 由投影加速梯度改为 active-set 直接法，LSQR 增加正规方程残差停止条件。合成比对
L=1000、JC69、NJ 拓扑，默认 `FitOptions`（最多 10000 次迭代），单次测量：

| 用例 | 更换前 | 更换后 |
|---|---:|---:|
| N=128 LS NNLS | 0.668 s | 0.008 s |
| N=512 LS NNLS | 12.427 s（未收敛） | 0.190 s |
| N=512 FM NNLS | 11.968 s（未收敛） | 0.186 s |
| N=512 FM NNLS，10% 重复序列 | 12.276 s（未收敛，SSQ 69.78） | 0.218 s（SSQ 64.81） |
| N=512 LS LSQR | 10.801 s（误报未收敛） | 1.264 s |
| N=512 FM LSQR | 10.592 s（误报未收敛） | 0.493 s |
| N=1024 LS NNLS | 未测 | 1.500 s |
| N=2048 LS NNLS | 未测 | 12.978 s |

除重复序列一行外，更换前后的 SSQ 在打印的 6 位有效数字内一致。这里的设置与第 5、9 节的
benchmark suite（最多 2000 次迭代）不同，不能直接相比；benchmark full suite 尚未重跑。

## 12. NNI 增量评分（2026-12-24）

精确 NNI 每轮对约 `2N` 个邻居各做一次 `O(N³)` 拟合。增量实现利用一次 NNI 只改变中心边
路径系数这一性质，在活跃集不变时用 Woodbury 低秩更新求解；活跃集变化时，无约束最小
二乘解给出 NNLS 下界，配合最优性 gap 修正后剪枝不可能改进的候选，其余情况精确回退。

Release、GCC 16.2.1、Xeon Gold 6138、单进程、重复 3 次取中位数：

| N | 精确 NNI | 增量 NNI | 加速 | 低秩评分 | 下界剪枝 | 精确回退 |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 3.200 s | 1.240 s | 2.58× | 695 | 1419 | 570 |
| 128 | 32.087 s | 11.127 s | 2.88× | 1498 | 3258 | 1244 |

增量与精确接口在随机/缺失距离、LS/FM 目标和多起点上最终拓扑、SSQ、枝长、移动数和评估数
一致；N=64/128 benchmark 结果 SHA256 完全一致。最坏情况下仍可能回退到逐候选精确评分，
因此不改变 NNI 局部最优语义，也不宣称全局最优。详见 [`NNI.md`](NNI.md)。

## 13. SPR 精确/增量搜索（2026-12-25）

SPR 已实现无根二叉树上的精确/增量最陡下降搜索。邻居按 split 集合去重，数量为
`2(n-3)(2n-7)`，包含 NNI 邻域。增量实现将未变 split 列对齐，只对变化的 k 列做 Woodbury
低秩正规方程更新；活跃集不变时精确评分，无约束下界剪枝不可能改进的候选，其余情况
调用完整 `fit_branches`。候选树流式生成，不同时保存全部邻居。

Quick suite 的 N=12 DNA 合成用例重复 3 次的中位耗时：精确 0.0450 s，增量 0.0346 s
（1.30×），结果 SHA256 一致。探索性规模测试中，N=16/20/24/28 的增量/精确耗时比约为
0.74/0.78/0.73/0.63。6-taxon 全拓扑枚举、可加距离恢复、缺失距离、非法移动和增量/精确
差分测试均通过。增量路径最坏情况仍回退到 `O(N⁵)` 的精确评分。详见 [`SPR.md`](SPR.md)。
