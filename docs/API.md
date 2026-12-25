# PHYLOCORE C++ API

**适用版本：** 0.2.0 候选版本  
**状态：** 公共入口已建立，但 API/ABI 尚未做长期兼容承诺。

## 1. 构建与链接

使用统一头文件：

```cpp
#include <phylocore/phylocore.hpp>
```

链接静态核心库：

```bash
c++ -std=c++20 -I<prefix>/include example.cpp \
  -L<prefix>/lib -lphylocore_core -o example
```

当前 `phylocore_core` 是静态库；CLI 默认静态链接。CUDA、共享库 ABI 和 CMake
package export 尚未提供。

## 2. 错误模型

- 所有库错误通过 `phylocore::Error` 抛出，它继承自 `std::runtime_error`。
- 文件、格式、维度、标签、字母表、数值和收敛状态错误不会静默替换为任意有限值。
- 调用方应捕获 `std::exception`，并在 CLI/工作流层转换为适当退出码。
- `UndefinedDistanceError`（`Error` 的子类）表示数据无法定义所选模型的距离，例如经验频率缺少
  某种碱基。CLI Bootstrap 把它计为失败的 replicate。
- `FitResult::converged == false` 不抛异常，但调用方必须检查该字段。

## 3. 所有权与生命周期

- 数据对象按值拥有序列、标签、矩阵和树节点。
- 输入通常以 `const&` 传入；返回对象按值返回。
- `fit_branches(Tree&, ...)` 会原地修改树的分支长度。
- `TreePathOperator` 持有 `const Tree&`。树必须比 operator 存活更久，且在 operator
  存在期间不能修改拓扑。修改拓扑后必须重新构造 operator。
- 函数不依赖当前工作目录；只有显式 I/O 函数接收文件路径。

## 4. Taxon 与标签顺序

- 标签是非空、区分大小写的字符串。
- `TaxonTable` 拒绝重复标签，内部使用从 0 开始的稳定整数 ID。
- `DistanceMatrix` 的下标对应传入建树或拟合函数的标签顺序。
- `neighbor_joining`、`upgma` 和 `build_tree` 按传入标签顺序创建 taxon ID。
- `fit_branches` 根据标签名重新映射距离矩阵，因此距离矩阵标签顺序可以与树不同。
- consensus 要求所有树具有相同标签集合，但允许顺序不同。

## 5. Alignment

```cpp
phylocore::Alignment alignment;
alignment.alphabet = "dna";  // dna | rna | protein
alignment.taxa = phylocore::TaxonTable::from_labels({"a", "b"});
alignment.sequences = {"ACGT", "ACGA"};
alignment.site_weights.assign(4, 1.0);
alignment.partitions.assign(4, {});
alignment.validate();
```

语义：

- 所有序列必须等长，序列数必须等于 taxon 数。
- `site_weights` 和 `partitions` 对非空比对必须显式初始化。
- DNA/RNA 会转为大写；`dna` 和 `rna` 字母表下 `U` 都映射为 `T`。
- 所有 DNA 距离模型都拒绝蛋白质比对。
- `.` 按缺失处理（Stockholm/A2M 的 gap 约定），不表示“与第一条序列相同”。
- F84 在碱基频率无法支持 ti/tv=2 时按 PHYLIP 的方式重置比值。
- DNA/RNA 距离只使用无歧义 `A/C/G/T` 进行 pairwise deletion。
- 蛋白质距离支持标准 20 种氨基酸、`B=N/D`、`Z=Q/E`；`X/-/?/*/.` 为缺失。
- JTT/PAM 拒绝 `J/O/U`。
- 当前库不执行 MSA，也不对 gap 或 ambiguity 做似然边际化。

## 6. SitePatternTable 与 Bootstrap

- `compress_patterns` 按完整 taxon 列模式压缩，并保留 `site_to_pattern` 映射。
- partition 是 pattern key 的一部分，不同分区不会合并。
- `weights` 是每个 pattern 的站点权重和。
- `bootstrap_weights` 返回 pattern 计数向量，总和为 `llround(total_weight)`。
- 当前 IID Bootstrap 适用于整数站点计数；非整数 site weight 的语义尚未固定。
- 随机数由调用方提供 `std::mt19937_64&`，同一标准库实现下相同 seed 可复现。
- CLI Bootstrap 为每个 replicate 使用由主 seed 和 replicate index 派生的独立随机流，
  并输出 `metadata.json`（模型、方法、有效/失败数、seed、版本、输入 SHA256、N/L/P）。

## 7. DistanceMatrix

- 内部为 packed lower triangle，但 `operator()(i, j)` 对对称访问返回同一值。
- 对角线必须为 0，负距离非法。
- `NaN` 表示无共同有效位点或缺失观测；`+Infinity` 表示模型饱和或 LogDet 奇异。
- `finite()` 检查所有元素；建树和 CLI 通常要求有限矩阵。
- 文本读取接受 `nan` 作为缺失值，要求矩阵对称（容差 1e-9）。
- `model` 和 `missing_policy` 是元数据字符串，不参与 packed storage。

## 8. 距离模型

DNA/RNA：

- `p`
- `jc69`
- `k80`
- `phylip-k80`
- `f84`
- `tn93`
- `logdet`

蛋白质：

- `jtt`
- `pam`（也接受 `dayhoff`、`dcmut` 别名）

`compute_distance(patterns, model, weights)` 用于 Bootstrap 权重；空权重表示使用
pattern 原始权重。

## 9. Tree 与建树

- `Tree` 使用整数 node ID、edge ID 和邻接表。
- `taxon_nodes[t]` 将 taxon ID 映射到节点；`node_to_taxon[node]` 反向映射，内部节点为 -1。
- NJ 允许负枝长，匹配 PHYLIP 默认行为。
- BIONJ 使用 `V = D` 初始化方差，按 Gascuel/ape 公式更新距离、方差和 λ；
  允许负枝长，近似并列 Q 使用相对 `1e-12` 容差。详见
  [`validation/BIONJ.md`](validation/BIONJ.md)。
- `dynamic_neighbor_joining` 使用 bin-pair 最小堆做精确剪枝，保持 canonical NJ
  拓扑/路径；尚未稳定快于默认 NJ，作为可选研究模式。详见
  [`validation/DYNAMIC_NJ.md`](validation/DYNAMIC_NJ.md)。
- NJ tie-break 按 active-node 顺序，具有确定性。
- UPGMA 生成 ultrametric 树；输入非 ultrametric 时可能出现负枝长。
- Newick 支持引号标签和 branch length；文本输出精度为 10 位小数。

## 10. 固定拓扑拟合

```cpp
phylocore::FitOptions options;
options.objective = phylocore::FitObjective::LeastSquares;
options.nonnegative = true;
auto result = phylocore::fit_branches(tree, distances, labels, options);
if (!result.converged) {
  // 处理未收敛
}
```

目标：

- `LeastSquares`：`w_ij = 1`。
- `FitchMargoliash`：`w_ij = 1 / max(D_ij, zero_distance_epsilon)^power`。

语义：

- 默认 `power=2`、`zero_distance_epsilon=1e-6`、`nonnegative=true`。
- `NaN` 距离作为缺失观测跳过；无限距离和负距离拒绝。
- 非负拟合使用 active-set（block principal pivoting）：正规矩阵由
  `TreePathOperator::normal_matrix` 在 `O(N²)` 内构造，自由变量用 Cholesky 求解并以
  matrix-free 梯度做迭代精化。`iterations` 是活跃集更新次数。
- 观测不足、部分枝长不可识别时，同一求解器返回其中一个最优解：未被观测约束的枝保持输入
  长度。活跃集更新超过 `3p` 次仍未结束时才退回投影加速梯度。
- 无约束拟合使用 matrix-free LSQR，残差趋零或残差与值域正交时停止（`tolerance`）。
- `kkt_tolerance` 用于投影梯度回退路径，也用于增量 NNI 的活跃集 KKT 校验。
- 权重跨度很大时（如零距离对应权重 `1e12`），`kkt_residual` 的舍入下限会远高于 `1e-8`；
  是否成功以 `converged` 为准。
- degree-2 root 的两条 serial root edges 不可单独识别；operator 将它们合并为一个参数，
  拟合后均分，保持所有 pairwise path 不变。

### NNI 拓扑搜索

```cpp
auto found = phylocore::nni_search(start_tree, distances, labels, options);
auto fast = phylocore::nni_search_incremental(start_tree, distances, labels, options);
```

- `nni_search` 是精确对照接口：每轮用 `fit_branches` 评分全部邻居（二叉树为
  `2(n-3)` 个）。`nni_search_incremental` 返回相同搜索结果，但活跃集不变时用中心边路径系数
  的低秩更新求解；无约束最小二乘下界证明候选不可能改进时剪枝；其余候选仍调用
  `fit_branches`。数值异常或活跃集变化会回退，最坏复杂度仍为逐候选精确评分。
- 两者都接受最优邻居，直到没有邻居改进目标函数；改进量须大于目标函数的舍入误差。
- 结果是 NNI 局部最优，不保证全局最优。
- 返回无根树；`unroot` 会合并二叉根的两条边。只在两端度数均为 3 的内部边上交换，多分叉
  节点不会被拆开。
- `nni_moves` 和 `apply_nni` 可单独使用。
- `evaluated_trees` 包含初始树；`incremental_scores`、`pruned_trees` 和
  `exact_fallbacks` 分别记录低秩评分、下界剪枝和精确回退的候选数。
- CLI：`phylocore fit TREE --distances FILE --search nni` 使用增量接口。

### SPR 拓扑搜索

```cpp
auto found = phylocore::spr_search(start_tree, distances, labels, options);
auto fast = phylocore::spr_search_incremental(start_tree, distances, labels, options);
auto moves = phylocore::spr_moves(found.tree);
auto neighbor = phylocore::apply_spr(found.tree, moves.front());
```

- `spr_search` 是精确对照接口：每轮对全部不同邻居调用 `fit_branches`。
  `spr_search_incremental` 返回相同搜索结果，但将未变 split 对齐后，只对变化的 k 列做
  Woodbury 低秩正规方程更新；活跃集不变时直接评分，无约束最小二乘下界证明候选不可能改进时
  剪枝，其余候选精确回退。数值异常、活跃集变化或变化列过多时回退，最坏复杂度仍为逐候选
  精确评分。
- 两者都接受最优邻居，直到没有邻居改进。结果是 SPR 局部最优，不保证全局最优。
- `spr_moves` 只接受无根二叉树；taxa 度数为 1，内部节点度数为 3，边数为 `2n-3`。
  多分叉树和少于 4 个 taxa 的树没有 SPR 搜索；`apply_spr` 对少于 4 个 taxa 的树抛错。
- 无根二叉树的不同 SPR 邻居数为 `2(n-3)(2n-7)`，包含全部 NNI 邻居，排除原拓扑。
- `SprMove` 用剪枝边、重接边和移植端表示；重接边必须位于保留分量。节点/边 ID 在应用后
  可能变化，taxon ID 和标签顺序保持不变。
- `apply_spr` 保持总枝长：重接边均分到两条新边，剪枝边长度用于连接移植子树，度-2 节点
  合并时相邻边长度相加。随后拟合会重新优化枝长。
- `evaluated_trees` 包含初始树；`incremental_scores`、`pruned_trees` 和
  `exact_fallbacks` 分别记录低秩评分、下界剪枝和精确回退的候选数。`max_moves` 语义与 NNI 相同。
- CLI：`phylocore fit TREE --distances FILE --search spr` 使用增量接口。

### 对距离求导

`FitSensitivity` 在固定拓扑下对最优性条件做隐式微分，给出枝长对距离的导数：

```cpp
auto result = phylocore::fit_branches(tree, distances, labels, options);
phylocore::FitSensitivity sensitivity(tree, distances, labels, options);
auto length_change = sensitivity.jvp(distance_tangent);   // 每条 edge
auto distance_gradient = sensitivity.vjp(length_gradient); // 每个无序 pair
```

- 传入的树必须是同一组参数下 `fit_branches` 的输出，不要经过 Newick 文本往返。
- Fitch-Margoliash 的权重依赖距离，导数已包含这一项；被 `zero_distance_epsilon` 截断的
  距离和缺失距离的导数为 0。
- 处于零边界的枝保持固定。`weakly_active_count() > 0` 表示解在活跃集切换点上，此时只是
  单侧导数。
- 枝长不可识别时构造函数抛出 `Error`。

## 11. TreePathOperator

`TreePathOperator` 实现 pair-to-edge path 矩阵的 matrix-free forward、adjoint 和 HVP：

- `forward(parameters)`：所有 taxon pair 的树路径长度，顺序为 `(0,1),(0,2),...`。
- `adjoint(pair_values)`：路径矩阵转乘。
- `hessian_vector_product(parameters, vector)`：`A^T A vector`。
- `normal_matrix(pair_weights)`：稠密 `A^T W A`，行优先。
- `forward_error_bound(parameters)`：`forward` 每个分量的舍入误差上界。
- `expand_parameters`：内部参数映射回 edge 枝长。
- `parameter_for_edge(edge)`：edge 到内部参数的映射；degree-2 根的依赖边返回 `-1`。
- `reduce_gradient`：edge gradient 映射回内部参数。
- `apply`：将参数写回原树。

`parameters` 当前不参与 HVP，因为路径算子对枝长是线性的。

可通过显式 taxon pair 列表构造稀疏观测算子：

```cpp
std::vector<std::pair<std::size_t, std::size_t>> observations{{0, 1}, {2, 3}};
phylocore::TreePathOperator sparse(tree, observations);
```

`fit_branches` 当前自动跳过 `NaN` 距离，并仅对有限观测构造稀疏 operator。

## 12. Split 与 Consensus

- `extract_splits` 返回无根树的 canonical split、支持度和枝长；degree-2 节点（如二叉根）
  两侧的边合并为一条枝，枝长相加。
- split 使用 `std::vector<std::uint64_t>` bitset；canonical 规则选择较小一侧，
  等大时按固定字典序选择互补表示。
- `TreeEnsembleAccumulator` 支持逐树添加、加权添加、标签重排和 taxon universe 校验。
- accumulator 在线维护 split 权重、平均枝长、terminal branch 统计和总权重。
- `split_support()` 返回所有已观察 split 的支持率；`consensus()` 生成最终树。
- `consensus_tree(vector<Tree>)` 是批量便利接口，内部复用同一个 accumulator。
- 权重大于等于 0，总权重大于 0；`Majority` 选择支持率严格大于 0.5 的 split，
  `Strict` 选择全部有效权重共有的 split。
- accumulator 内存随唯一 split 数增长，最坏情况下仍可能随树数量增长。

## 13. Tree Distance Metrics

- `rf_distance` 返回内部 split 对称差和 normalized RF。
- `weighted_rf_distance` 包含内部 split 和 terminal branch 的长度差。
- `tree_distance_matrix` 生成 B×B 矩阵，可选择 normalized 输出。
- 两棵树必须具有相同 taxon 标签集合，允许顺序不同。
- 多分叉树合法；quartet/triplet 尚未实现。
- 精确定义见 [`validation/TREE_METRICS.md`](validation/TREE_METRICS.md)。

## 14. 线程与复现

- 库没有可变全局状态；不同对象可以在不同线程独立使用。
- 不承诺同一对象并发修改的安全性。
- Bootstrap RNG 由调用方管理；并行 replicate 需要显式独立随机流。
- 跨标准库实现的随机序列不保证逐位一致。

## 15. API 稳定性

当前版本是 0.2.0：

- 统一头文件和版本信息已提供；
- 尚未承诺 C ABI、共享库 ABI 或跨版本二进制兼容；
- 公共类型、函数签名和错误语义可能随 0.2.0 演进；
- 示例和测试是 API 契约的一部分。
