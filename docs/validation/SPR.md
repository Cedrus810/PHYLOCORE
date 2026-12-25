# SPR 拓扑搜索

**日期：** 2026-12-25  
**实现：** `include/phylocore/search.hpp`、`src/spr.cpp`  
**语义：** [`../API.md`](../API.md) 第 10 节

SPR（subtree prune and regraft）是 NNI 之上的更大拓扑邻域。`spr_search` 保留逐候选
精确评分作为对照；`spr_search_incremental` 用于 CLI，在保持搜索结果的同时降低评分成本。

## 邻域与移动

- 只接受无根二叉树：taxa 度数为 1，内部节点度数为 3，边数为 `2n-3`。
- `SprMove` 包含剪枝边 `prune_edge`、重接边 `target_edge` 和移植端 `transplant_u`。
- 剪枝后，`transplant_u=true` 表示移植 `u` 侧分量，否则移植 `v` 侧分量；重接边必须位于
  保留分量。
- 应用时删除剪枝边和重接边，用新节点细分重接边，再连接移植子树；随后合并所有无标签度-2
  节点。taxon ID 和标签顺序保持不变，节点/边 ID 可能变化。
- 总枝长保持不变：重接边均分到两条新边，剪枝边长度用于连接移植子树，度-2 节点合并时
  相邻边长度相加。
- 不同邻居按 canonical split 集合去重，排除原拓扑。无根二叉树的邻居数为
  `2(n-3)(2n-7)`，包含全部 NNI 邻居。

## 搜索语义

`spr_search` 每轮评分全部不同 SPR 邻居，接受目标函数最优的一个，直到没有邻居改进。
改进量须大于目标函数的舍入误差。结果是 SPR 局部最优，不保证全局最优。

`spr_search_incremental` 将当前树和候选树的未变 split 列对齐。一次 SPR 只替换 k 个 split
列，因此候选正规方程可写为：

```text
H' = H + G Eᵀ + E Gᵀ + E M Eᵀ
b' = b + E q
```

其中 `E` 选择变化的列，`G=AᵀWU`、`M=UᵀWU`、`q=UᵀWd`。活跃集不变时用 Woodbury
更新精确求解自由变量并检查 KKT；无约束最小二乘解给出 NNLS 下界，配合最优性 gap 修正后
剪枝不可能改进的候选。其余情况调用 `fit_branches`。候选树流式生成，不同时保存全部邻居。

`evaluated_trees` 包含初始树；`max_moves` 与 NNI 相同：达到上限时返回当前树，不接受下一轮
移动。CLI 使用：

```bash
phylocore fit TREE --distances FILE --search spr --output OUTPUT
```

## 验证

- N=4/5/9 的邻居数符合 `2(n-3)(2n-7)`，拓扑互不相同且不含原树。
- 每个 NNI 邻居都包含在 SPR 邻域中。
- `apply_spr` 保持 taxa 数、标签顺序和总枝长。
- 非法边索引、相同剪枝/重接边、错误分量目标和多分叉树均被拒绝。
- N=10 可加距离上，从一个非 NNI 的 SPR 邻居出发，LS 和 FM 目标都能一步恢复真树拓扑和枝长。
- N=6 枚举全部 105 个拓扑：搜索结果与拓扑评分表一致，且没有 SPR 邻居更优。
- N=8 缺失距离下达到 SPR 局部最优。
- N=6/8/10 随机距离、缺失距离、LS/FM 目标和多起点上，增量与精确 SPR 的最终拓扑、SSQ、
  枝长、移动数和评估树数一致；强制覆盖低秩评分、下界剪枝和精确回退。
- 无约束拟合保留 LSQR 精确路径。
- Release CTest、Sanitizer、PHYLIP differential 和 CLI smoke 通过。

## Benchmark

Quick suite 使用 N=12、L=200、5% 突变的 DNA 合成数据，从 NJ 树出发。Release、GCC 16.2.1、
Xeon Gold 6138、重复 3 次取中位数：

```text
dna_n12_spr_search: 0.0450 s
dna_n12_spr_search_incremental: 0.0346 s
```

两种接口的结果 SHA256 完全一致。N=12 增量路径记录 1 次低秩评分、579 次下界剪枝和 32 次
精确回退。探索性规模测试中，N=16/20/24/28 的增量/精确耗时比约为 0.74/0.78/0.73/0.63。

精确 SPR 每轮有 `O(N²)` 个邻居，每次拟合 `O(N³)`，因此最坏情况每轮为 `O(N⁵)`。增量路径
在变化 split 数较少时更快，但最坏情况仍回退到精确评分，不改变局部最优语义。
