# PHYLOCORE 树系综指标语义

**更新日期：** 2026-12-24  
**对应实现：** `include/phylocore/metrics.hpp`、`src/metrics.cpp`

## 1. 标签与 Split

- 两棵树必须具有相同 taxon 标签集合，允许顺序不同。
- 内部比较使用第一棵树的 taxon 顺序作为 canonical universe。
- split 使用无根 bipartition；互补 split 映射到唯一表示。
- 多分叉树合法，split 数不固定为 `n-3`。
- degree-2 节点（如二叉根）两侧的边合并为一条枝，枝长相加；weighted RF 和一致树枝长
  因此与根的位置无关（taxa 数大于 2 时）。

## 2. Robinson-Foulds

设两棵树的内部 split 集合为 `A` 和 `B`：

```text
RF(A, B) = |A Δ B| = |A| + |B| - 2 |A ∩ B|
normalized_RF = RF / (|A| + |B|)
```

当两棵树都没有内部 split 时，`normalized_RF = 0`。

## 3. Weighted Robinson-Foulds

当前实现定义：

```text
weighted_RF =
  Σ_shared |length_A(split) - length_B(split)|
  + Σ_unique_A |length_A(split)|
  + Σ_unique_B |length_B(split)|
  + Σ_taxon |terminal_length_A(taxon) - terminal_length_B(taxon)|

normalized_weighted_RF =
  weighted_RF / (Σ_A |edge_length| + Σ_B |edge_length|)
```

当总枝长绝对值为 0 时，`normalized_weighted_RF = 0`。

说明：

- weighted RF 包含 terminal branches。
- 负枝长使用绝对值计入唯一 split 和归一化分母。
- 共享 split 使用枝长差的绝对值。
- 当前定义是 PHYLOCORE 的明确契约，尚未与 TreeDist/tqDist 做自动差分。

## 4. API

```cpp
auto rf = phylocore::rf_distance(first, second);
auto weighted = phylocore::weighted_rf_distance(first, second);
auto matrix = phylocore::tree_distance_matrix(
    trees, phylocore::TreeDistanceMetric::RobinsonFoulds, false);
```

`TreeDistanceResult` 包含：

- `distance`；
- `normalized_distance`；
- `shared_splits`；
- `total_splits`（并集大小）；
- 两棵树的总绝对枝长。

## 5. CLI

```bash
./build/phylocore treedist trees.nwk --metric rf --output rf.txt
./build/phylocore treedist trees.nwk --metric weighted-rf --normalized \
  --output weighted-rf-normalized.txt
```

输出为 PHYLIP 风格距离矩阵，行标签为 `tree0`、`tree1` 等。

Split support 导出：

```bash
./build/phylocore consensus trees.nwk --method majority \
  --support-output support.tsv --output consensus.nwk
```

TSV 包含 taxon 列表、split 索引、支持率、平均枝长和十六进制 mask。

## 6. 验证状态

已通过：

- 4-taxon 显式拓扑 oracle；
- 相同拓扑、不同拓扑、多分叉树；
- 标签置换不变性；
- 随机树对称性、单位阵和 normalized 范围；
- terminal branch 长度变化；
- CLI smoke。

待接入：

- TreeDist/tqDist 小规模自动差分；
- quartet/triplet 指标；
- B×B 矩阵的真正流式写出。
