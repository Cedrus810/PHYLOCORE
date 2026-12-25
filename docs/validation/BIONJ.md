# PHYLOCORE BIONJ 语义与验证

**更新日期：** 2026-12-24  
**实现：** `include/phylocore/tree.hpp`、`src/tree.cpp`

## 1. 算法契约

BIONJ 按 Gascuel (1997) 的 agglomerative 框架实现：

- 初始距离矩阵为 `D`，初始方差矩阵为 `V = D`。
- pair 选择使用与 NJ 相同的 Q 准则：
  `Q_ij = (r - 2) D_ij - S_i - S_j`。
- 枝长使用 NJ 公式：
  `l_i = 0.5 D_ij + (S_i - S_j) / (2(r - 2))`，
  `l_j = D_ij - l_i`。
- 方差加权系数：
  `lambda = 0.5 + Σ_k (V_jk - V_ik) / (2(r - 2)V_ij)`，
  并 clamp 到 `[0, 1]`；`V_ij = 0` 时 `lambda = 0.5`。
- 新距离：
  `D'_uk = lambda(D_ik - l_i) + (1-lambda)(D_jk - l_j)`。
- 新方差：
  `V'_uk = lambda V_ik + (1-lambda)V_jk - lambda(1-lambda)V_ij`。
- 最后三个 active subtree 使用与 NJ 相同的三枝长公式。

BIONJ 允许负枝长。当前实现保留 active-node 顺序，并对 BIONJ 的近似并列 Q
使用相对 `1e-12` 容差，避免增量行和与重算行和的浮点顺序翻转选择。

## 2. API 与 CLI

```cpp
auto tree = phylocore::bionj(distances, labels);
```

```bash
./build/phylocore build distances.txt --method bionj --output tree.nwk
```

Bootstrap 也接受 `--method bionj`。

## 3. 验证

- 独立标量参考实现，逐轮重算 row sums。
- 4–12 taxa、50 组随机矩阵的拓扑和 pairwise path 差分。
- 全零矩阵 tie-breaking 差分。
- 随机矩阵上确认 BIONJ 与 NJ 的路径长度存在差异，排除“NJ 别名”。
- CLI smoke、Release、Sanitizer 和 PHYLIP differential。

## 4. Benchmark

合成数据、Release、单进程：

| taxa | NJ | BIONJ | BIONJ/NJ |
|---:|---:|---:|---:|
| 128 | 0.002 s | 0.005 s | 2.41× |
| 512 | 0.056 s | 0.173 s | 3.11× |
| 2048 | 3.016 s | 9.766 s | 3.24× |

BIONJ 的额外成本主要来自方差矩阵维护和 λ 计算。当前未接入 FastME/ape 自动差分。

## 5. 参考

- Gascuel (1997), BIONJ: an improved version of the NJ algorithm based on a simple model of sequence data.
- ape `src/BIONJ.c` 的 Reduction4、Reduction10、Lamda 公式。
