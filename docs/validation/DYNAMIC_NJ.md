# PHYLOCORE Dynamic NJ 精确剪枝

**更新日期：** 2026-12-24  
**实现：** `dynamic_neighbor_joining`、`BuildMethod::DynamicNj`

## 1. 目标

在不改变 canonical NJ 无根树拓扑、pairwise path 和确定性 tie-break 的前提下，
减少每轮 pair 评分。当前实现是精确模式，不是 heuristic。

## 2. Bin-pair distance filter

设当前 active node 数为 `m`，行和为 `R_i`。将 active node 按行和分入固定数量的
bin，每个 bin 维护当前行和上界 `U_b`。每个 active pair 只 stored 在一个 bin-pair
最小堆中，堆键为 `d_ij`：

```text
Q_ij = (m - 2) d_ij - R_i - R_j
     >= (m - 2) d_ij - U_bx - U_by
```

由于 `m > 2`，堆按 `d_ij` 递增弹出时，一旦某个 pair 的下界大于当前最佳 Q
加浮点容差，该堆剩余 pair 都不可能成为新的最小 pair。

实现细节：

- 初始以及 active node 数降到上次重建数量的一半时，重建 bin 和堆；
- join 后仅加入新 node 与剩余 node 的 pair；
- 被删除 node 的 pair 采用 lazy deletion；
- 每轮扫描过的 active pair 在搜索结束后重新放回堆，供后续轮次使用；
- 每轮用上一轮最佳 pair（若仍 active）和第一个 active node 的所有 pair 作为初始上界；
- 候选 pair 仍用当前距离和行和直接计算 Q；
- tie 通过 active-node 顺序显式比较，不依赖堆顺序。

该结构参考了 NINJA 的 bin-pair distance filter 与 RapidNJ 的行和上界思想，
但实现、数据结构和回退策略由 PHYLOCORE 独立维护。

## 3. 自适应精确回退

堆剪枝在大量 tie、全零矩阵或退化距离上可能比稠密扫描更慢。因此：

- `n <= 64` 时直接使用 canonical 稠密扫描；
- 堆路径中，如果单轮检查的 active pair 超过
  `max(64, m² / 64)`，则关闭堆路径，后续轮次使用 canonical 稠密扫描；
- 回退只改变搜索策略，不改变 Q、距离更新、枝长或 tie-break 语义。

该阈值是性能保护，不是近似剪枝；任何被跳过的堆分支都由严格下界证明不可能
包含更优 pair。

## 4. API 与 CLI

```cpp
auto tree = phylocore::dynamic_neighbor_joining(distances, labels);
```

```bash
./build/phylocore build distances.txt --method dynamic-nj --output tree.nwk
```

Bootstrap 也接受 `--method dynamic-nj`。

## 5. 验证

- 4–64 taxa 随机矩阵与 canonical NJ 的 split 集合和 pairwise path 差分；
- 65/80 taxa 随机矩阵覆盖堆路径；
- 全零矩阵 6/10/20/65 taxa 覆盖精确回退和 tie-breaking；
- 标签置换；
- Release CTest 5/5；
- Sanitizer CTest 4/4；
- PHYLIP 3.697 differential 通过；
- 优化前后 Dynamic NJ benchmark 结果 SHA256 一致。

Newick 根节点子边旋转不视为不同树；oracle 使用无根 split 和路径长度。

## 6. 性能结果

修改前后使用同一合成输入、GCC 16.2.1 Release、固定 CPU 20、每个程序内部
重复 5 次取中位数，并交替运行 3 轮。下表为 3 轮中位数的中位数：

| taxa | 旧 Dynamic NJ | 新 Dynamic NJ | 加速 |
|---:|---:|---:|---:|
| 128 | 0.002912 s | 0.001586 s | 1.84× |
| 512 | 0.119722 s | 0.059433 s | 2.01× |
| 2048 | 6.096590 s | 3.769490 s | 1.62× |

这些结果说明新实现相对旧行下界版本有稳定收益，但不代表它始终快于 canonical NJ：
在本次合成数据上，N=128/512 仍略慢，N=2048 与 canonical NJ 处于同一量级，且没有
稳定胜出。因此默认建树方法仍为 canonical NJ，Dynamic NJ 保留为可选精确研究模式。

堆结构增加 `O(N²)` candidate storage 和更大的内存常数；距离矩阵本身也是 `O(N²)`。
当前没有外部强基线对比，以上数字只用于内部回归和 profiling。

## 7. 后续方向

- 增加 NINJA 风格 candidate/q-filter，减少已检查 pair 的重复堆操作；
- 研究更低的 candidate 内存布局和外部内存模式；
- 在真实距离矩阵上调整 bin 数量、重建频率和回退阈值；
- 与 RapidNJ、DecentTree/anjl、FastME 强基线对比。

## 8. 参考

- Simonsen et al., *Rapid Neighbour-Joining*, WABI 2008:
  https://users-birc.au.dk/cstorm/software/rapidnj/papers/SimonsenOthers2008_WABI.pdf
- Wheeler, *Large-scale neighbor-joining with NINJA*:
  https://wheelerlab.org/software/ninja/files/NINJA_preprint.pdf
- Mailund et al., *Recrafting the neighbor-joining method*, 2006:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3271233/
