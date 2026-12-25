# PHYLOCORE Benchmark 说明

**更新日期：** 2026-12-25  
**对应计划：** [`../EXECUTION_PLAN.md`](../EXECUTION_PLAN.md) Step 1

## 1. 构建

Benchmark 默认关闭，不影响普通 CLI 构建：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DPHYLOCORE_STATIC_LINK=ON -DPHYLOCORE_BUILD_TESTS=ON \
  -DPHYLOCORE_BUILD_BENCHMARKS=ON
cmake --build build --target phylocore_benchmark -j2
```

## 2. 运行

快速 smoke suite：

```bash
./build/phylocore_benchmark --quick --repeats 1 \
  --output build/benchmark-quick.json --csv build/benchmark-quick.csv
```

完整合成数据 suite：

```bash
./build/phylocore_benchmark --repeats 1 \
  --output build/benchmark-full.json --csv build/benchmark-full.csv
```

参数：

- `--quick`：使用较小规模，覆盖所有距离模型、NJ/UPGMA、LSQR/NNLS、Bootstrap 和蛋白质模型。
- `--repeats N`：每个用例重复 N 次，输出全部时间和中位数。
- `--output FILE`：JSON 输出路径。
- `--csv FILE`：可选 CSV 输出路径。

## 3. 当前用例

### Quick suite

- DNA：N=64、L=200、突变率 5%、缺失率 0%。
- 距离：p、JC69、K80、F84、TN93、LogDet。
- 建树：canonical NJ、dynamic NJ、BIONJ、UPGMA。
- 拟合：LSQR、NNLS、从 NJ 树出发的精确/增量 NNI 搜索，以及 50% 随机缺失距离的稀疏 NNLS。
- 精确/增量 SPR：独立 N=12、L=200 的 DNA 合成数据，从 NJ 树出发。
- Bootstrap：K80 + NJ，B=2。
- 蛋白质：N=32、L=100，JTT、PAM。

### Full suite

- DNA：N=128、512、2048，L=1000，突变率 5%、缺失率 0%。
- N=128 覆盖全部 DNA 距离模型；N=512/2048 先测 K80。
- 全部规模覆盖 NJ 和 UPGMA。
- N=128/512 覆盖 LSQR 和 NNLS。
- N=128 覆盖从 NJ 树出发的精确/增量 NNI 搜索。
- N=512 额外覆盖 80% 随机缺失距离的稀疏 NNLS。
- N=128 覆盖 K80 + NJ Bootstrap，B=10。
- 蛋白质：N=128、L=500，JTT、PAM。

所有合成数据由固定种子的 `std::mt19937_64` 生成，输入 FASTA 的 SHA256 会写入结果。

## 4. 输出字段

JSON 和 CSV 记录：

- 用例名、分组、taxa 数、比对长度、压缩模式数；
- alphabet、模型、随机种子、突变率、缺失率；
- 请求/有效/失败 replicate 数；
- NNI/SPR 的低秩评分数、下界剪枝数和精确回退数（其他用例为 0）；
- 输入 SHA256 和结果 SHA256；
- 每次耗时、中位数、进程峰值 RSS；
- PHYLOCORE 版本、编译器、构建类型、processor、CPU 型号和硬件并发数。

结果 SHA256 的语义：

- 距离：模型名和完整矩阵的 FP64 值；
- 树：Newick 文本；
- 拟合：Newick、SSQ、objective 和迭代数；
- Bootstrap：所有有效 replicate 的 Newick、有效/失败计数。

## 5. 2026-12-24 合成数据基线

环境：

```text
Compiler: GCC 16.2.1
Build: Release, C++20
CPU: Intel(R) Xeon(R) Gold 6138 CPU @ 2.00GHz
Processor: x86_64
Hardware concurrency reported: 80
```

完整 suite 共 30 个用例，Quick suite 共 20 个用例。下表保留早期单次基线：

| 用例 | 中位耗时 |
|---|---:|
| DNA N=128 K80 distance | 0.060 s |
| DNA N=128 TN93 distance | 14.640 s |
| DNA N=128 NJ | 0.003 s |
| DNA N=128 LSQR | 1.412 s |
| DNA N=128 NNLS | 2.266 s |
| DNA N=512 K80 distance | 0.752 s |
| DNA N=512 NJ | 0.201 s |
| DNA N=512 LSQR | 27.741 s |
| DNA N=512 NNLS | 43.655 s |
| DNA N=2048 K80 distance | 15.668 s |
| DNA N=2048 NJ | 18.002 s |
| DNA N=2048 UPGMA | 16.251 s |
| DNA N=2048 BIONJ | 9.766 s |
| DNA N=2048 dynamic NJ（Step 7B-2 前） | 6.166 s |
| Protein N=128 JTT | 3.762 s |
| Protein N=128 PAM | 3.103 s |

同日 NNI 增量评分对照（Release、GCC 16.2.1、Xeon Gold 6138、重复 3 次取中位数）：

| 用例 | 精确 NNI | 增量 NNI | 加速 | 低秩评分 | 下界剪枝 | 精确回退 |
|---|---:|---:|---:|---:|---:|---:|
| DNA N=64 | 3.200 s | 1.240 s | 2.58× | 695 | 1419 | 570 |
| DNA N=128 | 32.087 s | 11.127 s | 2.88× | 1498 | 3258 | 1244 |

精确与增量 NNI 在 N=64/128 上的结果 SHA256 完全一致。详细算法见
[`NNI.md`](NNI.md)。

SPR 精确/增量搜索（N=12、L=200、5% 突变、Release、重复 3 次取中位数）：

```text
dna_n12_spr_search: 0.0450 s
dna_n12_spr_search_incremental: 0.0346 s
```

两种接口的结果 SHA256 完全一致。N=12 增量路径记录 1 次低秩评分、579 次下界剪枝和
32 次精确回退。探索性规模测试中，N=16/20/24/28 的增量/精确耗时比约为
0.74/0.78/0.73/0.63。增量 SPR 最坏情况仍回退到精确评分。详见 [`SPR.md`](SPR.md)。

初步结论：

1. **NNLS 是当时最突出的中小规模瓶颈**，N=512 达到 43.7 秒（求解器已更换，见
   [`PROFILING_DECISION.md`](PROFILING_DECISION.md) 第 11 节）。
2. **TN93 的单模型成本很高**，N=128 达到 14.6 秒，需要优先 profile 数值优化部分。
3. **大规模距离和建树同时成为瓶颈**，N=2048 时 K80、NJ、UPGMA 均约 16–18 秒。
4. 蛋白质 JTT/PAM 在 N=128 已有可观成本，后续需要与 DNA 模型分开评估后端。
5. 峰值 RSS 是进程高水位，不能解释为单个用例的增量内存。

这些结果来自单次 full run，仅用于确定 profiling 优先级，不作为性能主张。Quick suite 连续运行两次的输入和结果 SHA256 完全一致，验证了当前合成数据和结果校验的可复现性。

## 6. 复现与解释

- 在同一二进制、同一输入和相同环境下，结果 SHA256 应一致。
- 耗时会受系统负载、频率调节和编译器影响，不能跨机器直接比较。
- `peak_rss_kib` 是进程高水位，不是单个用例的增量内存。
- 当前只使用合成数据，尚未接入 FastME、DecentTree/anjl、TreeDist/tqDist 强基线。
- TN93 在当前标量实现中成本较高，quick suite 的大部分时间通常来自 TN93。
- 在这些限制解除前，benchmark 结果只用于内部 profiling，不作为性能主张。

## 7. 后续接入

Step 6 决策门前需要补充：

1. 公开真实数据及许可记录；
2. FastME、DecentTree/anjl 等强基线；
3. 更细的 distance/NJ/fit/consensus 分阶段计时；
4. 冷/热启动和重复运行统计；
5. 优化前后同口径对比。
