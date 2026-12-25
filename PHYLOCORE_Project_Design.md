# PHYLOCORE — PHYLIP 经典算法现代化与高性能系统发育计算引擎

**文档类型：** 独立项目立项 / 算法设计 / 工程施工计划  
**日期：** 2026-12-23  
**项目名称：** PHYLOCORE（暂定，尚未检查名称冲突）  
**状态：** 原始设计文档（2026-12-23）；CPU 正确性切片已经实现，当前完成度、验证结果和限制见 [`docs/RESEARCH_STATUS.md`](docs/RESEARCH_STATUS.md)，后续执行顺序见 [`docs/NEXT_STEPS.md`](docs/NEXT_STEPS.md)。

> **阅读说明：** 本文保留项目立项时的目标、架构和算法路线。除明确标注“已实现”的内容外，文中功能、性能目标和研究设想均不代表当前代码已经具备。当前事实以 `docs/RESEARCH_STATUS.md` 为准。

---

## 0. 项目摘要

PHYLOCORE 是一个以经典 PHYLIP 算法为起点、面向现代 CPU/GPU 和科学计算工作流的系统发育数值计算库。

本项目不是 PHYLIP 的 GUI 重制版，不是简单的脚本包装器，也不打算重新实现全部 PHYLIP 程序，更不以替代 IQ-TREE / RAxML-NG 的全功能最大似然建树为目标。

目标是选择性继承 PHYLIP 中仍然有科学价值的距离计算、距离法建树、分支长度拟合、连续性状统计、重采样和树系综分析算法，并将其重新组织成具有统一数据结构、现代 API、可批处理、多后端加速和可微优化能力的计算基础设施。

三条自有技术主线：

1. **高性能距离与重采样引擎**：将 DNA、RNA、蛋白质的多序列比对转换成可复用的位点统计量；以 SIMD、位运算、GEMM 和 GPU 批处理实现进化距离与 Bootstrap。
2. **树结构数值优化引擎**：将 Fitch-Margoliash、最小二乘距离拟合及分子钟约束抽象成矩阵自由的线性算子、约束优化和可微计算问题。
3. **树系综与连续性状引擎**：原生表示大量树、支持度和拓扑差异；以树上 Gaussian message passing 统一处理经典性状模型，并提供批量及可微接口。

优先完成可用的独立开源软件；只有在现代竞争品上的公平 benchmark 或新算法获得实质性结果后，再决定方法论文的主张。

---

## 1. 原始项目：PHYLIP 是什么

### 1.1 背景

PHYLIP（PHYLogeny Inference Package）由华盛顿大学 Joe Felsenstein 发起，自 1980 年开始分发。它将大量系统发育统计方法实现为相对独立的小程序。官方当前文档描述其实现为 ANSI-compatible C；早期实现经历及具体版本演变可在源码审计时补充，不作为本项目成立的必要前提。

PHYLIP 的价值主要在经典方法本身：DNA/蛋白质进化距离、邻接法、最小二乘距离法、简约法、最大似然法、连续性状布朗运动模型、独立对比、基因频率距离以及 Bootstrap 和一致树分析。

它具有重要历史地位，但许多操作和数据交换机制仍保留早期独立可执行程序的设计方式。当前不应简单表述为“官方已确认永久停更”或“GitHub 已归档”；长期维护状态与开发分支的最后活动需要进一步核验。项目机会来自可验证的工程缺口，而不是对作者维护意愿的猜测。

### 1.2 上游原始地址（开工入口）

| 资源 | 地址 | 用途 |
|---|---|---|
| 官方主页 | https://phylipweb.github.io/phylip/ | 版本说明、项目介绍 |
| 官方分发网站仓库 | https://github.com/phylipweb/phylip | 分发页面、文档、下载资源；不要直接视为干净的当前源码主仓 |
| 官方源码下载入口 | https://phylipweb.github.io/phylip/getme-new1.html | 下载 Linux/Unix C 源码与文档归档 |
| 下载页当前指向的 tar.gz | https://phylipweb.github.io/phylip/download/phylip-3.697.tar.gz | 文件名为 3.697；本轮未成功取得归档字节，必须核对实际版本 |
| 官方编译说明 | https://phylipweb.github.io/phylip/sourcecode.html | 原始编译及平台说明 |
| 第三方源码镜像 | https://github.com/dunnlab/phylip | 3.697 历史快照，作为易审计的备用来源 |
| Bioconda 包 | https://bioconda.github.io/recipes/phylip/README.html | 3.697 软件包与旧版参考执行环境 |

### 1.3 版本与许可证

官方首页称 3.698 已提供源码，并修复一致树相关缺陷。官方说明自 3.696 起转向允许再使用的开放源代码许可证；官方分发网站仓库显示 BSD-2-Clause，Bioconda 将 PHYLIP 标为 BSD。

注意：官方下载文字描述 3.698，但该页实际 tar.gz 链接的文件名仍为 3.697。本次查阅未核验二进制归档内容，不能认定该文件内部一定是 3.698。更不能把早期 3.695 及更旧版本的授权条件自动视为新许可。历史文档也可能适用单独的版权声明。

本项目原则：

- 使用官方提供的开放源码版本作为参考，先核验实际内容、版本宏、发行说明及包内许可证。
- 独立重写数值算法及基础设施；保留必要的上游归属和原始版权声明。
- 若移植任何上游代码，或再使用其他项目代码，按文件记录来源及许可证；不混入与拟定项目许可证不兼容的实现。
- 推荐新实现采用 BSD-2-Clause（最终取决于依赖和授权审计）；不可仅凭网站仓库的标签给全部历史源码重新授权。
- 原始 PHYLIP 二进制和数据作为回归测试基线，不直接成为新运行时的必需依赖。

### 1.4 Baseline 获取步骤

在可以访问上游网站的开发环境中执行：

```bash
mkdir -p upstream
cd upstream
curl -fL https://phylipweb.github.io/phylip/download/phylip-3.697.tar.gz \
  -o phylip-upstream.tar.gz
sha256sum phylip-upstream.tar.gz
tar -tzf phylip-upstream.tar.gz | head -60
# 检查归档内容后再解包并编译
```

若官方归档无法取得：

```bash
git clone https://github.com/dunnlab/phylip.git phylip-mirror
git -C phylip-mirror rev-parse HEAD
```

镜像 README 给出的参考编译入口是 `phylip-3.697/src/Makefile.unx`。需实际检查相应 Makefile 和选定程序的构建方法，不假设命令可在任意现代编译器上直接通过。

创建 `docs/upstream/UPSTREAM_MANIFEST.md`，记录：

- 下载日期、链接、SHA256 / Git commit；
- 真实版本、构建工具链、全部使用的源码许可；
- 本次候选程序的文件位置与共享依赖；
- 官方文档、算法原始论文、示例输入及参考输出；
- 已知缺陷、版本差异、哪些行为需兼容、哪些是有意修正。

优先寻找 `dnadist.c`、`protdist.c`、`neighbor.c`、`fitch.c`、`kitsch.c`、`seqboot.c`、`consense.c`、`treedist.c`、`contml.c`、`contrast.c`、`gendist.c` 及相关共享代码。以上是按原程序名提出的审计清单，具体文件及依赖须由源码确认。

---

## 2. 为何重构：工程问题而非算法年代歧视

| 原有设计 | 实际问题 | PHYLOCORE 的改进 |
|---|---|---|
| 交互式菜单 | 难于脚本化和自动记录参数 | 统一 CLI、配置及 C++ API |
| 常用默认文件名 infile/outfile/outtree | 多任务需控制工作目录；自动化繁琐 | 显式 I/O 路径、流与独立输出 |
| 经典 PHYLIP 名称字段 10 字符 | ID 截断、碰撞和映射困难 | 内部稳定 taxon ID 与任意长度标签，支持严格格式及 relaxed 格式 |
| 各程序分别读写中间文件 | 重复解析、磁盘 I/O、格式转换 | 共享 Alignment、DistanceMatrix、Tree、TreeEnsemble |
| 经典 CPU 数据循环 | 大规模 pairwise 运算和重复采样难以充分利用现代设备 | 优先重构数据布局，再做 SIMD、并行和 GPU |
| 以一次建树为基本单位 | 多基因、多模型、多 Bootstrap 需外部调度 | Batch / streaming 执行图 |
| 统计方法与数值实现耦合 | 难复用优化器、分析梯度或扩展新目标函数 | 可组合算子、求解器、模型接口 |
| 缺少现代库式接口 | 与脚本生态和外部工作流耦合较深 | 原生 C++ API/ABI、静态 CLI、可复现流水线 |

不是每一个 PHYLIP 程序都必须有上述全部问题，也不应将默认文件名误解为所有情况下都不能更换。具体瓶颈必须由源码和 profile 实证。

---

## 3. 现有生态：明确不抢哪些地盘

| 竞争者 | 已经解决的问题 | 本项目策略 |
|---|---|---|
| IQ-TREE / RAxML-NG | 全功能 ML 建树、高级进化模型、树搜索、多核/SIMD | 不重做其主业务；可作为外部结果和拓扑参考 |
| UGENE | GUI、序列浏览、比对工作流及建树集成；其文档明确 PHYLIP NJ 在后台使用原 PHYLIP 实现 | 不做 GUI；未来可以提供新后端 |
| DecentTree | 并行 NJ/BIONJ/UPGMA，面向大数据的 C++ 库 | 它是现代 NJ baseline；不宣称普通并行 NJ 是创新 |
| RapidNJ / dynamic NJ / anjl | 快速或动态 NJ 搜索 | 实现准确性和性能对照，优先采用算法级剪枝思想 |
| FastME 2.0 | DNA/蛋白质距离、最小进化、拓扑搜索及 Bootstrap | 核心距离流水线对手；区分其最小进化目标和本项目 WLS 残差目标 |
| ape / phangorn / phytools | 丰富的 R 系统发育分析、距离拟合及性状统计 | 参考实现与验证基准，提供独立批量数值内核而非重做全部 R 生态 |
| phylolm | 线性时间多种性状模型似然与回归 | 不把基础线性时间 Gaussian pruning 当作创新 |
| TreeDist / tqDist | 树距离、split 信息及快速 quartet/triplet 比较 | 优先树系综原生数据结构和跨阶段融合，单项算法与强基线对比 |
| TreeTime | 时间树、分子钟、祖先序列分析 | kitsch 的距离约束不等于重新实现 TreeTime 的全功能模型 |

**真正空缺需要 benchmark 驱动验证：** 一个可以原生复用充分统计量、并行处理大量重采样、进行树结构受约束数值优化、后续直接分析整个树系综的紧凑计算库。不能凭模块名称或旧软件存在就宣布无人做过。

---

## 4. 继承范围

| PHYLIP 原程序 | 新模块 | 目标 | 优先级 |
|---|---|---|---|
| dnadist | distance.nucleotide | DNA/RNA 距离与位点统计 | P0 |
| protdist | distance.protein | 蛋白质进化距离及可选数值优化 | P1 |
| seqboot | resampling | 重采样权重、pattern compression、批处理 | P0 |
| neighbor | tree.construct | NJ、BIONJ、UPGMA 与参考实现 | P0 |
| fitch | tree.fit | LS/WLS、分支长度约束、拓扑改进 | P1 |
| kitsch | tree.clock | contemporaneous tips 的距离树与时钟约束 | P1 |
| consense | ensemble.consensus | split 支持度、严格/多数一致树 | P0 基础 / P1 扩展 |
| treedist | ensemble.metrics | RF、加权距离、距离矩阵和聚类 | P1 |
| contrast | trait.pic | 独立对比、性状关联 | P2 |
| contml | trait.gaussian | 连续性状 BM 模型、扩展 OU、多性状模型 | P2 |
| gendist | population.distance | Nei、Cavalli-Sforza chord、Reynolds 距离 | P2 |
| dnaml/proml、全部简约法、GUI 绘树 | 不纳入主线 | 避免无限扩张 | 非目标 |

注意：传统 contml 还包含基因频率相关模型，并且旧连续性状模型有独立、同速等假设。基因频率模式可作为后续独立扩展，不自动与任意多性状 Gaussian 模型等价。P0 不要求实现表中全部功能。

---

## 5. 核心架构

```mermaid
flowchart TD
    A[Aligned DNA / RNA / Protein] --> B[Alignment and site patterns]
    B --> C[Resampling weights]
    B --> D[Distance engine]
    C --> D
    D --> E[NJ / BIONJ / UPGMA]
    E --> F[Tree branch and topology solver]
    D --> F
    E --> G[Tree ensemble]
    F --> G
    G --> H[Consensus / RF / Split support]
    G --> I[Tree uncertainty analysis]
    J[Continuous traits] --> K[Tree Gaussian and PIC engine]
    E --> K
    F --> K
    G --> K
```

### 5.1 统一数据对象

- **TaxonTable**：无截断字符串标签与稳定整数 ID，明确 ID 重复、重命名、交集、重排语义。
- **Alignment**：等长已比对序列；DNA/RNA/蛋白质字母表、partition、site weight、缺失/歧义状态。不是 MSA 生成器。
- **SitePatternTable**：保持完整跨 taxon 列模式、模式频数、原始位点映射及 partition；压缩时不能混合不同模型/分区。
- **DistanceMatrix**：对称 packed lower-triangle 存储、显式有效性掩码及单位/模型元数据；可选择 dense、memory-mapped、tiled 输出。
- **TreeTopology**：稳定 taxon ID、内部节点 ID、parent/children 或无根邻接结构；以数组表示，支持多分叉、根操作、拓扑改动。
- **BranchLengths**：与边 ID 对齐的连续值，枝长单位及负值处理策略显式化。
- **TreeEnsemble**：树拓扑与枝长、权重、replicate ID、seed、模型参数；支持 streaming。
- **TraitTable**：taxon × trait 矩阵，单位、缺失值、观测噪声及协变量。

### 5.2 工程语言与后端

- C++20 + CMake，参考 FP64 CPU backend 是最终正确性基线。
- x86 SIMD（AVX2/AVX-512 capability dispatch）；其他平台先保证标量 CPU 正确性。
- CUDA backend：仅在适用的批量距离、重采样、算子/求解器及树系综阶段使用 GPU。
- 原生 C++20 API 与 CLI 使用同一核心；不引入脚本语言或框架运行时。
- CPU-only 发布默认静态链接为单文件 CLI；CUDA 作为可选 C++/CUDA 组件单独构建，不强制 CPU 用户安装 GPU 运行时。
- 不预选 Rust/C++ 双语言核心，减少重复实现；CLI 与 C++ API 使用同一核心。

---

## 6. 技术主线 A：现代进化距离计算

### 6.1 核心是充分统计量，不是把旧 C for-loop 一行行翻译到 CUDA

令 N 为 taxa 数量，L 为比对长度，P 为压缩后的位点模式数。对每个字母 a，定义 X[a] 为 N × P 的指示矩阵，M 为有效字符掩码，w 为位点模式权重。则 pairwise 计数为：

$$
C^{ab}_{ij} = \sum_{p=1}^{P}w_p X_{ip}^{a}X_{jp}^{b},
\qquad
V_{ij} = \sum_{p=1}^{P} w_p M_{ip}M_{jp}.
$$

对应矩阵形式：

$$
C^{ab}=X^a\operatorname{diag}(w)(X^b)^\mathsf{T}.
$$

其中 V 是 pairwise deletion 政策下的共同有效位点权重；对于硬 one-hot 且 1 个有效字符对应 1 个状态，匹配计数为：

$$
C^{\rm match}_{ij}=\sum_a C^{aa}_{ij},\quad
p_{ij}=1-\frac{C^{\rm match}_{ij}}{V_{ij}}.
$$

注意：

- 不应将 N × N × 20 × 20 的全部蛋白质统计量长期驻留；只按模型需求收集必要统计量，或分 tile 计算。
- 标准 DNA 模型（JC69、K80 等）可用少量计数；LogDet 及一般成对模型可能需要完整替换表。
- 支持 RNA 的 U/T 映射及明确的分区模型；不能把 RNA 二级结构成对依赖或 indel 模型偷换为普通独立位点 DNA 模型。
- 复现 PHYLIP 的 F84、Jukes-Cantor、Kimura、LogDet 及其实际支持参数；TN93 与新增模型另行验证。
- gap、N、IUPAC ambiguity、蛋白质 X/B/Z 等应有明确策略：complete deletion、pairwise deletion 或经过验证的 ambiguity likelihood。分数 one-hot 不自动等价于对未知状态进行严格似然边际化。
- 对无共同有效位点、饱和距离、奇异 LogDet、非有限值提供明确定义的错误或状态；不得静默替换成任意有限常数。

### 6.2 模型优先级

| 模型 | 实现方式 | 说明 |
|---|---|---|
| p-distance/Hamming | bit count 或匹配计数 | 参考测试 |
| JC69 | 闭式 | 接近饱和时显式处理 |
| K80 | transition/transversion 统计 | 闭式 |
| F84、TN93 | 依模型处理频率及距离 | 先验证与参考参数定义一致 |
| LogDet | 小矩阵 determinant / logdet | 对零频数、奇异性和修正项显式定义 |
| JTT/Dayhoff 等 | pairwise ML 距离 | 稳定的 1D 参数搜索；按上游定义复现 |
| WAG/LG 等 | 后续扩展 | 使用核验过的速率矩阵、频率与许可 |

对一般可逆替换模型，令 Q 为速率矩阵，P(t)=exp(Qt)。平稳、同质且沿路径模型一致的 pairwise likelihood 可写作：

$$
\log L_{ij}(t)=\sum_{a,b} C_{ij}^{ab}
\log[\pi_a P_{ab}(t)].
$$

对于歧义、缺失、位点速率混合或分区模型，需要保持各自的 likelihood 语义，不能混用由不同模型产生的计数。

- 利用 Q 的谱分解、稳定的矩阵指数及有界标量优化。
- 可复用 Q、频率和模型特定缓存，不重复逐位点扫描。
- 对 t→0 或长枝导致的数值退化进行测试。
- 如引入梯度或 Hessian 辅助求解，必须有括区/回退方案，确保不产生无效距离。

### 6.3 多后端算法选择

1. **Bit-packed 路线**：DNA 2-bit 编码加有效性/歧义掩码，XOR、popcount、SIMD；适用于均匀权重硬字符计数。
2. **GEMM 路线**：one-hot / 模式编码、加权矩阵乘；适用于批处理、部分加权统计、需要替换表的模型。
3. **Fused CUDA 路线**：按 pair/site tile 融合计数和距离变换，减少中间张量和 kernel launch。
4. **Scheduler**：依据 N、P、模型、重采样批次、显存、精度与硬件能力挑选后端，而非强制所有任务走 Tensor Core。

整数计数必须保证累加范围；例如 INT32 可能溢出，FP32/低精度计算只能在误差有界且经过验证时启用。优先复用 RESIDUUM 的经验，但不要求耦合其源码或依赖。

### 6.4 规模约束

标准两两距离输出本身具有 O(N²) 大小；压缩位点模式不会消除该限制。

| taxa N | FP64 完整矩阵 | FP64 仅下三角（不含对角） |
|---:|---:|---:|
| 1,000 | 8 MB | 约 4 MB |
| 10,000 | 0.8 GB | 约 0.4 GB |
| 50,000 | 20 GB | 约 10 GB |
| 100,000 | 80 GB | 约 40 GB |

以上仅是矩阵字节数（十进制单位），不含缓存、建树 workspace 和批次维度。需支持 tiled、packed、mmap/out-of-core；若采用稀疏/近似距离方法，作为独立模式明确误差与假设。不得宣称任意 dense exact 距离法可以突破 O(N²) 输出下界。

---

## 7. 技术主线 B：重采样与批量建树

### 7.1 Bootstrap 不生成上千份实体序列

经典的非参数位点 Bootstrap 中，每个 replicate 抽取 L 个（有放回）位点。将抽样结果表示为计数：

$$
\mathbf w^{(b)}\sim\operatorname{Multinomial}(L;1/L,\dots,1/L).
$$

对于可交换且同分区的位点，如果先按完整列模式压缩，则可以直接按原模式频数采样模式计数：

$$
\mathbf w_{\rm pattern}^{(b)}\sim
\operatorname{Multinomial}(L; m_1/L,\dots,m_P/L).
$$

这在上述普通独立位点重采样条件下，与先抽原始列再累积模式计数分布等价；不适用于需要保留相邻关系的 block bootstrap、特殊成对位点、不同分区混合或不同抽样设计。

实现：

- IID site bootstrap、分区内 bootstrap 起步。
- Jackknife、block、gene/locus bootstrap 后续分别定义。
- 确定性的 seed + replicate ID 派生随机流，避免线程调度改变结果；跨 backend 的随机数是否逐位相同应单独约定。
- 原序列保持只读；生成权重、切分批次、距离计算、建树和 split 汇总形成 streaming pipeline。
- 不分配 B × N² 的全量矩阵，限制在显存/内存预算内；运行中完成的 replicate 立即回收 workspace。
- 存储全部树为可选项。仅需支持度时可直接在线聚合。

### 7.2 NJ / BIONJ / UPGMA

Canonical NJ：

$$
Q_{ij}=(n-2)d_{ij}-r_i-r_j,\qquad
r_i=\sum_k d_{ik}
$$

选择 Q 的最小 pair 合并，并更新距离与行和。朴素算法每轮全扫描，时间 O(N³)，常规矩阵内存 O(N²)。NJ 拥有逐轮依赖，单棵小树不一定适合 GPU。

策略：

- 先写单线程确定性 canonical NJ reference。
- 再研究 RapidNJ 和 dynamic NJ 的精确剪枝条件；在保持 NJ 目标及 tie-break 规则情况下减少搜索量。
- BIONJ 与 UPGMA 独立实现、明确各自的方差更新和聚类假设。
- 在大量中小树的 Bootstrap 中优先利用批次并行；GPU 单树实现必须证明收益。
- 比较浮点、等距、负枝长、近零枝长、并列 Q 值时的行为；负枝长处理不能改变模式语义而不告知。
- 精确模式与 heuristic/approximate 模式分开；不能将不同拓扑默认归因于“GPU 浮点误差”。

需对标 DecentTree、FastME 和 dynamic NJ 等现代实现，而不仅仅是原始 PHYLIP。

---

## 8. 技术主线 C：可微树结构数值优化

### 8.1 从 fitch 抽象为通用 LS/WLS

对固定拓扑 T、观测 pairwise distance D 和枝长向量 ℓ：

$$
\min_{\ell\ge 0}
\frac12\sum_{i<j} w_{ij}[d_T(i,j;\ell)-D_{ij}]^2
+R(\ell;\theta).
$$

其中 d_T(i,j;ℓ) 为唯一树路径上枝长之和。经典 Fitch-Margoliash 权重可表达为 D 的负幂（具体参数及重复观测处理按原算法核验）；现代版本允许显式权重、掩码以及经验证的鲁棒损失或正则化。

要注意 D=0 所导致的权重奇点。必须提供清楚的零距离策略，而不是默默添加任意 epsilon。

设 A_T 为 pair-to-edge 路径矩阵：

$$
d_T=A_T\ell,
\qquad
(A_T)_{(ij),e}=\mathbf 1[e\in\operatorname{path}_T(i,j)].
$$

于是固定权重与二次目标下：

$$
\nabla_\ell L=A_T^\mathsf{T}W(A_T\ell-D),
\qquad
H v=A_T^\mathsf{T}W A_T v
$$

未计入额外正则项时，上述 Hessian-vector product 是精确的，不必形成 H。

### 8.2 Matrix-free 树算子

A_T 的形状约为 O(N²) × O(N)，显式构造会十分浪费，即使稀疏也取决于树路径长度。

- Forward：根到节点的距离加上 LCA 查询，
  $$d_T(i,j)=h_i+h_j-2h_{\operatorname{LCA}(i,j)}.$$
- Adjoint：对每个 pair 残差 r_ij，在 i 和 j 节点各加 r_ij、在 LCA 节点减 2r_ij；随后 postorder 累积，每条父边得到子树和。这恰好实现 A_T^T r，不需要显式路径矩阵。
- 实现可批处理的 Euler tour/LCA、树 prefix/postorder 及 pair tile。
- 对稠密 D，单次 forward/adjoint 仍需遍历 O(N²) pair；LCA 数据结构、并行规约、working set 决定实际速度。
- 对缺失或稀疏观测直接按 pair list 执行；不宣称超过信息下界。
- 以显式 A_T 的小例子、inner-product adjoint test 来验证实现。

### 8.3 优化器

- Unconstrained LS / WLS：QR/SVD 小问题参考；LSQR/LSMR 或合适的 Krylov matrix-free 算法处理大问题，注意 normal equations 条件数平方问题。
- 非负枝长：NNLS active-set、projected gradient 或受约束拟牛顿；返回 KKT residual、迭代状态、目标值和不可识别性警告。
- 批量问题可以共享拓扑及 LCA 缓存，也支持不同树的分组批处理。
- 可选结构化预条件器，按求解精度和真实收敛率评估。
- 低精度加速只有在 residual / KKT 和高精度回退充分验证之后才开放。

### 8.4 拓扑和分子钟

拓扑是离散对象，优化拆分为：

1. NJ/UPGMA 或其他来源给定初始拓扑；
2. 固定拓扑下优化连续枝长；
3. NNI/SPR 产生候选拓扑；
4. 使用局部增量算子、warm start 或严格筛选加速候选评分；
5. 在指定目标函数改善时接受拓扑移动。

先实现逐候选精确评分参考，再引入增量算法，不许用未经证明的局部近似冒充全局最优。

kitsch 风格时钟模型：对 contemporaneous tips，所有叶节点距根相同；以节点高度/时间差表示非负枝长，在固定拓扑下求有根 ultrametric 距离拟合。先验证高度单调约束与 root-to-tip 等长；异时采样、relaxed clock 和分子速率模型是新增问题，不默认属于原 kitsch 等价范围。

### 8.5 自动微分边界

固定拓扑、正则条件充分、活跃约束集稳定时，可用传统隐式微分，避免对全部 solver 迭代反向传播。

对带参数 θ 的平滑最优性条件：

$$
F(\ell^*,\theta)=0,\qquad
\frac{d\ell^*}{d\theta}=-
(\partial_\ell F)^{-1}\partial_\theta F.
$$

- 无约束光滑目标：基于 Hessian-vector product 计算 VJP/JVP。
- NNLS：在稳定活跃集的自由变量子空间求导；活跃集切换及奇异 Hessian 处导数可能不连续或不唯一。
- 离散拓扑选择、argmin tie、树重排不可默认 differentiable；拓扑变化处给出明确行为。
- 先用有限差分和显式小型解验证；再实现 C++ 自定义微分规则。
- 应用方向包括距离权重学习、树正则化、给定观测性状的分支长度调整、多基因距离的联合拟合。完整 ML phylogeny 不在本阶段。

---

## 9. 技术主线 D：树系综引擎

### 9.1 Split 表示

对同一 taxon universe 的无根树，将每条内部边转为 split/bipartition；按规范规则把互补分区映射至唯一表示（例如基数较小一侧，等大时按固定字典序）。有根树另定义 clade 语义。

- 小数据使用 bitset exact keys。
- 大数据研究 sparse/compressed keys、线性时间树比较或 verified hash representations；不可将概率性 hash 碰撞直接当成 exact equality。
- 明确所有树的 taxon 宇宙与缺失 taxon 的处理策略；默认相同标签集合，非同集树需显式求交或选其他经定义的指标。

### 9.2 在线统计

- 严格一致树、majority-rule consensus，兼容 split 选择。
- 树分支支持率：某 split 在 replicate 中出现次数 / 有效树数量，支持加权版本。
- RF distance、normalized RF（定义归一化分母）、weighted RF / branch score（明确缺失 split 的长度处理）。
- 两树比较、B×B 树距离、代表树选择、树空间聚类。
- Quartet/triplet 需要专门的高效算法；参照 tqDist，不得实际枚举全部四元组作为大规模主实现。

对 B 棵树，完整 B×B 距离矩阵也有 O(B²) 输出下界。支持 streaming 与近邻查询模式。

Bootstrap 支持度不等于贝叶斯后验概率，距离树系综也不自动等于某个严格统计模型的后验样本。报告中明确抽样方法、树算法及支持度定义。

### 9.3 研究延伸

利用矩阵自由优化、批量距离与标准树对象统一分析：

- 非参数重采样导致的拓扑与枝长不确定性；
- 多基因树之间的 disagreement；
- 多进化模型、距离权重、缺失处理策略产生的敏感性；
- 后续可选 consensus 或代表树上的性状推断。

不是单独重做 TreeDist 的全部指标，而是将树系综变为整个计算流水线的一等数据类型。

---

## 10. 技术主线 E：连续性状与系统发育统计

### 10.1 BM/OU 统一为树状 Gaussian model

BM 模型的一种标准表示：

$$
x_v\mid x_u\sim\mathcal N(x_u,\ell_{uv}\Sigma),
$$

其中 ℓ 是非负时间/枝长，Σ 为性状演化协方差。需要指定根状态固定、估计或适当的先验。

标量 OU 模型的转移：

$$
x_v\mid x_u\sim\mathcal N(
\mu+e^{-\alpha\ell}(x_u-\mu),
\tfrac{\sigma^2}{2\alpha}(1-e^{-2\alpha\ell})).
$$

对 α→0 的 BM 极限使用稳定数值实现；一般 multivariate OU 的协方差转移需单独计算和验证。

- 用 Gaussian pruning / message passing 在树上消元和推断潜在内部性状。
- 实现 PIC、PGLS、祖先性状后验/条件估计、观测噪声及缺失数据。
- 单性状在固定模型与合适树上可实现对节点数线性的计算；多性状一般有矩阵分解成本，不将其称为对所有维度均线性。
- 可用 autodiff 或解析 adjoint 获取模型参数/枝长导数。
- 连续特征 covariance 参数保证正定，例如 Cholesky 参数化。
- 先验证经典 contml/contrast 假设范围，再增加扩展模型。

已有 Ho & Ané 的线性时间算法及 phylolm，故基础 pruning 不是新算法贡献。候选创新是多个 trait、模型、树及回归任务的统一批处理、高性能可微内核，以及不确定性传播接口。

### 10.2 与现有研究的关联示例

在 GPCR 跨物种结合自由能研究中，可以将：

- 已对齐的 GPCR 同源序列及其系统发育树；
- 不同物种的实验或计算结合自由能；
- 结构、口袋残基或药理性状；
- 观测误差/ABFE 估计方差；

组织在同一 taxon universe 下，评估性状是否具有系统发育相关性，并将树不确定性传播至回归结果。

此处是未来应用示例：尚未证明 BM 或 OU 适用于这些性状，也不能仅凭序列树推断结合自由能或生物学因果关系。需要足够样本、同源关系与统计模型检验。

### 10.3 gendist 扩展

在后期引入基因频率输入、Nei 距离、Cavalli-Sforza chord distance 和 Reynolds genetic distance。按原始定义明确 locus、等位基因标签、缺失数据、样本量和频率归一化，不能将群体遗传频率距离与序列替换距离直接混用。

---

## 11. API 与使用方式（部分 CLI 已实现，完整 API 为设计目标）

### CLI

```bash
# 计算距离矩阵
phylocore distance aligned.fasta --alphabet dna --model k80 \
  --output distances.txt

# 对既有距离矩阵建树
phylocore build distances.txt --method nj --output tree.nwk

# 固定拓扑的枝长拟合
phylocore fit tree.nwk --distances distances.txt \
  --objective fitch-margoliash --nonnegative --output fitted.nwk

# 单进程批量 Bootstrap 和共识
phylocore bootstrap aligned.fasta --model jc69 --method nj \
  --replicates 1000 --seed 42 --output-dir result/

# 树系综分析
phylocore consensus result/trees.nwk --method majority --output consensus.nwk
phylocore treedist result/trees.nwk --metric rf --output rf.txt
```

输入输出同时支持显式文件、pipeline 参数及文档定义的 stdout/stderr 行为。距离矩阵采用原生文本或 packed 二进制格式，interchange 元数据需定义；不引入依赖外部脚本生态的封装格式。FASTA、Newick、严格/relaxed PHYLIP 是前期必需；NEXUS 后续。

### C++ API

```cpp
#include <phylocore/phylocore.hpp>

int main() {
  auto aln = phylocore::read_alignment("aligned.fasta");
  auto dist = phylocore::distance(aln, "k80");
  auto tree = phylocore::neighbor_joining(dist);
  auto ensemble = phylocore::bootstrap(aln, "k80", "nj", 1000, 42);
  auto consensus = ensemble.consensus("majority");
  auto rf = ensemble.distance_matrix("rf");
}
```

设计要求：算法状态不会依赖进程当前目录；每次运行输出模型、输入 hash、参数、随机种子、dtype、backend、版本、诊断和耗时；CLI 与 C++ API 使用同一核心，不重复实现数值算法。

---

## 12. 仓库建议布局

```text
PHYLOCORE/
├── CMakeLists.txt
├── LICENSE
├── NOTICE
├── README.md
├── include/phylocore/
├── src/
│   ├── core/               # TaxonTable, Alignment, Tree, packed buffers
│   ├── io/                 # FASTA, PHYLIP, Newick
│   ├── patterns/           # column compression and partition
│   ├── distance/           # nucleotide, protein, model registry
│   ├── resampling/         # RNG, weights, replicate scheduler
│   ├── tree/               # NJ, BIONJ, UPGMA, topology structures
│   ├── operators/          # path/LCA forward and adjoint
│   ├── optimize/           # WLS, NNLS, NNI/SPR, clock
│   ├── ensemble/           # splits, consensus, metrics
│   ├── traits/             # PIC, BM, OU, PGLS
│   ├── population/         # gene frequency distances
│   ├── backend/
│   │   ├── cpu/
│   │   └── cuda/
│   └── cli/
├── tests/
│   ├── reference/
│   ├── upstream_regression/
│   ├── properties/
│   └── differential/
├── benchmarks/
├── examples/
└── docs/
    ├── upstream/
    ├── adr/
    ├── mathematics/
    └── validation/
```

上游归档不得在未确认授权之前直接提交；合规的参考测试数据与制作脚本分开管理。不要默认使用全部第三方代码作为 vendor 依赖。

---

## 13. 施工计划与验收门槛

### M0 — 原项目审计与参考环境

- 获取真实上游归档，锁定版本、许可、hash、编译参数。
- 逐程序读算法说明、数据结构、I/O、随机数与边界处理。
- 原 PHYLIP 测试以独立目录执行，避免固定文件名覆盖。
- 保存合法测试输入、参数、输出及解析器。
- 锁定现代对手版本和许可证，不把旧 PHYLIP 当唯一对照。

**验收：** 能重现目标模块的参考行为；记录无法复现或已知缺陷。

### M1 — CPU 正确性核心（第一个可发布 MVP）

- TaxonTable、Alignment、SitePatternTable、DistanceMatrix、Tree。
- FASTA、PHYLIP、Newick I/O；任意长度标签与无碰撞导出策略。
- p-distance、JC69、K80。
- canonical NJ、UPGMA、基础 split/majority consensus。
- IID/bootstrap pattern weights、CLI 与 C++ 最小接口。

**验收：** CPU-only 安装，端到端生成树与一致树；验证模型、tie-break、缺失/饱和行为；全部提供参考测试。

### M2 — HPC 距离与重采样

- SIMD/bit packing、GEMM 路线、CUDA fused kernel。
- 模式压缩、分区、F84、TN93、LogDet、蛋白质距离逐项加入。
- tiled / packed / mmap 与 batch memory budget。
- exact NJ 加速与现代建树基线对照。
- 逐阶段 profiling、自动后端选择、并发与 CPU fallback。

**验收：** 同一统计语义、同一准确性等级下获得可测的吞吐或内存收益；任何无收益路径不默认开启。

### M3 — 树结构优化（核心自有方法）

- LCA/path operator 与 exact adjoint。
- 小问题显式 WLS oracle；矩阵自由 LSQR/NNLS。
- 多距离矩阵 / 多树批处理；NNI/SPR 与时钟约束。
- 经过验证的固定拓扑隐式微分与 I/O 接口。

**验收：** forward/adjoint 一致、目标函数和 KKT 条件满足、合成树恢复及有限差分梯度验证；与既有优化器对照。

### M4 — 树系综计算

- RF、加权树距离、strict/majority consensus、在线 split 支持度。
- 同 taxon universe 与多分叉处理；加权树与重复树。
- 稀疏/压缩表示，研究大规模 tree ensemble 分析。
- 完整流水线 benchmark。

**验收：** 在前述距离建树管线中无需中间序列文件和全量 B×N² 距离缓存；一致树和距离与参考工具核对。

### M5 — PIC / 连续性状与群体遗传

- BM scalar、PIC、PGLS，与 ape/phylolm 对照。
- 多性状、OU、测量误差、缺失和祖先状态推断。
- gendist 模型复现。
- 可选 GPCR 跨物种应用案例。

**验收：** 小规模显式 covariance 计算与树算法一致；模型导数验证；区分演化模型假设与实际数据支持。

---

## 14. 正确性、benchmark 与性能主张

### 14.1 回归测试矩阵

- 合成可加树距离：生成已知拓扑和枝长，在无噪声非退化条件下检验恢复或残差。
- 合成 ultrametric 距离、非负性约束、近零枝长、多分叉。
- JC69/K80 等可解析距离及模拟序列；饱和、全 gap、全相同序列、共同有效位点为零、标签超长/重复。
- 显式重采样列与 pattern-weight 方法在相同抽样索引下逐 replicate 对照；随机频率统计另外验证。
- 树 split 比较、根改变、叶标签置换、相同距离矩阵但并列最优 join；对于 ties 按设定评判等价性。
- adjoint 内积恒等式、有限差分 JVP/VJP、NNLS KKT residual、active-set switch。
- BM/OU 小树的显式协方差高精度 oracle、缺失观测及奇异参数边界。

### 14.2 性能矩阵

建议 N 取 128、512、2,048、8,192、32,768（更大规模按内存预算）；L 取 500、2,000、10,000；B 取 1、100、1,000，非全笛卡尔组合，挑选内存安全的代表场景。

- 重复位点比例、缺失率、替换深度、蛋白质字母表、树平衡性分别变化。
- 使用公开且可许可再分发的实数据（例如目标 GPCR 家族、病毒序列比对或开放 benchmark），记录来源、实际 N/L/P 与模型。
- 对单个 GPU 使用现有 RTX 3090 / 4090 等硬件；CPU 至少使用实际可用的 AVX2/AVX-512 机器，记录线程数与设备状态。
- 分别报告距离计数、模型求解、建树、枝长拟合、重采样、序列/数据传输、共识的 wall-clock。
- 包含总端到端时延、replicates/s、pairs/s、peak host/device memory、冷/热启动、误差与失败率。
- 对照：PHYLIP 参考；FastME、DecentTree/anjl、ape/phangorn、TreeDist/tqDist、phylolm 按功能选择。
- 对齐模型/参数、线程、缺失数据策略、筛选规则、精度和是否计入 I/O；不公平的比较另标记。

### 14.3 目标但非已实现结果

- CPU 现代化路径明显减少重复 I/O 和不必要的内存复制。
- GPU 后端优先在大批量距离或 Bootstrap 场景实现实测收益。
- M3 求解器在相同准确性/目标下展现性能、内存或可微能力优势。
- 不预先承诺任意固定倍数，不以击败几十年前的串行程序作为论文的唯一证据。

---

## 15. 发布与论文定位

### 软件层

首个稳定版保持范围紧凑：经典系统发育距离 + 重采样 + NJ/UPGMA + consensus，提供静态链接 CPU CLI、可选 C++/CUDA 后端、C++ API、完整文档、固定 baseline。

后续逐步加入 tree fitting、faster NJ、蛋白质替换模型及连续性状。向 UGENE 等现有前端提供可嵌入后端是可选合作方向，不是重写其功能。

### 方法论文候选（尚未证明创新性）

1. **Batched evolutionary distance and resampling**：充分统计量复用、模式权重、GPU/CPU 混合执行、显存预算下的树 Bootstrap 全流水线。
2. **Differentiable matrix-free distance-tree optimization**：树算子的高性能伴随、固定拓扑约束求解、隐式导数、多任务批量和拓扑邻域增量优化。
3. **Multi-tree phylogenetic comparative computation**：多性状 Gaussian 推断与树不确定性传播。

已有基于树路径的优化、动态 NJ、线性时间 Gaussian likelihood 和树比较成果，论文应以具体新增算法、可重复实验及强基线为核心，不把已有数学或简单工程移植写成原创突破。先做技术检索和实验，再决定是否拆分为独立论文或软件论文。

---

## 16. 开工指令（供后续代码代理使用）

1. 创建独立仓库 PHYLOCORE；不要从官方分发网站整仓 fork 后盲目重构。
2. M0 先完成上游归档及授权审计，记录 manifest 和基准运行方法。
3. 以算法替代而非界面复刻为核心；支持原始输入输出用于回归测试。
4. 先落地 CPU scalar reference 和统一数据对象，禁止一开始只写 CUDA。
5. M1 完成距离、Bootstrap、NJ/UPGMA 与共识完整最小流水线后，再启动性能优化。
6. 在 M2 比较 bit-packed / SIMD / GEMM / CUDA，不以 Tensor Core 为强制选型。
7. 在 M3 优先落地 path operator + adjoint 的自测，建立 matrix-free WLS/NNLS 再加入可微接口。
8. 每个新优化保留 baseline、独立正确性测试及可复现 benchmark；精确、近似、兼容和修正模式显式分离。
9. 不实现全套 ML 建树、GUI 或 MSA；未纳入主线的 PHYLIP 算法只有明确需求才立项。
10. 在证据不足时停留在工程目标，不许虚构性能数字、源码状态、兼容性或论文创新结论。

---

## 17. 参考资源

下列链接用于上游与竞争品审计。文中技术方案为拟定实现，不代表已取得功能或实测结果。本轮查阅日期 2026-12-23。

### 上游

- PHYLIP 官方主页与版本说明：https://phylipweb.github.io/phylip/
- 下载：https://phylipweb.github.io/phylip/getme-new1.html
- 官方分发仓库：https://github.com/phylipweb/phylip
- 第三方源码快照：https://github.com/dunnlab/phylip
- 原始 C 编译说明：https://phylipweb.github.io/phylip/sourcecode.html
- 距离及重采样程序：https://phylipweb.github.io/phylip/progs.algs.data.html
- Fitch 文档：https://phylipweb.github.io/phylip/doc/fitch.html
- Kitsch 文档：https://phylipweb.github.io/phylip/doc/kitsch.html
- 连续性状与独立对比：https://phylipweb.github.io/phylip/progs.data.cont.html
- 基因频率距离：https://phylipweb.github.io/phylip/progs.data.gene.html
- UGENE 集成 PHYLIP NJ：https://ugene.net/docs/alignment-editor/building-phylogenetic-tree/

### 现代算法和竞争软件

- Wang et al. (2023). DecentTree: scalable Neighbour-Joining for the genomic era. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btad536 ; https://github.com/iqtree/decenttree
- Clausen (2023). Scaling neighbor joining to one million taxa with dynamic and heuristic neighbor joining. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btac774
- anjl 作者关于 dynamic NJ 的说明：https://alimanfoo.github.io/2024/10/18/faster-neighbour-joining.html
- Lefort et al. (2015). FastME 2.0: A Comprehensive, Accurate, and Fast Distance-Based Phylogeny Inference Program. *Molecular Biology and Evolution*. https://academic.oup.com/mbe/article/32/10/2798/1212138
- TreeDist：https://ms609.github.io/TreeDist/
- Sand et al. (2014). tqDist: a library for computing the quartet and triplet distances between binary or general trees. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btu157
- Ho & Ané (2014). A linear-time algorithm for Gaussian and non-Gaussian trait evolution models. *Systematic Biology*. https://doi.org/10.1093/sysbio/syu005
- phylolm：https://github.com/lamho86/phylolm
- R phylogenetics 生态与相关软件：https://cran.r-project.org/web/views/Phylogenetics.html
- TreeTime：https://github.com/neherlab/treetime

---

**最终定位：PHYLOCORE 是从 PHYLIP 中选择性复活经典算法，并将其升级成现代高性能、可批量、可嵌入、连续参数可微的系统发育科学计算核心，而不是再造一个 1980 年架构的 PHYLIP。**
