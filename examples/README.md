# PHYLOCORE examples

- `minimal.cpp`：构造内存中的 DNA 比对，计算 K80 距离并生成 NJ Newick 树。

构建并运行：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPHYLOCORE_BUILD_EXAMPLES=ON
cmake --build build --target phylocore_example_minimal -j2
./build/phylocore_example_minimal
```

完整 API 语义见 [`../docs/API.md`](../docs/API.md)。
