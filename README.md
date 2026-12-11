# 行包暂存格里的扩散照明与双批读取

本地离线的合成台架资料与独立数学参考。`protocol.md` 给出物理契约，`samples` 提供两组参考和观测来件。需要 Clang C++17（试验用 Clang 14.0.6）及地址检查运行库。

`sh run.sh reference normal` 或 `sh run.sh reference boundary` 可核对均匀条件的解析来件；`sh run.sh inputs normal` 与 `sh run.sh inputs boundary` 检查台架输入区间。`sh run.sh asan` 在 ASan 下复跑两组夹具。
