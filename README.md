# 行包暂存格里的扩散照明与双批读取

本地离线的合成台架资料与独立数学参考。`protocol.md` 给出物理契约，`samples` 提供两组参考和观测来件。需要 Clang C++17（试验用 Clang 14.0.6）及地址检查运行库。

`sh run.sh reference normal` 或 `sh run.sh reference boundary` 可核对均匀条件的解析来件；`sh run.sh inputs normal` 与 `sh run.sh inputs boundary` 检查台架输入区间。`sh run.sh asan` 在 ASan 下复跑两组夹具。

`sh run.sh bench` 运行新建的二维辐射输运与换位实验复核（`fixture/bench.cpp`)：独立无散射斜入射参考在三档网格（40×32/80×64/160×128）上核对出射强度相对误差（≤0.02);160×128 柜体、16 方向、四组反射/散射候选下核对出入与吸收光量闭合（≤入射 0.5%)；并输出两方案（改挡光片 / 标签换位）的读出量、各候选下第一批达标区域、第二批能读/不能读/需补测范围、可证实与可承诺累计光量及各预约可完成剂量范围。`sh run.sh asan` 会同时在 ASan 下复跑该复核。
