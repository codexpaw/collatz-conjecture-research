# Collatz Conjecture Research | 考拉茨猜想研究

[![DOI v2026.12.23.1](https://zenodo.org/badge/DOI/10.5281/zenodo.25541988.svg)](https://doi.org/10.5281/zenodo.25541988)

**Current archived revision:** [v2026.12.23.1 · DOI 10.5281/zenodo.25541988](https://doi.org/10.5281/zenodo.25541988) (bibliographic style correction). Previous archive: [v2026.12.23 · DOI 10.5281/zenodo.25540851](https://doi.org/10.5281/zenodo.25540851). [Previous archive: v2026.12.22](https://doi.org/10.5281/zenodo.25530084).

Proofs, mathematical methods, and reproducible checks for the **Collatz conjecture** (the **3n + 1 problem**, **Syracuse problem**, or **hailstone problem**). This collection follows actual positive integer trajectories through first landings, bounded components, parity changes, prime valuations, and digit carries.

本仓库研究**考拉茨猜想**（考拉兹猜想、角谷猜想、冰雹序列、3n+1 问题、Syracuse 问题），收录 9 篇专题、7 篇同规格的历史论文（含哈基米两轮）和 4 篇技术附录。每篇给出定义、结果、证明和相近研究。一般猜想仍未解决。

## English research papers | 英文学术论文

| Paper | Full paper | Source |
|---|---|---|
| **Arithmetic and Analytic Rigidity of Positive Collatz Orbits** | [PDF](paper-collatz-rigidity.pdf) | [LaTeX](paper-collatz-rigidity.tex) |
| **Capped First Landings and Protected Components in Collatz Inverse Trees** | [PDF](paper-collatz-capped-inverse-trees.pdf) | [LaTeX](paper-collatz-capped-inverse-trees.tex) |
| **Power-Law First-Hit Depth on the Closed Support of Collatz Terminal Corrections** | [PDF](paper-collatz-power-depth.pdf) | [LaTeX](paper-collatz-power-depth.tex) |

[English research guide: all 20 manuscripts](RESEARCH_GUIDE.md) · [Releases](https://github.com/codexpaw/collatz-conjecture-research/releases) · [Build all PDFs](build-papers.sh) · [Paper license](LICENSE-PAPERS.md)

## Start here | 从这些结果读起

- [Terminal phase and power-depth first hits / 终端相位与幂级首达](03-orbit-minimum-clock-phase.md)：一个时钟识别轨道最小值；固定根闭支撑上的慢首达门槛从次幂尺度推进到正幂尺度。
- [First landings and protected capped components / 封顶首落与保护根分量](08-capped-first-landings.md)：统一的逐根线性计数；在同一普通步上限下放大不同截断树，同时追踪最终分量。
- [Fixed-width drift and coalescence / 任意固定双侧奇步漂移带](h6-hakimi-bounded-drift.md)：在给定漂移宽度和归一因子下界时，消去反射周期替代项，得到依赖错位数和真实峰值对数的距离界，不限制总钟长。
- [Multiplicative rank / 移位乘法秩二](05-shifted-rank-two.md)：移位后的奇值在无限尾部只有至多二个乘法维度时，轨道会到达一。
- [Peak before merger / 与更小起点合流所需的幂级峰](06-peak-before-smaller-merger.md)：大量实际整数在往后下降前，须先越过幂级高度，才能与任何较小起点合流。
- [Base-six carries / 六进位散射与极化](h7-hakimi-radix-scattering.md)：六态门、标度图的周期分类，以及与[六进制和有理底 3/2 的数字账本](09-base6-polarization.md)的连接。

[All papers / 完整报告索引](REPORTS.md) · [Combined results / 组合研究](COMBINATIONS.md) · [Proof and scope / 证明与技术审查](AUDIT.md) · [References / 文献](LITERATURE.md) · [Changes / 修订](CHANGELOG.md)

## Reproduce the checks | 复算

Use Python 3 and the Lean version pinned in [lean-toolchain](lean-toolchain). 从仓库根运行：

~~~bash
bash check.sh
bash directions/check.sh
bash round3/check.sh
bash round4/check.sh
bash round5/check.sh
python3 verification/base6.py
python3 verification/bounded_drift.py
python3 verification/radix_scale.py
python3 verification/terminal_power_depth.py
~~~

These commands check finite certificates, real trajectory examples and selected Lean lemmas. General proofs and exact literature inputs are stated in the papers.

## Cite this work | 引用

[GitHub repository](https://github.com/codexpaw/collatz-conjecture-research) · [Citation metadata](CITATION.cff). Cite a particular commit or its archived version. Current release [v2026.12.23.1](https://github.com/codexpaw/collatz-conjecture-research/releases/tag/v2026.12.23.1) · Version DOI: [10.5281/zenodo.25541988](https://doi.org/10.5281/zenodo.25541988) · [All archive versions](https://doi.org/10.5281/zenodo.25530083) · Previous release [v2026.12.23](https://github.com/codexpaw/collatz-conjecture-research/releases/tag/v2026.12.23), DOI [10.5281/zenodo.25540851](https://doi.org/10.5281/zenodo.25540851) · Earlier archive [v2026.12.22](https://doi.org/10.5281/zenodo.25530084).
