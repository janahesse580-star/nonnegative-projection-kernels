# 非负投影核的最优尾项代价与尖锐渐近式

**janahesse580 · 公开预印本 v1.0.0 · 2026 年 12 月 27 日 · 尚未经过同行评审**

[中文研究总结](paper/Summary-zh.pdf) · [完整英文论文](paper/CompletePaper.pdf) · [LaTeX 源码](paper/CompletePaper.tex) · [English](README.md) · [版本归档](https://github.com/janahesse580-star/nonnegative-projection-kernels/releases/tag/v1.0.0)

如果已经知道非负核在对角线上的积分，那么两点距离大于 $R$ 的那部分质量，至少要承担多少代价？答案取决于投影秩。一个具体例子是水平和法向维数相等时，靠近右端点，即使把一个自然的标量优化问题精确解出，仍可能少算因子 $e^{-1/4}$。

## 问题和适用范围

记法向维数为 $n$，水平投影秩为 $k$，总维数为 $N=n+k$。每个分量由两个相同的非负函数取值相乘，再乘一个只依赖投影点对的水平因子。后者介于零与 $C$ 之间，在对角线上等于一。允许这些分量的非负可测混合。论文求使下式始终成立的最小 $K$。

$$
M\le C(\lambda/2)^n V_N R^N D+K T_R .
$$

其中 $M$ 为总质量，$D$ 为对角积分，$T_R$ 为距离大于 $R$ 的尾积分，$V_N$ 为单位球体积。完整假设见[论文第 I 部式 (1.1)–(1.2)](paper/CompletePaper.pdf#page=4)。结论限于指定核模型，没有解决一般欧氏等球最密堆积或其指数极限问题。

## 建议优先核验的定理

**固定投影秩的相对损失。** $K_{n,k}$ 为给定秩的最优代价，$K_n$ 为对秩一致的代价。设 $B=1-\lambda^2/4$，$\nu=nk/(n+k)$，$\alpha=B/(1-B)$，$p=1-\alpha$。对任意 $n\to\infty$、整数 $k\ge1$ 和 $\lambda\to2^-$，[第 I 部定理 1.1](paper/CompletePaper.tex#L358) 给出

$$
\frac{K_{n,k}-1}{K_n-1}\sim
\left(\frac{d_*}{c_{-p}}\right)^{p/\alpha}
\exp\left[-\frac{\nu}{n}\mathfrak C(B\sqrt{\nu})\right].
$$

这里 $d_*$ 是单位球投影产生的标量最大值，$c_{-p}=\alpha^{\alpha/p}$。曲率项来自方差约定为 $1/2$ 的截断高斯矩。公式比较的是两个超额，哪怕超额极小，误差仍按相对值衡量。无需假设维数比收敛。若 $k=n$ 且 $B\sqrt n\to0$，最后一个因子趋于 $e^{-1/4}$。

**曲率函数的唯一最大点。** [第 I 部定理 1.2](paper/CompletePaper.tex#L375) 给出唯一峰位约 0.010631，峰值约 0.53956233。两侧无界区间采用解析估计。中间紧区间有三套不同的计算方法，另有[共享有理分割](results/curvature-cover.tsv)及 [Lean 有限核验](lean/README.md)。

**Nash 近似的适用边界。** 正秩情形的相对等价当且仅当 $\nu B^{2/n}\to0$，秩零则当且仅当 $n^2B\to0$。[第 I 部定理 1.3](paper/CompletePaper.tex#L500) 给出对数过渡。若其中的比值趋于零，不能把绝对误差直接当作相对误差。

其余各部讨论有限维谱比较、半轴高斯算子及 Airy 修正、临界和超临界过渡、混合核的平均稳定性、逐截面固定质量的损失、变半径不等式和双输入区间相关。十部分别编号，目录和证明指引在英文论文第 2–3 页。

## 阅读和复核

| 目的 | 材料 |
|---|---|
| 对照已有结果和优先权 | [逐项原创性判断](docs/Originality.zh-CN.md) · [英文文献比较](docs/Related-work.md) |
| 核查量词、证明顺序和反例 | [证明依赖](docs/Dependencies.zh-CN.md) · [逆向审查](docs/Audit.zh-CN.md) |
| 验证有限计算 | [复算说明](docs/Verification.md) · [任务表](docs/Tasks.tsv) · [参考日志](results) |
| 确定结论边界 | [未解决的问题](docs/Open-problems.zh-CN.md) · [形式化范围](lean/README.md) |

较有独立价值的候选成果集中在正秩全范围内的相对渐近、附加曲率、Nash 判据和稳定性。经典锐 Young 与 Nash 常数、若干变换系数及实数同输入区间常数已有先行结果。查新结论随证据更新，不构成全球首创证明。

在干净的 Python 3.12 环境中，从项目根目录执行以下命令。

~~~sh
python -B code/check_package.py
python -B -E -S code/curvature_integer.py
python -m pip install -r requirements.txt
python -B code/run_all.py --blas-threads 1 --exact-logs
python -B code/run_all.py --blas-threads 16 --exact-logs
~~~

纯整数程序只依赖标准库。两种配置各运行 46 项和额外两次重放。固定质量表有少量浮点末位差异，各用预先选定的基准。程序会保留有限样本中的反例。Lean 已检查整数运算、网格覆盖和九条代数引理。实数区间语义、解析尾部、极值唯一性和其余定理仍需阅读论文证明。

## 署名、引用与许可

janahesse580 发起项目、确定问题与研究范围并批准公开。OpenAI Codex 开展数学推导和文献比对，构造与核验论证，编写并运行复算程序，完成局部 Lean 检查，撰写论文和说明。上述核验均在项目内完成，仍需外部专家复核。

引用时请注明 janahesse580，*Sharp tail costs for nonnegative projection kernels*，预印本 v1.0.0（2026）及[对应版本](https://github.com/janahesse580-star/nonnegative-projection-kernels/releases/tag/v1.0.0)。详见 [CITATION.cff](CITATION.cff) 与 [版本说明](CHANGELOG.md)。

原创软件采用 [Apache-2.0](LICENSE)。原创论文、文档、图表及证书数据采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，适用范围见 [NOTICE](NOTICE)。
