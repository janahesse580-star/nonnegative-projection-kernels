# 分级对照与优先权判断

本表按[英文论文](../paper/CompletePaper.pdf)的部号和定理号定位。每个可点的编号都链接到[完整源文](../paper/CompletePaper.tex)的相应数学陈述，含表内略去的长公式。来源缩写链接到[作者、版本日期、原文与对读位置](Related-work.md)。同一结果的两种证明只计一次。

**判断尺度**　A 表示在所核范围内核心数学内容有明确差异的候选新增结果。B 是对既有结果的加强、推广或精化。C 是已知方法的直接推论、换元或独立证明。D 表示先行工作已覆盖。E 留给不确定的优先权、未证推广或证据不足的主张。高、中、有限表示对该项分类的把握，不是对数学正确性的概率估计。A、B 不构成全球首创证明。下文“否”表示由表列先行定理未见直接推出的办法，不排除其他文献或更短证明。

**模型与读法**　法向维数 $n$ 在第 VI–IX 部也记为 $m$，投影秩 $k$，$N=n+k$。在 I (1.1) 指定的非负可测分解、正交投影和有界水平因子下，优化
$M\le C(\lambda/2)^n V_N R^N D + K T_R$。$K_n=\sup_{k\ge0}K_{n,k}$，$K^{\rm pair}_n$ 是两个独立非负密度的代价。超额均指 $K-1$。等价号指比值趋于 1。表中不同部的局部参数可能重名，沿用各部原定义。

## 右端投影损失与极值

令 $B=1-\lambda^2/4$，$\nu=nk/N$，$\alpha=B/(1-B)$，$p=1-\alpha$。以下取 $n\to\infty$，任意整数 $k\ge1$，任意 $\lambda\to2^-$。$X=-n\log(1-\lVert w\rVert^2)/2-(n/2)\log(N/n)$，$w$ 是单位 $N$ 维球内均匀点的水平坐标。$d_*=\max_b D(b)$，$D(b)=\mathbb E[(e^{\alpha(X-b)}-e^{X-b})_+]/p$，$c_{-p}=\alpha^{\alpha/p}$。令 $d_l=\max_b\int_{-\infty}^b e^{l(z-b)}e^{-z^2}\,dz/\sqrt\pi$，以 $b_l$ 表示唯一取峰点，$g_l=-\log(d_l)/l$。本段高斯方差为 $1/2$。

| 位置 | 类别与把握 | 数学陈述 | 对读来源 | 可否直接推出，差异与限度 |
|---|---|---|---|---|
| [I 1.1](../paper/CompletePaper.tex#L358-L366) | A 中高 | $(K_{n,k}-1)/(K_n-1)\sim(d_*/c_{-p})^{p/\alpha}\exp[-(\nu/n)\mathfrak C(B\sqrt\nu)]$，无秩比、最低速率或场光滑假设。 | [WU](Related-work.md#wu) [WA](Related-work.md#wa) [JP](Related-work.md#jp) [CR](Related-work.md#cr) | 否。固定球、卷积范数和抛物面均值均未优化同一场上所有入射边。即使已知精确标量峰，$k=n$、$B\sqrt n\to0$ 仍少一个 $e^{-1/4}$。 |
| [I 1.2](../paper/CompletePaper.tex#L375-L385) | A 中 | $\mathfrak C(l)=(g_l-b_l)^2+(1-lb_l)/2$，两端为 $1/2,0$。先严格增后严格减，唯一峰位在 $(0.01063099618631,0.01063099618632)$，峰值在 $(0.53956232851052,0.53956232851053)$。 | [BM](Related-work.md#bm) [TR](Related-work.md#tr) | 否。标准逆 Mills 比性质与截断高斯次高斯代理未直接控制这个含对数峰值的二阶矩。程序证实特定函数的性质，未证其他表述中没人研究过它。 |
| [I 1.3](../paper/CompletePaper.tex#L500-L515) | A 中高 | $A=V_N/(V_k V_n)$，$\epsilon=1-(\lambda/2)^n$，$\mathsf N=A\epsilon(\sqrt{2(N+2)\epsilon}/j_{n/2,1})^n$。$\mathsf N/(K_{n,k}-1)=[1-(AB)^{2/n}]^{k/2}+o(1)$。相对等价当且仅当 $\nu B^{2/n}\to0$。 | [CL](Related-work.md#cl) [NB](Related-work.md#nb) [CM](Related-work.md#cm) | 否。Nash 给出候选常数，不能把固定 $n$ 极限直接代入双极限。右侧余项仅绝对一致。$k\to\infty$、$k/n\to r$、$\nu B^{2/n}\to s$ 时倒比趋于 $\exp[(s/2)(r/(1+r))^r]$，端点幂值为 $1,e^{-1}$。 |
| [I 11.1](../paper/CompletePaper.tex#L2198-L2207) | A 中 | $T_2>0$ 且实际超额除以最优超额趋于 1 时，按分量对角权 $\beta_1$ 有 $\int Q_f\,d\beta_1=o(B)$。$Q_f$ 为平移能量加 $B$ 倍截断对数质量罚项，$u_z^\dagger/\sqrt{W_*}$ 依联合测度趋零。 | [RS](Related-work.md#rs) [DE](Related-work.md#de) | 否。集合近等或固定支撑输运度量未给任意混合核的这两个带权缺口。无逐分量、无重排前的形状稳定性断言。 |
| [I 12.1](../paper/CompletePaper.tex#L2440-L2447) | A 中 | 每个非零截面都满足 $2\log(L_{f_z}/L_*)+y_0-a^\dagger=x\sqrt{W_*}$ 时，$(K_{n,k}^{[x]}-1)_+/(K_{n,k}-1)$ 与 $(1+x/\sqrt{W_*})_+^{W_*}e^{-x\sqrt{W_*}}$ 的全轴一致绝对差趋零。$W_*=-\alpha D(b_*)/D''(b_*)$。 | [BE](Related-work.md#be) [JP](Related-work.md#jp) | 否。固定每个截面的质量与仅固定总质量不同。结果对正部成立，不能在轮廓很小处声称相对等价。 |
| [I 13.1](../paper/CompletePaper.tex#L2567-L2577) | B 中 | $B\sqrt\nu\to\infty$，$\nu B^3\to t$，$nB^4\to s$。除以 $(K_n-1)R_{\rm sc}$ 的超额趋于 $e^{-1/t}$，改除以 $S_nR_{\rm sc}$ 则趋于 $e^{-1/t-1/(4s)}$，按连续端点取值。 | [WU](Related-work.md#wu) [IS](Related-work.md#is) | 否。前一项由水平峰移动产生，后一项另含法向强倾斜亏损。结论并不把两个单独的次阶展开直接相加成更高阶的场估计。 |

## 法向基准、更新函数与半轴谱

本段 $\phi,\Phi$ 是标准正态密度与分布函数。记 $M(s)$ 为 II 式 (1.2) 的高斯梯级更新变换，$t(H)$ 为半轴上 $e^{-H(x+y)}\phi(x-y)$ 的首特征值。$c_s=2^{1/3}\lvert z_1\rvert$，其中 $z_1$ 是最大 Airy 零点，$\beta=-\zeta(1/2)/\sqrt{2\pi}$，$\varkappa=-\zeta(-1/2)/(3\sqrt{2\pi})$。

| 位置 | 类别与把握 | 数学陈述 | 对读来源 | 可否直接推出，差异与限度 |
|---|---|---|---|---|
| [II 1.1](../paper/CompletePaper.tex#L3221-L3248)、[II 5.1](../paper/CompletePaper.tex#L3738-L3746) | A 中高 | 三个法向代价在 $1<\lambda<2$ 的超额均有相对一致式。右端 $G=\lambda\sqrt B$，$H=\sqrt n(B/(1-B))^{3/2}$，$K-1\sim G^n M(\sqrt{nB})^{-2}[t(H)/(1-B)]^{(1-B)/B}$。整个上下半区的正态拼接因子见 II 1.1。 | [CAP](Related-work.md#cap) [WU](Related-work.md#wu) [GL](Related-work.md#gl) [IS](Related-work.md#is) | 否。角尾、首阶谱极限和更新变换分别已知。此处以 $o(B)$ 对数误差反演后才得到超指数小量的相对精度。$K\to1$ 本身不够。 |
| [II 3.2](../paper/CompletePaper.tex#L3497-L3502)、[II 4.1](../paper/CompletePaper.tex#L3562-L3570)、[II 1.2](../paper/CompletePaper.tex#L3274-L3281) | B 中 | $a=\sqrt n/R$ 有界且正，$O/I=M(a)^{-2}(1+O(n^{-2/3}))$，球谱对数余项为 $O(a^2n^{-5/3})$。$0<L=-n\log(\lambda/2)\le L_0$ 时 $\log((K-1)/\mathcal A_n(L))=c_s^2/(5n^{1/3})+O_{L_0}(n^{-2/3})$。 | [DLMF](Related-work.md#dlmf) [GL](Related-work.md#gl) [SP](Related-work.md#sp) | 否。Bessel 零点展开能核对系数，未给任意极小 $a$ 的非局部球谱和边界积分联合余项。 |
| [II 7.1](../paper/CompletePaper.tex#L4004-L4017)、[II 7.2](../paper/CompletePaper.tex#L4038-L4056) | B 中 | 右端固定参数公式 $S_n$ 成为相对等价当且仅当 $nB^4\to\infty$。在 $L=o(n^{2/3})$ 内，Airy 式要求 $L=o(n^{4/9})$，乘 $\exp(2c_s\varkappa(2L)^{3/2}/n^{2/3})$ 后要求 $L=o(\sqrt n)$，对数下一项为 $-7L^2/(12n)$。 | [IS](Related-work.md#is) [GL](Related-work.md#gl) [DLMF](Related-work.md#dlmf) | 否。是新谱精度的推论。单独的首阶扩散或固定参数式均不足以决定这些失效尺度。 |
| [II 7.3](../paper/CompletePaper.tex#L4082-L4092) | B 中高 | 秩零 $L\to0$ 时 $(K-1)/\mathsf N_{n,0}\sim(L/(1-e^{-L}))^{n/2}$。相对等价要求且只要求 $nL\to0$，即 $n^2B\to0$。 | [CL](Related-work.md#cl) [NB](Related-work.md#nb) [DLMF](Related-work.md#dlmf) | 否。经典最佳常数确定基准，联合极限还要有统一的两参数误差。一般不能把幂比换成 $e^{nL/4}$。 |
| [III 1.1](../paper/CompletePaper.tex#L4274-L4284) | B 中高 | $\log t(H)=-c_sH^{2/3}+2\beta H+2c_s\varkappa H^{5/3}-H^2/6+O(H^{7/3})$，$H\downarrow0$。$H^{4/3}$ 项消失，单位正本征函数 $p_H(0)=\sqrt{2H}$。 | [IS](Related-work.md#is) [RR](Related-work.md#rr) [GL](Related-work.md#gl) [PC](Related-work.md#pc) [MD](Related-work.md#md) | 否。首阶 Airy 与边界位移有先行理论。附加谱系数和定量余项需边界配对和中心化积分。边界值本身由积分方程微分得到。 |
| [III 1.2](../paper/CompletePaper.tex#L4299-L4306) | A 中 | 取半轴调和函数 $w(x)=x+\beta+O(e^{-cx})$，$V(y)=\mathbf1_{y\ge\beta}w(y-\beta)$，$d(y)=V(y)-y_+$。$\int_0^\infty (V^2-y^2)=\varkappa/2$，$\int_0^\infty y d^2=1/32$。 | [GL](Related-work.md#gl) [BG](Related-work.md#bg) [RW](Related-work.md#rw) | 否。分解和变换系数已有。平移后平方、减去线性背景和带权平方不是直接读出的一阶更新矩。 |
| [III 1.1](../paper/CompletePaper.tex#L4274-L4284) | D 高 | $\log M(s)$ 使用的 $\beta s,-s^2/8,\varkappa s^3$ 三个系数。 | [GL](Related-work.md#gl) [PC](Related-work.md#pc) [BG](Related-work.md#bg) | 是。GL 方差二，令 $p=s/\sqrt2$ 即可。不同符号与方差不构成新结果。 |
| [III 2.2](../paper/CompletePaper.tex#L4458-L4461)、[III 4.1](../paper/CompletePaper.tex#L4626-L4638) | C 中 | III (2.1) 的均匀步长类中，带 $1+x^2$ 权的 $L^1$ 偏差至多 $\epsilon$ 给出更新变换对数的 $O(\epsilon)$ 一致差。强倾斜下 $\log(2\sqrt{2\pi}Ht(H))=-1/(4H^2)+O(H^{-4})$。 | [GL](Related-work.md#gl) [BG](Related-work.md#bg) | 分解、低频匹配以及简单本征值扰动的推导；精确的统一包装未确认更早出处。保守视为技术引理，不单列首创。 |
| III 附录 | B 中 | 对指定二维光滑域和紧支撑核，$\limsup(\lambda_\epsilon^{(1)}-\epsilon^{2/3}\Lambda)/\epsilon\le\mu-512/(2079\pi)$。 | [RR](Related-work.md#rr) | 否。与 v1 第 5 页定理 2.2 印刷正号冲突。该文证明内有相反符号。这里只给一例严格上界，不宣称一般纠正式。 |

## 有限维、全区间刚性与投影变体

本节 $P$ 表示半径二的球指示卷积，$M_f=\int f$。若无特别说明，输入非负且属于 $L^1\cap L^2$。

| 位置 | 类别与把握 | 数学陈述 | 对读来源 | 可否直接推出，差异与限度 |
|---|---|---|---|---|
| [IV 1.1](../paper/CompletePaper.tex#L5147-L5166) | A 中高 | 存在同一个 $n_*$，使所有 $n\ge n_*$ 及所有 $1<\lambda<2$ 有 $K_{n,0}=K_n=K_n^{\rm pair}$。单位输入下，$t-\langle f,Pg\rangle+c M_fM_g$ 控制到共同平移轨道的两项平方距离，$c=1-1/K$，$t=V_n\lambda^n/K$。 | [BF](Related-work.md#bf) [KA](Related-work.md#ka) [DY](Related-work.md#dy) [SP](Related-work.md#sp) [TP](Related-work.md#tp) | 否。两支撑可能不同且都随参数逸向无穷。连续严格吸引核或单个域的扰动定理不排除异支撑相遇。稳定常数可以依赖维数和参数。没有把指定正秩代价包含进等式。 |
| [V 1.1](../paper/CompletePaper.tex#L6225-L6253) | D 高 | 仅就 $n\ge2$、固定质量、$0<\rho<2^nV_n$ 的单输入 $\langle f,Pf\rangle-\rho\lVert f\rVert_2^2$ 而言，存在径向非增极大元。 | [BE](Related-work.md#be) [AB](Related-work.md#ab) | 是。取 BE 的 $K=\mathbf1_{B_2}$、$\Phi(s)=\rho s^2/2$、质量一，原能量乘 $-2$ 即是。其维数假设不覆盖一维。 |
| [V 1.1](../paper/CompletePaper.tex#L6225-L6253) | B 中 | 每个 $n\ge1$，第一角向核顶特征向量积分得 $u_A$，$A\mapsto\lambda_A$ 为 $(1,\infty)$ 到 $(1,2)$ 的连续严格递增双射，$K_{n,0}(\lambda_A)=1/(1-c_A)$。取等仅有平移和正伸缩。每维两端邻域、一维全段有双输入等同。 | [BE](Related-work.md#be) [BF](Related-work.md#bf) [KA](Related-work.md#ka) [DY](Related-work.md#dy) [BU](Related-work.md#bu) | 否。正算子思想有先例。球指示的平坦区和跳跃无法满足这些严格吸引核假设。单输入存在性不能推出双输入等同和完整参数化。 |
| [V 1.2](../paper/CompletePaper.tex#L6270-L6282)、[V 5.1](../paper/CompletePaper.tex#L6586-L6593) | A 中 | 固定 $n$，$h^{(n+1)/2} K(1+h)$ 从右实解析，首项 $C_n=\mu^{(n+1)/2}/(nc_n\rho_{(n-1)/2})$，线性相对项 $B_n=(7n-9)/4+o(1)$。任意固定 $L<2$，大维数覆盖 $1<\lambda\le L$。 | [KA](Related-work.md#ka) [SP](Related-work.md#sp) [TF](Related-work.md#tf) | 否。角窗缩放后得到截断幂核及后续扰动方程。固定维数展开和线性系数的大维极限按此顺序取，不代替 VI 的联合极限。 |
| [V 1.3](../paper/CompletePaper.tex#L6284-L6298)、[V 7.2](../paper/CompletePaper.tex#L7188-L7197) | B 中 | 单输入全段和注明的配对区间有最优平方阶的 $L^2$ 轨道亏损。下端达到 $C_n$ 的重排配对满足 $d/h\to p/(p-1)$、$(R_1-R_2)^2=o(h)$ 并有局部一致的边界轮廓，$p=(n+3)/2$。 | [DE](Related-work.md#de) [BU](Related-work.md#bu) [RS](Related-work.md#rs) | 否。固定支撑的输运距离及层集等号不能单独得到全空间 $L^2$ 距离或径向边界轮廓。近等号极限只涉及重排后。 |
| V §8 | C 中高 | 保对角的非负特征分解子类 $K^{\rm cp}_{n,k}(\lambda)=K_{N,0}(2(\lambda/2)^{n/N})$。 | [KR](Related-work.md#kr) [BU](Related-work.md#bu) | 由分解和秩零定义推出。因子测度若未假设 $\sigma$ 有限，需要选取载体，只要求对角不增和非对角几乎处处保持。不能推广成所有半正定因子的等式。 |
| [VI 1.1](../paper/CompletePaper.tex#L7513-L7530) | A 中 | $m\to\infty$，$\lambda_*\to1^+$，$a=2/\lambda_*^2-1$，$b=a/(1-a)$。$\lambda_*=\lambda$ 的法向三种代价有 $Q_m(a)K\sim2b/e^2$。$k\ge k_0$ 且 $\lambda_*=\lambda\mathcal B^{1/m}$ 时 $Q_m(a)K_{m,k}\sim4b^2/e^2$。 | [CAP](Related-work.md#cap) [TF](Related-work.md#tf) [LYZ](Related-work.md#lyz) | 否。两条式子的目标、参数和 b 的幂均不同。$Q_m$ 是反向球冠概率，逼近可任意快。小正秩没有在第二个断言中。 |
| [VI 1.2](../paper/CompletePaper.tex#L7537-L7551) | B 中高 | 固定法向维数 $m$、所有 $k\ge0$ 一致，$1\le(K_{m,k}-1)/\mathsf N_{m,k}\le1+O_m(\epsilon^{2/(m+8)})$。左边对全部 $0<\lambda<2$ 有效。 | [CL](Related-work.md#cl) [NB](Related-work.md#nb) [BP](Related-work.md#bp) [CM](Related-work.md#cm) | 否。加法 Nash 由经典常数得到，水平删边、截断质量和平滑的联合误差另需证明。 |
| [VI 1.3](../paper/CompletePaper.tex#L7558-L7569)、[VI 5.1](../paper/CompletePaper.tex#L8065-L8073) | B 中 | 非负且 Fourier 非负的 $g\in L^1\cap L^\infty$ 有 $\int g\le 2^{-N}V_N(1+h)^N\lVert g\rVert_\infty+C_N h^{-(N+1)/2}T$，$0<h\le1$，$T$ 为单位球外质量，幂最佳。半正定子类有限当且仅当 $\lambda>2^{-k/m}$。 | [KR](Related-work.md#kr) [TD](Related-work.md#td) [DS](Related-work.md#ds) | 硬支撑 $T=0$ 为已知定理。允许泄漏须另作傅里叶负部修复和球例。只证明阶，不声称精确最佳前因子。 |

## 内区、临界过渡与水平变分

本节 $Q_m(a)$ 和 $\mathsf F_m$ 见 VII §1，$d_s$ 为 VII §3 的完整场上确界，$c_s=(1+s)^{-1-1/s}$，$\Delta_s=d_s/c_s$。$s=0$ 时连续延拓，$\mathcal B=V_{m+k}/[V_mV_k(m/N)^{m/2}(k/N)^{k/2}]$，$k=0$ 取 1。$d_s$ 与 I 使用的标量峰须分清。

| 位置 | 类别与把握 | 数学陈述 | 对读来源 | 可否直接推出，差异与限度 |
|---|---|---|---|---|
| [VII 1.1](../paper/CompletePaper.tex#L8367-L8403)、[VIII 1.1](../paper/CompletePaper.tex#L10549-L10561) | A 中高 | 固定 $1<\lambda<\sqrt2$，$b=a/(1-a)$，$a=2/\lambda^2-1$。$Q_m(a)K\sim(1+2b)(b/(1+b))^{2b}\Delta_{2b}^{2b}$。两维同增时指定秩与统一类之比 $\sim(1+2b)(\pi km/N)^{-b}$。 | [JL](Related-work.md#jl) [JP](Related-work.md#jp) [MTW](Related-work.md#mtw) [CAP](Related-work.md#cap) | 否。$L^\infty$、输出卷积范数或指定球测度没有固定本问题的前因子。VIII 是同一结果的定参考点证明。 |
| [VII 1.1](../paper/CompletePaper.tex#L8367-L8403) | A 中 | $\lambda=\sqrt2 e^{t/\sqrt m}$、有界 t 有 $K^{-1}=F+2\delta(\log2-2+\log(F/(2\delta d_0)))+o(\delta)$。固定 $\sqrt2<\lambda<2$ 时 $K-1\sim G^m(A_*/\sqrt m)^{1/(1-p)}(p d_{-p})^{p/(1-p)}$。 | [CAP](Related-work.md#cap) [WU](Related-work.md#wu) [EP](Related-work.md#ep) | 否。$F$ 是实际球面分布值。仅有高斯弱极限或对数率会丢失临界修正和超临界前因子。 |
| [VII 3.1](../paper/CompletePaper.tex#L8631-L8648)、[VIII 2.1](../paper/CompletePaper.tex#L10603-L10620) | A 中高 | 对连续非负、无穷远消失、质量 1 且一阶绝对矩 $\le M_0$ 的轮廓，$\nu$ 足够大时，场上确界恰为唯一平移的标量平均峰 $D_f$，亏损至少 $cD_f\mathcal A$。门槛仅依赖 $M_0$。 | [CR](Related-work.md#cr) [SP](Related-work.md#sp) | 否。需要对任意振幅和标签保留相对亏损的 Fourier 比较。VII 与 VIII 这里是同一证明。 |
| [VII 3.2](../paper/CompletePaper.tex#L8807-L8826) | A 中 | 固定 $k>0$，$d_s=\mathcal D_k^{\rm G}(s)+O_k(m^{-1})$，$0<\mathcal D_k^{\rm G}<c_s$。$\nu\to\infty$ 时 $(1+s)\mathcal B d_s=1-1/((1+s)^2\nu)+O(\nu^{-2})$。 | [CR](Related-work.md#cr) [CAP](Related-work.md#cap) | 否。首项由降维得到，严格损失还用平行四边形，下一项由驻点方程得到。参数须在 $s>-1$ 紧集内。 |
| [VII 4.1](../paper/CompletePaper.tex#L8984-L8993)、[VII 5.1](../paper/CompletePaper.tex#L9158-L9178)、[VII 5.2](../paper/CompletePaper.tex#L9228-L9235) | A 中高 | $u$ 在 $(0,2)$ 紧集、$z$ 有界，支持函数 $\mathcal L=2\delta\mu_b^2 e^{(1+s)z}d_s(1+O(1/m))$。$\lambda$ 在 $(1,2)$ 紧集，唯一局部平衡根给 $K^{-1}=P(u_*)+O(\delta/m)$，K 与超额相对精度均为 $O(1/m)$。 | [JL](Related-work.md#jl) [JP](Related-work.md#jp) [CAP](Related-work.md#cap) | 否。移动参数可任意逼近临界点。线性根替代有额外 $O(\delta\log^2m/m)$，该替代是直接推论。 |
| [VII 6.1](../paper/CompletePaper.tex#L9344-L9367) | A 中 | 固定归一比 $U$ 在 $(0,2)$ 紧集，根 $e^{-x_*}=(1+s)d_s$ 处 $1-\mathcal J=F_*+\delta(\mu_b^2/(1+2b)-1)/b+O(\delta/m)$，商在零为 $2(\log2-2)-2$。 | [JP](Related-work.md#jp) [JL](Related-work.md#jl) [WU](Related-work.md#wu) [WA](Related-work.md#wa) | 否。每个有限试验要精确实现范数约束。先对固定边集合平移再校准，不能直接对支持函数取极限。 |
| VII §6.1 | B 中 | $m\ge3$、$0<U<\sqrt2$ 有 $J\le Q_m(a)\mu_{-p_m/2}^2\Delta_{-p_m}^{p_m}$，$p_m=2(1-a)f_m(a)/(m Q_m(a))$，$a=1-U^2/2$。 | [CAP](Related-work.md#cap) [JL](Related-work.md#jl) | 否。球冠生存函数的对数凹切线给角项，仍需负矩和场常数。 |
| VII §6.2 | C 高 | $0<\mathcal U<\sqrt2$ 时 $J\le(\mathcal U\sqrt{1-\mathcal U^2/4})^m$，秩零球试验达指数。 | [BL](Related-work.md#bl) [CY](Related-work.md#cy) [WU](Related-work.md#wu) [EP](Related-work.md#ep) | 是。锐 Young、插值、水平 Hölder 和单变量最小化给上界。球试验和相同指数结构均有先例。没有从这里声称一般堆积指数结论。 |
| VII 引理 2.1 | D 高 | 正阶及对数矩在双范数归一时的单变量极值轮廓 $h_b$。 | [LYZ](Related-work.md#lyz) | 是。偶延拓并按熵阶 2 归一。此处只对未截断的正阶和对数极值归 D。 |
| VII 引理 2.1 | C 中高 | $b>-1/2$、$b\ne0$ 时 $\mathbb E\min(X,S_b)^b=\mu_b(1+b\lVert g-h_b\rVert_2^2)$，另有对数极限。 | [LYZ](Related-work.md#lyz) | 不直接包含负阶与截断亏损，但由轮廓仿射表达式和极化恒等式即得，保守归 C。 |
| [VII 7.1](../paper/CompletePaper.tex#L9507-L9522)、[VII 9.1](../paper/CompletePaper.tex#L9990-L10006) | A 中 | 依平衡根，逆代价另加 $2\delta\mu_b^2\mathsf C_b/[m(q-\rho)]$，概率亏损另加 $2\delta\mu_b^2\mathsf C_b/(mq)$，余项 $o(\delta/m)$。固定正秩改用 $(D_{1/m}-S_{1/m})m/D_0$。 | [CAP](Related-work.md#cap) [TF](Related-work.md#tf) [WU](Related-work.md#wu) | 否。两个修正分母不同。固定正秩必须保留不等截面范数项。维数同增时若以两项显式水平式替代 $d_s$，需要 $\nu/\sqrt m\to\infty$。 |
| [VII 8.1](../paper/CompletePaper.tex#L9717-L9727) | A 中 | 所有固定 $m,k$，有限性恰为 $\lambda^m>\Theta_{m,k}$；$k>0$ 有 $1/\mathcal B\le\Theta_{m,k}<1$，等号门槛处代价无穷。 | [KR](Related-work.md#kr) [BU](Related-work.md#bu) | 否。硬约束是边两端半径和受限，远强于对一个正定函数做支撑截断。等号排除不假定存在最优场。 |
| [VII 8.2](../paper/CompletePaper.tex#L9806-L9812)、[VII 8.3](../paper/CompletePaper.tex#L9885-L9900) | B 中 | 高斯 $k=1$ 时 $(1+s_\#)\int_0^1e^{-s_\#(1-y^2)}dy=1$ 的 $s_\#\in(1,2)$ 之上，周期标签胜过全部常值。指定有限维高斯场常数另有带显式误差的有限矩阵逼近。 | [CR](Related-work.md#cr) [CD](Related-work.md#cd) | 否。周期反例给充分条件，不是精确临界值。有限逼近本身使用标准离散化和随机舍入。 |

## 变半径与复交叉相关

| 位置 | 类别与把握 | 数学陈述 | 对读来源 | 可否直接推出，差异与限度 |
|---|---|---|---|---|
| [IX 1.1](../paper/CompletePaper.tex#L11052-L11061)、[IX 1.2](../paper/CompletePaper.tex#L11099-L11107) | A 中高 | $k\ge3$，任意足够小的 $L^\infty$ 可测场有 $\int e^{-h}F^2-\mathcal Q_k(F,h)\ge c_k(D(F)+\lVert hF\rVert_2^2)$。$k=1,2$ 有任意小光滑周期反例，且所有 $m$ 满足 $\mathcal B\Theta_{m,k}>1+10^{-13}$。 | [DL](Related-work.md#dl) [BC](Related-work.md#bc) [CD](Related-work.md#cd) | 否。一般形状二阶变分不提供对任意高频可测扰动的余项。三维要保留波核。低维结果由移动端点和复解析余项给出。 |
| [IX 1.3](../paper/CompletePaper.tex#L11109-L11118) | A 中 | 固定 $k$，$\mathcal B\Theta_{m,k}$ 随 $m$ 不减，极限为 $\sup\mathcal Q_k(F,h)/\int e^{-h}F^2$。存在 $k_0$ 使所有 $k\ge k_0$ 及所有 $m$ 的乘积恰为 1。 | [CR](Related-work.md#cr) [CD](Related-work.md#cd) | 否。单调性本身为换元后直接比较。高维全局结论还需 VIII 的共同门槛。不能用 $k_0=3$ 代替存在量词。 |
| [IX 4.1](../paper/CompletePaper.tex#L11608-L11611)、[IX 5.1](../paper/CompletePaper.tex#L11634-L11641) | B 中 | $k=1,2$ 两模型在 $s\ge2\cdot10^{15}$ 有严格统一增益；二维高斯 $s\ge27/4$ 胜过常值，对每一固定这样的 s 可传至充分大 m 的球模型。 | [DL](Related-work.md#dl) [BC](Related-work.md#bc) | 否。参数范围来自指定频率及全区间有理证书，未判定最早失稳位置。 |
| [X 1.1](../paper/CompletePaper.tex#L11887-L11903) | D 高 | 相同实输入的区间平均自相关，经 $\sqrt{2L}\lVert f\rVert_1\lVert f\rVert_2$ 归一后常数 $0.805589851920739\ldots$ 与极值形状。 | [ER](Related-work.md#er) [BS](Related-work.md#bs) [DM](Related-work.md#dm) | 是。ER 的半区间长为 $1/2$，伸缩至 1 后根方程仅差常因子。承认其公开记录的先行性，不以外部稿件代替这里的证明。 |
| [X 1.1](../paper/CompletePaper.tex#L11887-L11903)、[X 1.2](../paper/CompletePaper.tex#L11928-L11942) | B 中 | 两个独立复输入的分母为 $\sqrt{2L}(\lVert f\rVert_1\lVert g\rVert_1\lVert f\rVert_2\lVert g\rVert_2)^{1/2}$，同一最佳常数，取等在共同平移与独立相位、正倍数轨道。单位二范数下乘法式和各 $0<c<1$ 加法式均有平方阶亏损。 | [ER](Related-work.md#er) [BS](Related-work.md#bs) [DM](Related-work.md#dm) [FK](Related-work.md#fk) [MO](Related-work.md#mo) | 否。区间指标乘子变号，不能以正定 Cauchy–Schwarz 直接极化。是否存在完全等价的已知广义定理，仍需外部复核。 |
| X §5 | C 高 | 有理帽函数的区间比超过 0.8055896。 | [DM](Related-work.md#dm) [ER](Related-work.md#er) | 已有更精确标量常数足以解析区分。帽函数给一个独立有限算术见证。这里只讨论表值若被当成严格上界的情形。 |

## 不进入成果主张的事项

| 项目 | 分级 | 处理 |
|---|---|---|
| 所有维数、所有参数的独立配对等同 | E | IV 只保证充分大法向维数；另有 V 的两端和一维全段。|
| $k\ge3$ 全部半径场的全局刚性 | E | IX 的小幅稳定性不覆盖大幅场，绝对维数门槛未量化。|
| 全部小正秩的下端点锋利等价，或半正定子类的最优前因子 | E | 缺少相应锐下界或上界。有限性判据和阶估计分别保留。|
| 其他术语下的优先权以及一般欧氏球堆积的推论 | E | 检索存在覆盖限制。没有把积分模型等同于任意离散点集，也没有提出一般堆积指数极限的解答。|

## 查新边界与结论

检索和原文比对在 2026 年 12 月 26 日至 27 日 UTC 进行。重点反查了最大或小球概率、碰撞熵、固定质量聚集扩散、正定函数支撑、非局部扩散、Gaussian ladder heights、Milne 边界校正、面积倾斜随机游走、谱支撑扰动、抛物面卷积和区间自相关。检索把文献版本、首次公开时间、变量缩放、目标泛函、误差类型及极限顺序分开记录。

实际检查了 arXiv、OpenAlex、Crossref、HAL、zbMATH、DataCite、Zenodo、OSF、GitHub、GitLab、MathOverflow、AIRR、期刊和作者站点。Google Scholar 在这一轮返回验证页，不能把它计作完整命中列表。Semantic Scholar 的关键词接口有 429 限制，单篇引文接口另有成功结果。GitLab 等返回的少量候选缺少精确对应，不能从命中数推断空白。引用图在每个种子上限量取样。可读性和版本覆盖有差异，没有把全部机器返回的记录当成已核读的定理。

本次检索使若干可能被误归为新结果的内容降为 C 或 D。较有价值的新增候选集中在 I 1.1–1.3、II 5.1、III 1.1–1.2、IV 1.1 和 VII–IX 的明确量词、前因子与场优化。关键判断仍有待同行复核。
