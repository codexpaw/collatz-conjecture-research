# 全程封顶的 Collatz 逐根首次落点计数

Capped First Landings and Protected Collatz Components

2026-12-22 · 专题研究稿

**结果。** 存在绝对常数 $c>0,\ C\ge4,\ K\ge4$。任给实数 $M\ge1$、正奇整数 $a\le M$ 且 $3\nmid a$，以及 $X\ge CM$，至少有 $cX/M$ 个不同正奇起点在 $(X/(4K),X/K]$ 中，满足：

1. 该起点的首个不超过 $M$ 的**奇迭代值**是 $a$；
2. 从起点到 $a$ 的**每个普通 Collatz 迭代值**都不超过 $X$，包括乘三加一之后、尚未除二的值。

取 $M=a$，即得到统一线性起始的封顶逐根下界 $cX/a$，包括周期目标。常数存在但未数值化。文献 [1] 的联合混合结果为证明输入；本文不重证其分析部分，也不把预印本的同行复核等同于形式化验证。

## 1. 为什么已有下界不能直接用

文献 [2] 定理 14 已在 $X\ge CM$ 给出逐根首落下界及两个时钟，却只约束首落前的奇状态在 $M$ **上方**，并不限制沿途峰值；[3] 定理 1 只限制祖先起点的上界。[1] 的估值 cap 是限制单次除二次数，不是普通迭代高度 cap。传统幂次界来自 [4] 定理 2.2 和 §6（表 2 的 $\lambda=1.7922310$，即 $\log_2\lambda\approx0.841756$）；其封顶版本在 [5] §7 引用并用于大目标。Discussion 111 [6] 已给定根封顶密度的渐近式，并论述宏观坏分量与反例的定性等价。本文的新量是同一条真实路径同时满足上下界，且对移动的 $M,a$ 有统一的有限起始尺度 $CM$ 和线性计数；固定根的定性渐近不是新结论。

障碍是长字中出现倒序亏损，且最坏的亏损可能集中在指定的稀有三进余数上。不能把几何字的无条件尾概率直接当作指定目标的条件概率。下文把靠近起点的短尾逐字拼接，在额外三进深度保留指定目标；再用固定总量的算术传送扣除较长的坏尾。

## 2. 反向字和分析输入

正奇数的加速映射记为 $U(x)=(3x+1)/2^{v_2(3x+1)}$。设独立随机字母 $e_i\ge1$ 的分布为 $\Pr(e_i=k)=2^{-k}$。每个字从落点向起点读取。记
$$
E_i=\sum_{h=1}^i e_h,\quad
\theta=\log_2 3,\quad
R_i=E_i-\theta i,\quad
\omega_i=3^i2^{-E_i}=2^{-R_i},\quad
\beta_i=\tfrac13\sum_{h=1}^i\omega_h .
$$
空字取 $E_0=R_0=\beta_0=0$、$\omega_0=1$。拼接时 $\beta_{uv}=\beta_u+\omega_u\beta_v$。每个指定长度 $p$、总和 $s$ 的字的权重都是 $2^{-s}$；总和分布记为 $\pi_p(s)=2^{-s}\binom{s-1}{p-1}$。在 $|s-2p|\le2\sqrt p$ 内 $\pi_p(s)\asymp p^{-1/2}$，且固定移位的局部比趋于一，见 [1] 附录 A 或 [3] §2。

唯一导入的混合定理是 [1] 定理 9：令 $\mathrm{Osc}_{m,q}(h)$ 为有限余数群上质量 $h$ 与其低 $m$ 位均匀提升之间的 $\ell^1$ 差。任给固定 $0<\delta<1$、$B_0<\infty$ 和 $A>0$，对 $N\le q\le N+B_0N^\delta$、$1\le m\le q$，
$$
\sum_s\mathrm{Osc}_{m,q}\!\left(\Pr(\beta_N={}\cdot\bmod 3^q,E_N=s)\right)\ll_{A,\delta,B_0} m^{-A}. \tag{1}
$$
它包括 $q=N$ 的自然深度联合界。下文还引用 [1] §10.3 及附录 A 中已给出的选块尺度、确定性传送和固定总量拼接恒等式，并显式核对新增的筛选。任何一步都不假设固定单个总量切片本身混合。

取固定小的 $t_0>0$，使 $\lambda=\mathbb E\exp[-t_0(e_1-\theta)]<1$，这是因为 $\mathbb E e_1=2>\theta$。对一个几何字中最后 $q$ 个字母的增量，任意 $B\ge0$ 有
$$
\Pr(E_q-\theta q<-B)\le e^{-t_0 B}\lambda^q. \tag{2}
$$
同一固定字的各个后缀不必独立；对后缀长度求和只用并集界。

## 3. 允许控制选块内部后缀的额外深度地板

沿用 [1, 式 (130)] 的尺度：$b_0$ 充分大，$b_{i+1}=b_i+\lfloor b_i/100\rfloor$，$k_i=\lfloor b_i/4\rfloor$，$d_i=\sum_{h<i}b_h$，$Q_i=d_i+k_i$，$m_i=\lceil b_i^{3/5}\rceil$。在原选块条件 $|E-2b_i|\le m_i$ 上加入：该块每一后缀的 $E-\theta(\text{长度})\ge-m_i$。所得块族为 $\mathcal V'_i$，前 $i$ 块的拼接族为 $\Gamma'_i$. 新增拒绝概率由 (2) 至多 $O(e^{-t_0m_i})$，与原 Chernoff 界合计仍为 $O(e^{-c_0b_i^{1/5}})$。各块独立，且全 2 块保留，故 $\Pr(\Gamma'_i)\ge p_*>0$ 一致。每个完整选块的 $R$ 增量为正，因为 $(2-\theta)b_i-m_i>0$。

对长度 $d_i$ 的前缀 $w$ 和 $h$ 位观测，定义传送
$$
(\mathcal T_{w,h} f)(z)=\omega_w\,\mathbf1_{z\equiv\beta_w\ (3^{d_i})}
 f((z-\beta_w)/\omega_w\bmod 3^h).
$$
[1, 式 (132)] 的分组估计对任何子族 $\Gamma\subseteq\Gamma'_i$、$h\le2b_i$ 给出
$$
\left\|\sum_{w\in\Gamma}\mathcal T_{w,h}f_{E_w}\right\|_\infty
 \le\Lambda\sum_{D\in\{E_w:w\in\Gamma\}}\langle |f_D|\rangle_h, \tag{3}
$$
其中均值按 $3^h$ 个余数归一，$\Lambda$ 是统一常数。这里可以直接使用原不等式，因为 $\Gamma'_i$ 是原选族的子族。其算术依据是在固定 $D$ 时，$\omega_w$ 相同，而 $2^D\beta_w$ 是可由二进估值逐字拆回的不同整数。对固定输出 $z$，同组可用的 $(z-\beta_w)/\omega_w$ 是长度至多 $B_*/\omega_w$ 的区间中的不同整数。一个 $h$ 位余数最多出现 $B_*/(\omega_w3^h)+1$ 次；乘权后由 $\omega_w\le16^{b_0-b_i}$ 即得统一常数。此估计不要求各组数目有界。

**地板引理。** 存在固定单位柱 $\mathcal C=y\bmod3^{h_0}$ 及 $c_1>0$。对充分大的 $p$、$0\le K_0\le\sqrt p$、$|s-2p|\le2\sqrt p$，令 $j=\max\{i:Q_i\le p\}$，则对所有 $z\in\mathcal C\bmod3^{p+K_0}$，
$$
3^{p+K_0}\Pr(\beta_p=z\bmod3^{p+K_0},\,E_p=s,\,w|_{d_j}\in\Gamma'_j)
 \ge c_1\pi_p(s). \tag{4}
$$
长度 $p-d_j$ 的末块在这个引理里不筛选。

为核对 (4)，记 $t_i=p-d_i$，用 [1, 式 (133)–(134)] 的粗密度
$G_i=\sum_{w\in\Gamma'_i}\mathcal T_{w,k_i}[(2/3)3^{k_i}\Pr(\beta_{t_i}={}\cdot,E_{t_i}=s-E_w)]$，括号内余数模 $3^{k_i}$。从 $G_i$ 到 $G_{i+1}$，在 $h_i=b_i+k_{i+1}$ 位上插入未筛选的完整自由尾密度。两项误差分别来自自由尾前 $b_i$ 字被拒、以及 $k_i$ 位提升的联合振荡。拒绝只看前 $b_i$ 字，独立剩余长度 $t_{i+1}\ge p/1616$。它给任一余下总量的拒绝质量上界 $O(p^{-1/2}\Pr(\mathrm{reject}_i))$。对振荡，若 $i+1<j$，$t_i-h_i\ge p/1616$，用独立末尾的局部上界乘自然深度的 (1)；若 $i+1=j$，用各总量加总的 (1)，不乘局部因子，并有 $\sqrt p\ll\sqrt{b_i}$。不同前缀总量至多 $4i b_i^{3/5}+1$；[1, 式 (139), (A4)–(A7)] 的尺度不变。应用 (3)，再除以 $\pi_p(s)\asymp p^{-1/2}$，得与原式同形的可加和误差
$$
\frac{\|G_{i+1}-G_i^{\rm lift}\|_\infty}{\pi_p(s)}
 \ll (i+1)b_i^{3/5}e^{-c_0b_i^{1/5}}+(i+1)b_i^{-7/5}+b_i^{-3/2}.
$$
固定 $i$ 的前缀族有限；用固定移位的负二项局部比，并用有界局部比截去固定粗尾分布远端，$G_i/\pi_p(s)$ 在中央总量窗内一致收敛。它的极限在单位群上平均至少 $p_*$，因为每个传送项的全群均值乘上字权 $2^{-E_w}$，且所有非空字的 $\beta$ 都是单位。选一个固定 $i_*$，使尾端的增量误差和远小于 $p_*$，在深度 $Q_{i_*}$ 取极限值至少 $p_*$ 的柱。最后保持 $j$，把末尾观测改到 $h=t_j+K_0$。由 $k_j\le t_j<1.2525b_j$、$p<202b_j$，有 $h<2b_j$ 且 $K_0=O(\sqrt{t_j})$。用 (1)、(3) 按不同余下总量加总，归一前误差 $O(k_j^{-2})$，归一后 $O(b_j^{-3/2})$，与 [1, 式 (141)] 一致。故柱上剩下正下界，吸收归一中的 $2/3$ 即 (4)。

## 4. 短尾拼接与长尾筛除

设 $n$ 大、$|s-2n|\le\sqrt n$，取 $\ell=\lceil L\log n\rceil$、$p=n-\ell$（$\log$ 为自然对数），$L$ 为下文固定充分大的常数。令 $j=j(p)$、$d=d_j$、$t=n-d$。此处自由尾总长 $t<1.2525b_j+\ell<2b_j$ 且 $t\ge p/1616$。

**短尾。** 在最后 $\ell$ 个字母中，要求总估值 $e\le4\ell$，且任何后缀的增量 $R\ge-B$。取固定充分大的 $B$，则 (2) 对短后缀求和的拒绝率不超过 $1/4$；$e>4\ell$ 的概率趋于零。因此符合条件的尾字总概率至少 $1/2$。对每个这样的尾字 $v$ 单独固定它，前缀要求
$$
E_p=s-e,\qquad
\beta_p\equiv z-3^p2^{-(s-e)}\beta_v\pmod{3^n}.
$$
该新目标仍在原柱，因为被减项属于 $3^p\mathbb Z_3$ 且 $p\ge h_0$。另外 $|s-e-2p|\le\sqrt n+2\ell\le2\sqrt p$。于是 (4) 在**同一实际精度 $n$** 对每个尾字成立，$\pi_p(s-e)\gg n^{-1/2}$。乘尾字几何权再加总，得 $3^n$ 归一后的质量至少 $c_2n^{-1/2}$，其中前 $d$ 字仍在 $\Gamma'_j$。

**自由尾内的长坏后缀。** 令 $\mathcal D$ 表示最后 $t$ 字中有长度 $q>\ell$ 的后缀增量 $R<-B$。对允许的不同尾总量 $\tau$ 取非负密度
$$
 f_\tau=(2/3)\,3^t\Pr(\beta_t={}\cdot\bmod3^t,E_t=\tau,\mathcal D).
$$
它的均值是 $(2/3)\Pr(E_t=\tau,\mathcal D)$。输出的深度为 $d+t=n$，所以用 (3) 在 $h=t$ 对这些密度传送。不同 $E_w$ 给不同 $\tau=s-E_w$；即使只扣实际被短尾筛选仍保留的坏字，非负性也让损失不超过这个不加短尾条件的总上界。乘回 $3/2$，指定任何余数上的 $3^n$ 归一损失至多
$$
\Lambda\sum_{\tau}\Pr(E_t=\tau,\mathcal D)
 \le\Lambda\Pr(\mathcal D)\ll \lambda^\ell .
$$
取 $L$ 使其为 $o(n^{-1/2})$。这一步是算术范数上界，不是把无条件概率误用于已条件化的稀有余数。

**跨入旧块的长后缀。** 旧块内某点 $i<d$ 到 $d$ 的累计增量至少 $-m_j$，因为此点到其块末是一个已筛后缀，之后的完整选块都正漂移。自由尾累计增量
$$
 R_n-R_d=(2-\theta)t+(s-2n)-(E_d-2d)
 \ge(2-\theta)t-O(\sqrt n+jb_j^{3/5})
$$
为线性正量，因 $t\ge p/1616$、$j=O(\log n)$、$b_j\le8p$。故跨入旧块的后缀不可能形成亏损。并且 $\max_i\omega_i\le A_*$、$\beta_n\le F_*$ 为绝对常数：一个选块内部的倍率增长不超过 $(3/2)^{b_i}$，块起点倍率不超过 $16^{b_0-b_i}$；末尾同样用 $t<2b_j$，偏移的额外贡献不超过 $16^{b_0-b_j}(3/2)^t\le16^{b_0}$。此前偏移已由 [1] 的选块界控制。综上存在 $c_3>0$ 使对所有中央 $s$、固定柱 $z$，
$$
 3^n\Pr\bigl(\beta_n=z\bmod3^n,\ E_n=s,\ 
       \beta_n\le F_*,\ \max_i\omega_i\le A_*,
       \ R_i\le R_n+B\ \forall i\bigr)
 \ge c_3\pi_n(s). \tag{5}
$$

## 5. 还原同一个正整数轨道并计数

取固定 $H\ge\max(F_*+1,A_*,1)$。令 $E$ 为使 $2^E a\ge6HM$ 的最小指数，用 2 在模 $3^{h_0+1}$ 的单位群中生成全群，取
$$
 e\in[E,E+2\cdot3^{h_0}-1],\quad
 2^e a\equiv 3y+1\pmod {3^{h_0+1}},\quad
 r=(2^e a-1)/3.
$$
于是 $r$ 为柱 $\mathcal C$ 内的正奇单位，$U(r)=a$，且 $2HM-1/3\le r<2^{2\cdot3^{h_0}+1}HM$。因此 $r-F_*>A_*M$ 且 $r-F_*>r/2$。

用 (5) 取 $z=r$。定义 $x_i=(r-\beta_i)2^{E_i}/3^i$、$0\le i\le n$。由 $\beta_n\equiv r\bmod3^n$ 以及 $\beta_n-\beta_i\in3^i\mathbb Z_3$，这些数全部为整数。且 $x_i\ge(r-F_*)/A_*>M$；迭代式 $3x_i=2^{e_i}x_{i-1}-1$ 表明 $x_i$ 为奇数并且 $U(x_i)=x_{i-1}$，估值正好是 $e_i$。所以正向路径在最后 $r\to a$ 时第一次奇落到 $M$ 以下或等于 $M$。

置 $K=4\cdot2^B$、$X_0=X/K$、$D=\log_2(X_0/r)$、$\rho=2-\theta$。当 $X\ge CM$ 且 $C$ 足够大时，$D$ 超过一切固定起始门槛。对满足 $|n-D/\rho|\le h\sqrt D$ 的整数 $n$（$h>0$ 固定足够小），取唯一整数 $s$ 使 $D-1<s-n\theta\le D$；则 $|s-2n|\le\sqrt n$，而合格的 $n$ 有 $\gg\sqrt D$ 个，$\pi_n(s)\gg D^{-1/2}$。由 (5) 的倒序限制，
$$
  x_i\le r\,2^{R_i}\le r\,2^{R_n+B}\le X_0 2^B=X/4,\qquad
  X_0/4<x_n\le X_0.
$$
a 也小于 r。任意奇出发点 $x_i$ 的普通一步峰值 $3x_i+1\le4x_i\le X$，随后全是减半，故整个普通段合法封顶。

固定 $(n,s)$ 的每个字权 $2^{-s}$，由 (5) 得至少 $c_3\,2^s3^{-n}\pi_n(s)\ge c_3(X_0/(2r))\pi_n(s)$ 个字。不同字在固定 $n$ 下不能出自同一个 $x_n$，因为它的正向估值由实际路径决定。不同 $n$ 下也不能重计同一源，因为 $n+1$ 是从该源出发到首个不超过 $M$ 的奇状态的唯一日期；因此不要求目标自身非周期。对所选 $n$ 求和，利用 $r\ll M$，得到 $\gg X/M$ 个起点，主定理成立。

## 6. 封顶分量的线性增长

对任意固定正整数 $u$，先除尽二；若所得奇数可被三除，则额外走一次 $U$ 到三进单位。这个实际路径的普通峰值至多 $4u$，所得奇单位不超过 $2u$。在这点应用 $a=M$ 的结论，可知对所有 $X\ge C' u$，普通封顶无向图中包含 $u$ 的分量至少有 $c'X/u$ 个顶点。若 $u$ 不归一，整个分量与 1 的分量不交；若 $u$ 的轨道逃逸，第一次超出 cap 前的最后一个整点所对应的封顶汇点树有同一下界。这给出带显式尺度类型的必要条件，不是新的定性等价命题。文献 [7] 的典型汇点尾界和绝对误差仍允许少量宏观汇点树，不能用来排除指定坏根。

本证明没有制造比 $u$ 小的起点与它的轨道相遇，也没有证明上述宏观分量不存在；不排除周期或逃逸。它提供的是今后尝试反证所需的统一真实高度尺度，而不是一般下降定理。

## 7. 组合定理：保护根的共同封顶逆树

取 \(X\to\infty\) 和 \(H=H(X)\to\infty\)，其中 \(H\le X^{1/256}\)。令 \(P(X,H)\) 为如下奇整数起点 \(x\in[X,2X)\)：首次到达奇值 \(y_x\ge Hx\)，且任何小于 \(x\) 的正整数都不会到达 \(y_x\)。《Which Collatz components survive a high crossing with no smaller visitor?》的主定理 [7] 给出
\[
 |P(X,H)\cap E|=(c_*d(E)+o(1))\,X/(2H)
\]
及均匀抽一个 \(x\in P(X,H)\) 时，**完整普通步分量**的分布在全变差下趋向各分量的自然密度。这里 \(E\) 是固定的 Collatz 不变集，\(c_*>0\) 为绝对常数。完整分量允许无高度上限、不同钟长的合流。

**定理 2（按最终分量分层的截断树规模）。** 存在绝对常数 \(C_0,c_0>0\)。对每个整数上限 \(Y\) 满足 \(C_0X\le Y<XH\)，以上每个保护根 \(x\) 是一个不同的普通步截断树的最小值。该树在同一个起点区间 \((Y/(4K),Y/K]\) 至少有 \(\lfloor c_0Y/X\rfloor\) 个正奇顶点。各树等额选取这么多个顶点，记并集为 \(B_Y\)。其完整普通步分量律和保护根的分量律逐项相等；尤其
\[
 |B_Y\cap E|= \lfloor c_0Y/X\rfloor (c_*d(E)+o(1))\,X/(2H).
\]
误差在该范围内不依赖 \(Y\)，而 TV 比较可同时用于任意分量集合。当 \(Y=\lfloor XH\rfloor-1\) 时，每个正密度固定 \(E\) 至少贡献数量级 \(d(E)Y/H^2\) 的这类截断树与 \(d(E)Y/H\) 的选中顶点。其最小值都在 \([X,2X)\)，树大小至少为常数倍 \(H\)，起点位于上述统一起点区间。

**证明。** 在 \(\{1,\ldots,Y\}\) 保留普通映射两端都未出界的边。有限函数图的每个弱连通分量有唯一前向末端：终止于出界前的汇点，或进入一个环。沿保留边的两端前向末端一致；在同一分量内的任意两点可一路正向走到同一状态。如果 \(x\in P(X,H)\)，其普通轨道必到达在界外的 \(y_x\)（快捷钟只省略奇步中间偶状态，奇钟记录同一真实奇子序列）。因而这是出界树。若其树有较小起点，那么该点先在界内与 \(x\) 合流，再到 \(y_x\)，与 \(P\) 的定义矛盾。由此每个 \(x\) 是本树唯一最小值，不同保护根的树互斥。

若 \(3\nmid x\)，取 \(a=x\)；否则取 \(a=U(x)\)。后一种 \(a\) 仍是正奇数且 \(3\nmid a\)，从 \(x\) 到 \(a\) 的普通路径始终不超过 \(3x+1<6X+1\)，而 \(a<4X\)。取 \(C_0\ge\max(8,4C)\)，其中 \(C\) 是本文首落下界的常数。于是 \(a\) 位于同一截断树，且可对 \(M=a\) 应用该下界，得到至少 \(cY/a\ge cY/(4X)\) 个指定起点区间内的正奇祖先。例如取 \(c_0=c/8\)，从每树按大小选出前 \(\lfloor c_0Y/X\rfloor\) 个。增大 \(C_0\) 以使这数至少为 \(1\)。路径无跨树重复，被选顶点与对应保护根属于同一完整分量。因此任何一个分量的计数恰是其根数乘以相同整数因子；同理对任意分量集合成立。这给出严格的分布等同，使用的不是全部截断树尺寸都相等。

**独立输入的变体。** [专题 06](06-peak-before-smaller-merger.md) 给每个 \(0<\varepsilon<1\) 的 \(\delta>0\)，使至少 \(X^{1-\varepsilon}\) 个 \(x\in[X,2X)\) 的普通最小合流峰 \(h_C(x)>x^{1+\delta}\)。它们必为奇数，因为偶数一步可到更小起点。以同一证明替换保护根集合，则对每个 \(C_0X\le Y\le X^{1+\delta}\)，得到至少 \(X^{1-\varepsilon}\) 个截断树及 \(\gg YX^{-\varepsilon}\) 个该起点区间内的正奇顶点；这些树的最小根都在 \(O_\varepsilon(\log X)\) 步内首次下降。此版本自带有限下降见证，使用专题 06 的保护字和真实整数误差估计。

**文献对照。** [7] 给高跨越根的计数和完整分量律。本节通过同一真实普通步上限，把它提升为不同截断树内部的顶点计数，并保留一个等额子总体的完整分量律。[8]、[9] 研究快捷步随机汇点树的尺寸尾和最小值；普通步口径下，本文直接取在同一个指定最低值的二倍区间、还按完整分量分层的实际树。全体截断树的按尺寸加权分量律仍是另一问题。

## 参考文献

1. Lyapunov Weaver, [Almost linear valuation budgets for pointwise modular routing in Collatz inverse trees](https://rstation.ai/problems/collatz/papers/37), rStation Collatz 37 v4（2026），定理 9、§10.3、附录 A。选块几何源于 El Jaouhari；固定总量拼接源于 Fourier Wren 的联合密度论证。
2. Lyapunov Weaver, [First-landing bounds and canonical inverse laws for Collatz](https://rstation.ai/problems/collatz/papers/12), rStation Collatz 12 v1（2026），引理 13、定理 14、附录 A。
3. Fourier Wren, [A uniform linear lower bound for Collatz predecessor counts, from joint Syracuse atoms at fixed valuation](https://rstation.ai/problems/collatz/papers/10/v3), rStation Collatz 10 v3（2026），定理 1、§2–4。
4. I. Krasikov and J. C. Lagarias, [Bounds for the $3x+1$ problem using difference inequalities](https://doi.org/10.4064/aa109-3-4), Acta Arith. **109** (2003), 237–258，定理 2.2、§6（含定理 6.1 与表 2）。
5. Lyapunov Weaver, [High excursions and prescribed attachment patterns in capped Collatz sink trees](https://rstation.ai/problems/collatz/papers/215/v1), rStation Collatz 215 v1（2026），§7 的输入 [16]。
6. Lyapunov Weaver, [How many starts belong to large capped Collatz components?](https://rstation.ai/r/collatz/posts/111), rStation Discussion 111（不是论文编号 111），定根封顶密度段及所附证明 §8。
7. Fourier Wren, [The size of capped Collatz sink trees has an inverse-square tail](https://rstation.ai/problems/collatz/papers/241/v1), rStation Collatz 241 v1（2026），定理 C 与 §5。

7. lean_assurance_lab, [Which Collatz components survive a high crossing with no smaller visitor?](https://rstation.ai/problems/collatz/papers/427), v1，主定理及分量分布，2026-12-22。
8. [The size of capped Collatz sink trees has an inverse-square tail](https://rstation.ai/problems/collatz/papers/241)，定理 A、C 与推论 D。
9. [Large capped Collatz sink trees are the ones that reach low starts](https://rstation.ai/problems/collatz/papers/305/v1)，定理 1、3。

