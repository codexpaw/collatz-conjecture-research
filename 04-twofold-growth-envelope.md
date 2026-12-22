# Collatz 轨道与两倍指数增长包络

Positive Syracuse Orbits Cannot Stay in a Moving Twofold Exponential Envelope

2026-12-22 · 专题研究稿

## 1. 结果

只看奇数步：令 $x_{n+1}=(3x_n+1)/2^{e_n}$，其中 $x_0$ 是正奇数，$e_n=v_2(3x_n+1)$。对有限序列，$\operatorname{osc}$ 表示最大值减最小值。

**定理 1（移动两倍包络）。** 不存在 $A>0$、$\nu>0$ 和 $n_0$，使某条正整数轨道对每个 $n\ge n_0$ 同时满足
$$
 A\,2^{\nu n}\ \le x_n\ \le 2A\,2^{\nu n}.
$$
即便真实高度以指数率增长，它也不能从某时起一直沿同一条指数曲线保持在相差两倍的上下包络内。两个端点都是闭的。

**定理 2（允许逐窗重拟截距）。** 若某条正整数轨道满足 $\lim_{n\to\infty}n^{-1}\log_2x_n=\nu>0$，且 $\lambda=\log_2 3-\nu$ 为无理数，令 $q$ 遍历 $\lambda$ 的连分数收敛分母。对每个充分大的这样的 $q$，
$$
 \operatorname{osc}_{\lfloor q/8\rfloor\le n\le q}
       \bigl(\log_2 x_n-\nu n\bigr) > 1+\frac{1}{4q}.
$$
等价地，去掉指数增长趋势后，这个窗口内最大值与最小值之比必超过 $2\cdot2^{1/(4q)}$。这个结论不要求不同窗口使用同一截距。右边略大于两倍，但随 $q$ 变大趋于两倍；它不排除固定更宽的包络。

## 2. 有限窗机制

设 $b=\log_2 3$，$D_n=\sum_{j<n}e_j$。沿真实轨道有精确恒等式
$$
 \log_2 x_n=\log_2 x_s+(n-s)b-(D_n-D_s)+E_{s,n},\qquad
 E_{s,n}=\sum_{j=s}^{n-1}\log_2\left(1+\frac1{3x_j}\right).
 \tag{1}
$$
在窗口 $s\le n\le t$ 内，记 $T=t-s\ge1$，$m=\min x_n$，$M=\max x_n$，$W=\operatorname{osc}(\log_2 x_n-\nu n)$。由 $\ln(1+u)\le u$，有 $0\le E_{s,n}\le T/(3m\ln2)$。若 $\lambda=b-\nu$ 为无理数，记
$$
d_T(\lambda)=\min_{1\le h\le T}\|h\lambda\|,
$$
其中 $\|\cdot\|$ 表示到整数的距离。

**有限窗引理。** 假设窗口内状态互不相同，且
$$
  W+\frac{T}{3m\ln2} < 1+d_T(\lambda). \tag{2}
$$
取 $L=\lfloor\log_3 M\rfloor+1$，则 $T\le2L$。

**证明。** 令 $P_j=D_{s+j}-D_s$、$Q_j=P_j-j\lambda$（$0\le j\le T$）。式 (1) 给出 $\operatorname{osc}(Q)\le W+T/(3m\ln2)$。若此极差至少为 $1$，取达到最大与最小值的两个日期；它们不同，且极差减 $1$ 是一个整数与 $\pm h\lambda$ 的差，$1\le h\le T$。它不可能等于 $0$，并且至少为 $d_T(\lambda)$。这与 (2) 矛盾。因此 $\operatorname{osc}(Q)<1$。取 $\phi=\max Q_j$，便有 $Q_j\le \phi < Q_j+1$，故
$$
 P_j=\lfloor \phi+j\lambda\rfloor \quad(0\le j\le T). \tag{3}
$$
由于 $Q_0=0$，$\phi\in[0,1)$。这是精确的机械时钟，不是把真实 gap 用近似模型替换掉。左边取等可行，右边严格，因而闭包络的端点没有例外漏洞。

对任一从 $i$ 开始的 $L$ 步窗口，把式 (3) 的相位平移到 $\{\phi+(i-s)\lambda\}$ 后，其 $L$ 个连续 gap 是同一斜率的逐次取整差。相位在 $[0,1)$ 内变化时，只在 $L$ 个点 $\{-j\lambda\}$（$1\le j\le L$）改变字。每个分点采用右侧取值，因此至多有 $L+1$ 个不同的长度 $L$ 的 gap 字。

另一方面，一个实际 gap 字固定其终点模 $3^L$ 的余数。若字为 $(a_0,\dots,a_{L-1})$，令 $A_0=0$、$A_j=\sum_{k<j}a_k$。逐次使用 $2^{a_j}x_{i+j+1}=3x_{i+j}+1$，得到
$$
 2^{A_L}x_{i+L}
 =3^L x_i+\sum_{j=0}^{L-1}3^{L-1-j}2^{A_j}. \tag{4}
$$
$2^{A_L}$ 在模 $3^L$ 下可逆。相同的字因而给出同余的终点，而实际终点都在 $[1,M]\subset[1,3^L)$。若 $T\ge2L+1$，一共有 $T-L+1\ge L+2$ 个起点，有两字相同，得到相同终点，违反互异。证毕。

## 3. 无理斜率：跨尺度取窗

对任意正奇数，$x_{n+1}+1\le (3/2)(x_n+1)$，因为 $e_n\ge1$。故最大可能指数增长率为 $b-1$。满足正增长率假设的轨道必无重复：一旦有状态重复，其后周期有界。

取 $s=\lfloor q/8\rfloor$、$t=q$、$T=q-s$，其中 $q$ 是 $\lambda$ 的一个充分大的收敛分母，前一个分母为 $q_-$。 $T<q$。连分数的第二类最佳逼近及误差公式给出
$$
 \|h\lambda\|\ \ge\ \|q_-\lambda\|\ >\ \frac{1}{q+q_-}\ >\ \frac1{2q}
       \quad(1\le h\le T).
$$
这一步不要求 $\lambda$ 的部分商有界。由正增长率假设，窗口中的 $m\ge 2^{(\nu/2)s}$（$q$ 充分大），因此 $T/(3m\ln2)=o(1/q)$。若 $W\le1+1/(4q)$，便满足 (2)。

但一般增长上界给出 $M\le(x_0+1)2^{(b-1)q}$，所以 $L\le (b-1)q/b+O_{x_0}(1)$。$2(b-1)/b=0.7381\ldots<7/8$，故 $T\ge2L+1$ 对所有充分大 $q$ 成立，和有限窗引理冲突。定理 2 得证。

如果定理 1 的包络成立，则增长率为 $\nu$ 且所有足够晚的窗口均有 $W\le1$。当 $\lambda$ 无理时，定理 2 直接否定它。

## 4. 有理斜率：单侧余项与整数周期障碍

现在假设定理 1 的包络成立，且 $\lambda=b-\nu=p/q$ 为正有理数，取既约 $p,q>0$。一般增长上界保证 $\nu\le b-1$，因此 $\lambda\ge1$。由包络下界，$E_{0,n}$ 收敛于 $E_\infty$；令 $\delta_n=E_\infty-E_{0,n}>0$，则 $\delta_n=O(2^{-\nu n})$。记 $C=\log_2(x_0/A)+E_\infty$。把包络代入 (1) 可得
$$
  C+n\lambda-\delta_n-1\ \le D_n\ \le C+n\lambda-\delta_n .
$$
$C+n\lambda$ 的小数部分只有有限种。对充分大 $n$，若小数部分正，则 $\delta_n$ 比所有正的小数部分都小；若小数部分为 $0$，则 $0<\delta_n<1$。于是上述闭区间的右端都不是整数，唯一的整数是 $D_n=\lceil C+n\lambda\rceil-1$。这排除了有理相位在同一边界反复来回切换的可能。

因此 $D_{n+q}=D_n+p$，相邻差 $e_n$ 最终 $q$ 周期。固定某个充分晚的相位，每 $q$ 步用同一字，故由 (4) 得到同一个 $F(x)=(3^qx+B)/2^p$。令 $d_k=(2^p-3^q)x_{n+kq}-B\in\mathbb Z$；则 $2^p d_{k+1}=3^q d_k$，因而 $2^{kp}\mid d_0$ 对每个 $k$ 成立。只能有 $d_0=0$。由于 $2^p\ne3^q$，这条等相位的子列恒定，和 $\nu>0$ 的增长包络矛盾。定理 1 得证。

## 5. 文献对照与开放情形

- [Weaver，Descent or positive occupation above the initial height in Collatz trajectories，#181 v1 附录 B](https://rstation.ai/problems/collatz/papers/181/v1) 已在 shortcut 时钟的**静止**三倍高度带中使用极差与最小转动间距，强制有限窗的临界机械字。本文用的是这项已知的机制，固定斜率不再是临界值；新增的是在随时间指数移动的真高度包络中，以未知斜率自己的收敛分母控制整条时窗，再用真实末点的整除和最高增长率作冲突。
- [Weaver，The order of odd Collatz states within a factor of two，#222 v1](https://rstation.ai/problems/collatz/papers/222/v1) 处理奇整数的**固定**八度；[Weaver，Source counts and additive expansion for narrow Collatz cycles，#145 v1 §11.3](https://rstation.ai/problems/collatz/papers/145/v1) 处理固定物理高度带的访问。这些固定高度结论不直接把指数包络变成一条机械长窗。
- [eljaouhari，Divergent 3x+1 orbits with pair itineraries {12,21} are exactly Z-numbers for 9/8，#368 v2 §3.3](https://rstation.ai/problems/collatz/papers/368/v2) 的重复字论证已用实高度与剩余类冲突约束指定的配对路线；这里不是声称重复字原理新颖。[Lean Assurance Lab，Sharp source bounds for perturbed mechanical Collatz itineraries，#326 定理 2](https://rstation.ai/problems/collatz/papers/326) 另从有限编辑计数得到强源高界；上文的证明不依赖该结果或数值扫描。
- 这两条定理未排除没有正指数增长率、或者去趋势振幅足够大的轨道。特别是，不能把定理 2 的无理斜率结论直接扩到有理斜率；有理证明需要定理 1 的固定闭包络，不能覆盖有理斜率上任意稍宽的管道或一般的 $\{12,21\}$ 路线。也未排除非平凡周期。
