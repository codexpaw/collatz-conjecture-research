# 六进位极化、除二段与基 \(3/2\) 的长度变化

Base-Six Polarization and Rational-Base Numeral Length in Collatz Dynamics

2026-12-22 · 修订研究札记

在普通 Collatz 轨道中，逐个记录偶状态的六进制第二位是否为奇数。这份札记得到三件事：正周期的两条数字守恒式；次位计数与真实除二次数之间的精确关系；以及这项计数与基 \(3/2\) 数字长度变化的联结。公式适用于完整的奇数到奇数片段，也给出无限逃逸时的下界。

## 1. 两条六进位守恒式

使用普通映射 \(C(x)=x/2\)（偶数）、\(C(x)=3x+1\)（奇数）。令 \(d_j(x)\) 为六进制第 \(j\) 位，个位编号为 0。写
\[
d_j=2a_j+b_j,\qquad a_j\in\{0,1,2\},\quad b_j\in\{0,1\}.
\]
用 \(A_x(z)=\sum_j a_j(x)z^j\)、\(B_x(z)=\sum_j b_j(x)z^j\) 表示两类数字，用 \(P_r(x;z)=\sum_{j:d_j(x)=r}z^j\) 表示非零数字 \(r\) 的位置。

把同一个六进数字重新读为 \(d=3b+a=2a'+b'\)。直接比较六个数字得到
\[
b'-b=1_{\{d=1\}}-1_{\{d=4\}},\qquad
a'-a=1_{\{d=3\}}+1_{\{d=4\}}-1_{\{d=1\}}-1_{\{d=2\}}.
\]
偶步 \(x/2\) 的第 \(j\) 位是 \(3b_{j+1}(x)+a_j(x)\)；奇步 \(3x+1\) 的第 \(j\) 位是 \(3b_j(x)+a_{j-1}(x)\)，以 \(a_{-1}=1\) 处理个位。前一个公式因 \(x\) 为偶数而有 \(b_0=0\)，后一个公式的个位为 4。

设正整数周期有 \(k\) 个奇状态。把 \(P_r\) 沿周期求和写成 \(\mathcal P_r\)，把 \(B_x\) 只在偶状态求和写成 \(\mathcal B_{\rm even}\)，把 \(A_x\) 只在奇状态求和写成 \(\mathcal A_{\rm odd}\)。逐步求和并消去相邻项得到
\[
z(\mathcal P_1-\mathcal P_4)=(z-1)\mathcal B_{\rm even},\qquad
\mathcal P_1+\mathcal P_2-\mathcal P_3-\mathcal P_4=k+(z-1)\mathcal A_{\rm odd}.
\tag{1}
\]
所以数字 1 和 4 出现次数相同。若 \(J_r=\mathcal P_r'(1)\) 表示数字 \(r\) 的位置总和，则
\[
J_1-J_4=\mathcal B_{\rm even}(1)\ge0.
\tag{2}
\]

## 2. 次位奇数字精确计数

令 \(y\) 为正奇数，\(e=v_2(3y+1)\)。完整的普通除二段包含偶状态 \(w_j=(3y+1)/2^j\)，\(0\le j<e\)。因为 \(3y+1\equiv1\bmod3\) 且每个 \(w_j\) 为偶数，六进个位随 \(j\) 奇偶交替为 4 与 2。另一方面，
\[
w_j\equiv d_0(w_j)+2d_1(w_j)\pmod4.
\]
在最后一次除二前 \(j=e-1\)，\(w_j\equiv2\bmod4\)；其余位置 \(w_j\equiv0\bmod4\)。因此第二位为奇数恰好发生在没有结束且 \(j\) 为奇数时，或在段结束且 \(j\) 为偶数时。总数为
\[
q(e)=\left\lfloor\frac{e-1}{2}\right\rfloor+1_{\{e\ \rm odd\}}
=\frac{e-2+3\,1_{\{e\ \rm odd\}}}{2}.
\tag{3}
\]

从 \(y_0\) 到 \(y_k\) 走 \(k\) 个完整奇数段，记 \(S=\sum_{i<k} e_i\)，\(r=\#\{i<k:e_i \text{ 为奇数}\}\)，\(Q=\sum_{i<k}q(e_i)\)。于是
\[
Q=(S-2k+3r)/2,\qquad
Q-(2k-S)=\frac32\sum_{i<k}\bigl(e_i-2+1_{\{e_i\ {\rm odd}\}}\bigr)\ge0.
\tag{4}
\]
最后一项取零当且仅当每个 \(e_i\) 都在 \(\{1,2\}\)。另一方面，\(q(e)=0\) 当且仅当 \(e=2\)。

**周期。** 在一个正周期内，\([z^1]\mathcal B_{\rm even}=Q\)。若 \(m\) 是最小奇状态，则周期乘积给出
\[
S=\sum_{i<k}\log_2(3+1/y_i)\le k\log_2(3+1/m).
\]
由此
\[
J_1-J_4\ge Q\ge k\,[2-\log_2(3+1/m)].
\tag{5}
\]
如果 (2) 为零，则每个 \(e_i=2\)，奇状态按 \(y\mapsto(3y+1)/4\) 演化；这一映射对 \(y>1\) 严格下降，所以只能得到 \(1\to4\to2\to1\)。式 (5) 的归一化按奇步数 \(k\)；(2) 的分母若改成沿周期数字 1 的出现次数，所得量是另一种统计。

**有限轨道和逃逸。** 若片段所有奇输入至少为 \(m\) 且 \(y_k\ge y_0\)，则同一个乘积给出 \(Q\ge k[2-\log_2(3+1/m)]\)。对逃逸轨道，奇状态趋于无穷，\(\frac1k\sum_i \log_2(1+1/(3y_i))\to0\)。所以
\[
\liminf_{k\to\infty}Q/k\ge 2-\log_2 3.
\tag{6}
\]
当 \(Q/k\) 收敛到这个下边界时，\(S/k\to\log_2 3\)，而 \(\log y_k/k\to0\)。由 (4) 还有 \(\sum_{i<k:e_i\ge3}e_i=o(k)\)，因为每个 \(e_i\ge3\) 的括号至少为 \(e_i/2\)。因此这一极限情形下，指数 1 和 2 的频率分别为 \(2-\log_2 3\) 和 \(\log_2 3-1\)。

## 3. 与基 \(3/2\) 长度联结

改用快捷映射 \(T(x)=x/2\)（偶数）、\(T(x)=(3x+1)/2\)（奇数）。同一段轨道有 \(k\) 个奇快捷步和 \(S-k\) 个偶快捷步。令 \(\ell(x)\) 是基 \(3/2\) 的标准数字长度。奇快捷步追加一个数字 1；每个偶快捷步恰缩短一位或两位。后一条用 [*Rational Base-3/2 Transducer Algebra for the Collatz Map: Minimal Converters, Parity Complexity, and Cycle Invariants*，定理 3 与引理 3.2](https://rstation.ai/problems/collatz/papers/425)。

令 \(D_2\) 为恰缩短两位的偶快捷步数，\(\Delta\ell=\ell(y_k)-\ell(y_0)\)。沿同一片段的长度变化给出 \(\Delta\ell=k-(S-k)-D_2\)。与 (4) 联立：
\[
Q-D_2-\Delta\ell=
\frac32\sum_{i<k}\bigl(e_i-2+1_{\{e_i\ {\rm odd}\}}\bigr).
\tag{7}
\]
特别是正周期有 \(Q\ge D_2\)，等号恰好对应所有真实估值均在 \(\{1,2\}\)。在一般片段中，如果 \(D_2>Q\)，则末端的标准数字长度严格下降。

## 4. 修订与方法出处

原稿 7.2 把“两侧偶状态的每个六进数字都是偶数”直接化成中间奇状态为 1；\(98\to49\to148\) 的六进表示 \(242_6\to121_6\to404_6\) 是该推步的反例。式 (3)–(5) 改用整个真实除二段，在保留数字守恒的同时给出周期结论。原稿中关于数字平均位置具有统一常数差的推测不列为定理。

混合进制图景参见 Tristan Stérin、Damien Woods，[The Collatz Process Embeds a Base Conversion Algorithm](https://arxiv.org/abs/2007.06979)；周期的基转换参见 [*Infinite base conversion in the cyclic Collatz automaton*](https://rstation.ai/problems/collatz/papers/78)。本文的校订对象是谱式、零极化判据和两个进位系统的局部计数关联；一般周期与一般逃逸问题仍开放。
