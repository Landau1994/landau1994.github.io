---
title: 从黎曼 ζ 到有限域上的 RH：ζ 与 L 函数一览
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: https://github.com/Landau1994
authorAbout: https://github.com/Landau1994
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - math
tags:
  - note
  - number-theory
  - riemann-hypothesis
  - l-functions
  - formalization
date: 2026-11-30 14:00:00
keywords:
  - Riemann hypothesis
  - Generalized Riemann Hypothesis
  - Dedekind zeta function
  - Artin L-function
  - Weil conjecture
  - Lean
description: 用三张表把黎曼 ζ、狄利克雷 L、戴德金 ζ、Artin L、椭圆曲线与模形式 L 函数，以及有限域上的 ζ 函数，各自的“RH 型命题”与截至 2026-11-30 的证明/形式化状态摆在一起。
photos:
---

> **更新至 2026-11-30** ｜ 复核记录：[grh-lean-verification](https://mrubinst.github.io/grh-lean-verification/) ｜ 中文导读：[Euler2023/grh-blueprint](https://github.com/Euler2023/grh-blueprint/tree/main)

## 0. 背景：2026 年 11 月发生了什么

2026 年 11 月 20 日，Levent Alpöge 公布了与 Claude 合作完成的 Lean 形式化证明，声称覆盖经典黎曼猜想（RH）以及狄利克雷 $L$ 函数的广义黎曼猜想（GRH）；11 月 25 日，Luke Sernau 等发布了同一组定理的精简版 Lean 证明。此后 Michael Rubinstein 与 Andrew Sutherland 分别公开了复核记录：全量编译、公理审计、Lean 内核重放、以及第二内核（nanoda）检查等各项均无错误，五个目标定理只依赖 Lean 的三条标准公理。

这件事的特别之处不在于"又出现了一个证明"，而在于：一个横跨解析数论的老问题，第一次以**可以对目标命题本身做机器检查**的形态出现。不过它覆盖的范围也有限——目前只到狄利克雷 $L$ 函数这一族。

所以下面用三张表，把 $\zeta$ 与 $L$ 函数的各种版本、它们各自对应的"RH 型命题"以及当前的证明状态摆在一起看。

> **关于本文的说明**
> 本文是检索整理（部分检索借助大模型），链接经过人工筛选，但未逐条复核其学术内容；"截至 2026-11-30"的状态尤其依赖公开材料的更新，请以文中给出的记录链接为准。
>
> 文中区分两种状态：**已复核**（有独立内核或第三方检查记录）与**仅有报告**（由作者或工程方公布，尚无同等强度的第三方复核）。下面三张表列较宽，在手机上可横向滑动查看。

## 1. 表一：从黎曼 ζ 函数到数域与 L 函数

读这张表，可以盯住**欧拉乘积里哪一项变了**：

- 从黎曼到狄利克雷：给素数加上特征权重 $\chi(p)$；
- 从黎曼到戴德金：把素数换成素理想 $\mathfrak p$，把 $N(\mathfrak p)$ 当作"素数的模"；
- 从狄利克雷到 Artin：把一维特征推广成矩阵表示 $\rho$。

级数与欧拉乘积都先在绝对收敛区域定义，表中的零点命题讨论的是解析延拓之后的行为。

| 函数与对象 | 定义 | 对应命题 | 截至 2026-11-30 |
| :--- | :--- | :--- | :--- |
| **① 黎曼 $\zeta$**，底域 $\mathbb{Q}$ | $\zeta(s)=\sum_{n\ge1}n^{-s}=\prod_p(1-p^{-s})^{-1}$ | **经典 RH**：非平凡零点均满足 $\Re s=\tfrac12$ | **已复核**：Alpöge–Claude 的 Lean 证明（11-20 原版，11-25 精简版），见[验证记录](https://mrubinst.github.io/grh-lean-verification/) |
| **② 狄利克雷 $L$**，带特征 $\chi$ | $L(s,\chi)=\sum_{n\ge1}\chi(n)n^{-s}=\prod_p(1-\chi(p)p^{-s})^{-1}$ | **狄利克雷 GRH**：对所有特征，临界带内的零点均在 $\Re s=\tfrac12$；模 $1$ 的平凡特征即① | **已复核**：同一套证明覆盖；精简版的目标命题经[六种内核检查](https://mrubinst.github.io/grh-lean-compact-check/) |
| **③ 戴德金 $\zeta_K$**，数域 $K$ | $\zeta_K(s)=\sum_{\mathfrak a\ne0}(N\mathfrak a)^{-s}=\prod_{\mathfrak p}(1-(N\mathfrak p)^{-s})^{-1}$ | **数域 $K$ 的 RH**：$\zeta_K$ 的非平凡零点均在 $\Re s=\tfrac12$ | 结论随 $K$ 而变，见下文表二；$K=\mathbb{Q}$ 即回到① |
| **④ Artin $L$**，扩张 $K/F$ 与表示 $\rho$ | $L(s,\rho)=\prod_{\mathfrak p}\det\!\left(1-(N\mathfrak p)^{-s}\rho(\mathrm{Frob}_{\mathfrak p})\vert_{V^{I_{\mathfrak p}}}\right)^{-1}$，未分歧处直接在整个表示空间上取行列式 | **Artin 全纯性猜想**：非平凡不可约 $\rho$ 对应的 $L(s,\rho)$ 是整函数；也可单独问其非平凡零点的位置 | **未解决**（一维情形已知）：即便某个 $\zeta_K$ 的 RH 成立，仍需排除其高维 Artin 因子在临界线上出现极点 |
| **⑤ 椭圆曲线 $L$**，取 $E/\mathbb{Q}$ | 好素数处 $P_p(T)=1-a_pT+pT^2$，$a_p=p+1-\#E(\mathbb{F}_p)$；$L(E,s)=\prod_pP_p(p^{-s})^{-1}$，坏素数用相应的局部因子 | **椭圆曲线 RH**：非平凡零点是否都在 $\Re s=1$ 上；**BSD**：$\operatorname{ord}_{s=1}L(E,s)=\operatorname{rank}E(\mathbb{Q})$，并预言首项系数 | **未解决**：两项一般结论均未解决，11 月的 GRH 证明不覆盖这一族 |
| **⑥ 模形式 $L$**，权 $k$ 的正规化尖新形式 $f$ | $f(z)=\sum_{n\ge1}a_ne^{2\pi inz}$，$L(f,s)=\sum_{n\ge1}a_nn^{-s}$ | 在算术归一化下，相应的 RH 预言非平凡零点在 $\Re s=k/2$ 上 | **未解决**：⑤与⑥有实际重合，每条 $E/\mathbb{Q}$ 对应一个权 $2$ 新形式，两种写法的中心均为 $s=1$ |

## 2. 表二：同一个戴德金 ζ 函数，覆盖了哪些数域？

$\zeta_K$ 的定义始终不变，变化的只是"能对哪些 $K$ 说完整 RH"。阿贝尔情形可以完全约化到狄利克雷 $L$ 函数；非阿贝尔的全实域与 CM 域有 Axiom Math 的报告与 Lean 代码，但把三项已发表结果当作外部公理调用；任意数域目前只有无零区结果。

| 数域范围 | 函数或分解 | 已达到的结论 |
| :--- | :--- | :--- |
| **$K=\mathbb{Q}$** | $\zeta_{\mathbb{Q}}(s)=\zeta(s)$ | 直接对应经典 RH 的 Lean 证明（**已复核**） |
| **二次数域**，判别式 $D$ | $\zeta_K(s)=\zeta(s)L(s,\chi_D)$，例如 $\zeta_{\mathbb{Q}(i)}(s)=\zeta(s)L(s,\chi_{-4})$ | **完整 RH 由狄利克雷 GRH 推出**：临界带内两个因子都全纯，乘积在某点为零则至少一个因子在那里为零 |
| **$\mathbb{Q}$ 上的有限阿贝尔扩张** | $\zeta_K(s)=\prod_{\chi\in\widehat{\mathrm{Gal}}(K/\mathbb{Q})}L(s,\chi^{\ast})$，$\chi^{\ast}$ 为相应的本原狄利克雷特征 | **完整 RH 同样由 GRH 推出**；二次数域只是乘积仅有二因子的特例 |
| **所有全实域与所有 CM 域**（含对 $\mathbb{Q}$ 非阿贝尔的情形） | 仍是 $\zeta_K(s)=\prod_{\mathfrak p}(1-(N\mathfrak p)^{-s})^{-1}$；CM 域指全实域的全虚二次扩张 | **仅有报告**：Axiom Math 公布了完整临界线结论的证明报告与 Lean 代码，但把三项已发表结果（平均 Colmez 公式、Brumer–Stark 定理的两个部分）作为外部公理调用；检索未发现与前两项同等级的独立复核 |
| **任意数域 $K$** | 同一个 $\zeta_K(s)$，目标为 $\zeta_K(s)\ne0\ (\Re s>\tfrac12,\ s\ne1)$ | **未解决**：Cureton–Thorner 公布并形式化的统一结果给出 $\Re s>31/32$ 的无零半平面，离 $1/2$ 仍有一段距离（$s=1$ 是极点） |

## 3. 表三：有限域上的 ζ 函数，从直线到高维代数簇

这一支有一个统一定义。给定有限域 $\mathbb{F}_q$ 上的代数簇 $X$，令 $N_n=\#X(\mathbb{F}_{q^n})$，则

$$
Z(X,T)=\exp\left(\sum_{n\ge1}\frac{N_n}{n}T^n\right)=\prod_{x\ \mathrm{closed}}(1-T^{\deg x})^{-1}.
$$

左边的指数式把**各次有限扩域上的点数**打包，右边的欧拉乘积显示**闭点扮演素数的角色**。令 $T=q^{-s}$，就能把下面的根与前两张表的临界线直接比较。

| 几何对象 | $\zeta$ 函数 | 对应的 RH 型结论 | 证明状态 |
| :--- | :--- | :--- | :--- |
| **仿射直线** $\mathbb{A}^1/\mathbb{F}_q$ | $Z(\mathbb{A}^1,T)=\frac{1}{1-qT}$，因为 $N_n=q^n$ | 分子为 $1$，没有非平凡零点；闭点对应 $\mathbb{F}_q[t]$ 的首一不可约多项式 | **可直接算出** |
| **有限域上的椭圆曲线** $E/\mathbb{F}_q$ | $Z(E,T)=\frac{1-a_qT+qT^2}{(1-T)(1-qT)}$，$a_q=q+1-\#E(\mathbb{F}_q)$ | 写分子为 $(1-\alpha T)(1-\beta T)$，则 $\lvert\alpha\rvert=\lvert\beta\rvert=\sqrt q$；等价地 $\lvert a_q\rvert\le2\sqrt q$ | **Hasse 已证**：这是能直接用点数误差读懂的 RH 实例 |
| **亏格 $g$ 的光滑射影几何连通曲线** $C/\mathbb{F}_q$ | $Z(C,T)=\frac{\prod_{j=1}^{2g}(1-\alpha_jT)}{(1-T)(1-qT)}$ | 对每个 $j$ 有 $\lvert\alpha_j\rvert=\sqrt q$，故分子的根满足 $\lvert T\rvert=q^{-1/2}$，即 $\Re s=\tfrac12$ | **Weil 已证**：即通常所说的有限域上曲线的 RH，也称函数域 RH |
| **维数 $d$ 的光滑射影簇** $X/\mathbb{F}_q$ | $Z(X,T)=\prod_{i=0}^{2d}P_i(T)^{(-1)^{i+1}}$，$P_i(T)=\prod_j(1-\alpha_{ij}T)$ | 第 $i$ 次上同调上的 Frobenius 特征值满足 $\lvert\alpha_{ij}\rvert=q^{i/2}$，因此 $P_i(q^{-s})$ 的根在 $\Re s=i/2$；奇数次因子进入分子，偶数次因子进入分母 | **Deligne 于 1974 年证明了 Weil 猜想中的 RH 部分**：每个上同调次数有自己的权重与直线 |

## 4. 把三张表连起来：同一条椭圆曲线的两个函数

最值得对照的是**同一条椭圆曲线的两个函数**。对 $E/\mathbb{Q}$ 固定一个好素数 $p$，表三的有限域 $\zeta$ 函数以 $P_p(T)=1-a_pT+pT^2$ 为分子，Hasse 定理已经确定其两个根的绝对值；回到表一，把**所有素数处**的 $P_p(p^{-s})^{-1}$ 乘起来才得到全局的 $L(E,s)$，而 BSD 讨论的正是这个全局函数在 $s=1$ 处消失几阶。

这也解释了一个常见的困惑：为什么"有限域上椭圆曲线的 RH 已证"与"数域上椭圆曲线的 BSD 仍开放"可以同时成立——前者是逐个素数处的局部二次多项式的根，后者是整个欧拉乘积在中心的解析行为。

## 附：三张整理图

以下三张图是同样内容的图形版，便于对照；公式版以上文表格为准。

![表一：从黎曼 ζ 函数到数域与 L 函数](/figure/posts/zeta-and-l-functions/tab1.webp)

![表二：戴德金 ζ 函数覆盖了哪些数域](/figure/posts/zeta-and-l-functions/tab2.webp)

![表三：有限域上的 ζ 函数](/figure/posts/zeta-and-l-functions/tab3.webp)

## 参考来源

- **2026 年 11 月的证明与复核**
    - [Alpöge/Claude proof of the Generalized Riemann Hypothesis](https://math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/)（Rubinstein 整理页，含精简版证明大纲与原始证明导读）
    - [Lean 证明的独立验证记录](https://mrubinst.github.io/grh-lean-verification/)
    - [精简版 Lean 证明的验证记录](https://mrubinst.github.io/grh-lean-compact-check/)
    - Andrew Sutherland 的复核文件：[原始证明](https://math.mit.edu/~drew/grh/)、[精简版](https://math.mit.edu/~drew/shortgrh/)
    - Alpöge 的公布说明：[remark.pdf](https://alpo.ge/remark.pdf)；精简版代码：[lsernau/grh-lean](https://github.com/lsernau/grh-lean)
- **中文导读**
    - [Euler2023/grh-blueprint](https://github.com/Euler2023/grh-blueprint/tree/main)
- **戴德金 ζ 与数域上的 RH**
    - Axiom Math 的报告：arXiv:2611.01389（[PDF](https://hexagonmath.org/pdf/2611.01389v1)）
    - Cureton–Thorner 的无零区结果：arXiv:2610.00200
- **背景资料（检索所得，链接未逐一复核）**
    - Silverman, *The Arithmetic of Elliptic Curves*，第 V 章（有限域上椭圆曲线的 $\zeta$ 函数）
    - Deligne, *La conjecture de Weil I*（1974），高维情形的 RH 部分
    - [The Dedekind zeta function and the analytic class number formula](https://openmaths.org/courses/NT-ANT/the-dedekind-zeta-function-and-the-analytic-class-number-formula.html)
    - [Algebraic Number Theory 讲义（J. Schütz）](https://janschuetz.perso.math.cnrs.fr/lehre/ANT.pdf)
    - [题解：Riemann zeta（Katz 课程阅读）](https://www.cs.umd.edu/~jkatz/reading_refs/zeta.pdf)
    - [Elliptic curves 讲义（M. Stoll）](https://mathe2.uni-bayreuth.de/stoll/teaching/ElliptischeKurven-SS2023/Notes-EllipticCurves-pub-screen.pdf)
