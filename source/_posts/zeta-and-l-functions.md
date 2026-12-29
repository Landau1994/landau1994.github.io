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
  - birch-swinnerton-dyer
  - tate-conjecture
date: 2026-11-30 14:00:00
updated: 2026-12-29 20:00:00
keywords:
  - Riemann hypothesis
  - Generalized Riemann Hypothesis
  - Dedekind zeta function
  - Artin L-function
  - Birch and Swinnerton-Dyer conjecture
  - Tate conjecture
  - Weil conjectures
  - Lean
description: 用三张表把黎曼 ζ、狄利克雷 L、戴德金 ζ、Hecke L、Artin L、椭圆曲线与模形式 L 函数，以及有限域上的 ζ 函数，各自的“RH 型命题”与截至 2026-12-29 的证明、形式化与独立复核状态摆在一起；并补记 BSD、Artin 全纯性、奇数 ζ 值代数独立与 Selberg 类反例。
photos:
---

> **更新至 2026-12-29** ｜ 复核记录：[GRH（11-21）](https://mrubinst.github.io/grh-lean-verification/) ｜ [OpenAI ERH（12-12）](https://mrubinst.github.io/openai-erh-lean-check/) ｜ [Sernau 版 ERH/Artin（12-19）](https://mrubinst.github.io/sernau-erh-lean-check/)
> [弱 BSD（12-24）](https://math.mit.edu/~drew/openai-bsd/) ｜ [强 BSD（进行中）](https://mrubinst.github.io/openai-bsd-lean-check/) ｜ [奇数 ζ 值与 MZV（12-14）](https://math.mit.edu/~drew/leopoldt/)

## 0. 背景：一个月里发生了什么

2026 年 11 月 20 日，Levent Alpöge 公布了与 Claude 合作完成的 Lean 形式化证明，覆盖经典黎曼猜想（RH）以及狄利克雷 $L$ 函数的广义黎曼猜想（GRH）；11 月 25 日，Luke Sernau 等发布了同一组定理的精简版 Lean 证明。此后 Michael Rubinstein 与 Andrew Sutherland 分别复核：全量编译、公理审计、Lean 内核重放以及第二内核（nanoda）检查均无错误，五个目标定理只依赖 Lean 的三条标准公理。

这篇文章 11 月底的结论是“目前只到狄利克雷 $L$ 函数这一族”。一个月后，这个说法已经过时：

- **12 月 7 日**，Alpöge 公布了 41 条 Lean 命题，其中前三条是：所有数域的 Dedekind $\zeta$ 函数的 RH（ERH）、Dedekind 猜想、Artin 全纯性。随后证明发布，Sernau 将其改写为可读版；**12 月 19 日**，Rubinstein 对 Sernau 版完成独立复核（六个内核），覆盖 RH/GRH/ERH、Artin 全纯性与 Artin $L$ 的 RH、Dedekind 猜想与 Brauer 问题，以及 abc 等。
- **12 月 11/12 日**，OpenAI 的 math 仓库发布 family 384：一篇 145 页的预印本声称对所有数域证明 ERH，并附 Lean 形式化；**12 月 12 日**，Rubinstein 完成独立复核：RH、GRH、ERH 以及 Hecke/Artin $L$ 的五个命题全部通过，六个内核接受。
- **12 月 19 日**，family 386 发布弱 BSD、Sha 有限性、椭圆曲线对称幂的 RH、Tate 猜想（除子）等；**12 月 20 日、24 日**，Sutherland 完成六条 Lean 命题的独立检查（48/48）。
- **12 月 25 日（12 月 27 日合并入仓库）**，family 387 发布强 BSD（数域上所有阿贝尔簇）、椭圆曲线强 BSD、Artin 全纯性的另一证明、Artin 扭曲的等变 BSD 等；Rubinstein 的独立检查截至 **12 月 29 日 10:26 UTC** 仍在进行：模块编译已完成，11/11 导出对比通过，官方 Comparator 2/11，整体约 80%，预计还需要 2–3 天。

所以这篇文章现在要回答的，不再只是“GRH 目前覆盖到哪一族”，而是：**哪些 RH 型命题已经有了可检查的 Lean 证明，哪些只是预印本，哪些仍开放。**

> **关于本文的说明**
> 本文是检索整理（部分检索借助大模型），链接经人工筛选；数学内容未逐条复核。状态截至 **2026-12-29**，尤其依赖公开验证页面的后续更新；强 BSD 的复核页面是实时更新的，请以页面为准。
>
> 文中区分三种状态：
> - **已复核**：有独立第三方对具体 Lean 命题的检查记录（多内核、Comparator、隔离机器等）；本文尽量注明检查覆盖的命题，而不是笼统地说“整篇论文已复核”。
> - **作者预印本 + Lean**：由 OpenAI math 仓库或其他作者自行发布，附有 Lean 形式化，但尚未检索到同等强度的独立复核。
> - **仅有报告**：尚未找到独立检查记录。
>
> 还要提醒：机器检查通过只说明列出的 Lean 命题从三条标准公理推出；这些命题是否准确转写了论文中的定理、论文其余部分是否正确，是另一层人工审查。OpenAI 仓库自己也说明，这些手稿更适合被理解为 raw research data，而不是精雕细琢的学术论文；未形式化的结果可能有问题。下面三张表在手机上可横向滑动查看。

## 1. 表一：从黎曼 ζ 函数到数域与 L 函数

读这张表，仍然可以盯住**欧拉乘积里哪一项变了**：

- 从黎曼到狄利克雷：给素数加上特征权重 $\chi(p)$；
- 从黎曼到戴德金：把素数换成素理想 $\mathfrak p$，把 $N(\mathfrak p)$ 当作“素数的模”；
- 从狄利克雷到 Hecke：把有理数域上的特征换成数域上的 Hecke 特征 $\psi$；
- 从 Hecke 到 Artin：把一维特征推广成有限 Galois 群的矩阵表示 $\rho$。

级数与欧拉乘积都先在绝对收敛区域定义；表中的零点命题讨论解析延拓之后的行为。

| 函数与对象 | 定义 | 对应命题 | 截至 2026-12-29 |
| :--- | :--- | :--- | :--- |
| **① 黎曼 $\zeta$**，底域 $\mathbb Q$ | $\zeta(s)=\sum_{n\ge1}n^{-s}=\prod_p(1-p^{-s})^{-1}$ | **经典 RH**：非平凡零点均满足 $\Re s=\tfrac12$ | **已复核（三套 Lean）**：Alpöge–Claude、OpenAI 384、Sernau 版；日期与细节见注 1。 |
| **② 狄利克雷 $L$**，带特征 $\chi$ | $L(s,\chi)=\sum_{n\ge1}\chi(n)n^{-s}=\prod_p(1-\chi(p)p^{-s})^{-1}$ | **狄利克雷 GRH**：所有特征，临界带内的零点均在 $\Re s=\tfrac12$；模 $1$ 的平凡特征即① | **已复核**：Alpöge–Claude 与 Sernau 版覆盖所有特征，OpenAI 384 覆盖本原特征；更早的 $7/8$ 无零区（003，9 月 30 日）已形式化，并被超过。（注 2） |
| **③ 戴德金 $\zeta_K$**，数域 $K$ | $\zeta_K(s)=\sum_{\mathfrak a\ne0}(N\mathfrak a)^{-s}=\prod_{\mathfrak p}(1-(N\mathfrak p)^{-s})^{-1}$ | **数域 $K$ 的 RH**：$\zeta_K$ 的非平凡零点均在 $\Re s=\tfrac12$ | **已复核**：OpenAI 384 与 Sernau 版，所有数域；见下表二。 |
| **③′ Hecke $L$**，有限阶 Hecke 特征 $\psi$ | $L(s,\psi)=\prod_{\mathfrak p}(1-\psi(\mathfrak p)(N\mathfrak p)^{-s})^{-1}$（未分歧处；分歧处用相应的局部因子） | **Hecke $L$ 的 RH 型命题**：在开临界带内全纯，零点均在 $\Re s=\tfrac12$ | **已复核**：OpenAI 384 的 Lean（12 月 12 日），任意数域上的有限阶 Hecke 特征。（注 3） |
| **④ Artin $L$**，扩张 $K/F$ 与表示 $\rho$ | $L(s,\rho)=\prod_{\mathfrak p}\det\!\left(1-(N\mathfrak p)^{-s}\rho(\mathrm{Frob}_{\mathfrak p})\vert_{V^{I_{\mathfrak p}}}\right)^{-1}$，未分歧处直接在整个表示空间上取行列式 | **Artin 全纯性猜想**：非平凡不可约 $\rho$ 对应的 $L(s,\rho)$ 是整函数；**Artin RH**：零点均在 $\Re s=\tfrac12$ | **已复核**：Sernau 版证明 Artin 全纯性与 Artin $L$ 的 RH（12 月 19 日）；OpenAI 384 定位带内零点/极点；OpenAI 387 的预印本另给证明（12 月 25 日）。（注 4） |
| **⑤ 椭圆曲线 $L$**，取 $E/\mathbb Q$ | 好素数处 $P_p(T)=1-a_pT+pT^2$，$a_p=p+1-\#E(\mathbb F_p)$；$L(E,s)=\prod_pP_p(p^{-s})^{-1}$，坏素数用相应的局部因子 | **椭圆曲线 RH**：非平凡零点是否都在 $\Re s=1$ 上；**弱 BSD**：$\operatorname{ord}_{s=1}L(E,s)=\operatorname{rank}E(\mathbb Q)$；**强 BSD**：首项系数等于 BSD 公式 | **RH 与弱 BSD 已复核**（Sutherland，12 月 20/24 日）；**强 BSD** 见 OpenAI 387 预印本 + Lean，独立复核进行中（12 月 29 日约 80%）。（注 5） |
| **⑥ 模形式 $L$**，权 $k$ 的归一化尖新形式 $f$ | $f(z)=\sum_{n\ge1}a_ne^{2\pi inz}$，$L(f,s)=\sum_{n\ge1}a_nn^{-s}$ | 在算术归一化下，相应的 RH 预言非平凡零点在 $\Re s=k/2$ 上 | **一般未解**；386 的对称幂 RH、030 的虚二次域模性均为预印本；387 的 Lean 覆盖权 $2$ 尖点特征形式的共轭解析秩相等（复核中）。（注 6） |

**表一注**

1. **三套 Lean 证明**：Alpöge–Claude 的 GRH 证明（11-20 原版、11-25 精简版）由 Rubinstein 与 Sutherland 独立复核；OpenAI 384 的 Lean 由 Rubinstein 在 12 月 12 日复核；Alpöge–Anonymous–Claude 的 41 条定理经 Sernau 可读版由 Rubinstein 在 12 月 19 日复核。384 的论文明确说，它与 Alpöge 的 ERH 公告相互独立，且不作优先权声明。三条路线的证明方法并不相同；Sernau 版与 Alpöge–Claude 的 11 月证明同属 Alpöge 等人的工作，但形式化代码与命题范围不同。
2. **$7/8$ 无零区（family 003）**：OpenAI 在 2026-09-30 声称 $\zeta$ 与所有 Dirichlet $L$ 在 $\Re s>7/8$ 无零点，并对 $\mathbb Q(\sqrt{-3})$ 上的有限阶 Hecke $L$ 成立；10-01 另给出 Landau–Siegel 零点的统一排除，10-05 给出 $11/12$ 的替代证明。Lean 覆盖 $7/8$、Dirichlet/Hecke 与 Siegel 零点排除；有第三方 Comparator/nanoda 重放与命题核对（Reilly，2026-10-20），但不是对论文的同行评审；10-05 的 $11/12$ 证明未在 Lean 范围内。该结果现已被 GRH/ERH 超过。
3. **Hecke $L$**：384 的 Lean 允许删去任意有限个欧拉因子；它给出开临界带内的全纯性与零点位置。
4. **Artin $L$**：384 的 Lean 只证明 Artin $L$ 有亚纯延拓，且开临界带内的零点与极点都在临界线上；它不排除临界线上的极点。Sernau 版进一步证明 `artin_holomorphy`、`artin_holomorphy_riemannHypothesis` 与 `exists_isArtinEulerFactor`：分别给出整函数性、零点位置（对给定的欧拉因子）以及欧拉因子的存在性。OpenAI 387 的《Artin holomorphy and positive interpolation》给出另一证明，处理所有数域上的有限像表示。
5. **BSD 与椭圆曲线 RH**：Sutherland 对 386 的 48 项检查覆盖六条命题：weak BSD（$E/\mathbb Q$）、$E/\mathbb Q$ 的 Sha 有限性、数域上所有阿贝尔簇的 Sha 有限性、全局函数域上所有阿贝尔簇的完整 BSD 与 Sha 有限性、有限域上维数 $\le2$ 的除子 Tate 猜想（$\mathbb Q_\ell$ 与 $\mathbb Z_\ell$ 系数），以及从 386 证明中提取的椭圆曲线 RH。387 的 11 条 challenge（强 BSD 等）独立复核尚未完成。强 BSD 论文说明：对一般数域上的阿贝尔簇，$L$ 函数目前只延拓到 $\Re s>1$ 与 $s=1$ 的一个邻域；整体亚纯延拓与函数方程仍开放。
6. **模形式**：386 的预印本声称 $\operatorname{Sym}^mE$ 的 RH，但 386 的 Lean 复核页明确说“symmetric powers 不在本次形式化范围”；387 的 Lean 覆盖权 $2$ 尖点特征形式的共轭解析秩相等，不是一般模形式 $L$ 的 RH。OpenAI 030 的虚二次域模性也不等于这些 $L$ 函数的 RH。

## 2. 表二：同一个戴德金 ζ 函数，覆盖了哪些数域？

12 月之前，这张表是在比较“哪些 $K$ 已经能说完整 RH”。现在答案已经变成：**所有数域**都有两条独立路线（OpenAI 384 的 ERH，以及 Alpöge–Anonymous–Claude/Sernau 的 ERH）。因此表的重点转为：同一个 $\zeta_K$ 如何通过不同的 $L$ 函数分解，把特殊情形约化到狄利克雷/Hecke/Artin $L$；以及 11 月的部分结果在时间线上的位置。

| 数域范围 | 函数或分解 | 已达到的结论 |
| :--- | :--- | :--- |
| **$K=\mathbb Q$** | $\zeta_{\mathbb Q}(s)=\zeta(s)$ | **已复核**：经典 RH；见①。 |
| **二次数域**，判别式 $D$ | $\zeta_K(s)=\zeta(s)L(s,\chi_D)$，例如 $\zeta_{\mathbb Q(i)}(s)=\zeta(s)L(s,\chi_{-4})$ | **已复核**：临界带内两个因子都全纯，乘积在某点为零则至少一个因子在那里为零；由①与②推出。 |
| **$\mathbb Q$ 上的有限阿贝尔扩张** | $\zeta_K(s)=\prod_{\chi\in\widehat{\mathrm{Gal}}(K/\mathbb Q)}L(s,\chi^{\ast})$，$\chi^{\ast}$ 为相应的本原狄利克雷特征 | **已复核**：由狄利克雷 GRH 经分解推出；Sernau 版还证明了 Dedekind 猜想（$\zeta_K/\zeta_k$ 整函数）与 Brauer 问题。 |
| **所有全实域与所有 CM 域** | 仍是 $\zeta_K(s)=\prod_{\mathfrak p}(1-(N\mathfrak p)^{-s})^{-1}$；CM 域指全实域的全虚二次扩张 | **已复核，作为任意数域的特例**。11 月 Axiom Math 的报告只覆盖这一范围，并把三项已发表结果作为外部公理调用；现已被全数域结果覆盖。 |
| **任意数域 $K$** | 同一个 $\zeta_K(s)$，目标为 $\zeta_K(s)\ne0\ (\Re s>\tfrac12,\ s\ne1)$ | **已复核**：OpenAI 384 与 Sernau 版，独立复核。更早的 OpenAI 003 给出 $\Re s>7/8$ 的无零区（9 月 30 日，已形式化）；$31/32$ 与 $11/12$ 的无零区都已被超过。 |

**表二注**：$K=\mathbb Q$ 是 Alpöge–Claude GRH 的特例；二次与阿贝尔情形是 GRH 的标准推论。任意数域的两条 ERH 证明分别来自 OpenAI 384（12 月 12 日复核）与 Alpöge–Anonymous–Claude/Sernau 版（12 月 19 日复核）。Axiom Math 的 11 月报告与 Cureton–Thorner 的 $31/32$ 结果在 12 月之后不再是“最强已知”，保留它们是为了看清这一个月的变化。OpenAI 003 的 $7/8$ 结果在 9 月 30 日声称、已有 Lean 形式化；10 月 5 日的 $11/12$ 替代证明未在 Lean 范围内。

## 3. 表三：有限域上的 ζ 函数，从直线到高维代数簇

这一支有一个统一定义。给定有限域 $\mathbb F_q$ 上的代数簇 $X$，令 $N_n=\#X(\mathbb F_{q^n})$，则

$$
Z(X,T)=\exp\left(\sum_{n\ge1}\frac{N_n}{n}T^n\right)=\prod_{x\ \mathrm{closed}}(1-T^{\deg x})^{-1}.
$$

左边的指数式把**各次有限扩域上的点数**打包，右边的欧拉乘积显示**闭点扮演素数的角色**。令 $T=q^{-s}$，就能把下面的根与前两张表的临界线直接比较。

| 几何对象 | $\zeta$ 函数 | 对应的 RH 型结论 | 证明状态 |
| :--- | :--- | :--- | :--- |
| **仿射直线** $\mathbb A^1/\mathbb F_q$ | $Z(\mathbb A^1,T)=\frac{1}{1-qT}$，因为 $N_n=q^n$ | 分子为 $1$，没有非平凡零点；闭点对应 $\mathbb F_q[t]$ 的首一不可约多项式 | **可直接算出** |
| **有限域上的椭圆曲线** $E/\mathbb F_q$ | $Z(E,T)=\frac{1-a_qT+qT^2}{(1-T)(1-qT)}$，$a_q=q+1-\#E(\mathbb F_q)$ | 写分子为 $(1-\alpha T)(1-\beta T)$，则 $\lvert\alpha\rvert=\lvert\beta\rvert=\sqrt q$；等价地 $\lvert a_q\rvert\le2\sqrt q$ | **Hasse 已证**：这是能直接用点数误差读懂的 RH 实例 |
| **亏格 $g$ 的光滑射影几何连通曲线** $C/\mathbb F_q$ | $Z(C,T)=\frac{\prod_{j=1}^{2g}(1-\alpha_jT)}{(1-T)(1-qT)}$ | 对每个 $j$ 有 $\lvert\alpha_j\rvert=\sqrt q$，故分子的根满足 $\lvert T\rvert=q^{-1/2}$，即 $\Re s=\tfrac12$ | **Weil 已证**：即通常所说的有限域上曲线的 RH，也称函数域 RH |
| **维数 $d$ 的光滑射影簇** $X/\mathbb F_q$ | $Z(X,T)=\prod_{i=0}^{2d}P_i(T)^{(-1)^{i+1}}$，$P_i(T)=\prod_j(1-\alpha_{ij}T)$ | 第 $i$ 次上同调上的 Frobenius 特征值满足 $\lvert\alpha_{ij}\rvert=q^{i/2}$，因此 $P_i(q^{-s})$ 的根在 $\Re s=i/2$；奇数次因子进入分子，偶数次因子进入分母 | **Deligne 于 1974 年证明了 Weil 猜想中的 RH 部分**：每个上同调次数有自己的权重与直线 |

表三里的 RH 型结论都是经典结果（Hasse、Weil、Deligne），不是 2026 年 12 月的新证明。12 月的新进展出现在表三的“另一条 Weil 猜想线”上：

- **除子上的 Tate 猜想**：OpenAI 386 的预印本声称，正特征有限生成域上任意维光滑 proper 簇的除子 Tate 猜想成立；在有限域上，对所有 $\ell\ne p$ 取整系数也成立。Lean 与独立复核只覆盖有限域上维数 $\le2$ 的情形（$\mathbb Q_\ell$ 与 $\mathbb Z_\ell$ 系数）；一般维数与正特征有限生成域的部分只有预印本。
- **阿贝尔簇的 Tate 猜想与 Hodge 标准猜想**：OpenAI 032（10-06）声称证明复 CM 阿贝尔簇的有理 Hodge 猜想；Milne 在 12 月 19 日的报告《On the Hodge, Tate, and standard conjectures for abelian varieties》中解释了如何由此得到有限域上所有阿贝尔簇的 Tate 猜想，以及任意特征下阿贝尔簇的 Hodge 标准猜想。032 的 Lean 形式化（10 月 26 日补上）只覆盖 CM 阿贝尔簇的 Hodge 猜想本身；Tate/Hodge 标准猜想的推论不在 Lean 范围，也未见同等级的专门独立复核页。仓库在 10 月 7 日撤回过三篇与 Hodge 有关的依赖论文，主线 CM 论文不在撤稿名单中。
- **全局函数域上的完整 BSD**：OpenAI 386 的 Lean 与 Sutherland 的复核覆盖所有阿贝尔簇在全局函数域上的完整 BSD 公式与 Sha 有限性；这把表三的局部 $\zeta$ 函数与表一的全局 $L$ 函数在函数域情形接了起来。

## 4. 把三张表连起来：同一条椭圆曲线的两个函数

最值得对照的仍是**同一条椭圆曲线的两个函数**。对 $E/\mathbb Q$ 固定一个好素数 $p$，表三的有限域 $\zeta$ 函数以 $P_p(T)=1-a_pT+pT^2$ 为分子，Hasse 定理已经确定其两个根的绝对值；回到表一，把**所有素数处**的 $P_p(p^{-s})^{-1}$ 乘起来才得到全局的 $L(E,s)$。

这条对照以前常被用来说明一个困惑：为什么“有限域上椭圆曲线的 RH 已证”与“数域上椭圆曲线的 BSD 仍开放”可以同时成立——前者是逐个素数处的局部二次多项式的根，后者是整个欧拉乘积在中心的解析行为。截至 2026-12-29，这个说法需要改写：

- **弱 BSD**（$\operatorname{ord}_{s=1}L(E,s)=\operatorname{rank}E(\mathbb Q)$）由 OpenAI 386 的 Lean 证明，并经 Sutherland 独立复核（12-20/24）。
- **强 BSD**（首项系数等于 BSD 公式）由 OpenAI 387 的预印本与 Lean 覆盖所有数域上的阿贝尔簇；独立复核进行中（12-29 约 80%）。
- **椭圆曲线 RH**（完备 $L$ 函数的零点都在 $\Re s=1$）已由 Sutherland 从 386 的证明中导出并复核；**对称幂的 RH** 仍在 386 的预印本中，未形式化。
- 对 $E/\mathbb Q$，模性定理给出全局 $L(E,s)$ 的整函数延拓；对一般数域上的阿贝尔簇，387 只把 $L$ 函数延拓到 $\Re s>1$ 与 $s=1$ 的邻域，**整体亚纯延拓与函数方程仍未证明**。

换句话说，表三的有限域 RH 是 20 世纪的经典定理，早已有独立于 Lean 的标准证明；表一的 BSD 与椭圆曲线 RH 则是 2026 年 12 月的新进展，二者的“已验证”含义不同。

## 5. 补记：ζ 的特殊值与一般 L 函数的边界

### 5.1 奇数 ζ 值的代数独立（family 382）

12 月 11 日的 family 382 还给出一个与 RH 无关、但直接关于 $\zeta$ 值的进展：$\pi,\zeta(3),\zeta(5),\ldots$ 在 $\overline{\mathbb Q}$ 上代数独立；由 2 和 3 组成的词的 MZV 在 $\mathbb Q$ 与 $\overline{\mathbb Q}$ 上都构成 Hoffman 基，维数满足 Zagier 公式。Sutherland 在 12 月 12–14 日独立检查了 family 382 的 8 条 challenge（24 条定理），全部通过。同一族还给出 $\zeta(2n+3)$ 的无理性、$\zeta(3)$ 的超越性，以及 $\pi$ 的多项式逼近界。这些结果不在“RH 型命题”的三张表里，但属于同一批 2026 年 12 月的预印本，值得单独记一笔。

另外，387 的强 BSD 论文还声称：按 $\mathbb Q$-同源类与整数 $m\ge2$ 编号的值 $L(E,m)$，在纯周期域上代数独立。这个结论不在 Lean 范围，也未见独立复核，列在这里仅作记录。

### 5.2 Selberg 类中的反例：不能把 RH 外推到所有 L 函数

反过来，12 月 20–22 日由 Rubinstein 指导、Claude/Codex/Gemini 完成的工作给出：**存在次数 4 的 Selberg 类函数，在 $1/2<\Re s<1$ 内有零点**。论文的论证分两种情形：若 $\zeta$ 的 RH 不成立，$\zeta^4$ 本身就是这样的函数；若 $\zeta$ 的 RH 成立，则构造一族实系数、整函数、非自守的例子，其零点实部趋于 $11/20$。这否证了“Selberg 类的所有成员都满足 RH”的期望，也否证了 Murty 表述下带 $n_F\ge1$ 的 Selberg 猜想 A；论文还证明该函数不是自守的（这一步未形式化）。

Lean 验证覆盖论文 Theorem 1.2 与 Theorem 1.5 的**存在性命题**（12-21/23，六个内核与 Comparator 均通过）；它把三条经典估计作为假设（Selberg 均方、Brun–Titchmarsh、Shiu），$\zeta$ 的 RH 则由已有的 Lean 证明提供。形式化只断言存在一个在 $(21/40,23/40)$ 内有实零点的例子，不包含非实零点、零点的精确位置、唯一性或非自守性。

所以，表一中把函数族分得那么细是有必要的：**RH 型命题是对具体 $L$ 函数族说的，不能被外推成“所有 $L$ 函数都满足 GRH”**。Selberg 类的反例正好说明了这条边界。

## 附：三张整理图

以下三张图是同样内容的摘要版，便于对照；公式与状态细节以上文表格为准。

![表一：从黎曼 ζ 函数到数域与 L 函数](/figure/posts/zeta-and-l-functions/tab1.webp)

![表二：戴德金 ζ 函数覆盖了哪些数域](/figure/posts/zeta-and-l-functions/tab2.webp)

![表三：有限域上的 ζ 函数](/figure/posts/zeta-and-l-functions/tab3.webp)

## 参考来源

- **2026 年 11 月的原始 GRH 证明与复核**
    - [Alpöge/Claude proof of the Generalized Riemann Hypothesis](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/)（Rubinstein 整理页）
    - [GRH Lean 证明的独立验证记录](https://mrubinst.github.io/grh-lean-verification/)；[精简版验证记录](https://mrubinst.github.io/grh-lean-compact-check/)
    - Andrew Sutherland 的复核文件：[原始证明](https://math.mit.edu/~drew/grh/)、[精简版](https://math.mit.edu/~drew/shortgrh/)
    - Alpöge 的公布说明：[remark.pdf](https://alpo.ge/remark.pdf)
- **Alpöge–Anonymous–Claude 的 41 条定理（含 ERH、Artin 全纯性、Dedekind 猜想）**
    - [41 条定理的说明与证明纲要](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/)（Sernau 版；Rubinstein 页）
    - [Sernau 版 ERH/Artin/Dedekind/abc 的独立复核](https://mrubinst.github.io/sernau-erh-lean-check/)
    - [lsernau/abc-lean](https://github.com/lsernau/abc-lean)
- **OpenAI math 仓库（2026 年 9–12 月）**
    - [openai/math](https://github.com/openai/math)；[history.md](https://github.com/openai/math/blob/main/history.md)
    - family 384：[论文](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf)、[Lean scope](https://github.com/openai/math/blob/main/lean/docs/384.md)、[独立复核](https://mrubinst.github.io/openai-erh-lean-check/)
    - family 003：[7/8 论文](https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf)、[11/12 替代证明](https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/paper2.pdf)、[Landau–Siegel](https://github.com/openai/math/blob/main/preprints/Uniform-exclusion-of-Landau-Siegel-zeros-October-1-2026/paper.pdf)、[Reilly 的 corpus replay 与命题核对](https://doi.org/10.5281/zenodo.23505836)、[Rubinstein 的证明导读](https://www.math.uwaterloo.ca/~mrubinst/quasi_rh_notes/)
    - family 386：[Lean scope](https://github.com/openai/math/blob/main/lean/docs/386.md)、[Sutherland 的独立检查](https://math.mit.edu/~drew/openai-bsd/)、[弱 BSD 论文](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/paper.pdf)、[对称幂 RH 论文](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf)
    - family 387：[Lean scope](https://github.com/openai/math/blob/main/lean/docs/387.md)、[Rubinstein 的独立检查（实时）](https://mrubinst.github.io/openai-bsd-lean-check/)、[UWaterloo 摘要](https://www.math.uwaterloo.ca/~mrubinst/openai_bsd/)、[强 BSD 论文](https://github.com/openai/math/blob/main/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/paper.pdf)、[Artin 全纯性论文](https://github.com/openai/math/blob/main/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/paper.pdf)
    - family 382：[Lean scope](https://github.com/openai/math/blob/main/lean/docs/382.md)、[Sutherland 的独立检查](https://math.mit.edu/~drew/leopoldt/)、[奇数 ζ 值论文](https://github.com/openai/math/blob/main/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/paper.pdf)
    - family 032：[Lean scope](https://github.com/openai/math/blob/main/lean/docs/032.md)、[论文](https://github.com/openai/math/blob/main/preprints/The-rational-Hodge-conjecture-for-CM-abelian-varieties-October-6-2026/paper.pdf)
    - family 030：[论文](https://github.com/openai/math/blob/main/preprints/Modularity-of-elliptic-curves-over-imaginary-quadratic-fields-October-4-2026/paper.pdf)
- **外部相关结果**
    - Milne, [On the Hodge, Tate, and standard conjectures for abelian varieties](https://arxiv.org/abs/2612.32557)（2026-12-19）
    - [A function of degree 4 in the Selberg class with zeros off the critical line](https://www.math.uwaterloo.ca/~mrubinst/selberg_d4/)（[论文](https://www.math.uwaterloo.ca/~mrubinst/selberg_d4/selberg-d4.pdf)与 [Lean 验证](https://mrubinst.github.io/selberg-d4-lean-check/)）
- **更早的部分结果（现已被超过）**
    - Axiom Math 的报告：arXiv:2611.01389（[PDF](https://hexagonmath.org/pdf/2611.01389v1)）
    - Cureton–Thorner 的无零区结果：arXiv:2610.00200
- **背景资料**
    - Silverman, *The Arithmetic of Elliptic Curves*，第 V 章（有限域上椭圆曲线的 $\zeta$ 函数）
    - Deligne, *La conjecture de Weil I*（1974），高维情形的 RH 部分
    - [The Dedekind zeta function and the analytic class number formula](https://openmaths.org/courses/NT-ANT/the-dedekind-zeta-function-and-the-analytic-class-number-formula.html)
    - [Algebraic Number Theory 讲义（J. Schütz）](https://janschuetz.perso.math.cnrs.fr/lehre/ANT.pdf)
    - [题解：Riemann zeta（Katz 课程阅读）](https://www.cs.umd.edu/~jkatz/reading_refs/zeta.pdf)
    - [Elliptic curves 讲义（M. Stoll）](https://mathe2.uni-bayreuth.de/stoll/teaching/ElliptischeKurven-SS2023/Notes-EllipticCurves-pub-screen.pdf)
