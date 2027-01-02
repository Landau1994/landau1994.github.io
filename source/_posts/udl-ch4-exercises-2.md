---
title: UDL 第 4 章习题笔记（二）：恒等映射、折线折叠与深度效率（4.7–4.11）
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: 'https://github.com/Landau1994'
authorAbout: 'https://github.com/Landau1994'
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - implementation
tags:
  - note
  - deep-learning
  - AI
date: 2027-01-02 20:10:00
keywords:
  - Understanding Deep Learning
  - ReLU network
  - linear regions
  - parameter counting
  - depth versus width
description: Understanding Deep Learning 第 4 章习题 4.7–4.11 的推导笔记：用 ReLU 表示恒等映射、四段满幅折叠函数及其 4^n 次复合、两单元与四单元的振荡能力、等宽深层网络的参数公式，以及同参数量浅网与深网的区域数和运行速度比较。
photos:
---

## 第 4 章收尾

上一篇做了 4.1–4.6（复合、结构超参数、尺度重分配、矩阵方程）。这一篇 4.7–4.11 收掉第 4 章，两条线：

- **折线折叠**（4.7–4.9）：用 ReLU 造出恒等映射、四段在 0 与 1 之间往返的折线，以及它反复复合后的段数；再问两单元能否三段振荡、四单元能否五段振荡。
- **参数量与代价**（4.10–4.11）：等宽深层网络的参数公式，以及“同参数量的浅网与深网”在区域数和运行速度上的对比。

教材：Prince, *Understanding Deep Learning*, MIT Press, 2023（[在线版](https://udlbook.github.io/udlbook/)）。

## 4.7 用 ReLU 造出恒等映射

> **原题 4.7.** Choose values for the parameters $\phi=\{\phi_0,\phi_1,\phi_2,\phi_3,\theta_{10},\theta_{11},\theta_{20},\theta_{21},\theta_{30},\theta_{31}\}$ for the shallow neural network in equation 3.1 (with ReLU activation functions) that will define an identity function over a finite range $x\in[a,b]$.

取

$$
(\phi_0,\phi_1,\phi_2,\phi_3,\theta_{10},\theta_{11},\theta_{20},\theta_{21},\theta_{30},\theta_{31})
=(0,\,1,\,-1,\,0,\,0,\,1,\,0,\,-1,\,0,\,0).
$$

于是 $h_1=\operatorname{ReLU}(x)$、$h_2=\operatorname{ReLU}(-x)$、$h_3=0$，输出

$$
f(x)=h_1-h_2=\operatorname{ReLU}(x)-\operatorname{ReLU}(-x).
$$

$x\ge0$ 时为 $x$，$x<0$ 时为 $0-(-x)=x$。所以这组参数在**整个实线**上就是恒等映射，当然在任意有限区间 $[a,b]$ 上成立，包括全负区间和跨零区间。

## 4.8 四段折叠与自身的反复复合

> **原题 4.8\*.** Figure 4.9 shows the activations in the three hidden units of a shallow network … Find values of $\phi_0,\phi_1,\phi_2,\phi_3$ that … create a function with four linear regions that oscillate between output values of zero and one. … How many linear regions will we create if we compose this network with itself? How many will we create if we compose it with itself $K$ times?

![图 4.9 三个隐藏单元的激活：斜率 $1,1,-1$，折点在 $1/6,2/6,4/6$（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch4-exercises-2/fig-4.9.webp)

由折点与斜率，三个隐藏单元是

$$
h_1=\operatorname{ReLU}(x-1/6),\quad
h_2=\operatorname{ReLU}(x-1/3),\quad
h_3=\operatorname{ReLU}(2/3-x).
$$

要让折线依次通过 $(0,0),(1/6,1),(1/3,0),(2/3,1),(1,0)$，四段斜率应为 $6,-6,3,-3$。第一段只有 $h_3$ 激活，斜率为 $-\phi_3=6$，故 $\phi_3=-6$；由 $g(0)=\phi_0+\frac23\phi_3=0$ 得 $\phi_0=4$；第二段斜率 $\phi_1-\phi_3=-6$ 给 $\phi_1=-12$，第三段 $\phi_1+\phi_2-\phi_3=3$ 给 $\phi_2=9$。所以

$$
(\phi_0,\phi_1,\phi_2,\phi_3)=(4,\,-12,\,9,\,-6),
$$

$$
g(x)=
\begin{cases}
6x, & 0\le x\le 1/6,\\
2-6x, & 1/6\le x\le 1/3,\\
3x-1, & 1/3\le x\le 2/3,\\
3-3x, & 2/3\le x\le 1.
\end{cases}
$$

四个分支都以非零斜率把本段一一映到整个 $[0,1]$。所以复合 $g\circ g$ 时，每一段旧分支都会完整扫过第二份网络的三个内部折点 $1/6,1/3,2/3$，被切成 4 段——总共 **16 段**。而且每段仍完整跨过 $[0,1]$、相邻段斜率反号，不会合并。

![四段折叠函数 $g$ 与自复合 $g\circ g$ 的结果（本页重画）](/figure/posts/udl-ch4-exercises-2/fig-4.8-compose.webp)

反复复合：记 $g^{\circ1}=g$、$g^{\circ(n+1)}=g\circ g^{\circ n}$，上面的归纳给出 $N_n=4^n$。原题“compose it with itself $K$ times”按答案册约定是在原来的 $g$ 后**再复合 $K$ 次**，共 $K+1$ 份网络，答案 $4^{K+1}$；若用 $g^{\circ K}$ 的记法则是 $4^K$——两种写法只差次数定义，一次自复合恒为 16 段。

## 4.9 两单元与四单元的满幅往返

> **原题 4.9\*.** Following problem 4.8, is it possible to create a function with three linear regions that oscillates back and forth between output values of zero and one using a shallow network with two hidden units? Is it possible to create a function with five linear regions that oscillates in the same way using a shallow network with four hidden units?

**两单元：不能。** 先假设三段斜率依次为 $p,-q,r>0$（先上升；若先下降，用 $1-f$ 反射即可，不改变单元数）。两个折点的斜率跳量是 $d_1=-q-p$、$d_2=r+q$。每个 ReLU 若向右激活，在第一个折点左侧的斜率贡献是 0；若向左激活，该贡献等于跳量的相反数。输出只有常数偏置、没有输入到输出的直连线性项，因此最左段斜率只能是

$$
0,\quad -d_1=p+q,\quad -d_2=-(q+r),\quad -d_1-d_2=p-r,
$$

没有一个是 $p$（因为 $p,q,r>0$、$q+r>0$）——矛盾。所以两单元做不到三段满幅往返，“最多三个区域”的计数上界并不保证这种形状可实现。

**四单元：可以。** 取

$$
h_1=\operatorname{ReLU}(x-1/9),\quad
h_2=\operatorname{ReLU}(x-1/3),\quad
h_3=\operatorname{ReLU}(5/9-x),\quad
h_4=\operatorname{ReLU}(x-7/9),
$$

$$
F(x)=5-\frac{27}{2}h_1+9h_2-9h_3+9h_4 .
$$

四个内部折点为 $1/9,1/3,5/9,7/9$，从左到右五段斜率为 $9,-\frac92,\frac92,-\frac92,\frac92$，依次通过 $(0,0),(1/9,1),(1/3,0),(5/9,1),(7/9,0),(1,1)$。每段完整跨过 $[0,1]$，斜率反号，五段不能合并。

![四单元五段满幅往返的显式构造（本页重画）](/figure/posts/udl-ch4-exercises-2/fig-4.9-five-regions.webp)

## 4.10 等宽深层网络的参数公式

> **原题 4.10.** Consider a deep neural network with a single input, a single output, and $K$ hidden layers, each of which contains $D$ hidden units. Show that this network will have a total of $3D+1+(K-1)D(D+1)$ parameters.

| 部分 | 权重数 | 偏置数 | 合计 |
| :--- | :--- | :--- | :--- |
| 输入到第一隐藏层 | $D$ | $D$ | $2D$ |
| 相邻隐藏层之间（$K-1$ 组） | $D^2$ | $D$ | $D(D+1)$ |
| 最后隐藏层到输出 | $D$ | $1$ | $D+1$ |

所以

$$
P=2D+(K-1)(D^2+D)+(D+1)=3D+1+(K-1)D(D+1).
$$

$K=1$ 时回到浅层情形 $P=3D+1$。矩阵形状也一致：$\Omega_0\in\mathbb R^{D\times1}$，中间 $\Omega_k\in\mathbb R^{D\times D}$，$\Omega_K\in\mathbb R^{1\times D}$；隐藏偏置 $KD$ 个，输出偏置 1 个。

## 4.11 同参数量：区域数与运行速度

> **原题 4.11\*.** Consider two neural networks that map a scalar input $x$ to a scalar output $y$. The first network is shallow and has $D=95$ hidden units. The second is deep and has $K=10$ layers, each containing $D=5$ hidden units. How many parameters does each network have? How many linear regions can each network make (see equation 4.17)? Which would run faster?

**参数量**（用 4.10 的公式）：

$$
P_{\text{shallow}}=3\times95+1=286,\qquad
P_{\text{deep}}=3\times5+1+9\times5\times6=286 .
$$

两者相同。

**浅层区域数**：每个单元至多贡献一个折点，95 个单元至多 96 段；取 $f(x)=\sum_{j=1}^{95}\operatorname{ReLU}(x-j)$，每过一个整数折点斜率加 1，全部保留，故最大为 **96**。

**深层区域数上界**：在上一层划出的任一仿射区间内，五个新预激活各自至多有一个零点，把该区间至多切成 6 段；十个隐藏层至多给出 $6^{10}$ 段。这个上界可以通过构造达到（笔记里给了显式的六分支折线 $G$，每段都完整映到 $[0,1]$，五单元逐层复合）：

$$
6^{10}=60\,466\,176 .
$$

对照原书式 (4.17)：$N_r=\left(\frac{D}{D_i}+1\right)^{D_i(K-1)}\sum_{j=0}^{D_i}\binom Dj$，在 $D_i=1$ 时就是 $(D+1)^K$，代入即得 96 与 $6^{10}$。

**谁更快**：普通稠密前向计算下（每个连接一次乘加，不计激活），浅网有 $95+95=190$ 次乘加、95 次 ReLU、两个串行仿射阶段；深网有 $5+9\times25+5=235$ 次乘加、50 次 ReLU、十一个串行仿射阶段。在能并行计算同层单元的硬件上，浅网的串行依赖更短，**按原书的比较意图通常预期浅网延迟更低**。但具体速度还取决于硬件、批量、矩阵实现与调度开销——参数量相同并不保证运行时间相同，区域数多也不等于一定更慢或更快。

## 小结

这五题把第 4 章的主旨落到一个具体对比上：

1. **深度买的是“折线折叠”**：同样的参数量，浅网最多 96 段，10 层网络可以有 $6^{10}$ 段——深度通过反复复合把区域数变成指数增长。
2. **但表达能力不等于计算代价**：深网的串行深度更大，乘加数也略多（235 vs 190）；在并行硬件上，浅网通常延迟更低。
3. **构造要显式**：4.7–4.9 以及 4.11 的六分支折线都说明，上界之外还得给出一组参数或折线，才能说“可以达到”。

第 5 章（损失函数）见。

## 参考

- Prince SJD. *Understanding Deep Learning*. MIT Press, 2023. 免费在线版：[udlbook.github.io/udlbook](https://udlbook.github.io/udlbook/)
- 第 4 章习题（印刷 p. 55 / PDF p. 69）；图 4.9（印刷 p. 55 / PDF p. 69）；式 (4.17)（印刷 pp. 52–53 / PDF pp. 66–67）
- 教材原图注明出处；标"本页重画"的图为本页自绘

*最后更新于 2027-01-02。*
