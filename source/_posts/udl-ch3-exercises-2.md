---
title: UDL 第 3 章习题笔记（二）：参数非唯一性、线性区域与参数计数（3.7–3.12）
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
date: 2026-12-12 20:10:00
keywords:
  - Understanding Deep Learning
  - ReLU
  - Heaviside
  - linear regions
  - parameter counting
description: Understanding Deep Learning 第 3 章习题 3.7–3.12 的推导笔记：最小二乘下参数不唯一、三种激活函数换掉 ReLU 后的计算图、线性区域的斜率关系与退化条件，以及两个网络的参数计数。
photos:
---

## 承接上一篇

上一篇做了 3.1–3.6，讲浅层网络"能表示什么"和"参数怎么缩放"。这一篇 3.7–3.12 继续往下，分三组：

- **3.7**：参数与函数的对应关系——最小二乘损失下参数不唯一；
- **3.8–3.10**：线性区域——换激活函数、四段斜率的关系、少于四段的条件；
- **3.11–3.12**：参数计数。

教材仍是 Prince, *Understanding Deep Learning*, MIT Press, 2023（[在线版](https://udlbook.github.io/udlbook/)）。

## 3.7 最小二乘下没有唯一最优参数

> **原题 3.7.** Consider fitting the model in equation 3.1 using a least squares loss function. Does this loss function have a unique minimum? i.e., is there a single "best" set of parameters?

记

$$
f_\vartheta(x)=\phi_0+\sum_{j=1}^{3}\phi_j\operatorname{ReLU}(\theta_{j0}+\theta_{j1}x),\qquad
L(\vartheta)=\sum_{i=1}^{I}\bigl(f_\vartheta(x_i)-y_i\bigr)^2 .
$$

任取一个隐藏单元 $j$，都能构造另一组参数、保持整个函数不变：

- 若 $(\theta_{j0},\theta_{j1})\ne(0,0)$，令 $(\widetilde\theta_{j0},\widetilde\theta_{j1})=2(\theta_{j0},\theta_{j1})$、$\widetilde\phi_j=\phi_j/2$，其余参数不动。由 ReLU 的正齐次性，该项贡献不变，但参数已经不同；
- 若 $(\theta_{j0},\theta_{j1})=(0,0)$，该单元恒为零，把 $\phi_j$ 改成 $\phi_j+1$，输出也不变；
- 此外，交换两个隐藏单元的全部输入参数与输出权重，求和结果同样不变。

所以只要有一组参数达到最小损失，上述变换就能给出另一组同样最优、但数值不同的参数。**损失函数没有唯一极小点**——准确地说，是没有唯一的极小解集合；这并不保证预测函数本身不唯一，也没有保证某个训练算法会收敛到全局极小。

## 3.8 把 ReLU 换成 Heaviside、tanh 或矩形函数

> **原题 3.8.** Consider replacing the ReLU activation function with (i) the Heaviside step function, (ii) the hyperbolic tangent function $\tanh[z]$, and (iii) the rectangular function $\operatorname{rect}[z]$ … Redraw a version of figure 3.3 for each of these functions. The original parameters were: $\phi=\{-0.23,-1.3,1.3,0.66,-0.2,0.4,-0.9,0.9,1.1,-0.7\}$.

其中

$$
\operatorname{heaviside}(z)=\begin{cases}0,&z<0,\\1,&z\ge0,\end{cases}
\qquad
\operatorname{rect}(z)=\begin{cases}0,&z<0,\\1,&0\le z\le1,\\0,&z>1.\end{cases}
$$

基线（ReLU）的图 3.3 如下：

![图 3.3 ReLU 版本的逐级计算（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch3-exercises/fig-3.3.webp)

三个预激活与统一输出为

$$
z_1(x)=-0.2+0.4x,\quad z_2(x)=-0.9+0.9x,\quad z_3(x)=1.1-0.7x,
$$
$$
y_a(x)=-0.23-1.3\,a(z_1)+1.3\,a(z_2)+0.66\,a(z_3).
$$

**(i) Heaviside。** 三个单元是示性函数：

$$
h_1=\mathbf 1_{[1/2,\infty)},\quad h_2=\mathbf 1_{[1,\infty)},\quad h_3=\mathbf 1_{(-\infty,11/7]},
$$

$$
y_H(x)=\begin{cases}
0.43,&x<1/2,\\
-0.87,&1/2\le x<1,\\
0.43,&1\le x\le 11/7,\\
-0.23,&x>11/7.
\end{cases}
$$

![Heaviside 版本的计算图（按题给参数重画）](/figure/posts/udl-ch3-exercises-2/fig-3.8-heaviside.webp)

一般参数下，输出是至多三个阈值处的加权阶跃叠加，即**分段常数**函数；跳变可以重合或抵消。负的输入斜率会把阶跃方向反过来，也决定端点上取左值还是右值。

**(ii) 双曲正切。**

$$
y_{\tanh}(x)=-0.23-1.3\tanh(-0.2+0.4x)+1.3\tanh(-0.9+0.9x)+0.66\tanh(1.1-0.7x).
$$

![tanh 版本的计算图（按题给参数重画）](/figure/posts/udl-ch3-exercises-2/fig-3.8-tanh.webp)

这是三个平移、缩放的平滑 S 形函数加常数。对任何有限参数，它在实线上光滑、有界，但一般**不是分段线性**的；各单元权重与方向不同，输出不必单调。

**(iii) 矩形函数。** 解 $0\le z_j\le1$ 得

$$
h_1=\mathbf 1_{[1/2,3]},\qquad h_2=\mathbf 1_{[1,19/9]},\qquad h_3=\mathbf 1_{[1/7,11/7]},
$$

$$
y_{\mathrm{rect}}(x)=-0.23-1.3\,\mathbf 1_{[1/2,3]}+1.3\,\mathbf 1_{[1,19/9]}+0.66\,\mathbf 1_{[1/7,11/7]}.
$$

![矩形函数版本的计算图（按题给参数重画）](/figure/posts/udl-ch3-exercises-2/fig-3.8-rect.webp)

这是至多三个加权矩形脉冲与常数之和，仍是**分段常数**；每个非零斜率的单元贡献一个有限闭区间，最多六个端点。端点重合时仍要按闭区间逐项求和。

总结成一句话：Heaviside 与 rect 把网络变成分段常数函数，tanh 把它变成光滑的有界函数；三者的"表达能力"都由单元个数决定，但形状差别很大。

## 3.9 第三段的斜率等于第一段加第四段

> **原题 3.9\*.** Show that the third linear region in figure 3.3 has a slope that is the sum of the slopes of the first and fourth linear regions.

沿用图 3.3 的激活顺序（$\theta_{11},\theta_{21}>0$、$\theta_{31}<0$，三个零点 $t_1<t_2<t_3$），各段斜率为：

| 区域 | 激活单元 | 斜率 |
| :--- | :--- | :--- |
| 第 1 段 $x<t_1$ | $h_3$ | $s_1=\phi_3\theta_{31}$ |
| 第 2 段 $t_1<x<t_2$ | $h_1,h_3$ | $s_2=\phi_1\theta_{11}+\phi_3\theta_{31}$ |
| 第 3 段 $t_2<x<t_3$ | $h_1,h_2,h_3$ | $s_3=\phi_1\theta_{11}+\phi_2\theta_{21}+\phi_3\theta_{31}$ |
| 第 4 段 $x>t_3$ | $h_1,h_2$ | $s_4=\phi_1\theta_{11}+\phi_2\theta_{21}$ |

直接相加即得 $s_3=s_1+s_4$。注意这只是图 3.3 特定激活顺序下的关系——它不是任意三个 ReLU 单元都满足的恒等式。

## 3.10 什么时候会少于四个线性区域

> **原题 3.10.** Consider a neural network with one input, one output, and three hidden units. The construction in figure 3.3 shows how this creates four linear regions. Under what circumstances could this network produce a function with fewer than four linear regions?

把输出写成 $f(x)=\phi_0+\sum_{j=1}^{3}\phi_j\operatorname{ReLU}(b_j+a_jx)$。$a_j=0$ 时该项为常数，不产生折点；$a_j\ne0$ 时唯一候选折点是 $t_j=-b_j/a_j$，穿过它时斜率跳变量为 $\phi_j\lvert a_j\rvert$（正负号只影响方向）。把同零点的单元合并，定义

$$
J(t)=\sum_{j:\,a_j\ne0,\ t_j=t}\phi_j\lvert a_j\rvert .
$$

由于各项连续，$J(t)=0$ 时左右两段斜率相同、函数值也接上，不能算两段；于是

$$
\text{区域数}=1+\#\{\,t:J(t)\ne0\,\}.
$$

要达到四段，需要三个单元都有非零输入斜率、非零输出权重，且三个候选零点互不相同。少于四段的情形有三类：

1. **没有有效折点**：某个 $a_j=0$（单元是常数）或 $\phi_j=0$（该单元不影响输出）；
2. **折点重合**：多个 $t_j$ 相同，只算一个折点；若对应 $J(t)=0$ 还会完全抵消（例如 $\operatorname{ReLU}(x)-\operatorname{ReLU}(x)=0$）；
3. **有限视窗**：折点都在观察区间（如 $[0,2]$）之外，视窗内只有一段——全实线上的区域数并没有减少，这是另一个计数口径。

## 3.11 图 3.6 的参数数：18

> **原题 3.11\*.** How many parameters does the model in figure 3.6 have?

![图 3.6 一输入、四隐藏单元、双输出的网络（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch3-exercises-2/fig-3.6.webp)

$$
h_j=\operatorname{ReLU}(\theta_{j0}+\theta_{j1}x)\ (j=1,\dots,4),\qquad
y_k=\phi_{k0}+\sum_{j=1}^{4}\phi_{kj}h_j\ (k=1,2).
$$

- 隐藏层：每个单元 1 个权重 + 1 个偏置，$4\times2=8$；
- 输出层：每个输出 4 个权重 + 1 个偏置，$2\times5=10$；
- 合计 **18**（权重 12、偏置 6）。两路输出共享同一组隐藏参数，不能重复计数。

## 3.12 图 3.7 的参数数：13

> **原题 3.12.** How many parameters does the model in figure 3.7 have?

![图 3.7 双输入、三隐藏单元、单输出的网络（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch3-exercises-2/fig-3.7.webp)

$$
h_j=\operatorname{ReLU}(\theta_{j0}+\theta_{j1}x_1+\theta_{j2}x_2),\qquad
y=\phi_0+\phi_1h_1+\phi_2h_2+\phi_3h_3.
$$

- 隐藏层：每个单元 2 个权重 + 1 个偏置，$3\times3=9$；
- 输出层：3 个权重 + 1 个偏置，$3+1=4$；
- 合计 **13**（权重 9、偏置 4）。ReLU 本身没有可训练参数，输入 $x_1,x_2$ 也不计入。

## 小结

这六题串起来是三件事：

1. **函数与参数不是一一对应的**。缩放对称、置换对称，加上"零输入单元"的自由度，使最小二乘损失没有唯一极小解——这也是后面讨论正则化与优化景观的伏笔。
2. **"线性区域"要按输出函数数，不能按激活标签数**。区域数 $=1+\#\{t:J(t)\ne0\}$；零斜率、零输出权重、折点重合都会减少段数。
3. **参数计数有固定公式**：权重 $=n_{\text{in}}n_{\text{hid}}+n_{\text{hid}}n_{\text{out}}$，偏置 $=n_{\text{hid}}+n_{\text{out}}$，激活函数本身不占参数。

下一篇做 3.13–3.18，收尾第 3 章：两个输入的几何解释、区域数上界与深层网络的参数结构。

## 参考

- Prince SJD. *Understanding Deep Learning*. MIT Press, 2023. 免费在线版：[udlbook.github.io/udlbook](https://udlbook.github.io/udlbook/)
- 第 3 章习题（印刷 pp. 39–40 / PDF pp. 53–54）；式 (3.15)（印刷 p. 40 / PDF p. 54）；图 3.3、3.6、3.7（印刷 pp. 28–31 / PDF pp. 42–45）
- 文中教材原图注明出处；标"按题给参数重画"的图为本页依公式绘制

*最后更新于 2026-12-12。*
