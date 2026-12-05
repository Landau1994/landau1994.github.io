---
title: UDL 第 3 章习题笔记：浅层网络的表达与参数化（3.1–3.6）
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
date: 2026-12-05 20:10:00
keywords:
  - Understanding Deep Learning
  - ReLU
  - shallow neural network
  - piecewise affine
  - parameter symmetry
description: Understanding Deep Learning 第 3 章六道习题（3.1–3.6）的推导笔记：线性激活的退化、激活模式与折点、分段斜率、改一个隐藏单元，以及 ReLU 的非负齐次性与缩放对称性。
photos:
---

## 为什么从第 3 章开始

写作计划里写的是"从第 2 章起"，但 UDL 第 2 章（回归与求导）只有 2.1–2.3 三道题，偏基础语言；习题库里从**第 3 章（浅层神经网络）**开始单列，共 18 题。所以这第一篇落在第 3 章，选 3.1–3.6 六题，正好覆盖"表达"与"参数化"两条线。

教材：Simon J. D. Prince, *Understanding Deep Learning*, MIT Press, 2023（免费在线版：[udlbook.github.io](https://udlbook.github.io/udlbook/)）。题号、印刷页与 PDF 页按习题库的核对记录给出。

## 3.1 线性激活下还剩什么

> **原题 3.1.** What kind of mapping from input to output would be created if the activation function in equation 3.1 was linear so that $a[z]=\psi_0+\psi_1z$? What kind of mapping would be created if the activation function was removed, so $a[z]=z$?

式 (3.1) 是 $y=\phi_0+\sum_{j=1}^{3}\phi_j a[\theta_{j0}+\theta_{j1}x]$。代入仿射激活：

$$
\begin{aligned}
y
&=\phi_0+\sum_{j=1}^{3}\phi_j\bigl[\psi_0+\psi_1(\theta_{j0}+\theta_{j1}x)\bigr]\\
&=\underbrace{\Bigl(\phi_0+\psi_0\sum_j\phi_j+\psi_1\sum_j\phi_j\theta_{j0}\Bigr)}_{A}
+\underbrace{\Bigl(\psi_1\sum_j\phi_j\theta_{j1}\Bigr)}_{B}x .
\end{aligned}
$$

所以输出永远是**单一的仿射函数** $A+Bx$，可能退化成常数，没有折点。移除激活只是 $\psi_0=0,\psi_1=1$ 的特例，结论一样：隐藏单元再多也只是"几条直线相加"，仍是直线。

## 3.2 四个区间的激活模式

> **原题 3.2.** For each of the four linear regions in figure 3.3j, indicate which hidden units are inactive and which are active (i.e., which do and do not clip their inputs).

![图 3.3 一个浅层网络（1 个输入、3 个隐藏单元、1 个输出）的逐级计算：a–c 是激活前值，d–f 经 ReLU 裁剪，g–i 按输出权重加权，j 求和并加偏置。阴影区中 $h_2$ 未激活，$h_1$ 与 $h_3$ 激活（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch3-exercises/fig-3.3.webp)

记 $z_j(x)=\theta_{j0}+\theta_{j1}x$，$h_j=\operatorname{ReLU}(z_j)$。图 3.3 的设定是 $\theta_{11},\theta_{21}>0$、$\theta_{31}<0$，三个零点从左到右为

$$
t_1=-\frac{\theta_{10}}{\theta_{11}}<t_2=-\frac{\theta_{20}}{\theta_{21}}<t_3=-\frac{\theta_{30}}{\theta_{31}} .
$$

| 区间 | $h_1$ | $h_2$ | $h_3$ |
| :--- | :--- | :--- | :--- |
| $x<t_1$ | 不激活 | 不激活 | 激活 |
| $t_1<x<t_2$ | 激活 | 不激活 | 激活 |
| $t_2<x<t_3$ | 激活 | 激活 | 激活 |
| $x>t_3$ | 激活 | 激活 | 不激活 |

例如第二区间满足 $z_1>0,z_2<0,z_3>0$，输出只接收 $h_1,h_3$ 的贡献。各边界点上对应单元 $h_j=0$，所以折点两侧函数值连续，但导数不唯一。

## 3.3 折点位置与四段斜率

> **原题 3.3\*.** Derive expressions for the positions of the "joints" in function in figure 3.3j in terms of the ten parameters $\phi$ and the input $x$. Derive expressions for the slopes of the four linear regions.

折点来自激活前值穿过零：$\theta_{j0}+\theta_{j1}t_j=0$，即 $t_j=-\theta_{j0}/\theta_{j1}$（$j=1,2,3$）。代入输出可得折点纵坐标 $\bigl(t_j,f(t_j)\bigr)$；偏置 $\phi_0$ 只平移高度，不改变横坐标。

在不含折点的区间上，只有激活的单元对导数有贡献：

$$
f'(x)=\sum_{\{j:\ \theta_{j0}+\theta_{j1}x>0\}}\phi_j\theta_{j1}.
$$

代入图 3.3 的四种激活模式，四段斜率为：

| 区间 | 斜率 |
| :--- | :--- |
| $x<t_1$ | $\phi_3\theta_{31}$ |
| $t_1<x<t_2$ | $\phi_1\theta_{11}+\phi_3\theta_{31}$ |
| $t_2<x<t_3$ | $\phi_1\theta_{11}+\phi_2\theta_{21}+\phi_3\theta_{31}$ |
| $x>t_3$ | $\phi_1\theta_{11}+\phi_2\theta_{21}$ |

三处斜率跳变依次为 $\phi_1\theta_{11}$、$\phi_2\theta_{21}$、$-\phi_3\theta_{31}$。注意两个退化情形：若某个 $\theta_{j1}=0$，该单元是常数；若某个 $\phi_j=0$，对应候选点不产生折点；零点重合时跳变要合并，不能直接算作三个折点。

## 3.4 改掉第三个隐藏单元之后

> **原题 3.4.** Draw a version of figure 3.3 where the $y$-intercept and slope of the third hidden unit have changed as in figure 3.14c. Assume that the remaining parameters remain the same.

![图 3.14 原题 3.4 的设定：a、b 与图 3.3 相同，c 中第三个隐藏单元的截距与斜率被改过，零点位于 1 与 2 之间（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch3-exercises/fig-3.14.webp)

图 3.14c 只画了直线，没有印出精确系数，所以只能参数化：第三个激活前值变成递增直线，零点落在 $1$ 与 $2$ 之间，记

$$
z'_3(x)=\gamma(x-t),\qquad \gamma>0,\ 1<t<2 .
$$

其余参数取原题 3.8 给出的数值：

$$
z_1(x)=-0.2+0.4x,\quad z_2(x)=-0.9+0.9x,\quad
y(x)=-0.23-1.3h_1(x)+1.3h_2(x)+0.66h'_3(x).
$$

三个零点依次为 $1/2$、$1$、$t$。在 $0\le x\le 2$ 上，输出为

$$
y(x)=
\begin{cases}
-0.23, & 0\le x\le \tfrac12,\\[2pt]
0.03-0.52x, & \tfrac12<x\le 1,\\[2pt]
-1.14+0.65x, & 1<x\le t,\\[2pt]
-1.14+0.65x+0.66\gamma(x-t), & t<x\le 2.
\end{cases}
$$

四段斜率依次是 $0,\ -0.52,\ 0.65,\ 0.65+0.66\gamma$。与原图相比，左端变成常数段，第三个单元只在末段贡献正斜率。作图时可取 $\gamma=0.7,\ t=11/7$（即 $z'_3=-1.1+0.7x$）作为一组与原图方向、零点次序一致的数值实现——这组取值是为作图选的，不代表原图给定了精确系数。

![按 $z'_3=-1.1+0.7x$ 重画的十面板计算图：a–c 激活前值，d–f 激活值，g–i 加权值，j 求和后的输出（本页按参数化重画，折点由公式确定）](/figure/posts/udl-ch3-exercises/fig-dl004.webp)

## 3.5 ReLU 的非负齐次性

> **原题 3.5.** Prove that the following property holds for $\alpha\in\mathbb{R}^+$: $\operatorname{ReLU}[\alpha z]=\alpha\operatorname{ReLU}[z]$. This is known as the non-negative homogeneity property of the ReLU function.

设 $z\in\mathbb{R}$、$\alpha>0$。若 $z\ge0$，则 $\alpha z\ge0$，有 $\operatorname{ReLU}(\alpha z)=\alpha z=\alpha\operatorname{ReLU}(z)$；若 $z<0$，则 $\alpha z<0$，两边都是零。故等式成立。

边界 $\alpha=0$ 时两边也都是零，所以结论可放宽到 $\alpha\ge0$。负数缩放一般不成立：取 $\alpha=-1,z=1$，左边为 $0$，右边为 $-1$。

## 3.6 隐藏单元的缩放对称性

> **原题 3.6.** Following on from problem 3.5, what happens to the shallow network defined in equations 3.3 and 3.4 when we multiply the parameters $\theta_{10}$ and $\theta_{11}$ by a positive constant $\alpha$ and divide the slope $\phi_1$ by the same parameter $\alpha$? What happens if $\alpha$ is negative?

记 $z(x)=\theta_{10}+\theta_{11}x$，其余单元与偏置合为 $C(x)$，则原输出为 $f(x)=C(x)+\phi_1\operatorname{ReLU}(z(x))$，修改后为

$$
\widetilde f(x)=C(x)+\frac{\phi_1}{\alpha}\operatorname{ReLU}(\alpha z(x)).
$$

**$\alpha>0$**：由非负齐次性，$\frac{\phi_1}{\alpha}\operatorname{ReLU}(\alpha z)=\phi_1\operatorname{ReLU}(z)$，于是 $\widetilde f\equiv f$。第一单元的激活值乘了 $\alpha$，输出权重除以 $\alpha$ 恰好抵消——**同一函数的两种等价参数化**。

**$\alpha<0$**：写成 $\alpha=-\beta$（$\beta>0$），则 $\frac{\phi_1}{\alpha}\operatorname{ReLU}(\alpha z)=-\phi_1\operatorname{ReLU}(-z)$，而 $\operatorname{ReLU}(z)+\operatorname{ReLU}(-z)=\lvert z\rvert$，所以

$$
\widetilde f(x)-f(x)=-\phi_1\bigl[\operatorname{ReLU}(-z(x))+\operatorname{ReLU}(z(x))\bigr]=-\phi_1\lvert z(x)\rvert .
$$

也就是说，激活的一侧被翻转了：原来 $z>0$ 的一侧贡献 $\phi_1 z$，修改后为零；原来 $z<0$ 的一侧原来为零，修改后贡献 $\phi_1 z$。要让整条实线上输出不变，只能 $\phi_1=0$ 或 $z$ 恒为零。

## 小结

这六题其实在讲两件事：

1. **表达**：线性/仿射激活下，网络退化为单条直线；ReLU 把它们变成分段仿射函数，折点由 $\theta$ 的零点决定，每段斜率是"当前激活单元的输出权重 × 输入权重"之和。
2. **参数化**：ReLU 的非负齐次性意味着同一函数存在无穷多组等价参数（把一个单元的输入权重乘 $\alpha$、输出权重除以 $\alpha$）。这既是后面正则化与优化讨论的背景，也提醒我们"参数唯一"从来不是想当然的。

下一篇从 3.7 开始：参数计数、线性区域数量，以及几个网络的组合。

## 参考

- Prince SJD. *Understanding Deep Learning*. MIT Press, 2023. 免费在线版：[udlbook.github.io/udlbook](https://udlbook.github.io/udlbook/)
- 习题原文与定位：第 3 章习题（印刷 pp. 39–40 / PDF pp. 53–54）；网络公式见式 (3.3)–(3.4)（印刷 p. 27 / PDF p. 41）

*最后更新于 2026-12-05。*
