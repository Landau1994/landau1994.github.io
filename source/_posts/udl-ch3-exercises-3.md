---
title: UDL 第 3 章习题笔记（三）：高维输入的线性区域与参数计数（3.13–3.18）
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
date: 2026-12-19 20:10:00
keywords:
  - Understanding Deep Learning
  - linear regions
  - hyperplane arrangement
  - parameter counting
description: Understanding Deep Learning 第 3 章习题 3.13–3.18 的推导笔记：二维输入的七种激活模式、三维输入最多 8 个区域、Zaslavsky 公式给出 7 与 16、两个网络方程与作图，以及浅层全连接网络的参数公式。
photos:
---

## 收尾第 3 章

前两篇做了 3.1–3.12：表达、参数化、最小二乘与线性区域。这一篇 3.13–3.18 把第 3 章收掉，三件事：

- **高维输入的区域**：3.13 读二维的七种激活模式，3.15 证三维最多 8 个区域，3.18 用 Zaslavsky 公式算二维最大 7 与 16；
- **方程与作图**：3.14 写出三输入双输出的五条方程，3.16 写两输入四隐藏三输出的方程并画图；
- **参数计数**：3.17 给出一般浅层全连接网络的参数公式。

教材：Prince, *Understanding Deep Learning*, MIT Press, 2023（[在线版](https://udlbook.github.io/udlbook/)）。

## 3.13 二维输入下的七种激活模式

> **原题 3.13.** What is the activation pattern for each of the seven regions in figure 3.8j? In other words, which hidden units are active (pass the input) and which are inactive (clip the input) for each region?

![图 3.8 三隐藏单元的二维浅层网络：a–c 为三个激活前值平面，d–f 为 ReLU 裁剪后，g–i 为加权，j 为输出形成的七个线性区域（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch3-exercises-3/fig-3.8.webp)

记 $z_d=\theta_{d0}+\theta_{d1}x_1+\theta_{d2}x_2$、$h_d=\operatorname{ReLU}(z_d)$。三个单元的零预激活是三条直线，把平面分成七个区域；在每个开区域内 $s_d=1$ 表示 $z_d>0$。

| 图中的位置 | $(s_1,s_2,s_3)$ | 激活单元 | 非激活单元 |
| :--- | :--- | :--- | :--- |
| 上方、陡升线左侧 | $(1,0,0)$ | $h_1$ | $h_2,h_3$ |
| 右上方、缓升线上侧 | $(1,1,0)$ | $h_1,h_2$ | $h_3$ |
| 最右侧、缓升线下侧 | $(1,1,1)$ | $h_1,h_2,h_3$ | 无 |
| 下方、陡升线与下降线之间 | $(0,1,1)$ | $h_2,h_3$ | $h_1$ |
| 左下方 | $(0,0,1)$ | $h_3$ | $h_1,h_2$ |
| 最左侧、下降线与缓升线之间 | $(0,0,0)$ | 无 | $h_1,h_2,h_3$ |
| 中央三角形 | $(1,0,1)$ | $h_1,h_3$ | $h_2$ |

三种 $2^3=8$ 种形式上的符号组合里，$(0,1,0)$ 没有对应区域——三个半平面没有公共内部点。所以“三个单元”并不自动给出八个非空区域；边界上至少一个 $z_d=0$，不计作新的开区域。

## 3.14 三输入双输出网络的五条方程

> **原题 3.14.** Write out the equations that define the network in figure 3.11. There should be three equations to compute the three hidden units from the inputs and two equations to compute the outputs from the hidden units.

![图 3.11 三输入、三隐藏单元、双输出的网络（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch3-exercises-3/fig-3.11.webp)

隐藏层（每个单元接收三个输入，并各有一个偏置）：

$$
\begin{aligned}
h_1&=a[\theta_{10}+\theta_{11}x_1+\theta_{12}x_2+\theta_{13}x_3],\\
h_2&=a[\theta_{20}+\theta_{21}x_1+\theta_{22}x_2+\theta_{23}x_3],\\
h_3&=a[\theta_{30}+\theta_{31}x_1+\theta_{32}x_2+\theta_{33}x_3].
\end{aligned}
$$

输出层（两个仿射组合）：

$$
\begin{aligned}
y_1&=\phi_{10}+\phi_{11}h_1+\phi_{12}h_2+\phi_{13}h_3,\\
y_2&=\phi_{20}+\phi_{21}h_1+\phi_{22}h_2+\phi_{23}h_3.
\end{aligned}
$$

参数总数：隐藏层 $3\times(3+1)=12$，输出层 $2\times(3+1)=8$，共 **20**。图中箭头是 15 个权重，另有 5 个偏置没画出来；输入不是参数。

## 3.15 三维输入最多有几个区域

> **原题 3.15\*.** What is the maximum possible number of 3D linear regions that can be created by the network in figure 3.11?

“三维”指输入空间 $\mathbb R^3$。固定三个单元的激活状态后，每个 ReLU 或为恒等、或为零，两个输出都是输入的仿射函数；每种模式对应三个开半空间的交（凸集），非空时只有一个连通区域。模式至多 $2^3=8$ 种，所以区域数至多 8。

这个上界可以达到：取

$$
h_1=\operatorname{ReLU}(x_1),\quad h_2=\operatorname{ReLU}(x_2),\quad h_3=\operatorname{ReLU}(x_3),
\qquad
y_1=h_1+h_2+h_3,\quad y_2=h_1+2h_2+4h_3 .
$$

三个坐标平面把 $\mathbb R^3$ 分成八个卦限，正好实现八种模式；模式 $s=(s_1,s_2,s_3)$ 下 $\nabla y_1=(s_1,s_2,s_3)$，八个梯度互不相同，跨过任一坐标平面梯度都变化，因此不会合并。所以

$$
N_{\max}=8 .
$$

特殊参数可能让平面重合、某些模式为空，或让输出权重把折痕抵消——8 是可达到的最大值，不是每组参数都能得到。

## 3.16 两输入四隐藏三输出的网络

> **原题 3.16.** Write out the equations for a shallow network with two inputs, four hidden units, and three outputs. Draw this model in the style of figure 3.11.

四个隐藏单元：

$$
\begin{aligned}
h_1&=a[\theta_{10}+\theta_{11}x_1+\theta_{12}x_2],&
h_2&=a[\theta_{20}+\theta_{21}x_1+\theta_{22}x_2],\\
h_3&=a[\theta_{30}+\theta_{31}x_1+\theta_{32}x_2],&
h_4&=a[\theta_{40}+\theta_{41}x_1+\theta_{42}x_2].
\end{aligned}
$$

三个输出：

$$
\begin{aligned}
y_1&=\phi_{10}+\phi_{11}h_1+\phi_{12}h_2+\phi_{13}h_3+\phi_{14}h_4,\\
y_2&=\phi_{20}+\phi_{21}h_1+\phi_{22}h_2+\phi_{23}h_3+\phi_{24}h_4,\\
y_3&=\phi_{30}+\phi_{31}h_1+\phi_{32}h_2+\phi_{33}h_3+\phi_{34}h_4.
\end{aligned}
$$

![按图 3.11 风格画的两输入、四隐藏单元、三输出网络（本页独立绘制，省略偏置）](/figure/posts/udl-ch3-exercises-3/fig-3.16-network.webp)

两层共 $2\times4+4\times3=20$ 条连接，加 $4+3=7$ 个偏置，参数总数 **27**。相邻层全连接，线条交叉处不是计算节点。

## 3.17 浅层全连接网络的参数公式

> **原题 3.17\*.** Equations 3.11 and 3.12 define a general neural network with $D_i$ inputs, one hidden layer containing $D$ hidden units, and $D_o$ outputs. Find an expression for the number of parameters in the model in terms of $D_i$, $D$, and $D_o$.

$$
h_d=a\!\left[\theta_{d0}+\sum_{i=1}^{D_i}\theta_{di}x_i\right]\ (d=1,\dots,D),
\qquad
y_j=\phi_{j0}+\sum_{d=1}^{D}\phi_{jd}h_d\ (j=1,\dots,D_o).
$$

隐藏层 $D_iD$ 个权重 + $D$ 个偏置，输出层 $DD_o$ 个权重 + $D_o$ 个偏置，所以

$$
P=D_iD+D+DD_o+D_o=(D_i+1)D+(D+1)D_o .
$$

验算：$(D_i,D,D_o)=(3,3,2)$ 得 $4\times3+4\times2=20$（图 3.11）；$(2,4,3)$ 得 $3\times4+5\times3=27$（3.16）。若有权重共享、稀疏连接或激活函数自带参数，这个公式不再直接适用。

## 3.18 二维最大区域数：7 与 16

> **原题 3.18\*.** Show that the maximum number of regions created by a shallow network with $D_i=2$-dimensional input, $D_o=1$-dimensional output, and $D=3$ hidden units is seven, as in figure 3.8j. Use the result of Zaslavsky (1975) that the maximum number of regions created by partitioning a $D_i$-dimensional space with $D$ hyperplanes is $\sum_{j=0}^{D_i}\binom{D}{j}$. What is the maximum number of regions if we add two more hidden units to this model, so $D=5$?

二维输入下，每个单元的非零权重定义一条激活边界直线；所有由这些直线划开的开区域内，激活模式固定，输出是仿射函数，所以网络的区域数不超过直线的划分数。用原题给的 Zaslavsky 结果，

$$
N_{\max}(D,2)=\binom D0+\binom D1+\binom D2=1+D+\frac{D(D-1)}2 .
$$

- $D=3$：$1+3+3=7$；
- $D=5$：$1+5+10=16$。

为什么网络也能达到上界：取 $D$ 条彼此不平行、任意三条不共点的直线，令输出 $y=\sum_{d=1}^{D}h_d$。跨过某条边界时只有对应单元改变激活，输出梯度的改变量就是该直线的法向量（非零），折痕被保留。也可以直接数：第 $k$ 条直线与前面 $k-1$ 条交于不同点，被切成 $k$ 段，每段多分出一个区域，故 $1+\sum_{k=1}^{D}k=1+\frac{D(D+1)}2$，与上式一致。平行、三线共点、零权重或输出退化都会减少区域数。

## 小结

第 3 章到这里收完。这六题可以压缩成三句话：

1. **区域数由激活边界的划分决定，且上界取决于输入维数**：二维 $1+D+D(D-1)/2$，三维最多 $2^D$（这里是 8）；要保住上界，边界得在一般位置、输出权重不能为零。
2. **写方程与画图是一回事**：参数下标按“目标单元—来源单元”排，输出层只做仿射组合，偏置永远不画但要计入。
3. **参数计数有闭式**：$P=(D_i+1)D+(D+1)D_o$；3.17 是公式，3.11/3.16 都是它的特例。

下一篇进第 4 章（深度神经网络）：4.1–4.6，从浅层走到深层。

## 参考

- Prince SJD. *Understanding Deep Learning*. MIT Press, 2023. 免费在线版：[udlbook.github.io/udlbook](https://udlbook.github.io/udlbook/)
- 第 3 章习题（印刷 pp. 39–40 / PDF pp. 53–54）；图 3.8（印刷 p. 32 / PDF p. 46）、图 3.11（印刷 p. 35 / PDF p. 49）；Zaslavsky 的说明（印刷 p. 38 / PDF p. 52）
- 教材原图注明出处；标"本页独立绘制"的图为本页自绘

*最后更新于 2026-12-19。*
