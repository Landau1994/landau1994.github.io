---
title: UDL 第 4 章习题笔记（一）：复合、结构超参数与深层网络的方程（4.1–4.6）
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
date: 2026-12-26 20:10:00
keywords:
  - Understanding Deep Learning
  - deep neural network
  - hyperparameters
  - parameter counting
description: Understanding Deep Learning 第 4 章习题 4.1–4.6 的推导笔记：两个折线网络的复合、深层网络的四个结构超参数、两层 ReLU 的尺度重分配、三层隐藏网络的矩阵方程与维数、深度与宽度的读法，以及加深加宽的权重代价。
photos:
---

## 进入第 4 章

第 3 章收完浅层网络（3.1–3.18）。从这一篇开始做深度网络（deep neural networks）。4.1–4.6 分三组：

- **复合与结构**：4.1 把两个折线网络复合起来，4.2 认出图里的四个结构超参数；
- **重参数化与方程**：4.3 证明 ReLU 网络的尺度重分配，4.4 写出三层隐藏网络的逐层式与嵌套式并给出各矩阵维数；
- **深度、宽度与代价**：4.5 读深度宽度，4.6 比较加深与加宽的权重代价。

教材：Prince, *Understanding Deep Learning*, MIT Press, 2023（[在线版](https://udlbook.github.io/udlbook/)）。

## 4.1 两个折线网络的复合

> **原题 4.1\*.** Consider composing the two neural networks in figure 4.8. Draw a plot of the relationship between the input $x$ and output $y'$ for $x\in[-1,1]$.

![图 4.8 两个待复合的折线网络：上为 $y=f(x)$，下为 $y'=g(y)$（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch4-exercises-1/fig-4.8.webp)

记第一网络 $y=f(x)$、第二网络 $y'=g(y)$，复合结果是 $g(f(x))$。分段来做最清楚：若在一个输入段上 $f(x)=a_i x+b_i$，在相应的 $g$ 段上 $g(u)=c_j u+d_j$，则

$$
(g\circ f)(x)=c_j a_i x+c_j b_i+d_j .
$$

所以结点来自两处：$f$ 自己的折点，以及每个 $g$ 的折点 $u_j$ 在 $f$ 各段上的逆像 $x=(u_j-b_i)/a_i$（只保留落在该段内的解；$a_i=0$ 时整段是常数）。把 $f$ 依次遍历 $g$ 的值域，就能看出形状。

原图没有给出全部折点的精确坐标，笔记里用一组按图估读的有理节点复算：

| 函数 | 有序节点 |
| :--- | :--- |
| $f:(x,y)$ | $(-1,0),\,(-2/5,1),\,(0,-1),\,(3/5,1),\,(1,0)$ |
| $g:(u,y')$ | $(-1,3/5),\,(-1/5,-4/5),\,(1/2,-2/3),\,(4/5,0),\,(1,0)$ |

![按上述节点逐段复合的结果：上排为 $f,g$，下排为复合曲线；平台出现在 $f$ 的峰附近，左右各有一个谷，中央是正峰（本页据估读节点重画）](/figure/posts/udl-ch4-exercises-1/fig-4.1-composite.webp)

形态上：$f$ 的四段依次把输入送入 $[0,1]$、$[-1,1]$、$[-1,1]$、$[0,1]$（第二段反向遍历），$g$ 在 $u$ 接近 $1$ 时为零，所以 $f$ 的两个峰附近各形成一段水平平台；$f(0)=-1$ 对应中央正峰；左右两个谷来自 $f$ 两次经过 $g$ 的最低点。按这组节点是 12 个最大仿射段——这是对估读近似的计数，不是从原图恢复的精确参数。

## 4.2 图 4.6 里的四个结构超参数

> **原题 4.2.** Identify the four hyperparameters in figure 4.6.

![图 4.6 三个隐藏层的深层网络：各层的权重矩阵与偏置向量（Prince, *Understanding Deep Learning*, 2023）](/figure/posts/udl-ch4-exercises-1/fig-4.6.webp)

按 §4.3.1 的约定，结构超参数是隐藏层数 $K$ 与每层隐藏单元数 $D_1,\ldots,D_K$。图中三层依次含 4、2、3 个单元：

$$
K=3,\qquad D_1=4,\quad D_2=2,\quad D_3=3 .
$$

权重 $\Omega_0,\ldots,\Omega_3$ 与偏置 $\beta_0,\ldots,\beta_3$ 具体数值是训练学出来的**参数**，不是超参数；输入维数 $D_i=3$、输出维数 $D_o=2$ 由任务给定，也不在这四个之内。

## 4.3 两层 ReLU 网络的尺度重分配

> **原题 4.3.** Using the non-negative homogeneity property of the ReLU function (see problem 3.5), show that [equation 4.18] … where $\lambda_0$ and $\lambda_1$ are non-negative scalars.

要证的等式是

$$
\operatorname{ReLU}\!\left[\boldsymbol\beta_1+\lambda_1\boldsymbol\Omega_1
\operatorname{ReLU}[\boldsymbol\beta_0+\lambda_0\boldsymbol\Omega_0\mathbf x]\right]
=\lambda_0\lambda_1\operatorname{ReLU}\!\left[
\frac{1}{\lambda_0\lambda_1}\boldsymbol\beta_1
+\boldsymbol\Omega_1\operatorname{ReLU}\!\left[\frac{1}{\lambda_0}\boldsymbol\beta_0+\boldsymbol\Omega_0\mathbf x\right]\right].
$$

先设 $\lambda_0,\lambda_1>0$。把内层写成

$$
\boldsymbol\beta_0+\lambda_0\boldsymbol\Omega_0\mathbf x
=\lambda_0\Bigl(\frac{\boldsymbol\beta_0}{\lambda_0}+\boldsymbol\Omega_0\mathbf x\Bigr),
$$

用逐坐标的非负齐次性提出 $\lambda_0$；代回外层后，外层输入同样可整理成 $\lambda_0\lambda_1[\cdots]$，再对最外层 ReLU 用一次齐次性，右边即得。关键点是：**提取尺度时偏置必须一起除**，不能只缩放权重矩阵。

零尺度要单独说：$\lambda_1=0$ 时左边是 $\operatorname{ReLU}(\boldsymbol\beta_1)$，与 $\lambda_0$ 无关；$\lambda_0=0,\lambda_1>0$ 时左边与输入 $\mathbf x$ 无关。而右边含 $1/\lambda$ 项，在零处没有定义——所以式 (4.18) 的重参数化只在两个尺度严格为正时成立，原题的“non-negative”需要打这个补丁。

## 4.4 三层隐藏网络的矩阵方程与维数

> **原题 4.4.** Write out the equations for a deep neural network that takes $D_i=5$ inputs, $D_o=4$ outputs and has three hidden layers of sizes $D_1=20$, $D_2=10$, and $D_3=7$, respectively, in both the forms of equations 4.15 and 4.16. What are the sizes of each weight matrix $\boldsymbol\Omega_\bullet$ and bias vector $\boldsymbol\beta_\bullet$?

逐层形式（$\mathbf a$ 逐坐标作用，如 ReLU）：

$$
\begin{aligned}
\mathbf h_1&=\mathbf a[\boldsymbol\beta_0+\boldsymbol\Omega_0\mathbf x]\in\mathbb R^{20},\\
\mathbf h_2&=\mathbf a[\boldsymbol\beta_1+\boldsymbol\Omega_1\mathbf h_1]\in\mathbb R^{10},\\
\mathbf h_3&=\mathbf a[\boldsymbol\beta_2+\boldsymbol\Omega_2\mathbf h_2]\in\mathbb R^{7},\\
\mathbf y&=\boldsymbol\beta_3+\boldsymbol\Omega_3\mathbf h_3\in\mathbb R^{4}.
\end{aligned}
$$

嵌套形式：

$$
\mathbf y=\boldsymbol\beta_3+\boldsymbol\Omega_3
\mathbf a\!\left[\boldsymbol\beta_2+\boldsymbol\Omega_2
\mathbf a\!\left[\boldsymbol\beta_1+\boldsymbol\Omega_1
\mathbf a[\boldsymbol\beta_0+\boldsymbol\Omega_0\mathbf x]\right]\right].
$$

维数如下（矩阵“目标层 × 前一层”，偏置长度等于目标层宽度）：

| 连接 | 权重矩阵 | 偏置向量 |
| :--- | :--- | :--- |
| 输入 $\to\mathbf h_1$ | $\Omega_0\in\mathbb R^{20\times5}$ | $\beta_0\in\mathbb R^{20}$ |
| $\mathbf h_1\to\mathbf h_2$ | $\Omega_1\in\mathbb R^{10\times20}$ | $\beta_1\in\mathbb R^{10}$ |
| $\mathbf h_2\to\mathbf h_3$ | $\Omega_2\in\mathbb R^{7\times10}$ | $\beta_2\in\mathbb R^{7}$ |
| $\mathbf h_3\to$ 输出 | $\Omega_3\in\mathbb R^{4\times7}$ | $\beta_3\in\mathbb R^{4}$ |

例如 $\Omega_1\mathbf h_1$ 是 $(10\times20)(20\times1)=10\times1$，与 $\beta_1$ 相容。最后一层没有再套激活函数，与本章输出约定一致。

## 4.5 深度与宽度怎么读

> **原题 4.5.** Consider a deep neural network with $D_i=5$ inputs, $D_o=1$ output, and $K=20$ hidden layers containing $D=30$ hidden units each. What is the depth of this network? What is the width?

按书内定义（§4.3.1）：隐藏层数是深度，每层隐藏单元数是宽度。所以

$$
\text{深度}=K=20,\qquad\text{宽度}=D=30 .
$$

输入维数 5、输出维数 1 不计入；总隐藏单元数 $20\times30=600$ 是总量，不是宽度。

## 4.6 加深还是加宽，权重增加更多？

> **原题 4.6.** Consider a network with $D_i=1$ input, $D_o=1$ output, and $K=10$ layers, with $D=10$ hidden units in each. Would the number of weights increase more if we increased the depth by one or the width by one? Provide your reasoning.

一个输入、一个输出、$K$ 个宽度 $D$ 的隐藏层，权重总数为（两端连接各 $D$，相邻隐藏层间 $K-1$ 个 $D\times D$ 矩阵）：

$$
W(K,D)=D+(K-1)D^2+D=2D+(K-1)D^2 .
$$

- 原模型：$W(10,10)=20+9\cdot100=920$；
- 加深一层：$W(11,10)=20+10\cdot100=1020$，增加 **100**；
- 加宽一个单位：十个隐藏层全变为宽 11，$W(10,11)=22+9\cdot121=1111$，增加 **191**。

**加宽增加得更多**（多 91 个），因为加宽会同时扩大九个隐藏层间的所有矩阵，而不是只添一个单元的连接。若连偏置一起算（偏置数 $KD+1$），原模型 1,021 个参数，加深后 1,131（+110），加宽后 1,222（+201），结论不变——但那不是“权重数”。

## 小结

这六题铺的是第 4 章的基本功：

1. **复合仍是分段仿射**：多层堆叠的本质是把前一层的输出反馈进后一个折线函数，折点会繁殖；网络区域数随深度增长，正是 4.1 这类复合在起作用。
2. **结构超参数与学到的参数要分清**：深度、宽度、各层单元数是结构（4.2、4.5），权重与偏置由训练得到。
3. **尺度对称与代价**：ReLU 的正齐次性让同一函数有无穷多组等价参数（4.3，注意零尺度的边界）；加重参数时，加宽的成本比加深更陡（4.6）。

下一篇 4.7–4.11：矩阵记法下的参数计数、深度带来的收益与“为什么深”。

## 参考

- Prince SJD. *Understanding Deep Learning*. MIT Press, 2023. 免费在线版：[udlbook.github.io/udlbook](https://udlbook.github.io/udlbook/)
- 第 4 章习题（印刷 p. 53 / PDF p. 67）；图 4.6（印刷 p. 48 / PDF p. 62）、图 4.8（印刷 p. 54 / PDF p. 68）；式 (4.15)–(4.16)（印刷 p. 49 / PDF p. 63）、式 (4.18)（印刷 p. 54 / PDF p. 68）
- 教材原图注明出处；标"本页据估读节点重画"的图为本页自绘

*最后更新于 2026-12-26。*
