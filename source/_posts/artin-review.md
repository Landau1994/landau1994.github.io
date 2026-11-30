---
title: 读 Artin《Algebra（第二版）》：从模 n 同余类到 Galois 理论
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
  - algebra
  - galois-theory
  - number-theory
date: 2025-01-12 01:37:44
keywords:
  - Artin Algebra
  - abstract algebra
  - Galois theory
  - representation theory
  - 书评
description: Artin《Algebra（第二版）》书评与学习路线：从模 n 的整数加法群、素域、线性代数与矩阵群，到多项式环、域扩张与 Galois 理论，并附国内外考试与竞赛中的例题。
photos:
---

## 缘起

2024.03–2025.01，我断断续续用将近一年时间把 Artin 的《Algebra》第二版通读了三遍，下面这份述评就是这个过程的产物。

最初动笔的缘起是知乎上的这个提问，后来它慢慢长成了一份“学习纲领”：从群 $\mathbb{Z}_n^{\times}$、环 $\mathbb{Z}_n$、域 $\mathbb{F}_p$ 一路走到 Galois 理论。文末还附了一些近年出现在国内外考试与竞赛里的题目，都没有超出 Artin 这本书的范围。

- 知乎原回答：[能说一本或几本在你在学数学路上对你影响最大的一本书吗？](https://www.zhihu.com/question/555672024/answer/3418569722)

Artin 的编排对初学者并不友好：第二版开篇就是线性代数，很多人可能已经在别处被线性代数“审美疲劳”过一次，于是还没读到抽象代数就放弃了。但耐着性子读下去会发现，前面那些线性代数与后面的抽象代数并不是割裂的——Artin 用表示论把它们缝在了一起，面向本科的教材里几乎没有人做得这么好。

当然，这本书缺点也不少：例子与计算极多，但“口水话”也多，定义有时过于特殊（例如只定义了交换幺环）。风格相近、口碑同样很好的还有 Dummit & Foote，后者在系统性与习题量上更胜一筹，适合在读完 Artin 之后接续。

全文分五部分：先沿着“整数加法群 → 同余类环 → 素域”这条最具体的线索走到抽象定义；再看 Artin 如何用线性代数与矩阵群搭起表示论的入口；然后是多项式环与理想；最后是域扩张与 Galois 理论。第六节是我收集的一些考试与竞赛题，可以当练习题用。

## 一、从模 n 的整数加法群到素域

### 1.1 整数加法群的子群

这部分对应 Artin 的 §2.3。记 $\mathbb{Z}a=\{na\mid n\in\mathbb{Z}\}$。

**定理 2.3.3**　整数加法群 $(\mathbb{Z},+)$ 的每个子群都是某个 $a\in\mathbb{Z}$ 的倍数构成的集合 $\mathbb{Z}a$。

这个看起来平淡的结论，能推出初等数论里好几条核心命题——这是 Artin 全书反复示人的风格：先抽象，再回来解释具体。

### 1.2 最大公约数与最小公倍数

对非零的 $a,b\in\mathbb{Z}$，定义

$$
S=\mathbb{Z}a+\mathbb{Z}b=\{n\in\mathbb{Z}\mid n=ra+sb,\ r,s\in\mathbb{Z}\}.
$$

容易验证 $S$ 是整数加法群的子群，由定理 2.3.3，存在 $d>0$ 使得 $S=\mathbb{Z}d$。于是有

**命题 2.3.5**

1. $d$ 整除 $a,b$（因为 $a,b$ 都在集合 $\mathbb{Z}d$ 中）；
2. 若整数 $e$ 同时整除 $a,b$，则 $e$ 也整除 $d$；
3. 存在整数 $r,s$ 使得 $d=ra+sb$。

由 1 知 $d$ 是公因数，由 2 知它是公因数中最大的那个，于是 $d=\gcd(a,b)$。

**推论 2.3.6**　$\gcd(a,b)=1\Longleftrightarrow\exists\,r,s\in\mathbb{Z},\ ra+sb=1$。

**推论 2.3.7**　对素数 $p$，$p\mid ab\Rightarrow p\mid a$ 或 $p\mid b$。

以上的命题告诉我们：整数加法群两个子群的和仍构成子群，而新子群的生成元恰是原来两个生成元的最大公约数。那么另一种最自然的操作——求交集——会给出什么？对非零的 $a,b$，令 $S=\mathbb{Z}a\cap\mathbb{Z}b$，它同样是子群且非平凡，故存在 $m>0$ 使 $S=\mathbb{Z}a\cap\mathbb{Z}b=\mathbb{Z}m$。

**命题 2.3.8**

1. $m$ 同时整除 $a,b$；
2. 若整数 $n$ 能同时被 $a,b$ 整除，则 $n$ 也被 $m$ 整除。

于是 $m$ 就是最小公倍数 $m=\operatorname{lcm}(a,b)$。

**推论 2.3.9**　若 $d=\gcd(a,b)$，$m=\operatorname{lcm}(a,b)$，则 $ab=dm$。

回头看，这一小节其实给出了一张“子群运算 ↔ 数论运算”的对照表：子群的和对应 $\gcd$，子群的交对应 $\operatorname{lcm}$，而两者生成元之积满足 $ab=dm$。到 §2.4 讲循环群时，Artin 会把这套对应关系接到群同构上去。

### 1.3 同余、等价类与商群

§2.9 讲的同余类是最简单、也是内涵最丰富的等价类。五个公式可以概括这一节：

- $\bar a=a+\mathbb{Z}n=\{a+kn\mid k\in\mathbb{Z}\}$；
- $\mathbb{Z}_n=\mathbb{Z}/\mathbb{Z}n=\{\bar0,\bar1,\cdots,\overline{n-1}\}$；
- $\mathbb{Z}\to\mathbb{Z}/\mathbb{Z}n$；
- $\bar a+\bar b=\overline{a+b}$；
- $\bar a\,\bar b=\overline{ab}$。

> To say $a=b$ in $\mathbb{Z}/\mathbb{Z}n$ means $a\equiv b \pmod n$.

从 $\mathbb{Z}\to\mathbb{Z}/\mathbb{Z}n$ 这一行可以看出：通过模算术，一个有无穷多元素的整数群与一个有限元素的同余类群被联系了起来，而加法与乘法的运算法则还保持形式不变。这正是后面“商结构”的雏形。

参见：[群论学习（12）：循环群的同构](https://zhuanlan.zhihu.com/p/604451551)。

到这里，初等数论里最基本的工具——同余与裴蜀定理——已经可以从整数加法群的研究中自然得到。

### 1.4 运算律与群、环、域

上一小节讨论的是最具体的两类群：循环群与整数加法群。这一小节从具体过渡到抽象，回顾群、环、域这三个核心对象。以下定义均以 Artin 的书为准；如无特殊说明，书中的加法和乘法就是日常的整数加法与乘法。

需要先明确一点：本科的代数学和中小学代数的入门基础是一样的，都从三种运算律——结合律、交换律、分配律——出发。

（见 Artin, §2.2, P40）若集合 $G$ 与其上的运算 $\cdot$ 满足如下性质，则称 $G$ 为**群**：

1. 运算是结合的：$(a\cdot b)\cdot c=a\cdot(b\cdot c)$，$\forall a,b,c\in G$；
2. 有单位元 $1$：$1\cdot a=a$，$a\cdot1=a$，$\forall a\in G$；
3. 每个元素可逆：$\forall a\in G,\ \exists b\in G$，$ab=1$ 且 $ba=1$。

群的内容见第 2、6、7、14 章，一般的抽象代数书都会讲，这里不再赘述。

整数加法群与 $n$ 阶同余类加法群本质上只讨论了整数上的加法运算。一旦在同一个集合上同时定义加法与乘法，并用分配律把两种运算耦合起来，就有了**环**。

**定义 11.1.3**　$(+,-,\times,1)$ 环 $R$ 是定义有两种运算 $+,\times$ 且满足如下公理的集合：

1. 对运算 $+$，$R$ 是阿贝尔群（满足交换律的群），记为 $R^{+}$，其单位元记为 $0$（也有书里记为 $0_R$）；
2. 对运算 $\times$，满足交换律与结合律，其单位元记为 $1$；
3. 分配律：$\forall a,b,c\in R$，$(a+b)c=ac+bc$。

具体到整数加法群 $(\mathbb{Z},+)$ 与 $n$ 阶同余类加法群 $(\mathbb{Z}/n\mathbb{Z},+)$，若再添上乘法，就得到整数环 $(\mathbb{Z},+,\cdot)$ 与同余类环 $(\mathbb{Z}/n\mathbb{Z},+,\cdot)$。书里写作“整数环 $\mathbb{Z}$”与“环 $\mathbb{Z}/n\mathbb{Z}$”。

若乘法下每个元素都有逆，就得到**域**。

**定义 3.2.2**　域 $F$ 是定义两种运算的集合，且满足：

$$
F\times F\overset{+}{\longrightarrow}F,\qquad F\times F\overset{\times}{\longrightarrow}F
$$

1. $+$ 使 $F$ 成为阿贝尔群，记为 $F^{+}$，单位元记为 $0$；
2. $\times$ 也使 $F$ 成为阿贝尔群，记为 $F^{\times}$，单位元记为 $1$；
3. 分配律：$\forall a,b,c\in F$，$a(b+c)=ab+ac$。

从小学到高中见过的域有 $\mathbb{Q},\mathbb{R},\mathbb{C}$；再加上本节的内容，我们手里有了整数环与同余类环 $\mathbb{Z},\mathbb{Z}/n\mathbb{Z}$，以及域 $\mathbb{Q},\mathbb{R},\mathbb{C}$。除此之外，从数集出发还能构造或抽象出什么具体的例子？一个可行的突破点是进一步深挖 $\mathbb{Z}/n\mathbb{Z}$。

### 1.5 循环群的生成元

这部分参看 Artin P46–47 以及 P497。

前面讨论的都是加法群，从这里开始看乘法群。最简单的乘法群是有限循环群 $C_n=\langle x\rangle=\{1,x,\cdots,x^{n-1}\}$，其中 $x$ 是生成元。

生成元 $x$ 究竟“是什么”，书中没有限定。一个很有启发性的做法是把它明确为 $n$ 次单位根 $x=\zeta_n=e^{2\pi i/n}$，好处有四条：

1. 由此可以把有限循环群看作非零复数乘法群的子群；
2. 考虑到复数乘法的几何意义，$C_n$ 就是旋转 $\rho_\theta$（$\theta=2\pi/n$）生成的旋转群，群元素对应复平面上正 $n$ 边形的顶点；
3. 这个表示能很干净地证明 $n$ 阶循环群与同余类加法群同构（群同构见 Artin P51）。构造映射

$$
f:C_n\longrightarrow(\mathbb{Z}/n\mathbb{Z},+),\qquad e^{2\pi ia/n}\longmapsto\bar a,
$$

于是

$$
\begin{aligned}
f\!\left(e^{2\pi ia/n}\cdot e^{2\pi ib/n}\right)
&=f\!\left(e^{2\pi i(a+b)/n}\right)\\
&=\overline{a+b}\\
&=\bar a+\bar b\\
&=f\!\left(e^{2\pi ia/n}\right)+f\!\left(e^{2\pi ib/n}\right).
\end{aligned}
$$

4. 还可以借这个表示研究生成元的个数。若 $\zeta_n^r$ 也是生成元，则存在 $k$ 使 $\zeta_n=(\zeta_n^r)^k$，故 $\zeta_n^{rk-1}=1$，即 $n\mid rk-1$；若 $d=\gcd(n,r)>1$，则 $d\mid rk-1$ 与 $d\mid r$ 推出 $d\mid1$，矛盾，所以 $\gcd(n,r)=1$。反过来 $\gcd(n,r)=1$ 时 $r$ 显然给出生成元。于是生成元个数为

$$
\varphi(n)=\sum_{1\le k\le n,\ \gcd(n,k)=1}1,
$$

这就是欧拉函数。

### 1.6 素域

上一节说明了 $n$ 阶循环群与同余类加法群同构。若在 $\mathbb{Z}/n\mathbb{Z}$ 上同时定义乘法，就得到同余类环。问题来了：这个环里的非零元素能否单独对乘法构成群？换句话说，非零元素是否都可逆？

答案是否定的。取 $\mathbb{Z}/6\mathbb{Z}=\{\bar0,\bar1,\bar2,\bar3,\bar4,\bar5\}$，把 $\bar2$ 与环中所有元素相乘得到 $\{\bar0,\bar2,\bar4\}$，其中没有 $\bar1$，故 $\bar2$ 不可逆。一般而言，对 $\bar a\in\mathbb{Z}/n\mathbb{Z}$，

$$
\exists\,\bar b\in\mathbb{Z}/n\mathbb{Z},\ \bar a\bar b=\bar1
\Longleftrightarrow ab\equiv1\pmod n
\Longleftrightarrow ab-mn=1,
$$

最后一个等式有解当且仅当 $(a,n)=1$。可见 $n$ 为合数时总存在不可逆的非零元；而 $n=p$ 为素数时，每个非零元都乘法可逆。

**定理 3.2.5**　若 $p$ 是素数，则每个非零的模 $p$ 同余类均乘法可逆，此时 $\mathbb{Z}/p\mathbb{Z}$ 是域，记为 $\mathbb{F}_p$，称为**素域**。

**定理 3.2.11**　素域 $\mathbb{F}_p$ 对应的乘法群 $\mathbb{F}_p^{\times}$ 是阶为 $p-1$ 的循环群。

于是 $\mathbb{F}_p^{\times}$ 与加法群 $C_p$ 并不同构——前者的阶是 $p-1$。$\mathbb{F}_p^{\times}$ 的生成元称为**原根**，由 $\varphi(p)=p-1$ 及循环群生成元的计数，原根的个数是 $\varphi(p-1)$。

顺带得到了**费马小定理**：若 $\gcd(a,p)=1$，则 $a^{p-1}\equiv1\pmod p$。

### 1.7 域的特征

见 Artin P53。

$\mathbb{F}_p$ 与 $\mathbb{Q},\mathbb{R},\mathbb{C}$ 最大的差别在于：把元素 $1$ 不断累加，对 $\mathbb{F}_p$ 加到 $p$ 份时得到 $0$，而对 $\mathbb{Q},\mathbb{R},\mathbb{C}$ 永远得不到 $0$。我们说 $\operatorname{char}(\mathbb{F}_p)=p$，而 $\operatorname{char}(\mathbb{Q})=\operatorname{char}(\mathbb{R})=\operatorname{char}(\mathbb{C})=0$。

**引理 3.2.10**　对域 $F$，$\operatorname{char}(F)$ 是素数或 $0$。

特征这个概念在文献里出现得极频繁，比如论文标题里：

> Resolution of singularities of an algebraic variety over a field of characteristic zero. I, II. *Ann. of Math.* (2) **79** (1964), 109–203; 205–326.

又比如摘要里：

> In this paper we give an example of a triangulated category, linear over a field of characteristic zero, which does not carry a DG-enhancement. … (*A k-linear triangulated category without a model*, *Ann. of Math.* (2) **191** (2020), no. 2, 393–437.)

知道这个概念之后，读论文标题至少能判断：大佬研究的是什么域，结论对有理数、实数、复数是否成立。

## 二、线性代数、矩阵群与表示论

### 2.1 线性代数与抽象代数并不割裂

有些国内的线性代数教材有个很误导人的名字，叫“高等代数”。想从里面找多项式的内容，往往败兴而归。另一些删减版的数学分析教材则叫“高等数学”，仿佛编者只能用神秘莫测的书名，来遮掩知识广度、深度与证明严密性的缺失。如果书是面向只求应用的非数学专业学生，为什么不叫“微积分初步”或“线性代数初步”呢？

所谓高等代数教材，通常会教一堆既不说明数学意义、也不说明应用意义的行列式计算题，以及线性相关、线性无关、特征子空间之类的证明题。高明的老师会告诉聪明的学生其中的门道，但大多数情况是念 PPT 的老师与只会机械做题的学生把这门课混过去了。而所谓抽象代数教材，讲的内容确实有意思，可一些关键定理和例子，其证明和理解似乎又暗含着线性代数的语言。

有没有一本书能把线性代数和抽象代数结合起来，成为读者心目中真正意义上的高等代数？有，**就是 Artin 这本书**。下面用几个具体例子说明这一点。

### 2.2 域上的向量空间

对应第 1、3 章。

在 1.4 节，我们在整数上定义了群、环、域的例子。类似地，也可以在有理数集、实数集、复数集上构造群、环、域。一种有效的方式是借助线性代数的语言。

最熟悉的向量空间是 $\mathbb{R}^n$ 及其子空间，Artin 第一章讲的就是这些。更一般地，可以在任意域 $F$ 上定义向量空间。

**定义 3.3.1**　域 $F$ 上的向量空间 $V$ 是一个带有两种合成运算的集合：

1. 加法：$V\times V\to V$，$(v,w)\mapsto v+w$，其中 $v,w\in V$；
2. 标量乘法：$F\times V\to V$，$(c,v)\mapsto cv$，其中 $c\in F$，$v\in V$。

且满足：

- 加法使 $V$ 成为交换群 $V^{+}$，单位元为 $0$；
- $1v=v$，$\forall v\in V$；
- 结合律：$(ab)v=a(bv)$，$\forall a,b\in F$，$\forall v\in V$；
- 分配律：$(a+b)v=av+bv$，$a(v+w)=av+aw$，$\forall a,b\in F$，$v,w\in V$。

结合同构的概念，可以把 $F$ 上 $n$ 阶矩阵构成的集合 $F^{n\times n}$ 视作由长度为 $n^2$ 的列向量构成的向量空间。

也可以用 $F$ 上的 $n$ 阶可逆矩阵构造群：$GL_n(F)$ 表示 $F$ 上所有 $n$ 阶可逆矩阵构成的集合，它是一个群；其子群 $SL_n(F)$ 由行列式为 $1$ 的矩阵构成。

若 $F$ 是有限域 $\mathbb{F}_p$，矩阵群就成为有限群。例如

$$
GL_2(\mathbb{F}_2)=\left\{\begin{pmatrix}1&0\\0&1\end{pmatrix},\begin{pmatrix}0&1\\1&0\end{pmatrix},\begin{pmatrix}1&1\\0&1\end{pmatrix},\begin{pmatrix}1&0\\1&1\end{pmatrix},\begin{pmatrix}0&1\\1&1\end{pmatrix},\begin{pmatrix}1&1\\1&0\end{pmatrix}\right\}
$$

是一个 $6$ 阶群（阶为 $(4-1)(4-2)=6$），并且可以验证 $GL_2(\mathbb{F}_2)\cong S_3$——这是“线性群的元素就是置换”的最早、最好用的例子。

### 2.3 线性变换

对应第 4 章。

无论是解线性方程组还是做基变换，线性变换都是核心概念。关于线性变换，最重要的两条知识是维数定理与特征值。

**定理 4.1.6（维数公式）**　令 $T:V\to W$ 为线性变换，则

$$
\dim(\ker T)+\dim(\operatorname{im}T)=\dim V,
$$

其中 $\text{nullity}=\dim(\ker T)$，$\text{rank}=\dim(\operatorname{im}T)$，而

$$
\ker T=\{v\in V\mid T(v)=0\},\qquad \operatorname{im}T=\{w\in W\mid w=T(v)\ \text{for some }v\}.
$$

另一件重要的事是特征值、特征向量与特征多项式，以及 Cayley–Hamilton 定理；与之相关的是矩阵对角化与 Jordan 标准形。这部分许多教材都有，Artin 写得也很详细，不再赘述。

只需提一句：2024 年阿里预赛第 2 题考了矩阵对角化与 Jordan 标准形（据说有 Lie 群、Lie 代数的背景），第 3 题第一问考的正是 Cayley–Hamilton 定理。

### 2.4 一般线性群

对应第 5、6、8、9、10 章。

$GL_n$ 的子群在数学与物理中都非常重要。其中特殊线性群 $SL_n$、正交群 $O_n$、酉群 $U_n$ 与辛群 $Sp_{2n}$ 被称为**典型群**。Artin 讲这么多线性代数，正是为了突出这些群在几何与表示论中的作用。它们的定义是：

- $SL_n=\{P\in GL_n(\mathbb{R})\mid \det P=1\}$；
- $O_n=\{P\in GL_n(\mathbb{R})\mid P^{t}P=I\}$；
- $U_n=\{P\in GL_n(\mathbb{C})\mid P^{\ast}P=I\}$；
- $Sp_{2n}=\{P\in GL_{2n}(\mathbb{R})\mid P^{t}SP=S\}$，其中 $S=\begin{pmatrix}0&I\\-I&0\end{pmatrix}$。

再加上行列式为 $1$ 的限制，就得到 $SO_n$ 与 $SU_n$。

有趣的是，线性群会与流形联系起来：

**命题 9.7.8**　正交群 $O_n$ 是一个维数为 $\frac12 n(n-1)$ 的流形。

### 2.5 群表示论初步

见第 10 章。这一章最重要的是特征标的计算，它在物理、化学与数论里都很有用。

一个有趣的事实是，Artin 在序言里说：

> I resisted including group representations, Chapter 10, for a number of years, on the grounds that it is too hard. But students often requested it, and I kept asking myself: **If the chemists can teach it, why can't we?**

## 三、多项式、算术基本定理、环与理想

### 3.1 多项式环、环同态与理想

对应第 11 章。

Artin 在书开头已经介绍了整数环 $\mathbb{Z}$。与 $\mathbb{Z}$ 类似，多项式环上也有带余除法

$$
g(x)=f(x)q(x)+r(x).
$$

以多项式环 $\mathbb{Z}[x]$ 为例，它与熟悉的 $\mathbb{Z}$ 关系非常密切：通过 $x\mapsto a$（$a\in\mathbb{Z}$）可以建立环同态 $\mathbb{Z}[x]\to\mathbb{Z}$。由此可以抽象出 substitution principle（代入原理）。事实上，用代入原理可以证明：对二元多项式 $f(x,y),g(x,y)$，存在唯一的多项式 $q(x,y),r(x,y)$ 使得

$$
g=fq+r.
$$

Artin 是通过环同态的核来引出理想的。其实还可以更有启发性一些：仍以 $\mathbb{Z}$ 为例，考虑子环 $2\mathbb{Z}$，它由所有被 $2$ 整除的整数组成，可以观察到两件事——其中任意两个元素相加仍是 $2$ 的倍数；若 $a\in2\mathbb{Z}$、$b\in\mathbb{Z}$，则 $ab\in2\mathbb{Z}$。把这两条性质抽象到一般环上，就得到**理想**：

**定义 11.3.13**　理想 $I$ 是环 $R$ 的非空子集，满足

1. $I$ 对加法封闭；
2. 若 $s\in I$，$r\in R$，则 $rs\in I$。

一种特殊的理想称为**主理想**：$(a)=aR=Ra=\{ra\mid r\in R\}$。

再举一例：环同态 $\varphi:\mathbb{R}[x]\to\mathbb{R}$，$x\mapsto2$，则 $\ker\varphi=(x-2)$ 是主理想，它表示所有被 $x-2$ 整除的多项式构成的集合。

接下来 Artin 讨论了商环。通过商环可以构造新的域，例如**例 11.4.5** 指出

$$
\mathbb{Z}[i]/(i-2)\cong\mathbb{F}_5
$$

（因为 $i\equiv2$ 迫使 $i^2\equiv4$，而 $i^2=-1$，于是 $5\equiv0$）。另一个重要概念是**整环**，即满足消去律的环。第 11 章最后讲的是极大理想；在 §11.9 中 Artin 还顺带提了极大理想与代数几何的联系。

### 3.2 算术基本定理、整除与分解

对应第 12 章。

如果想把 $\mathbb{Z}$ 上整除与分解的性质推广到任意环，就会发现：对高斯整数 $\mathbb{Z}[i]$ 完全成立，对 $\mathbb{Z}[\sqrt{-5}]$ 却不成立。这正是引入唯一分解整环（UFD）的动机。

用理想的语言可以重新理解整除、不可约与素元：

- $a\mid b$ 等价于 $(b)\subset(a)$；
- $a$ 不可约，等价于 $(a)<(1)$ 且不存在主理想 $(c)$ 使 $(a)<(c)<(1)$；
- $p$ 是素元，等价于：若 $ab\in(p)$，则 $a\in(p)$ 或 $b\in(p)$。

借助理想的语言，可以证明：

**定理 12.2.13**　若环 $R$ 是整环，则以下条件等价：

1. $R$ 中的元素可以分解为有限个因子的乘积；
2. $R$ 中的主理想不包含无穷递增链 $(a_1)<(a_2)<\cdots$。

结合 $\mathbb{Z}$ 是 UFD，就能证明算术基本定理：

**定理 12.1.2.c**　每一个不为 $1$ 的正整数都可以唯一地写成素数的乘积。

### 3.3 环上的线性代数、Z-模与阿贝尔群

对应第 14 章。这一部分最重要的定理，是终于证明了有限生成阿贝尔群的结构定理。

**定理 14.7.3**　一个有限生成的阿贝尔群是 $k$ 个循环群与一个自由阿贝尔群的直和：

$$
V=C_{d_1}\oplus\cdots\oplus C_{d_k}\oplus L,
$$

其中 $d_i\ge1$ 且 $d_i\mid d_{i+1}$（$i=1,\cdots,k-1$）。

### 3.4 二次域

对应第 13 章，可以看作代数数论初步。章末讲了 lattice，似乎是在讲 Minkowski 定理，但给出的结论没有那么强。这一章更好的替代品是 [Benjamin Green 的代数数论讲义](https://people.maths.ox.ac.uk/greenbj/papers/ANT-web.pdf)。

## 四、域扩张

这一部分对应 Artin 第二版第 15 章。下面沿着 Artin 的顺序，把域扩张一步步走一遍。

### 4.1 域扩张的概念

对一对域 $F,K$，若 $F\subset K$，就称 $K$ 是 $F$ 的**域扩张**，记作 $K/F$。常见的有三类：

- **数域**：$\mathbb{C}$ 的子域 $K$。可以证明 $K$ 总包含 $\mathbb{Q}$，因此每个数域都是 $\mathbb{Q}$ 的扩张；
- **有限域**：元素个数有限的域。可以证明任意有限域都是某个素域 $\mathbb{F}_p$ 的扩张；
- **函数域**：有理函数域 $\mathbb{C}(t)$ 的扩张。有理函数域要到代数几何发展之后才被研究得比较清楚；函数域的研究在代数与分析之间搭了一座桥——在有理函数域上做积分，会得到椭圆函数、digamma 函数这类“酷炫”的函数。若函数域上还能定义微分运算，就得到**微分域**，微分域理论里最著名的定理是 Liouville 定理。

那么如何构造扩张？一种方式是通过下面要讲的代数元素与超越元素。

### 4.2 代数元素与超越元素

设 $K/F$ 是域扩张，$\alpha\in K$。若 $\alpha$ 是某个以 $F$ 中元素为系数的首一多项式的根，即存在

$$
f(x)=x^n+a_{n-1}x^{n-1}+\cdots+a_0,\qquad a_i\in F
$$

使 $f(\alpha)=0$，则称 $\alpha$ 在 $F$ 上是**代数的**；否则称为**超越的**。按此定义，$42$ 与 $\sqrt2$ 在 $\mathbb{Q}$ 上都是代数的，而用数学分析的方法可以证明 $\pi$ 在 $\mathbb{Q}$ 上是超越的。

这两种元素最大的用处，是通过替换同态

$$
\varphi:F[x]\longrightarrow K,\qquad x\longmapsto\alpha
$$

把 $F$ 上的多项式环与域扩张 $K$ 联系起来。并且 $\ker\varphi=\{0\}$ 当且仅当 $\alpha$ 在 $F$ 上超越；$\ker\varphi\ne\{0\}$ 当且仅当 $\alpha$ 在 $F$ 上代数。Artin 书中重点讨论的是 $\alpha$ 代数的情况。

若 $\alpha$ 在 $F$ 上代数，由于 $F[x]$ 是主理想整环，$\ker\varphi$ 是主理想，由一个首一多项式 $f(x)$ 生成。

**命题 15.2.3**　若 $\alpha$ 在 $F$ 上代数，对应的首一多项式为 $f(x)$，则以下条件等价，并称满足它们的 $f(x)$ 为 $\alpha$ 在 $F$ 上的**不可约多项式**：

1. $f$ 是 $F[x]$ 中以 $\alpha$ 为根的次数最小的首一多项式；
2. $f$ 是 $F[x]$ 中的不可约元素，且 $\alpha$ 是 $f$ 的根；
3. $\alpha$ 是 $f$ 的根，且 $f$ 生成 $F[x]$ 的极大理想；
4. 若 $\alpha$ 也是多项式 $g$ 的根，则 $f\mid g$。

不可约多项式的次数，称为 $\alpha$ 在 $F$ 上的**次数**。

记包含 $F$ 与 $\alpha$ 的 $K$ 的最小子域为 $F(\alpha)$。一个自然的问题是：对代数元素 $\alpha$，是否有 $F[\alpha]=F(\alpha)$？答案是肯定的。

**命题 15.2.6**

1. 正则映射 $F[x]/(f)\to F[\alpha]$ 是同态，并且 $F[\alpha]$ 是域，即 $F[\alpha]=F(\alpha)$；
2. 更一般地，若 $\alpha_1,\alpha_2,\cdots,\alpha_k$ 是 $K/F$ 中的代数元素，则 $F(\alpha_1,\cdots,\alpha_k)=F[\alpha_1,\cdots,\alpha_k]$。

证明的思路就是把环上类似的性质换成域上的说法，详见原文。

下面这个命题把代数元素的次数与线性空间联系起来：

**命题 15.2.7**　若 $\alpha$ 是 $F$ 上的代数元素，其不可约多项式 $f$ 的次数为 $n$，则 $(1,\alpha,\cdots,\alpha^{n-1})$ 构成 $F(\alpha)$ 作为 $F$ 上线性空间的一组基，特别地 $[F(\alpha):F]=n$。

例如三次单位根 $\omega=e^{2\pi i/3}$ 在 $\mathbb{Q}$ 上的不可约多项式是 $x^2+x+1$，次数为 $2$，而 $(1,\omega)$ 构成 $\mathbb{Q}(\omega)$ 在 $\mathbb{Q}$ 上的基。

对两个代数元素 $\alpha,\beta$，如何判断 $F(\alpha)$ 与 $F(\beta)$ 是否同构？

**命题 15.2.8**　设 $\alpha$ 与 $\beta$ 分别是域扩张 $K/F$ 与 $L/F$ 上的代数元素。若 $\alpha$ 与 $\beta$ 的不可约多项式相同，则有域同构

$$
\sigma:F(\alpha)\longrightarrow F(\beta),\qquad \alpha\longmapsto\beta,
$$

并且 $\sigma$ 在 $F$ 上是恒等的。

据此可以定义 $F$-同构。

**定义 15.2.9**　令 $K$ 与 $K'$ 是同一个域 $F$ 的扩张，保持 $F$ 中元素不变的同构 $\varphi:K\to K'$ 称为 $F$-同构（或域扩张同构）。若存在这样的 $\varphi$，则称 $K,K'$ 是同构的域扩张。

**定理 15.2.10**　令 $\varphi:K\to K'$ 为 $F$-同构，$f\in F[x]$。若 $\alpha$ 是 $f$ 在 $K$ 中的根，令 $\alpha'=\varphi(\alpha)$ 为其在 $K'$ 中的像，则 $\alpha'$ 也是 $f$ 的根。

### 4.3 尺规作图与二次扩张

对应 Artin §15.5。

经典的尺规作图里总隐含开平方的操作。用扩张的语言写出来就是：

**定理 15.5.6**　令 $p$ 是一个可构造点，则存在整数 $n$ 与一列域

$$
\mathbb{Q}=F_0\subset F_1\subset\cdots\subset F_n=K
$$

满足：

- $K$ 是实数域的子域；
- 点 $p$ 的坐标属于 $K$；
- $[F_{i+1}:F_i]=2$，$i=0,\cdots,n-1$；
- $[K:\mathbb{Q}]$ 是 $2$ 的幂。

**推论 15.5.7**　令 $a$ 是一个可构造数，则 $a$ 是代数数，且 $[\mathbb{Q}(a):\mathbb{Q}]$ 是 $2$ 的幂。

**推论 15.5.9**　令 $p$ 是素整数。若正 $p$ 边形可用尺规作图作出，则存在整数 $r$ 使 $p=2^r+1$（即 $p$ 是 Fermat 素数）。

### 4.4 函数域

对应 Artin §11.9、§15.9。

常见的函数域是数域上有理函数构成的域，例如 $\mathbb{C}(t)$。有趣的是，可以用黎曼面建立函数域扩张与几何的联系：

**定理 15.9.4（黎曼存在定理）**　$F$ 上 $n$ 次函数域的同构类与连通的 $n$ 层覆叠空间 $T$ 的同构类之间存在双射，使得由添加一个不可约多项式 $f(t,x)$ 的根得到的扩张 $K$ 对应其黎曼面 $X$。

这个定理作者没有给出证明，需要看黎曼面或其他复变教材。

### 4.5 代数封闭性

对应 §15.10。

**定理 15.10.1**　复数域 $\mathbb{C}$ 是代数封闭的，即任意复系数的非常数多项式都有复根。

Artin 的证明是复分析里常见的做法，详见原书。

## 五、Galois 理论初步

Galois 理论的出现意味着代数学研究的一次范式转变：代数学不必是暴力计算，也不必依赖只有天才才掌握的变形与构造技巧。那些奇妙的代数变形并非夜里女神托梦所得，而是源自某种有迹可循的规律——只要搞明白规律，再加上一定量自然的计算，就能证明许多看起来只能靠灵感点化的命题。

这部分对应 Artin 第 16 章。需要说明的是，这本教材面向本科生，有些定理（例如 Kronecker–Weber 定理）没有给出证明——讲清楚它们需要更多知识与理解力。书里的记号与概念都比较基础，但这不意味着内容平凡；对初学者来说，一上来就搬出范畴论的语言，未必能抓住核心。

### 5.1 根式可解与域扩张

如果想快速了解 Galois 理论，可以直奔“方程根式可解性”这条主线：

**命题 16.12.2**　令 $F$ 为 $\mathbb{C}$ 的子域。对复数 $\alpha$，以下两个命题等价；满足其一就称 $\alpha$ 在 $F$ 上是**可解的**：

1. 存在一列 $\mathbb{C}$ 的子域 $F=F_0\subset F_1\subset\cdots\subset F_r=K$，使 $\alpha\in K$，并且对 $j=1,\cdots,r$ 有 $F_j=F_{j-1}(\beta_j)$，其中 $\beta_j$ 的某个幂落在 $F_{j-1}$ 中；
2. 存在一列 $\mathbb{C}$ 的子域 $F=F_0\subset F_1\subset\cdots\subset F_r=K$，使 $\alpha\in K$，并且对 $j=1,\cdots,r$，$F_{j+1}$ 是 $F_j$ 的素数次 Galois 扩张。

如果对域扩张已有印象，就能看出：条件 1 是把“根式可解”用域扩张的语言重新组织了一遍，而条件 2 的核心是 **Galois 扩张**。那么什么样的扩张才是 Galois 扩张？先看一个习题：

**习题 6.2**　令 $K=\mathbb{Q}(\sqrt2,\sqrt3,\sqrt5)$，求 $[K:\mathbb{Q}]$，并证明 $K$ 是 $\mathbb{Q}$ 的 Galois 扩张，确定其 Galois 群。

### 5.2 从根的共轭到 Galois 群

从最简单的例子出发：$F=\mathbb{Q}$，$K=\mathbb{Q}(\sqrt2)$。任一 $\alpha\in K$ 可写成 $\alpha=a+b\sqrt2$（$a,b\in\mathbb{Q}$）。定义共轭映射

$$
\sigma(\alpha)=a-b\sqrt2,\qquad \sigma(a)=a,
$$

则 $\sigma$ 是 $K$ 的自同构，并且保持 $F$ 中元素不变——这种自同构称为 $F$-自同构。于是 $G=\{1,\sigma\}$ 构成二阶循环群。

推广到一般情形：$K/F$ 的所有 $F$-自同构构成一个群，称为 $K$ 上的 **Galois 群**，记作 $\operatorname{Gal}(K/F)$。上例中出现了很有意思的现象

$$
\lvert\operatorname{Gal}(K/F)\rvert=[K:F]=2.
$$

这种“群阶等于扩张次数”的特殊情形什么时候成立？这正是下面要讨论的。

### 5.3 分裂域与不动域

先补两个概念。

**分裂域**：对域 $F$ 与 $f(x)\in F[x]$，扩张 $K/F$ 称为 $f$ 在 $F$ 上的分裂域，如果

1. $f$ 在 $K$ 中完全分裂：$f(x)=(x-\alpha_1)\cdots(x-\alpha_n)$，$\alpha_i\in K$；
2. $K=F(\alpha_1,\cdots,\alpha_n)$。

**不动域（fixed field）**：设 $H$ 是域 $K$ 的自同构构成的群，定义

$$
K^{H}=\{\alpha\in K\mid \sigma(\alpha)=\alpha,\ \forall\sigma\in H\}.
$$

### 5.4 Galois 扩张

对一般的域 $F$ 与扩张 $K$，若 $\lvert\operatorname{Gal}(K/F)\rvert=[K:F]$，就称 $K/F$ 是 **Galois 扩张**。

**定理 16.6.4**　令 $K/F$ 是有限扩张，$G$ 是其 Galois 群，则以下条件等价：

1. $K/F$ 是 Galois 扩张，即 $\lvert G\rvert=[K:F]$；
2. $F=K^{G}$；
3. $K$ 是 $F$ 的分裂域。

回到习题 6.2。取三个自同构 $\sigma_1,\sigma_2,\sigma_3$：

$$
\begin{cases}
\sigma_1(\sqrt2)=-\sqrt2\\ \sigma_1(\sqrt3)=\sqrt3\\ \sigma_1(\sqrt5)=\sqrt5
\end{cases}
\qquad
\begin{cases}
\sigma_2(\sqrt2)=\sqrt2\\ \sigma_2(\sqrt3)=-\sqrt3\\ \sigma_2(\sqrt5)=\sqrt5
\end{cases}
\qquad
\begin{cases}
\sigma_3(\sqrt2)=\sqrt2\\ \sigma_3(\sqrt3)=\sqrt3\\ \sigma_3(\sqrt5)=-\sqrt5
\end{cases}
$$

它们相互独立，取乘积可得

$$
\operatorname{Gal}(K/\mathbb{Q})\cong(\mathbb{Z}/2\mathbb{Z})^3,\qquad \lvert\operatorname{Gal}(K/\mathbb{Q})\rvert=8.
$$

再算扩张次数。注意每一步添加的平方根都不在前一个域里（$\mathbb{Q}(\sqrt2,\sqrt3)$ 的二次子域只有 $\mathbb{Q}(\sqrt2)$、$\mathbb{Q}(\sqrt3)$、$\mathbb{Q}(\sqrt6)$，不含 $\sqrt5$），于是每个 $[F_{i+1}:F_i]=2$：

$$
[K:\mathbb{Q}]=[K:\mathbb{Q}(\sqrt2,\sqrt3)]\cdot[\mathbb{Q}(\sqrt2,\sqrt3):\mathbb{Q}]=2\cdot 4=8.
$$

于是 $\lvert\operatorname{Gal}(K/\mathbb{Q})\rvert=[K:\mathbb{Q}]$，$K/\mathbb{Q}$ 是 Galois 扩张。

**推论 16.6.5**

1. 每一个有限扩张 $K/F$ 都被包含在某个 Galois 扩张之中；
2. 若 $K/F$ 是 Galois 扩张，$L$ 是中间域，则 $K/L$ 也是 Galois 扩张，且 $\operatorname{Gal}(K/L)$ 是 $\operatorname{Gal}(K/F)$ 的子群。

下面的定理初步刻画了 Galois 群对根的置换作用，也给出了计算 Galois 群的一种方法。

**定理 16.6.6**　设 $K/F$ 是 Galois 扩张，Galois 群为 $G$，$g\in F[x]$ 在 $K$ 上完全分裂，根为 $\beta_1,\cdots,\beta_r$。则：

1. $G$ 作用在根集 $\{\beta_i\}$ 上；
2. 若 $K$ 是 $g$ 在 $F$ 上的分裂域，则该作用是忠实的，从而 $G$ 嵌入对称群 $S_r$；
3. 若 $g$ 在 $F$ 上不可约，则该作用是传递的；
4. 若 $K$ 是 $g$ 的分裂域且 $g$ 在 $F$ 上不可约，则 $G$ 是 $S_r$ 的传递子群。

### 5.5 Galois 主定理

这是 Galois 理论的核心。

**定理 16.7.1（主定理）**　令 $K$ 是 $F$ 的 Galois 扩张，$G$ 是对应的 Galois 群，则 $G$ 的子群 $H$ 与中间域 $L$ 之间存在对应

$$
H\;\longmapsto\; K^{H},\qquad L\;\longmapsto\;\operatorname{Gal}(K/L),
$$

且两个方向互为逆映射。

**推论 16.7.2**

1. 若 $L,L'$ 是中间域，$H,H'$ 是对应的子群，则 $L\subset L'\Longleftrightarrow H\supset H'$；
2. 对应到 $F$ 的子群是 $\operatorname{Gal}(K/F)$，对应到 $K$ 的子群是平凡子群 $\{1\}$；
3. 若 $L$ 对应 $H$，则 $[K:L]=\lvert H\rvert$，$[L:F]=[G:H]$。

**推论 16.7.3**　有限 Galois 扩张 $K/F$ 只有有限多个中间域。

若已知中间域 $L$，什么时候 $L/F$ 也是 Galois 扩张？

**定理 16.7.5**　令 $K/F$ 是 Galois 扩张，$G$ 是其 Galois 群，$L$ 是与子群 $H$ 对应的不动域。则 $L/F$ 是 Galois 扩张当且仅当 $H$ 是 $G$ 的正规子群，此时

$$
\operatorname{Gal}(L/F)\cong G/H.
$$

### 5.6 分圆域与正 17 边形尺规作图

至此已经能看出，Galois 理论把群、域、线性代数与多项式可解性串到了一起。接下来把注意力集中到最简单的方程 $x^n-1=0$。

忽略 $x=1$ 这个根，考虑

$$
f(x)=\frac{x^n-1}{x-1}=x^{n-1}+\cdots+x+1.
$$

由欧拉公式，$\zeta_n=e^{2\pi i/n}$ 是 $f(x)=0$ 的根，称 $\mathbb{Q}(\zeta_n)$ 为**分圆域**。由于 $\mathbb{Q}(\zeta_n)$ 是 $x^n-1$ 在 $\mathbb{Q}$ 上的分裂域，由定理 16.6.4，$\mathbb{Q}(\zeta_n)/\mathbb{Q}$ 是 Galois 扩张。它的次数是多少？

若 $\zeta_n$ 是本原单位根，联系前文“循环群的生成元”中的计算可以证明

$$
\operatorname{Gal}(\mathbb{Q}(\zeta_n)/\mathbb{Q})\cong(\mathbb{Z}/n\mathbb{Z})^{\times},\qquad [\mathbb{Q}(\zeta_n):\mathbb{Q}]=\varphi(n).
$$

遗憾的是，Artin 没有讨论这个一般情形，只处理了 $n=p$ 为素数的情况：

**命题 16.10.2**

1. 令 $p$ 是素数，$\zeta=e^{2\pi i/p}$，则 $\operatorname{Gal}(\mathbb{Q}(\zeta)/\mathbb{Q})$ 是阶为 $p-1$ 的循环群，且 $\operatorname{Gal}(\mathbb{Q}(\zeta)/\mathbb{Q})\cong\mathbb{F}_p^{\times}$；
2. 对 $F'\subset\mathbb{C}$，$\operatorname{Gal}(F'(\zeta)/F')$ 是循环群。

关于分圆域的中间域，Artin 给出了：

**定理 16.10.12**　令素数 $p>2$，$L$ 是 $\mathbb{Q}(\zeta_p)$ 中包含的 $\mathbb{Q}$ 的二次扩张，则

$$
L=\begin{cases}\mathbb{Q}(\sqrt p),& p\equiv1\pmod 4,\\[2pt] \mathbb{Q}(\sqrt{-p}),& p\equiv3\pmod 4.\end{cases}
$$

Artin 没有给出证明（可参考 Milne 的 ANT 讲义第 142 页，或熟悉数论的读者可以用高斯和来证），只用 $p=17$ 与 $p=11$ 两个例子说明：前者对应高斯用尺规构造正 17 边形，后者说明正 11 边形不能尺规作图。

这一点可以不太严格地“猜”出来：$17-1=2^4$，而 $11-1=2\times5$。两者都含有一个二次扩张，但 $\mathbb{Q}(\zeta_{11})$ 相比 $\mathbb{Q}(\zeta_{17})$ 还多出一个五次扩张，意味着要面对一个五次方程——这超出了尺规作图的能力。

把正 11 边形的情形算清楚。$\mathbb{F}_{11}^{\times}=\langle2\rangle$，故 $\operatorname{Gal}(\mathbb{Q}(\zeta_{11})/\mathbb{Q})$ 由 $\sigma:\zeta\mapsto\zeta^2$ 生成，$\sigma$ 的阶为 $10$。取子群

$$
H_1=\langle\sigma^2\rangle\ (\text{阶 }5),\qquad H_2=\langle\tau\rangle,\ \tau:\zeta\mapsto\zeta^{-1}\ (\text{阶 }2).
$$

$\tau$ 作用在 $\{\zeta,\cdots,\zeta^{10}\}$ 上的轨道是 $\{1,-1\},\{2,-2\},\{3,-3\},\{4,-4\},\{5,-5\}$，对应的不变量为

$$
\alpha_i=\zeta^{i}+\zeta^{-i},\qquad i=1,\cdots,5.
$$

记 $\alpha=\alpha_1$，由 $\zeta+\zeta^{-1}=\alpha$ 可以递推

$$
A_1=\alpha,\quad A_2=\alpha^2-2,\quad A_3=\alpha^3-3\alpha,\quad A_4=\alpha^4-4\alpha^2+2,\quad A_5=\alpha^5-5\alpha^3+5\alpha,
$$

其中 $A_i=\zeta^i+\zeta^{-i}$。再利用 $\sum_{i=1}^{5}A_i+1=0$，得到 $\alpha$ 的极小多项式

$$
f(x)=x^5+x^4-4x^3-3x^2+3x+1.
$$

另一方面，$\sigma^2$ 把 $\alpha_i$ 按 $i\mapsto 4i$ 置换，形成一个 $5$-循环 $(1,4,5,2,3)$，所以 $f$ 的 Galois 群是五阶循环群，$f(x)=0$ 是根式可解的（具体求根过程可看[这个视频](https://www.bilibili.com/video/BV12h411b76b/)；用高斯和的解法见[这份讲义](https://people.reed.edu/~jerry/332/30kummer.pdf)）。

**定理 16.10.13（Kronecker–Weber）**　$\mathbb{Q}$ 的每一个阿贝尔扩张都被包含在某个分圆域 $\mathbb{Q}(\zeta_n)$ 之中。

Artin 同样没有给出证明，常见的证明需要类域论的进阶知识，可参考 [Milne 的 CFT 讲义](https://www.jmilne.org/math/CourseNotes/CFT.pdf) 1.4 节，或 [MIT 18.785 的讲义](https://math.mit.edu/classes/18.785/2021fa/LectureNotes20.pdf)。

### 5.7 Galois 群的计算

分圆域的 Galois 群最好算。在 §16.8、§16.9 中，Artin 还计算了三次与四次方程的 Galois 群。

**定理 16.8.5**　令 $K$ 是 $F$ 上不可约三次多项式 $f$ 的分裂域，判别式为 $D$，$G=\operatorname{Gal}(K/F)$。则

1. 若 $D$ 是 $F$ 中的完全平方数，则 $[K:F]=3$，$G=A_3$；
2. 若 $D$ 不是完全平方数，则 $[K:F]=6$，$G=S_3$。

**命题 16.9.5**　令 $G$ 是不可约四次多项式 $f$ 的 Galois 群。则

1. 若 $D$ 是完全平方数，则 $G$ 是 $A_4$ 或 $D_2$；
2. 若 $D$ 不是完全平方数，则 $G$ 是 $S_4$、$D_4$ 或 $C_4$。

### 5.8 求根公式与 Kummer 扩张

对应 §16.11。

**定理 16.11.1**　令 $F$ 是 $\mathbb{C}$ 的子域，包含 $p$ 次单位根 $\zeta=e^{2\pi i/p}$（$p$ 为素数）。若 $K/F$ 是 $p$ 次 Galois 扩张，则在 $F$ 上添加一个元素 $\beta$ 即可生成 $K$，其中 $\beta^p\in F$。

这样的扩张称为 **Kummer 扩张**。借助 Kummer 扩张与 Lagrange 预解式，可以推出三次方程的求根公式。这部分 Artin 写得不算详细，条理也有点乱，建议结合 Dummit 一起读。

### 5.9 五次方程何时根式可解

对应最后一节 §16.12。

回到命题 16.12.2。以分圆扩张为例：方程 $x^{17}-1=0$ 是根式可解的，对应的扩张链为

$$
\mathbb{Q}\subset L_1\subset L_2\subset L_3\subset\mathbb{Q}(\zeta_{17}),
$$

其中 $L_1=\mathbb{Q}(\sqrt{17})$，且每一步的次数都是 $2$。

也并非所有五次方程都根式不可解。例如 $x^5-1=0$，除 $x=1$ 外可以用根式写出一个复根

$$
\zeta_5=\frac14\left(-1+\sqrt5+i\sqrt{2\sqrt5\,(1+\sqrt5)}\right),
$$

其余复根由 $\zeta_5$ 的幂给出。

真正不可解的条件来自 Galois 群：

**定理 16.12.4**　令五次多项式 $f$ 是 $\mathbb{C}$ 的子域 $F$ 上的不可约多项式，若其 Galois 群 $G$ 是 $A_5$ 或 $S_5$，则 $f$ 的根在 $F$ 上不可解。

**推论 16.12.6**　令 $f(x)$ 是 $\mathbb{Q}$ 上的五次不可约多项式。若 $f$ 有五个实根，则其 Galois 群是 $S_5$，此时 $f(x)=0$ 的根在 $\mathbb{Q}$ 上不可解。

具体例子：$x^5-16x+2=0$ 的根在 $\mathbb{Q}$ 上根式不可解。

反过来，有些看起来不可解的五次方程其实可解，例如 $x^5+20x+32=0$，解法见[这个回答](https://www.zhihu.com/question/457898479/answer/2474204869)。

如果对解析解有执念，还可以换到函数域上解五次方程——借助超几何函数或椭圆函数（可能是因为它们能参数化代数曲线），相关资料见 [Bring radical](https://en.wikipedia.org/wiki/Bring_radical) 与[这个回答](https://www.zhihu.com/question/24239308/answer/128638165)。

## 六、国内外考试与竞赛中的例题

下面这些题目都没有超出 Artin 这本书的范围，可以用来检验自己是否真的把书读进去了。

### 6.1 CMC 决赛

第十五届 CMC（中国大学生数学竞赛）决赛，数学高年级组第 10 题：

> 设 $p$ 为素数，$n$ 是正整数，有限群 $G$ 的阶为 $p^n$。求证：对任意 $0\le k\le n$，$G$ 有 $p^k$ 阶正规子群。

### 6.2 清华 CACA

2024 年 12 月 CACA 第 11 题：

> 设 $S_6$ 为 $6$ 元对称群，称 $x,y\in S_6$ 是共轭的，如果存在 $\sigma\in S_6$ 使 $y=\sigma x\sigma^{-1}$。设 $x\in S_6$ 是 $2$ 阶元，则与 $x$ 共轭的元素个数的所有可能值之和为？

### 6.3 Putnam

题目与解答见 [Putnam 官网](https://maa.org/putnam/)。

线性代数题（2023 B6）：

> Let $n$ be a positive integer. For $i,j\in\{1,2,\cdots,n\}$, let $s(i,j)$ be the number of pairs $(a,b)$ of nonnegative integers satisfying $ai+bj=n$. Let $S$ be the $n\times n$ matrix whose $(i,j)$-entry is $s(i,j)$; compute $\det S$.

这题可以用数学归纳法，也可以用矩阵分解的技巧。

与第 13 章（二次域）有关的一题（2023 A4）：

> Let $v_1,\cdots,v_{12}$ be unit vectors in $\mathbb{R}^3$ from the origin to the vertices of a regular icosahedron. Show that for every vector $v\in\mathbb{R}^3$ and every $\epsilon>0$, there exist integers $a_1,\cdots,a_{12}$ such that $\lVert a_1v_1+\cdots+a_{12}v_{12}-v\rVert<\epsilon$.

### 6.4 丘成桐大学生数学竞赛

2023 年个人全能赛：

> (1) Express the quotient ring
> $$\mathbb{Z}[x_1,x_2,x_3]/(x_1x_2+x_3^2-2)$$
> as $\mathbb{Z}[x_1,\cdots,x_n]/(f_1,\cdots,f_m)$ for some integers $n,m$ such that for all $i$: (a) $f_i$ are square-free; (b) $\deg f_i\le2$; (c) all coefficients of $f_i$ equal $1$.
> (2) Can every quotient ring $\mathbb{Z}[z_1,\cdots,z_k]/I$ be expressed in this form?

### 6.5 阿里巴巴全球数学竞赛

2024 年，代数和数论赛道决赛第 1 题：

> 设 $\operatorname{Mat}_2(\mathbb{Z})$ 为 $2\times2$ 整系数矩阵环，$R$ 为其子环
> $$R=\left\{\begin{pmatrix}a&b\\c&d\end{pmatrix}\in\operatorname{Mat}_2(\mathbb{Z})\ \middle|\ a\equiv d\equiv0\pmod{2024}\right\}.$$
> 通过 $\operatorname{Mat}_2(\mathbb{Z})$ 在 $V:=\mathbb{Q}^2$ 上的自然左作用，把 $V$ 看成左 $R$-模。$V$ 中的一个 $R$-格是指一个左 $R$-子模 $L\subset V$，使得 $L$ 作为 $\mathbb{Z}$-模有限生成，且 $L\otimes_{\mathbb{Z}}\mathbb{Q}=V$。两个 $R$-格等价，如果它们作为左 $R$-模同构。求 $V$ 中 $R$-格等价类的个数（有限或无限），并证明你的答案。

### 6.6 国内外名校博资考

Artin 是本科教材，但其中的知识点足以覆盖一些博资考里的抽象代数题。博资考与竞赛不太一样：有些题目是出题老师“送温暖”的，问得比较直接。

**Harvard 博资考**（2024 年 9 月 3 日，Day 1 第 4 题，综合性很强）：

> 令 $k_0=\mathbb{Z}/p\mathbb{Z}$，$k$ 是包含 $k_0$ 的代数闭域。固定 $a\in k$，令 $P(X)=X^{p^2}+aX^p+X$，$K=k(y)$ 为单变量有理函数域。
>
> (a) 证明 $V:=\{x\in k\mid P(x)=0\}$ 是 $k_0$ 上的二维向量空间；
> (b) 令 $F$ 为在 $K$ 上添加 $P(x)=y$ 的一个根得到的扩张，证明 $F/K$ 是 Galois 扩张，且 Galois 群同构于 $V$；
> (c) 求介于 $K$ 与 $F$ 之间的域 $E$ 的个数（不含 $K,F$ 本身）。

**北京大学数院博资考**：

> 证明：$p^n$ 阶有限域是 $\mathbb{Z}/p\mathbb{Z}$ 的 Galois 扩张，且其 Galois 群是有限循环群。

**清华大学求真书院博资考**：

> 题 7：令 $F=\mathbb{Q}\left(\cos\frac{\pi}{15}\right)$。
> (1) 证明 $F/\mathbb{Q}$ 是 Galois 扩张；(2) 求 $\operatorname{Gal}(F/\mathbb{Q})$；(3) 求域扩张链 $\mathbb{Q}=F_0\subset F_1\subset\cdots\subset F_k=F$，使每个 $[F_{i+1}:F_i]$ 为素数。
>
> 题 8：考虑环 $\mathbb{Z}\left[\frac{1+\sqrt{-3}}{2}\right]$。
> (1) 证明它是欧几里得整环；
> (2) 设 $p\ge5$ 为素数，$\alpha$ 是 $\mathbb{F}_p$ 的代数闭包中的元素且 $\alpha^3=-1$，求证 $(\alpha-\alpha^{-1})^2=-3$，并证明 $p$ 在 $\mathbb{Z}\left[\frac{1+\sqrt{-3}}{2}\right]$ 中不可约当且仅当 $p\equiv2\pmod3$。

个人感觉：想搞定阿里竞赛和丘赛，读完 Artin 大概只能让你读懂题目，真正解题还得啃一啃 Dummit。

## 七、总结与结论

### 7.1 关于这本书的优缺点

M. Artin 这本书来自 MIT 课堂的讲义。他本人是一流数学家，家学（父亲是 E. Artin）与师承（博士导师是 Zariski）都很硬，因此他清楚代数里许多定理的源流与动机，知道如何用合适的例子把抽象概念讲清楚，也能驾轻就熟地把这些知识与数学研究关联起来。书里也吸收了同事的帮助：Harold Stark（代表作与类数 1 猜想有关）为书中的数论内容提过建议，Gilbert Strang（MIT 讲线性代数最有名的老师）为线性代数部分提过建议。

同时要记住这是一本本科教材。Artin 自己在序言里也承认：

> Though I've taught algebra for years, various aspects of this book remain experimental, and I would be very grateful for critical comments and suggestions from the people who use it.

正如前面各处指出的，一些不那么常规的定理，这本书并没有给出证明。这也是它被诟病的地方之一。知乎上这位朋友的评价比较中肯：

> 至于 Artin 的 Algebra，我觉得如果让我在本科阶段只能学一本代数书的话，那我会毫不犹豫地选择 Artin。Artin 的书最大的优点是非常注重例子和计算，比如如何利用正规化子计算类方程，以及利用环同构定理计算 $\mathbb{Z}[i]/(a+bi)$ 这种问题就讲了非常多，并且材料也很丰富，从线性代数到李群初步，从交换代数到代数几何初步都有涉及。但是最大的问题是口水话太多，并且书中的很多定义都太特殊了（Artin 书中定义环只定义了交换幺环），如果单纯拿这本书来学抽代不太可能学得很扎实。
>
> —— mrth，[知乎](https://zhuanlan.zhihu.com/p/1248358561)

### 7.2 其他学习资源

- Benedict Gross 在哈佛以 Artin 这本书为底本讲过课，B 站上有视频，最后一节课还讲了 $L$ 函数：[哈佛大学 抽象代数](https://www.bilibili.com/video/BV1Ds41167HE/)；
- 知乎上有知友整理的课程笔记，从[群与子群](https://zhuanlan.zhihu.com/p/615617191)开始；
- 代数和数论方向可以接着读 J. S. Milne 的讲义：FT（域论）、ANT（代数数论）、CFT（类域论），Kronecker–Weber 定理的证明在 CFT 里；
- 也可以看肖梁老师的[课程主页](http://faculty.bicmr.pku.edu.cn/~lxiao/2024fall/2024fall.htm)。其他方向按自己的需求制定学习计划。

### 7.3 Artin 与 Dummit

关于这两本书的比较，math.stackexchange 上有一段常被引用的评价：

> Artin is still much better to learn group theory with. But after that, Dummit takes over the exposition in D & F and the presentation really takes flight. On the other hand, Artin no longer provides the intuitive insight or as extensive a presentation that Dummit provides in very accessible form.

出处：[Comparing Artin with Dummit and Foote](https://math.stackexchange.com/questions/1425961/comparing-artin-with-dummit-and-foote-algebra-text)、[Abstract algebra book recommendations](https://math.stackexchange.com/questions/49253/requesting-abstract-algebra-book-recommendations)。

## 后记

这篇回答构思了很久，终于写完了。写作过程中，我在生活工作里、也在互联网上经历了不少事，对“做学问”这件事有了一些更深入的认识。

对自己而言，我越来越清楚地意识到：虽然身处一个浮躁、众声喧哗的时代，注意力常被各种事情分散，但获取知识的途径比前辈容易了太多。对于学问，能入门固然对得起自己的旨趣；但要提升研究水平与创造水平，就不是小聪明能实现的事了。提升研究水平，底子是天赋，可以人为努力的是态度，能把梦想照进现实的是持之以恒的心态。

行文力求让 Artin 将数论、线性代数、抽象代数贯通起来的风格为读者接受，也力求做到“贯通而不庞杂，贯通而不浅薄”。

希望读到这里的人，无论觉得思维流畅还是觉得本文水平一般，只要有志于攻克本科生水平的代数学，都建议认真读读 Artin 的书，或者更详细的 Dummit，再接着看后续的进阶课程。数学如此宏大，接触了代数学的思维方式之后，真的能看到一种贯通的可能性。

最后，希望大家都能做学问，或至少学自己感兴趣的事物，最终能如韩愈作文一般，达到这样的境界：

> 本深而末茂，形大而声宏，行峻而言厉，心醇而气和，昭晰者无疑，优游者有余。


