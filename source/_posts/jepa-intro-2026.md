---
title: JEPA：不重建像素，在表征空间里预测世界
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
  - AI
  - jepa
  - self-supervised-learning
  - world-model
  - deep-learning
date: 2026-12-14 20:00:00
keywords:
  - JEPA
  - 自监督学习
  - 世界模型
  - I-JEPA
  - V-JEPA
  - LeJEPA
  - 表征学习
description: JEPA（Joint Embedding Predictive Architecture）不在像素或 token 上重建，而是在表征空间里预测目标。本文从 I-JEPA、V-JEPA、V-JEPA 2 讲到 LeJEPA 与 2026 年单细胞、蛋白质上的尝试，并讨论它的用途与局限。
photos:
---

> **一句话** ｜ JEPA 不学习“还原输入”，而是学习“预测另一部分输入的表征”。它把自监督学习的目标从像素级重建挪到了表示空间，也被 Yann LeCun 视为通向世界模型的一条主线。

过去几年，自监督学习大致有三条路：

- **生成式**：遮住一部分输入，让模型把像素、token 或缺失的基因表达重建出来（如 MAE、BEiT）；
- **不变性 / 对比式**：对同一输入做多种增强，让不同视角的嵌入彼此接近（如 SimCLR、BYOL、DINO）；
- **JEPA**：不重建原始输入，也不要求手工定义的视角不变，而是**用一部分输入的表征去预测另一部分输入的表征**。

前两条路大家都熟悉，第三条路由 Yann LeCun 在 2022 年的立场论文 [A Path Towards Autonomous Machine Intelligence](https://openreview.net/forum?id=BZ5a1r-kVsf) 中系统提出，随后由 I-JEPA、V-JEPA、V-JEPA 2 等论文一步步做成了可扩展的模型。本文按“是什么—怎么做—做到了哪—还差什么”的顺序介绍 JEPA，最后单独聊聊它在生物信息学里的机会。

## JEPA 是什么

JEPA 的全称是 **Joint Embedding Predictive Architecture**，中文常译作“联合嵌入预测架构”。注意它是**一类架构**，不是某一个模型。一个典型的 JEPA 有三样东西：

1. **上下文编码器** $f_\theta$：把可见的输入 $x$ 编码成表征；
2. **目标编码器** $f_{\bar\theta}$：把要预测的目标 $y$ 编码成表征；它通常不参与反向传播，权重由上下文编码器做指数滑动平均（EMA）得到；
3. **预测器** $g_\phi$：以上下文表征和额外的条件变量 $z$ 为输入，预测目标的表征。

训练目标可以写成：

$$\min_{\theta,\phi}\ \mathbb{E}_{(x,y)\sim\mathcal{D}}\left[\left\|g_\phi\big(f_\theta(x), z\big)-\mathrm{sg}\big(f_{\bar\theta}(y)\big)\right\|^2\right],\qquad \bar\theta \leftarrow \tau\bar\theta + (1-\tau)\theta$$

其中 $\mathrm{sg}(\cdot)$ 表示 stop-gradient；上式以 L2 损失为例（V-JEPA 等实现会用 L1）。损失完全在**表征空间**里计算，训练时不需要把目标解码回像素或 token。这里的 $z$ 在不同工作里有不同含义：在 I-JEPA 里它是目标块的位置与 mask token，在 LeCun 最初的框架里它是一个潜变量，用来容纳“同一段上下文可能对应多种未来”的不确定性。

一句话概括 JEPA 和联合嵌入（joint embedding）的区别：**联合嵌入学的是“不变性”，JEPA 学的是“可预测性”**。前者希望同一张图的不同裁剪有相同的表征，后者希望从一块图预测另一块图的表征。

## 为什么要在表征空间预测

如果目标是重建，模型就必须为大量不可预测的细节分配容量：一片草叶的位置、雨滴的形状、单细胞测序里的 dropout。这些细节往往是噪声，至少和下游任务无关。

JEPA 的做法是让目标编码器自己决定“什么值得保留”。如果某个信息能从上下文预测出来，它就会进入预测目标；如果预测不出来，它有机会在目标表征里被忽略。这样得到的特征更偏向语义，而不是像素。

代价也很直接：**预测目标本身是学出来的，而且会动**。目标编码器如果坍缩成常数输出，预测器不费吹灰之力就能把损失降到零，整个训练就废了。所以 JEPA 的核心工程问题并不是“预测器够不够大”，而是**如何防止表征坍缩**。

常见的办法有两类：

- **非对称结构**：I-JEPA、V-JEPA 用 EMA 目标编码器加 stop-gradient，让目标不跟着预测器一起“作弊”；
- **显式正则**：VICReg 用方差与协方差正则把嵌入撑开；LeJEPA 提出的 SIGReg 则更进一步，直接约束嵌入接近各向同性高斯分布。

这些方法解决的是同一个问题，但取舍不同。非对称结构简单，却引入了 EMA 衰减率等训练细节；正则方法更“显式”，但需要对分布做假设。2025 年的 LeJEPA 就是后一条路上很重要的一个尝试。

## I-JEPA：一张图切成块

I-JEPA（2023，CVPR）是 JEPA 在图像上的第一个完整实例。它把一张图切成 patch，从中取一个覆盖 85%–100% 区域的 context block，再随机取 4 个面积 15%–20% 的 target block（去掉与 context 重叠的部分），让预测器根据 context 的表征预测目标块的表征。

有几个设计值得注意：

- **目标块要先编码整张图再取**，不是在输入上把目标块遮掉再编码。这保证了目标表征的语义层级；
- **目标块要大**：大块更接近“物体/场景”级别，预测起来更有语义；
- **context 要分布得开**：太集中就退化成插值；
- **不需要手工数据增强**：masking 本身就提供了预测任务的难度。

论文里的消融实验显示，把损失改回像素空间预测会明显拉低线性探测性能；在 16 张 A100 上训练 ViT-H/14 不到 72 小时，ImageNet-1K 线性探测达到 79.3%，448 分辨率的 ViT-H/16 达到 81.1%。

## V-JEPA 与 V-JEPA 2：从图像到视频和规划

**V-JEPA（2024）** 把同样的想法搬到视频：在 200 万段视频上预训练，训练目标是在表征空间预测被 mask 掉的时空块。它不用文本、不用负样本、不用重建，也不依赖预训练图像编码器。冻结骨干后，ViT-H/16 在 Kinetics-400 上达到 81.9%，Something-Something v2 上 72.2%，ImageNet-1K 上 77.9%。

**V-JEPA 2（2025）** 把规模继续推大：使用超过 100 万小时的互联网视频，模型最大到 10 亿参数。它在运动理解（SSv2 top-1 77.3）和人类动作预测（Epic-Kitchens-100 recall-at-5 39.7，比此前最好结果提升 44%）上取得很强表现；把视频编码器与一个 8B 语言模型对齐后，在视频问答上也达到同规模最优（PerceptionTest 84.0，TempCompass 76.9）。

V-JEPA 2 里更值得单独说的一步是 **V-JEPA 2-AC**。它与前面的“预测缺失块”不同：

1. 冻结 V-JEPA 2 的视频编码器；
2. 只用不到 62 小时无标注机器人视频（Droid 数据集）训练一个动作条件预测器；
3. 预测器以历史帧、动作和末端执行器状态为条件，自回归地预测未来帧的表征；
4. 规划时，用基于图像目标的模型预测控制，在潜空间里搜索能把当前状态推向目标状态的动作序列。

作者把 V-JEPA 2-AC 零样本部署到两个实验室的 Franka 机械臂上，完成了抓取和放置任务，没有收集目标环境的数据，也没有任务级训练或奖励。这是“JEPA 作为世界模型”最具体的一次演示。

需要强调的是，**JEPA 本身不是世界模型**。它首先是一个表征学习目标；只有当它被训练成“给定动作，预测未来潜状态”，并且被放进规划循环里，才成为 LeCun 意义上的世界模型的一部分。LeCun 提出的完整图景还包括分层 JEPA（H-JEPA）、代价模块与执行器，这些目前都还没有被完整实现。

## 2025–2026：向更多模态和更干净的目标扩展

这两年 JEPA 的变体很多，比较有代表性的有几条线：

**LeJEPA（2025）** 试图给 JEPA 补上理论。它指出，JEPA 的嵌入如果服从各向同性高斯分布，下游预测风险最小；并据此提出 SIGReg（Sketched Isotropic Gaussian Regularization），用它替代 stop-gradient、EMA、多超参调度等经验技巧。论文声称在 10 多个数据集、60 多个架构上稳定，ViT-H/14 在 ImageNet-1K 线性探测上达到 79%，训练目标只需要一个权衡超参数。需要说明的是，这些是作者自己的大规模实验，理论假设的普适性还需要独立复现来检验。

**LLM-JEPA（2025）** 尝试把 JEPA 用到语言模型。它在 LLM 的微调和预训练中引入 JEPA 式目标，在 NL-RX、GSM8K、Spider、RottenTomatoes 等数据集和多个模型家族上优于标准训练目标。语言是离散符号，很难像图像那样自然地定义“上下文—目标”两视图，所以这条路目前仍是早期探索。

**VL-JEPA（2025）** 把视觉-语言模型的目标从“自回归生成 token”换成“预测目标文本的连续嵌入”。在同等视觉编码器和训练数据的严格对比中，它用少 50% 的可训练参数取得更强表现；推理时只在需要时调用轻量文本解码器，选择性解码在保持性能的同时把解码操作数降到原来的约 1/2.85。分类、检索、判别式 VQA 这些任务可以直接在嵌入空间完成。

**LeWorldModel（2026）** 则试图解决 JEPA 世界模型训练不稳定的问题：它只用两个损失——下一嵌入预测损失和高斯分布正则——就从原始像素端到端稳定训练，模型只有约 1500 万参数，单卡几小时可训完。作者报告它在 2D/3D 控制任务上具备竞争力，规划速度比基于基础模型的世界模型最高快 48 倍。

## 在生物信息学里，JEPA 能做什么

生物数据有一个和图像很像的特点：**观测很稀疏，噪声很大，而且我们关心的往往不是观测本身，而是观测背后的状态**。单细胞 RNA 测序的 dropout 率经常超过 90%；如果训练目标是重建计数，模型很容易把技术噪声当成信号去拟合。JEPA 提供的是另一种选择：不重建计数，而是从部分基因的表达预测整个细胞的嵌入。

**Cell-JEPA（2026）** 就是这么做的。它从部分基因观测预测细胞级嵌入，迫使模型学习对 dropout 稳健的特征。在零样本细胞类型聚类上，它的 AvgBIO 为 0.72，scGPT 为 0.53，相对提升 36%。但论文也诚实指出：在单细胞系的扰动预测中，它改善了绝对状态重建，却没有改善效应量估计。也就是说，表征学习和扰动建模解决的是两个互补的问题。

**ProteinJEPA（2026）** 则把 JEPA 用于蛋白质语言模型。它不是用 JEPA 取代掩码语言建模（MLM），而是把两者相加：在 MLM 之外，增加一个余弦损失，从完整序列预测教师模型半深度的隐藏状态。在 19 个任务、ESM2-35M/150M 和 3 个随机种子下，MLM+JEPA 在 114 组计算量匹配的对比中赢下 78 组、步数匹配赢下 76 组；在结构和同源性敏感任务上的中位提升为 +0.0106，高于其他任务的 +0.0041。但**只用 JEPA 训练会让下游性能崩溃**，而且从随机初始化开始训练时收益更小、跨种子不稳定。作者的结论很明确：JEPA 是 MLM 的补充，不是替代。

这和[虚拟细胞的世界模型](/2026/11/30/virtual-cell-world-model-2026/)那篇讨论的是同一个方向：我们真正想要的是一个能表示细胞状态、并且能预测状态如何随干预演化的系统。JEPA 提供了一种训练这种表示的目标，但“能表示”离“能推演、能规划”还有距离。

## 局限与争议

JEPA 很优雅，但现在还不能把它当成通用解。几个真实的限制：

1. **不是生成模型**。训练时没有解码器，不能直接生成像素或序列；需要稠密输出时，往往还要加解码器或任务头。
2. **证据主要来自线性/注意力探针**。冻结骨干后训练一个线性分类器或轻量注意力头，测的是表征的可分性，不等于模型具备任务能力。
3. **规划演示的适用范围有限**。V-JEPA 2-AC 是固定相机下的桌面机械臂、短时抓取放置任务；长程规划、复杂环境、多任务泛化都还没有被证明。
4. **“世界模型”的说法容易被过度解读**。V-JEPA 2 证明了特定物理预测和规划任务可行，不支持“模型已经理解了世界”这样的强结论。
5. **坍缩防治仍有大量经验成分**。LeJEPA 的理论很漂亮，但它对分布和架构的假设还需要更多独立工作检验。
6. **JEPA-only 未必更好**。ProteinJEPA 的结果提醒我们：在某些模态里，潜空间预测会和原有目标互补，而不是取代它。

还有一个更根本的问题：**应该预测什么？** 目标编码器是学出来的，它可能系统性地丢掉对某些下游任务很重要、但难以从上下文预测的细节——比如稀有变异、蛋白的细微构象变化、细胞状态里的低频亚群。JEPA 的“语义”是对预测任务而言的语义，不一定是对生物学问题而言的语义。

## 结语

JEPA 的核心赌注其实很简单：**对于理解世界，预测表征可能比重建输入更接近我们真正想要的东西**。它放弃了生成式模型对像素级细节的执着，也绕开了对比学习对数据增强的依赖，把“预测”从输入空间搬到了表示空间。

从 I-JEPA 到 V-JEPA 2，再到 LeJEPA、LLM-JEPA、VL-JEPA、Cell-JEPA、ProteinJEPA，这条路线在三年里扩展得很快。但它是否真能成为通向通用智能的主干，现在没有人能下结论。对做生物数据的人来说，更务实的态度或许是：**把 JEPA 当作工具箱里的一个新目标函数，而不是一个必须取代重建的答案**。

## 参考文献

- LeCun Y. *A Path Towards Autonomous Machine Intelligence*. OpenReview, 2022. [链接](https://openreview.net/forum?id=BZ5a1r-kVsf)
- Assran M, Duval Q, Misra I, et al. *Self-Supervised Learning from Images with a Joint-Embedding Predictive Architecture* (I-JEPA). CVPR 2023. [arXiv:2301.08243](https://arxiv.org/abs/2301.08243)
- Bardes A, Garrido Q, Ponce J, et al. *Revisiting Feature Prediction for Learning Visual Representations from Video* (V-JEPA). 2024. [arXiv:2404.08471](https://arxiv.org/abs/2404.08471)
- Assran M, Bardes A, Fan D, et al. *V-JEPA 2: Self-Supervised Video Models Enable Understanding, Prediction and Planning*. 2025. [arXiv:2506.09985](https://arxiv.org/abs/2506.09985)
- Balestriero R, LeCun Y. *LeJEPA: Provable and Scalable Self-Supervised Learning Without the Heuristics*. 2025. [arXiv:2511.08544](https://arxiv.org/abs/2511.08544)
- Huang H, LeCun Y, Balestriero R. *LLM-JEPA: Large Language Models Meet Joint Embedding Predictive Architectures*. 2025. [arXiv:2509.14252](https://arxiv.org/abs/2509.14252)
- Chen D, Shukor M, Moutakanni T, et al. *VL-JEPA: Joint Embedding Predictive Architecture for Vision-language*. 2025. [arXiv:2512.10942](https://arxiv.org/abs/2512.10942)
- Maes L, Le Lidec Q, Scieur D, LeCun Y, Balestriero R. *LeWorldModel: Stable End-to-End Joint-Embedding Predictive Architecture from Pixels*. 2026. [arXiv:2603.19312](https://arxiv.org/abs/2603.19312)
- ElSheikh A, Wang R, Wu W, et al. *Cell-JEPA: Latent Representation Learning for Single-Cell Transcriptomics*. 2026. [arXiv:2602.02093](https://arxiv.org/abs/2602.02093)
- Ofer D, Shahaf D, Linial M. *ProteinJEPA: Latent prediction improves protein language model pretraining*. 2026. [arXiv:2605.07554](https://arxiv.org/abs/2605.07554)
