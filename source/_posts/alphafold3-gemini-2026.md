---
title: 谷歌深夜放大招！AlphaFold3史诗级加强！（转载）
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: 'https://github.com/Landau1994'
authorAbout: 'https://github.com/Landau1994'
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - others
tags:
  - note
  - AI
  - AlphaFold
  - protein-structure
date: 2026-12-16 09:30:00
keywords:
  - AlphaFold 3
  - Gemini 4
  - 蛋白质结构预测
  - CASP17
  - 同源序列
  - 多序列比对
  - BioTender
description: 转载 BioTender《谷歌深夜放大招！AlphaFold3史诗级加强！》：谷歌用 Gemini 4 为 AlphaFold 3 整理同源序列与参考结构，15 个 CASP17 目标的平均 TM-score 从 0.66 提升至 0.84。
photos: /figure/posts/alphafold3-gemini-2026/cover.webp
---

![](/figure/posts/alphafold3-gemini-2026/cover.webp)

> **转载** ｜ 原文：[谷歌深夜放大招！AlphaFold3史诗级加强！](https://mp.weixin.qq.com/s/JIjMwGz4z5WLfI7EwGtI7w) ｜ 公众号：BioTender ｜ 作者：Max ｜ 2026-12-16

原文文字与图片版权归 BioTender 及作者所有，本文仅作学习存档；如涉版权问题请联系删除。

![BioTender Daily Papers](/figure/posts/alphafold3-gemini-2026/fig01.webp)

文 / Max · BioTender

![谷歌深夜放大招！AlphaFold3史诗级加强！](/figure/posts/alphafold3-gemini-2026/fig02.webp)

谷歌在新报告里放了两张图，画的是褐藻里的同一种酶。两张图中，灰色的螺旋都是实验测出的结构。左图里，模型预测的橙色螺旋和灰色的错开了一大截。到了右图，**蓝色的螺旋几乎把灰色的盖住了。**

两张图都用 AlphaFold 3 做预测，**谷歌沿用了同一套模型权重。** 右图多了一道工序。Gemini 找来一批和这种酶有亲缘关系的蛋白质，把它们的氨基酸序列整理好，交给 AlphaFold 3 参考。

![灰色为实验测出的结构。彩色结构越接近灰色，预测与实验越吻合（图源：Google Antigravity，结构报告案例 1）](/figure/posts/alphafold3-gemini-2026/fig03.webp)

北京时间 12 月 16 日凌晨 1 点半，谷歌公布了 Gemini 4 参与多项科学研究的结果。这两张图出自其中一份蛋白质结构预测报告。**在 15 个有实验结构可供对照的目标上，谷歌报告的平均 TM-score 从 0.66 提高到 0.84。**

## 褐藻里的 9 条序列

这种酶叫萜烯合酶 5AT，褐藻用它来合成天然产物。在蛋白质结构预测比赛 CASP17 里，它的编号是 T1331。研究人员用 TM-score 衡量预测的整体形状和实测结构有多像。满分是 1。**开头那两张图，左边得了 0.40，右边得了 0.98。**

![谷歌同日公布多项科学研究进展（图源：Google DeepMind，Gemini 4 科学研究总览）](/figure/posts/alphafold3-gemini-2026/fig04.webp)

预测一种蛋白质的形状，为什么还要看它的亲戚？一条氨基酸链折叠起来，**原本沿着链条隔得很远的两个位置，在空间里可能正好挨着。** 对照一批有亲缘关系的蛋白质，如果一个位置的氨基酸发生变化，另一个位置也常常跟着变，模型就多了一条判断它们在空间里是否靠近的线索。

研究人员把许多条相关序列排在一起，让相应的位置上下对齐。这叫作**多序列比对**。常用数据库收录的褐藻蛋白质序列比较少。这一次，默认搜索只找到了少量片段，每段覆盖的长度都不到这种酶的三成。

![褐藻萜烯合酶 5AT 的参考序列（图源：BioTender 根据谷歌结构报告案例 1 整理）](/figure/posts/alphafold3-gemini-2026/fig05.webp)

Gemini 在褐藻的基因组和测序资料里找到了 **9 条不同的褐藻同源序列**。谷歌报告说，补上这批资料后，AlphaFold 3 在第一轮预测中给出了很高的置信度。后续搜索又找到了 500 多条亲缘关系更远的序列。**图中 0.98 的得分，来自补充了这些资料之后的最终预测。**

换到另一个目标 T2417，资料一下子多了起来。这种蛋白质由三个相同的亚基组成。最初就搜到了几千条序列，其中约 96% 是短片段。**AlphaFold 3 把两端的形状都预测得比较准，连接两端的地方却扭了个角度。**

![比较两幅图中间的连接处，可以看到两端相对朝向的变化（图源：Google Antigravity，结构报告案例 3）](/figure/posts/alphafold3-gemini-2026/fig06.webp)

Gemini 整理后留下了 778 条不同的序列，里面的短片段约占 47%。团队还更新了用来参考的已知结构。**这一次，三个亚基伸出的长臂在相邻亚基之间交错排列，整体得分从 0.64 提高到 0.97。**

## 15 个目标里，10 个达到 0.90

这些蛋白质来自 2026 年 CASP17 的困难蛋白质和复合物组。**谷歌团队在比赛截稿后、实验结构公布前完成了预测，没有正式参赛。** 到 11 月 29 日，已有 15 个目标公开了实验测得的原子坐标，团队据此核对预测结果。

![灰柱为比赛公布的基准结果，蓝紫色柱为 Gemini 辅助的结果。H2424 的基准组标为未提交（图源：Google Antigravity，结构报告图 1）](/figure/posts/alphafold3-gemini-2026/fig07.webp)

谷歌用大赛公布的 AlphaFold 3 基准结果作对照。按谷歌采用的标准，TM-score 达到 0.90，就归入整体形状接近实验结果的一组。**基准结果中有 5 个目标达到这个分数。加入 Gemini 后，有 10 个目标达到 0.90 或更高。**

不同蛋白质的变化幅度不一样。比如 T2406，由两条相同的蛋白质链组成。**原来的得分已经有 0.86，加入 Gemini 后是 0.98。** 谷歌在报告里提到，对那些相关序列很丰富、AlphaFold 3 本来就很有把握的蛋白质，采用这套做法带来的提升通常较小。

![T2406 的两条蛋白质链组成一个二聚体（图源：Google Antigravity，结构报告案例 6）](/figure/posts/alphafold3-gemini-2026/fig08.webp)

## 17 个亚基围成的环

谷歌还单独展示了一个编号为 T2404 的蛋白质复合物。它由 17 个相同的亚基组成，一共有 4471 个氨基酸残基。**直接预测整个复合物时，AlphaFold 3 给出了一段弯曲的弧，两端之间留着一个缺口。**

这次，两种预测用的是同一份序列比对资料。**Gemini 让 AlphaFold 3 先预测其中 4 个亚基构成的一小段。** 按照这一段的弯曲角度和相邻亚基的位置关系，团队得到了右图里闭合的圆环。

![中间深蓝色的部分由 4 个亚基组成，右边是 17 个亚基的组装预测（图源：Google Antigravity，结构报告图 2）](/figure/posts/alphafold3-gemini-2026/fig09.webp)

圆环下方的数字和前面的 TM-score 含义不同。这里用的是 pLDDT，表示模型对局部结构有多大把握，满分为 100。**两幅完整结构图的平均置信度分别是 71.2 和 87.7。** 谷歌发文时，这个复合物的实验结构还没有公开，因此它单独列在前面 15 个目标之外。

## 在实验室里测酶的反应速度

同一晚，谷歌还公布了另一项研究。**研究人员在实验室测试了 Gemini 4 参与设计的 800 多个酶样本，覆盖三类反应。** 其中两类由酯酶催化，一类用来做标准测试，另一类涉及塑料添加剂 DEHP 的分解。

![谷歌另一项研究用实验测量了不同酶的催化活性（图源：Google Antigravity，酶研究报告题图）](/figure/posts/alphafold3-gemini-2026/fig10.webp)

第三类反应用到的是 Rubisco。植物在光合作用中靠这种酶把二氧化碳里的碳固定下来。**谷歌这次选用的是细菌里的 Rubisco，它由两个亚基组成。** 植物里常见的 Rubisco 则有 16 个亚基。

研究人员测量了这种酶固定二氧化碳的速度。**第一批 224 个设计里，约 89% 测到了活性。其中反应最快的一个，催化速率达到了这种细菌天然酶的 1.37 倍。**

**原文与图片来源**

- Google Antigravity · [蛋白质结构预测](https://antigravity.google/blog/gemini-extends-protein-structure-prediction/)
- Google DeepMind · [Gemini 4 科学研究总览](https://blog.google/innovation-and-ai/models-and-research/google-deepmind/gemini-4-accelerating-science/)
- Google Antigravity · [酶研究与实测数据](https://antigravity.google/blog/exploring-enzyme-sequence-structure-space-with-gemini/)

![BioTender 全平台关注](/figure/posts/alphafold3-gemini-2026/fig11.webp)
