---
title: 周沛劼团队获全球虚拟胚胎挑战赛第一名（转载）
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
  - virtual-cell
date: 2026-12-14 20:40:00
keywords:
  - 周沛劼
  - 虚拟胚胎挑战赛
  - NeurIPS 2026
  - 虚拟细胞
  - 单细胞
  - AI4Science
description: 转载 PKUCQB《周沛劼团队获全球虚拟胚胎挑战赛第一名》：北京大学周沛劼团队在 NeurIPS 2026 虚拟胚胎挑战赛中，以 219.67 分获人类团队赛道第一，并介绍其从虚拟细胞到虚拟胚胎的方法积累。
photos: /figure/posts/pku-virtual-embryo-2026/cover.webp
---

![](/figure/posts/pku-virtual-embryo-2026/cover.webp)

> **转载** ｜ 原文：[周沛劼团队获全球虚拟胚胎挑战赛第一名](https://mp.weixin.qq.com/s/jZ-Z8j_FdLExNZHm9Ymw3w) ｜ 公众号：PKUCQB ｜ 2026-12-14

原文文字与图片版权归公众号「PKUCQB」所有，本文仅作学习存档；如涉版权问题请联系删除。

2026年12月12日，NeurIPS 2026官方竞赛虚拟胚胎挑战赛（Virtual Embryo Challenge）在亚特兰大正式公布最终获奖名单。在北京大学国际机器学习研究中心周沛劼研究员指导下，数学科学学院博士生张振毅、定量生物学中心博士生王子涵与化学与分子工程学院博士生周雨涛组成的Bat团队，**以219.67分获得人类团队赛道（Human Team）第一名。**

![图1｜NeurIPS 2026虚拟胚胎挑战赛专题研讨会现场公布人类赛道最终获奖名单](/figure/posts/pku-virtual-embryo-2026/fig01.webp)

**一场关于生命如何发育的全球挑战赛**

本届虚拟胚胎挑战赛由NeurIPS、斯坦福大学、哈佛大学、加州大学圣迭戈分校、卡内基梅隆大学等多家机构合作组织，并获得Laude Institute支持。赛事吸引了麻省理工学院、牛津大学等全球数百支高校、科研机构、以及大模型和生物医学技术企业团队参与，设有人类团队与AI智能体两条赛道。两条赛道共用相同的隐藏测试数据和评分标准，分别评奖，直接检验不同建模思路对胚胎发育过程的预测能力。

![图2｜虚拟胚胎挑战赛官网主页（https://virtualembryo.ai/challenge）](/figure/posts/pku-virtual-embryo-2026/fig02.webp)

比赛依托覆盖小鼠胚胎11个发育时间点、约100万个细胞的多模态单细胞与空间转录组数据，围绕胚胎发育提出了三个直观却颇具挑战的问题：

- **细胞接下来会变成什么？** 依据早期观测，预测两天后心脏的细胞组成与基因表达（任务一）。
- **细胞会出现在三维空间的什么位置？** 同时预测细胞的基因表达与三维空间坐标，涵盖胚胎插值与心脏外推两项评测（任务二）。
- **基因敲除会带来什么改变？** 在缺少目标突变体训练数据的条件下，预测β-catenin条件敲除后胚胎的分子状态与三维结构变化（任务三）。

这类任务的难点在于，现有的单细胞和空间转录组测序都会破坏样本。实验只能在不同胚胎上采集离散时刻的静态切片，无法对同一枚胚胎连续追踪。模型必须从彼此独立的快照里摸清发育规律，再去推演尚未观测到的状态。

**团队的方案**

经过赛后复核与公示，组委会在研讨会现场确认了最终获奖名单。团队在四个隐藏测试榜上均明显高于基线，以219.67分位列人类团队赛道第一（同时超过最终公布的自动化Agent赛道各团队得分），并受邀通过预录报告视频在专题研讨会上分享获奖方案。

![图3｜NeurIPS 2026虚拟胚胎挑战赛官方最终获奖榜单（https://virtualembryo.ai/challenge/leaderboard）](/figure/posts/pku-virtual-embryo-2026/fig03.webp)

在胚胎发育过程中，细胞类型比例、胞内基因表达和三维组织形态会同时变化；不同实验的解剖取材范围有大有小，胚胎在三维空间里的朝向也互不相同。如果使用常规连续神经网络解码器从头重建单细胞表达谱，真实数据中原本清晰的生物学零值和基因协同结构往往会被抹平。

为此，团队选择了更贴近实测数据本身的路径：直接以官方实测细胞为起点，在整数分子计数空间和对齐后的三维坐标系中推演后续演化。做心脏外推时，团队先将心腔血细胞、周边非心脏组织与真正的心脏核心区分开，避免取材范围和血细胞比例波动掩盖心肌本身的成熟方向；三维心脏预测同样先从E10.5胸腔切片中分离出完整的心脏核心，再拟合生长尺度。

在三维整胚插值任务中，团队先在三维空间内做保持左右手性的刚体旋转对齐，消除不同样本摆放角度的差异，再用最优传输匹配细胞位置，并按空间区域保留未改动的实测单细胞表达谱。其余外推任务则结合二项稀疏抽样与同亚型近邻计数更新，留住单细胞的真实稀疏结构。

面对β-catenin条件敲除任务，团队结合该基因缺失引发第二心场发育受损与心脏环化停滞的生物学机制，用较早发育阶段的野生型状态近似发育迟缓，并在相关谱系中定向下调Wnt通路基因，让扰动预测回到正确方向。

![图4｜NeurIPS 2026专题研讨会现场播放团队报告视频（左为现场主持人，右为团队预录报告画面）](/figure/posts/pku-virtual-embryo-2026/fig04.webp)

**从虚拟细胞到虚拟胚胎：团队的系列工作积累**

支持团队此次虚拟胚胎挑战赛中的核心思路，是在鄂维南院士指导下，中心周沛劼研究员、李铁军教授以及张磊教授等团队近年来开展紧密合作，扎根应用数学的基本思想并结合前沿AI技术，围绕动态AI虚拟细胞与虚拟组织持续积累的方法体系。针对不同时间点空间切片坐标系不一致的问题，团队开发了时空动力学方法**stVCR（Nature Methods 2026）**，并进一步发展了水平流匹配方法**Horizon**，在动力学建模中主动剥离组织整体的平移和旋转，只学习组织内部的真实形变，这也直接启发了此次三维整胚的手性对齐设计。

围绕更一般的细胞与组织动态建模，周沛劼研究员团队还陆续发展了多细胞相互作用动力学模型**CytoBridge**，通过非平衡平均场薛定谔桥将邻域配体-受体信号通信显式引入时空演化；提出谱系约束流匹配框架**PhyloFM**，将发育树、克隆条形码和CRISPR等异构谱系记录统一转化为拓扑约束，同步推断细胞输运与命运分支；并开发科学智能体**CellCompass**，结合模块化动力学引擎，可根据新的单细胞实验模态自主组合、改写并核验数学模型。

借由这次虚拟胚胎挑战赛的检验，机器学习中心团队也将继续把离散单细胞保真与三维连续动力学结合起来，推动数字生命模型从单细胞进一步走向组织、器官和完整生物体。

**赛事与相关论文**

[1] Virtual Embryo Challenge (NeurIPS 2026 Competition). 官方最终榜单：<https://virtualembryo.ai/challenge/leaderboard>

[2] Wang Z, Li J, Zhang Z, Zhou P. Horizontal Flow Matching for Single-Cell Spatiotemporal Dynamics (Horizon). arXiv, 2026. <https://arxiv.org/abs/2611.24764>

[3] Zhang Z, Wang Z, Tian Q, et al. Virtual dynamics of spatiotemporal single-cell interactions (CytoBridge). bioRxiv, 2026. <https://doi.org/10.64898/2026.11.04.764438>

[4] Wang Z, Zhang Z, Yang X, Tang C, Zhou P. Reconstructing lineage-constrained gene-program dynamics with PhyloFM. bioRxiv, 2026. <https://doi.org/10.64898/2026.07.29.741462>

[5] Zhang Z, Wang Z, Tian Q, Zhou B, Zhou T, Nie Q, Zhou P. Building virtual cell dynamics that evolve with biological measurements (CellCompass). bioRxiv, 2026. <https://doi.org/10.64898/2026.10.23.761350>
