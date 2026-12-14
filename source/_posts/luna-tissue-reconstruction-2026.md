---
title: 组织重建：用生成式 AI 从解离单细胞还原空间图谱（Nature Methods, 2026）
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: 'https://github.com/Landau1994'
authorAbout: 'https://github.com/Landau1994'
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - genomics
tags:
  - note
  - spatial-transcriptomics
  - generative-ai
  - diffusion-model
  - single-cell
date: 2026-12-14 10:20:00
keywords:
  - LUNA
  - 空间转录组
  - 扩散模型
  - 单细胞
  - 空间重建
  - SE(2) 不变性
  - 帕金森病
description: Nature Methods 2026 论文笔记（Yu et al.）：LUNA 用条件扩散模型加线性复杂度注意力，仅凭解离单细胞的表达谱生成细胞的二维空间坐标，在百万级全脑 MERFISH 上达到 ρ=0.95，并用于 Slide-tags 补全与病理区域定位。
photos:
---

> Yu T, Ekbote C, Morozov N, et al. *Tissue reconstruction with generative AI.* **Nature Methods**. 2026. doi:[10.1038/s41592-026-03332-2](https://doi.org/10.1038/s41592-026-03332-2)

## 一句话

把“单细胞测序丢掉了空间位置”这个老问题，当成一个**条件生成任务**来做：训练一个扩散模型，以解离后的基因表达为条件，直接从噪声里“生成”每个细胞的二维坐标；模型学到的不是某一张参考切片的对齐关系，而是组织本身的空间先验。

论文给出的模型叫 LUNA（Location reconstruction Using geNerative AI）。它在 123 万细胞的小鼠全脑 MERFISH 数据上重建坐标与真实位置的空间自相关达到 Pearson $\rho = 0.95$，并把同一套框架用到了数据补全和病理区域定位上。

## 问题：参考切片就是一堵墙

单细胞 RNA 测序（scRNA-seq）为了得到表达谱必须把组织解离，空间上下文随之丢失。已有的补救办法大致两类：

- **参考映射（reference mapping）**：Tangram、CytoSPACE、scSpace、CeLEry 这一类，把待定位的细胞映射到一张**预先给定且要求匹配**的空间参考切片上。它们本质是“对齐”而不是“重建”：参考切片选错、或者测试个体与参考个体差异较大，性能就塌；也无法跨多张切片学到统一的空间先验。
- **无参考重建**：以 novoSpaRc 为代表的最优传输方法，硬假设“物理上邻近的细胞表达必然相似”。在皮层这种分层清楚的组织里还能凑合，到了细胞类型高度混杂、边界模糊的组织就失效。

论文的假设是：多张空间切片上训练一个生成模型，配合全局/局部自注意力与一个对平移、旋转不变的相对距离损失，模型就能把“空间先验”学进参数里，之后只看表达谱也能反推位置。

## 方法

![图 1 LUNA 的总体框架：a，解离单细胞的表达谱 UMAP（左）经“组织重建”还原为空间切片（右）；b，训练流程——表达谱作为条件、真实坐标加噪、去噪后得到预测坐标，损失对旋转平移不变；c，推断时从标准高斯噪声逐级去噪；d，推断时间与显存随细胞数线性增长（Yu et al., Nature Methods 2026, Fig. 1）](/figure/posts/luna-tissue-reconstruction-2026/fig1-overview.webp)

### 模型与损失

LUNA 建立在条件去噪扩散概率模型（DDPM）之上：

- **骨干网络**由多层 Transformer 组成，但注意力用的是线性复杂度的 efficient attention，而不是全量两两细胞查询。后者在几十万细胞时显存直接爆掉；前者让时间与显存都随细胞数 $m$ 线性增长，即 $\mathcal{O}(m)$。
- **损失函数**不回归绝对坐标，而是回归**所有细胞对之间的相对距离**：

$$
\mathcal{L}_{\text{diff}} = \frac{1}{m^2}\left\|\Delta(\hat{R}) - \Delta(R_{\text{gt}})\right\|_F^2
$$

  其中 $\Delta(\cdot)$ 是由坐标矩阵得到的成对距离矩阵。这个形式天然对平移和旋转不变，也就是具有 $SE(2)$-invariance 的几何性质。这一点很关键：切片从哪个方向切、怎么摆，模型不需要知道；换成回归绝对坐标，模型会把采样朝向当成信号记住，泛化时崩掉。

- **推理**时从标准高斯噪声 $\epsilon \sim \mathcal{N}(0, I)$ 出发，条件输入是单细胞表达矩阵 $X$，逐步去噪（$T \to 0$）得到坐标。因为是**连续物理空间**上的生成，不受“有限的物理 spot 网格”限制，理论上可以生成任意密度的组织结构——这是它相对于 spot 网格类算法的一个结构性优势。
- **不确定度**：换多个随机种子重复生成，用核密度估计（KDE）得到高密度置信区（HDR），等于给每个细胞的物理位置配了一个贝叶斯式的可信区间。

训练细节：学习率 $5 \times 10^{-4}$，最大扩散步数 $T = 1000$，余弦加噪调度（cosine noise schedule，$\nu = 2$）。

### 数据与辅助分析

- **小鼠全脑**：Allen Brain Cell（ABC）MERFISH 全景图谱，训练集为 Animal 1（147 张切片、285 万细胞），测试集为 Animal 2（66 张切片、123 万细胞）。个体之间的划分是跨个体泛化的关键。
- **小鼠运动皮层（MOp）** MERFISH：33 张切片训练、31 张切片测试，用来做跨个体基准对比。
- **小鼠中枢神经系统 scRNA-seq 图谱**：108 万细胞、13 张冠状切片，配合 STARmap PLUS 估计真值。
- **Slide-tags**：小鼠胚胎 E14 脑切片，以及人的转移性黑色素瘤、扁桃体、皮层。
- **作者自己做的 Xenium**：帕金森病模型小鼠脑，248 基因 panel，用于检验“纯表达谱能否定位病理区域”。

辅助分析用了 SpatialDE、Moran's I 空间自相关、Harmony（批次整合）、OmniPath（配体—受体对）和 UMAP。

### 湿实验验证

- 8 周龄雄性 C57BL/6J 小鼠；对照组（野生型，n=2）与单侧背侧纹状体立体定位注射 $2\,\mu\text{l}$（$2.5\,\mu\text{g}/\mu\text{l}$）$\alpha$-突触核蛋白原纤维（$\alpha$-syn PFFs）诱发的帕金森病模型（注射后 3 个月，即 3MPI 取脑，n=1 用于下游严格解剖匹配分析）。
- 10x Genomics Xenium 原位空间转录组，248 基因小鼠脑 panel，冷冻切片 $10\,\mu\text{m}$，靶向杏仁核与纹状体。
- Post-Xenium 免疫荧光：抗 pSer129 $\alpha$-synuclein（clone EP1536Y，1:1,000）标病理性聚集，Alexa488 二抗；ASHLAR 拼图，wsireg / elastix 做弹性配准，DAPI 通道与 Xenium 坐标严格对齐。

验证逻辑很干净：Xenium 捕获到的真实坐标作为 ground truth 评估重建精度；再看 LUNA 只凭转录组预测出的“病理聚集热区”是否落在 IF 染出来的同一片脑区。

## 结果

### 全脑尺度与零样本

![图 2 123 万细胞的小鼠全脑重建：a，Animal 1 训练、Animal 2 推断；b，三个代表性切片的 ground truth（上）与预测（下）；c，四类神经递质；d，*Rxfp1*/*Rorb* 两个空间可变基因；e，*Rorb* 的 Moran's I 相关（ρ=0.99）；f–i，零样本设置下未见细胞类别（NP-CT-L6b Glut、血管细胞）的定位与标志基因（Yu et al., Nature Methods 2026, Fig. 2）](/figure/posts/luna-tissue-reconstruction-2026/fig2-wholebrain.webp)

- 在 123 万细胞的 ABC MERFISH 数据上，重建坐标与真实位置的空间自相关（Moran's I）达到 Pearson $\rho = 0.95$；单个基因 *Rorb* 达到 $\rho = 0.99$。嗅球、皮层多层结构、脑干轮廓都能对上。
- **零样本**：对训练集里完全没出现的 31 个大类细胞（例如 NP-CT-L6b 谷氨酸能神经元、血管细胞），模型仅凭共享的连续转录特征就把它们放到了正确的位置——皮层深层、脉管系统。这说明模型学到的不全是“细胞类型到位置的查表”，而包含了一层可插值的几何先验。

### 跨个体基准

在小鼠运动皮层（MOp）的跨个体测试中，平均 Spearman 秩相关（SRC）为 $0.448$：

- 相对最优基线 scSpace 提升 **63%**；
- 在“随机参考切片”这种更苛刻的场景下相对 scSpace 高出 **121%**；
- 即使给基线额外注入最优匹配切片的先验，LUNA 仍比最优基线 CeLEry 高 **37.5%**。

换句话说，当参考切片不匹配时，参考映射类方法的优势迅速消失，而 LUNA 不依赖某一具体参考切片。

### 计算效率

4 万个细胞的空间推断在单张消费级 GPU 上约 4 分钟完成，显存约 6 GB，时间与显存都随细胞数线性增长。这一点决定了它能在百万细胞规模上跑。

### 哪些基因在“决定”组织架构

单基因掩码实验找出几个主效基因：调控少突胶质细胞髓鞘形成的 *Cldn11*、与 GABA 能神经元投射相关的 *Igfbpl1*、神经变性标志物 *Vgf* / *Nefh*、皮层分层发育基因 *Nr2f1*。作者的解读是：组织宏观拓扑在很大程度上被少数标志基因的表达模式“编码”了，这也解释了为什么仅凭表达谱就能恢复出相当准确的解剖结构。

### 数据补全

![图 5 Slide-tags 稀疏数据的空间补全：a–e，小鼠 E14 脑；f–i，人黑色素瘤中 *CLU*+ / *DISC1FP1*+ 生态位；j–k，补全后检出的空间可变基因（含 *POLR3D*、*U2SURP*）（Yu et al., Nature Methods 2026, Fig. 5）](/figure/posts/luna-tissue-reconstruction-2026/fig5-slidetags.webp)

Slide-tags 这类技术在微流控环节会丢失一部分细胞核的空间标签。LUNA 给这些丢失坐标的细胞核赋回位置：

- 小鼠胚胎脑数据扩增 **95.5%**；
- 黑色素瘤数据从 4,804 个细胞补到 6,466 个；
- 下游空间可变基因（SVG）检测灵敏度提升 **83%**，检出 *MYC* 靶通路以及 *POLR3D*、*U2SURP* 等候选驱动因子；
- 肿瘤细胞被分成 *CLU*+ 与 *DISC1FP1*+ 两个空间生态位。

### 帕金森病模型：不用测空间也能定位病灶

![图 6 帕金森病模型的空间重建：a，α-syn PFF 注射与病理扩散示意；b，MERFISH 预训练 → 对照样本微调 → 3MPI 推断；c，NP-CT-L6b Glut 与 DG-IMN Glut 亚群的训练/测试/预测位置；d，局部基因表达差异识别病理区域；e–f，IF 染出的 α-syn 聚集区与 LUNA 预测的病理区域重合（Yu et al., Nature Methods 2026, Fig. 6）](/figure/posts/luna-tissue-reconstruction-2026/fig6-parkinson.webp)

这是全文最有意思的一段。用野生型切片微调过的模型，去重建 3MPI 患病小鼠的切片；输入**没有任何空间坐标**，只靠表达谱差异，模型定位出的高密度区域正好是 IF 染出的 pSer129 $\alpha$-syn 纤维聚集区（杏仁核神经元聚集区），局部伴随 *Myl4*、*Cdh9*、*Bdnf* 等基因的紊乱。配套的判据是局部表达发散度（JSD）：病灶区域在重建空间里表现为局部表达异质性的异常升高。

## 主要图

| 图 | 内容与结论 |
| :--- | :--- |
| Fig 1 | 模型总体概念与架构：自注意力捕获细胞间关系，扩散加噪/去噪把单细胞 UMAP 聚类恢复成解剖切片；推断时间与显存呈线性复杂度 $\mathcal{O}(m)$。 |
| Fig 2 | 123 万细胞全脑 MERFISH 重建与零样本表现：嗅球、皮层多层、脑干轮廓；未见细胞类别（NP-CT-L6b Glut、Vascular）的空间复位与标志基因分布。 |
| Fig 3 | 关键结构基因解析与基准横向测评：单基因掩码鉴定 *Igfbpl1*、*Cldn11*、*Vgf* 等主效基因；MOp 跨个体实验中对比 Tangram、CytoSPACE、scSpace、CeLEry。 |
| Fig 4 | 108 万细胞小鼠 CNS scRNA-seq 图谱解离复位与不确定度量化：映射回 13 个冠状切片，用 KDE 定义高密度置信区（HDR），展示不同亚型细胞的可置换程度。 |
| Fig 5 | Slide-tags 稀疏数据空间插补与黑色素瘤微环境：补全未测得坐标的细胞核，划分 *CLU*+ / *DISC1FP1*+ 生态位，提升 SVG 挖掘能力。 |
| Fig 6 | $\alpha$-突触核蛋白帕金森病病理扩散预测：仅用野生型切片微调的模型重建 3MPI 患病切片，纯靠表达谱差异定位 IF 验证的 $\alpha$-syn 纤维聚集区。 |

## 批判性阅读

创新点值得记两条：

1. **问题重述**：不再把单细胞逆向定位当成“一对一参考切片对齐”，而是定义为**连续物理空间上的条件生成任务**。这个视角转换让“无需参考切片”和“任意空间密度”同时成立。
2. **两个工程选择**：$SE(2)$ 不变的成对距离损失，绕开了切片朝向/形变带来的过拟合；线性复杂度注意力，绕开了扩散模型在数万到数十万细胞上做全连接注意力的显存瓶颈。这两点是可以迁移到其他“生成几何结构”任务上的。

但边界也很清楚：

- **只有 2D**。目前只在二维切片上做自回归生成，无法直接捕获三维器官的立体穿透与各向异性梯度；虽然可以逐层预测，但层与层之间的空间相干性没有被严格约束。
- **强绑定共享基因 panel**。作为条件扩散模型，输入维度绑定在训练时用的共同基因 panel 上（MERFISH / Xenium 固定的几百到上千个基因）。要扩到全转录组或跨平台，得借助 Nicheformer、scGPT 这类细胞基座模型做嵌入对齐，直接跨 panel 迁移并不容易。
- **先验会变成幻觉**。模型倾向于还原“统计学上合理的健康组织拓扑”。如果病理状态伴随严重坏死、大面积解剖畸变或切片断裂，它可能生成一个看起来正常、实际上不存在的结构——这正是“生成式”方法在生物医学里最需要警惕的失败模式。
- **湿实验验证规模很小**。PD 模型下游的严格解剖匹配分析只用了 n=1 的患病动物，IF 验证虽然有力，但样本量本身限制了结论的普遍性；把它当作“概念验证”而非“稳健的病理定位工具”更合适。

## 值得带走的三点

- **评测口径要换**：跨个体、随机参考切片、零细胞类型，这三种划分才测得出“空间先验”是否真的学到；单一切片的随机划分很容易被参考映射类方法刷高。
- **不变性比容量更值钱**：把旋转/平移不变性写进损失，比堆更大骨干更能解决泛化问题。
- **生成式模型可以被“反过来用”**：这里最有价值的不是重建本身，而是“重建之后看哪里对不上”——用局部表达发散度反推病理区域，等于一个不需要空间测序的病灶探测器。

## 数据与代码

- 代码：[mlbio-epfl/LUNA](https://github.com/mlbio-epfl/LUNA)（Zenodo: [10.5281/zenodo.21203881](https://doi.org/10.5281/zenodo.21203881)）
- 公开数据：Allen Brain Cell MERFISH 图谱、Brain Image Library（10.35077/g.21）、Broad Single Cell Portal（SCP1830、SCP2170、SCP2171、SCP2169、SCP2167）、Figshare（10.6084/m9.figshare.33017210）

## 参考文献

- Biancalani T, et al. Deep learning and alignment of spatially resolved single-cell transcriptomes with Tangram. *Nat. Methods*. 2021.
- Nitzan M, et al. Gene expression cartography. *Nature*. 2019；Moriel N, et al. *Nat. Protoc*. 2021.（novoSpaRc）
- Zhang Y, et al. *Nat. Commun*. 2023.（CeLEry）
- Russell AJC, et al. Slide-tags: scalable, multiplexed spatial profiling of single cells. *Nature*. 2024.
- Ho J, Jain A, Abbeel P. Denoising Diffusion Probabilistic Models. *NeurIPS*. 2020.
- Xu M, et al. GeoDiff: a geometric diffusion model for molecular conformation generation. *ICLR*. 2022.

> 文中插图引自原论文（Yu et al., *Nature Methods*, 2026），版权归原作者与期刊所有，仅作学习引用。

*最后更新于 2026-12-14。*
