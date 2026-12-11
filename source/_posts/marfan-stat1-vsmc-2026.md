---
title: 成熟 iPSC 来源的血管平滑肌细胞揭示 STAT1 在马凡综合征表型转换中的作用（EMBO Mol Med, 2026）
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: 'https://github.com/Landau1994'
authorAbout: 'https://github.com/Landau1994'
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - reference
tags:
  - note
  - single-cell
  - vascular-biology
  - ipsc
  - marfan-syndrome
date: 2026-12-11 13:20:00
keywords:
  - Marfan syndrome
  - FBN1
  - iPSC
  - vascular smooth muscle cell
  - STAT1
  - phenotypic switching
  - aortic aneurysm
description: EMBO Molecular Medicine 2026 论文笔记：用细胞周期调控把患者来源 iPSC 分化为成熟收缩型平滑肌细胞，发现 FBN1 突变经异常激活的 STAT1 驱动合成型表型转换，靶向敲低 STAT1 可减轻马凡综合征小鼠的主动脉瘤。
photos:
---

> **2026 · EMBO Molecular Medicine · 干湿结合研究** ｜ doi:[10.1038/s44321-026-00571-w](https://doi.org/10.1038/s44321-026-00571-w)

> **一句话**
> 本研究开发了一种通过靶向调控细胞周期把患者来源 iPSC 高效分化为成熟收缩型血管平滑肌细胞（miVSMCs）的无血清方案，并发现 *FBN1* 突变通过异常激活 STAT1 信号通路驱动平滑肌细胞向合成型表型转换；靶向敲低 STAT1 可显著改善马凡综合征小鼠的主动脉瘤表型。

## 1. 背景与问题

- **研究问题**：马凡综合征（MFS）中 *FBN1* 突变导致血管平滑肌细胞（VSMC）病理性表型转换的具体分子机制是什么，能否找到延缓或阻止胸主动脉瘤（TAA）发生发展的治疗靶点。
- **现有空白**：MFS 的动物模型与术后主动脉组织难以还原人类遗传多样性和早期病理变化；常规 iPSC 诱导的 VSMC 通常停留在未成熟的合成表型（缺乏 MYH11 等典型收缩标志物），异质性高、分化耗时长，作为高保真体外疾病模型受到限制。
- **假设**：精确调控细胞周期（促成退出增殖周期并维持在非 G1 期偏好）可以把 iPSC 来源平滑肌细胞推向生理性收缩表型；用这套成熟体系构建的患者特异性细胞与基因校正同基因对照，能够解析驱动异常表型转换的核心信号分子。

## 2. 方法

### 干实验（Dry Lab）

- **单细胞分析流程**：Seurat 做降维聚类（vst 筛选高变基因、PCA、UMAP，分群分辨率 0.2）；Cluster Similarity Spectrum（CSS）做样本批次整合；scVelo（RNA velocity）、Slingshot、CytoTRACE 做发育轨迹与细胞潜能分析。
- **差异与富集**：DESeq2（负二项分布 Wald 检验）做差异表达，clusterProfiler 做 GO/KEGG 富集，另有 GSEA；蛋白质组差异用 limma 的经验贝叶斯检验。
- **数据集**：本研究生成的 D0、D3、D6 单细胞转录组（BioProject PRJNA1272466）；MFS 患者与基因校正 miVSMCs 的 bulk RNA-seq（NGDC HRA011776、BioProject PRJNA1272466）；FLAG-STAT1 互作蛋白的 LC-MS 数据（iProX PXD082068）；显微影像数据存于 BioImage Archive（S-BIAD3931）。
- **关键参数**：单细胞质控保留基因数 $\ge 2000$、线粒体基因比例 $\le 7.5\%$；回归去除 G2M/S 期细胞周期评分；取前 20 个主成分。
- **代码**：使用公开 R/Python 包，未提供独立代码仓库。

### 湿实验（Wet Lab）

- **样本**：3 例 MFS 患者与 3 例健康供体的主动脉组织及原代平滑肌细胞；MFS 患者外周血来源 iPSC（MFS #1：c.684_736+4del；MFS #2：c.C8034A；MFS #3：c.G3172C 与 c.T3186A）。动物为 8–10 周龄雄性 BALB/c Nude 裸鼠（血管移植）与 8 周龄雄性 $Fbn1^{\text{C1041G/+}}$ 杂合小鼠及同窝 WT 雄鼠。
- **分化与成熟**：CHIR99021 诱导侧板中胚层 3 天，Activin A + PDGF-BB 再 3 天（至 D6），随后用 Repsox + PDGF-BB + Y-27632 + TGF-β1 鸡尾酒培养基成熟 7 天（D13）。
- **基因编辑**：CRISPR-Cas9 结合可切除的 piggyBac 转座子系统，构建无痕基因校正的等基因对照株、Tet-On STAT1-GFP-Flag 过表达株与 AAVS1-CAG-GCaMP6s 钙流指示株。
- **功能验证**：FUCCI 细胞周期荧光指示、胶原凝胶三维收缩实验、划痕迁移、茜素红钙化染色、ox-LDL 摄取（Oil Red O）、裸鼠皮下原位微血管网构建（Matrigel 混合移植）。
- **机制筛选**：FLAG 免疫共沉淀偶联串联质谱（IP-MS）筛选互作蛋白，辅以靶向 siRNA 敲低文库。
- **体内干预**：AAV9-Sm22a-shRNA(miR30) 在平滑肌内特异性敲低 *Stat1*，高频超声心动图动态监测主动脉根部与升主动脉内径，EVG 染色评估中膜弹性纤维断裂与厚度。
- **验证手段**：Western blot、qPCR、免疫荧光/免疫组化全面验证收缩标志物（ACTA2、CNN1、TAGLN、MYH11）与通路活性（pSmad2/3、pERK1/2）的变化，并在基因编辑同基因对照细胞和 $Fbn1^{\text{C1041G/+}}$ 小鼠中完成表型挽救验证。

## 3. 主要结果

1. **机制层面**：STAT1 在 MFS 患者主动脉组织与患者来源平滑肌细胞中显著上调；TGF-β1 异常激活可刺激 STAT1 表达，而 STAT1 过表达又会反过来诱导 Smad2/3 与 ERK1/2 磷酸化，推动细胞从收缩型转向合成型。干扰与 STAT1 结合的蛋白（SPTAN1、TPM2、PKP2 等）可以恢复收缩标志物表达。
2. **技术层面**：建立 14 天两阶段无血清平滑肌成熟方案（D0–D6 前体诱导，D6–D13 鸡尾酒成熟），使 *MYH11* 上调数百倍，并建立对卡巴胆碱（Carbachol）的生理性钙流响应。AAV9 靶向敲低小鼠平滑肌 *Stat1* 后，升主动脉扩张显著减小（$P < 0.0001$），平滑肌分化标志物水平回升。
3. **临床意义**：把 STAT1 认定为马凡综合征主动脉瘤发生的关键中介与促发因素，为靶向阻断平滑肌表型转换（降解剂或抑制剂）提供了直接的实验依据。

### 关键图表

| 图 | 内容与要点 |
| :--- | :--- |
| **Fig 1** | **iVSMCs 分化轨迹构建**：CHIR99021 + PDGF-BB/Activin A 诱导 6 天得到平滑肌细胞（高表达 ACTA2/CNN1/TAGLN 但缺 MYH11）；scRNA-seq 结合 CSS、RNA velocity 与 CytoTRACE，解析出从干细胞经中胚层到三个平滑肌亚群的分化路线图。 |
| **Fig 2** | **细胞周期调控驱动成熟**：亚群 1 富集细胞周期基因，Repsox + PDGF-BB + Y-27632 + TGF-β1 鸡尾酒减少 G1 期比例；诱导至 D13 显著上调 MYH11、SMMHC、Calponin 等收缩标志物，迁移率下降。 |
| **Fig 3** | **miVSMCs 体内外功能验证**：在裸鼠皮下与内皮细胞共同形成成熟微血管；体外呈现经典主动脉平滑肌功能（PDGF-BB 促迁移表型转换、高磷诱导钙化结节、ox-LDL 摄取、卡巴胆碱诱发的钙瞬变）。 |
| **Fig 4** | **FBN1 突变 miVSMCs 复现马凡表型**：经无痕 CRISPR-Cas9 校正对比，患者来源突变细胞表现为 TGF-β1 分泌增加、Smad2/3 与 ERK1/2 磷酸化激活、MMP 表达升高、收缩力下降、增殖与迁移增强，较完整地重现了病理表型。 |
| **Fig 5** | **转录组鉴定 STAT1 为关键介质**：3 例患者细胞共有上调基因集中于 IFN 通路，其中 STAT1 显著升高；敲低 STAT1 可逆转 MFS 细胞中 ACTA2、CNN1、TAGLN、MYH11 的下调；MFS 患者主动脉组织中 STAT1 显著积聚。 |
| **Fig 6** | **平滑肌特异性敲低 Stat1 缓解小鼠胸主动脉瘤**：AAV9 介导的 VSMC 特异性敲低抑制了 $Fbn1^{\text{C1041G/+}}$ 小鼠主动脉根部与升主动脉的进行性扩张，恢复弹性纤维结构完整性，上调收缩标志物蛋白水平。 |
| **Fig 7** | **STAT1 介导 TGF-β 依赖性表型转换**：TGF-β1 可诱导 STAT1；STAT1 过表达促发 Smad2/3 与 ERK1/2 磷酸化并抑制收缩蛋白；IP-MS 鉴定出 173 个互作蛋白，siRNA 筛选证实敲低 SPTAN1、TPM2、PKP2 可恢复收缩标志物表达。 |

## 4. 贡献与局限

**这篇论文往前推了什么**

- **概念上**：把干扰素/STAT1 通路与经典 TGF-β/Smad 通路放进同一个正反馈回路里，用以解释平滑肌细胞从分化收缩表型转向去分化合成/迁移表型，从而把 STAT1 摆到非免疫性血管遗传病变的病理节点上。
- **技术上**：绕开耗时数周、表型不稳的平滑肌诱导瓶颈，依据单细胞转录组揭示的细胞周期依赖性，提出 14 天快速成熟的无血清分化方案（纯度高、稳定表达 MYH11）；并按 CRISPR-Cas9 加 piggyBac 荧光负选，实现无外源序列残留的单核苷酸突变无痕校正。

**可质疑之处**

- 体内实验只用了雄性小鼠。文中解释雄鼠主动脉病变更严重，但缺少雌性小鼠中干预有效性的数据。
- STAT1 与 Smad2/3/ERK1/2 之间究竟是直接结合，还是经由下游转录级联相互激活，尚未彻底解析；SPTAN1、TPM2 等骨架蛋白如何在结构层面解离或影响收缩复合体组装，也还需要结构生物学与生物物理学的证据。
- 缺少血管类器官，或在包含内皮—免疫—平滑肌细胞、带三维流体剪切力环境下的长时程互作评估。

## 5. 可引用的原文表述

- “Treating with the complete cocktail caused a reduction in proliferative activity and enhanced cell cycle exit, which is consistent with the increased expression of contractile VSMC markers.”（平滑肌成熟与细胞周期退出）
- “In the context of Marfan syndrome pathogenesis, STAT1 appears to function as a critical mediator of aberrant cellular signaling and subsequent phenotypic switching in vascular smooth muscle cells.”（转录因子作为表型转换中介的精炼表述）
- “Through this highly efficient genome-editing system, selection markers were seamlessly excised by transfecting excision-only transposase while reserving the point mutation.”（无痕基因校正的方法学句式）

## 6. 相关文献

- Granata A, et al. An iPSC-derived vascular model of Marfan syndrome identifies key mediators of smooth muscle cell death. *Nat Genet*. 2016.
- Pedroza AJ, et al. Single-cell transcriptomic profiling of vascular smooth muscle cell phenotype modulation in Marfan syndrome aortic aneurysm. *Arterioscler Thromb Vasc Biol*. 2020.
- Kirchmer MN, et al. Modulation of vascular smooth muscle cell phenotype by STAT-1 and STAT-3. *Atherosclerosis*. 2014.
- Wang G, et al. Efficient, footprint-free human iPSC genome editing by consolidation of Cas9/CRISPR and piggyBac technologies. *Nat Protoc*. 2017.

---

论文：Yao Q, Pan Z, Tian L, Kong W, Liu H, Zhu J, Zhou Z, Liu X, Ma B, Jiang W, Wang K. *Mature iPSC-derived vascular smooth muscle cells reveal a role for STAT1 in phenotypic switching in Marfan syndrome*. EMBO Mol Med. 2026. doi:[10.1038/s44321-026-00571-w](https://doi.org/10.1038/s44321-026-00571-w)
