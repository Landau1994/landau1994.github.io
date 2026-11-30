---
title: Single-cell variant-to-enhancer-to-gene map for coronary artery disease
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: https://github.com/Landau1994
authorAbout: https://github.com/Landau1994
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - genomics
tags:
  - note
  - genomics
  - genetics
  - sc-seq
  - ATAC-seq
  - HiC
  - caqtl
  - perturb-seq
  - multi-omics
  - cad
date: 2026-11-30 12:00:00
keywords:
  - single-cell multiome
  - coronary artery disease
  - caQTL
  - enhancer-gene linkage
  - Hi-C
  - Perturb-seq
  - AMOTL2
description: Nature 2026 论文笔记：整合人冠状动脉单核多组学、单细胞 caQTL、组织 Hi-C 与阵列式 Perturb-seq，构建非编码 CAD 风险变异的“变异-增强子-基因”图谱。
photos:
---

> **2026 · Nature** ｜ 原文：[Single-cell variant-to-enhancer-to-gene map for coronary artery disease](https://www.nature.com/articles/s41586-026-11275-z) ｜ DOI: 10.1038/s41586-026-11275-z ｜ 代码：[jamrute/CAD-scV2E2G](https://github.com/jamrute/CAD-scV2E2G)

> **TL;DR（一句话总结）**
> 本研究对人冠状动脉组织开展了单核多组学（snRNA-seq + snATAC-seq）、全基因组 Hi-C 以及体外阵列式 Perturb-seq 分析，构建了全基因组的单细胞“变异-增强子-基因”（scV2E2G）图谱，揭示了 CAD 非编码 GWAS 风险变异如何通过细胞状态依赖的染色质调控与 3D 基因组重塑（如调控 *AMOTL2* 与细胞外基质重塑程序）驱动平滑肌细胞（SMC）的致病表型转换。

## 1. 研究背景与待解问题

- **Research Question**：如何把数百个位于非编码区的冠状动脉疾病（CAD）GWAS 风险变异，精准映射到具体的致病细胞类型、动态细胞状态、顺式调控元件（增强子）以及远端靶基因程序？
- **The Gap**：
    1. 尽管降脂治疗已相当成功，CAD 患者仍存在巨大的、独立于血脂的残余风险，亟需直接靶向血管壁机制的药物。
    2. 以往的 scRNA-seq 无法直接解析非编码基因组；而单独的 snATAC-seq 缺少同一细胞核内的互补转录组信息，难以高置信度地把增强子连到靶基因（E2G）。
    3. 传统基于伪批量（pseudobulk）的 caQTL 分析会掩盖细胞状态动态变化（如 SMC 向纤维肌细胞 FMC 表型转换）过程中的等位基因效应；人类冠状动脉组织此前也缺乏研究远端基因调控的三维染色质构象（Hi-C）图谱。
- **Hypothesis**：在真实的人类冠状动脉组织中整合单核多组学（同一细胞核同时捕获 RNA 与 ATAC）、单细胞动态 caQTL 建模以及 3D 基因组（Hi-C / Hi-ChIP），能够系统解码非编码 CAD 风险变异在特定血管细胞状态下的顺式与远端三维调控网络，并通过高通量 CRISPRi Perturb-seq 揭示其共同收敛的核心致病基因程序。

## 2. 方法

### 💻 Dry Lab (In Silico)

- **Algorithm/Model**：
    - 基础处理与聚类：CellRanger ARC (v6.1)、ArchR (v1.0.3)、Seurat (v5.5.1/v4)、SCTransform、Harmony、MACS2。
    - 增强子-基因连接预测：监督式单细胞分类器 scE2G（scE2GMulti-ome）。
    - 遗传学与 QTL 建模：LDSC（分层连锁不平衡评分回归）；RASQUAL（v1.1，联合建模等位基因不平衡与总读段计数的伪批量 caQTL）；**泊松混合效应模型（Poisson Mixed-Effects, PME）**（基于 lme4 建模单细胞水平的连续细胞状态 FMC 评分与基因型的交互作用 $\beta_{\text{FMC}\times\text{G}}$）。
    - 转录因子足迹与结合预测：卷积神经网络模型 seq2PRINT、多尺度足迹工具 PRINT、chromVAR。
    - Perturb-seq 分析：Mixscape（去除逃逸细胞并提取局部扰动特征）、DESeq2、fgsea、共识非负矩阵分解（cNMF）、decoupleR（DoRothEA）、稳健秩聚合（RRA, RobustRankAggreg）。
    - 3D 基因组与染色质网络：nf-core Hi-C 流程；AQuA Tools（固有归一化 inherent normalization，并用于构建跨样本染色质互作网络 “Mosaics”）；Hi-C-Pro（单倍型分相 allele-specific loops）；Hi-CuP；FitHiChIP。
- **Datasets**：
    - 本研究自产：44 例人冠状动脉单核 Multi-ome（126,804 个细胞核）+ 15 例人冠状动脉组织全基因组 Hi-C。
    - 整合与参考数据：整合 Turner et al. (2022) 冠状动脉 snATAC-seq，构建包含 88 个样本、245,562 个细胞核的跨血统 caQTL 荟萃图谱（Meta-map）；GTEx v8 动脉组织 bulk eQTL；1000 Genomes Project；Aragam et al. (2022) CAD GWAS 汇总统计量。
- **Key Parameters**：
    - scE2G 调控互作阈值：score > 0.171（对应 K562 细胞 CRISPRi 验证集 70% 召回率），搜索窗口为 TSS 周围 $\pm 5\text{ Mb}$。
    - RASQUAL 伪批量 caQTL：顺式窗口 $\pm 10\text{ kb}$，样本内特定细胞类型至少 20 个细胞，峰平均至少 5 条 reads；两步法多重检验校正（局部 BH 校正 + 4 次基因型置换经验零分布校准，全基因组 FDR < 5% 或 10%）。
    - cNMF：测试 $k=5\sim 10$，迭代 100 次，局部密度阈值 0.01，最优选 $k=8$（保留 6 个生物学意义明确的程序）。
    - Hi-C 与 Hi-ChIP 分辨率：5-kb bin size。
- **Code Availability**：[GitHub: jamrute/CAD-scV2E2G](https://github.com/jamrute/CAD-scV2E2G)

### 🧪 Wet Lab (In Vitro/Vivo)

- **Samples**：
    - 人类临床组织：从心脏移植受体（慢性心力衰竭，缺血性或非缺血性心肌病）及非衰竭供体心脏中分离的左前降支（LAD）近端冠状动脉组织（Multi-ome $n=44$，外周血白细胞基因分型 $n=39$，组织 Hi-C $n=15$）。
    - 原代细胞：原代人冠状动脉平滑肌细胞（**HCASMCs**，野生型及表达 dCas9-Zim3 或 dCas9-KRAB 的工程细胞）与原代人冠状动脉内皮细胞（**HCAECs**）。
- **Key Assays**：
    - 单核多组学：7-AAD 流式分选细胞核后，用 10x Genomics Chromium Single Cell Multi-ome ATAC + Gene Expression 测序。
    - 基因分型：Illumina GSA-24-V3 SNP 芯片（结合 TOPMED 面板，minimac4 插补、Eagle 分相）。
    - 染色质构象与表观组实验：Arima 组织原位 Hi-C；HCASMC 与 HCAEC 中的 H3K27ac ChIP-seq 及 Hi-ChIP；不同基因型 HCASMC 细胞系的单倍型解析 CTCF ChIP-seq，以及 ChIP-qPCR / TaqMan 等位基因特异性定量。
    - 阵列式 Perturb-seq：在受激 HCASMCs 中（3 天完全培养基 → 3 天血清饥饿 → 3 天血清恢复，模拟表型转换），以靶向 8 个 CAD GWAS 位点 TSS 或候选增强子的慢病毒 sgRNA 池做阵列式转导，结合 Incucyte 活细胞成像监测增殖，并用 Parse Biosciences Evercode WT v3 单细胞转录组测序（质控后 76,179 个细胞）。
- **Validation**：
    - **EMSA 与超迁移（Supershift）**：验证 rs658956 等位基因直接破坏 HCASMC 核提取物中 AP-1（c-Jun/c-Fos）转录因子的结合。
    - **单基因靶向 CRISPRi + RT-qPCR**：在 HCASMCs 中抑制候选增强子，验证其对 *MYO9B*（rs7246865）、*LOXL1*（rs11636934）、*NAV1*（rs650720）、*PALLD*（rs7696431）以及远端基因 *AMOTL2*（rs9876658，对比 HCASMC 与 HCAEC）表达的调控。
    - **表型与功能表征**：在 *AMOTL2* 敲低（KD）的 HCASMCs 中进行免疫荧光（ACTA2、CNN1）、bulk RNA-seq，并用 HoloMonitor M4 全息活细胞成像监测 72 小时增殖动态。

## 3. 主要结果

### 核心发现

1. **单细胞 caQTL 与动态状态依赖性调控**：在四大类主要血管细胞中鉴定出 **11,269 个 caQTL**；在 SMC 中利用单细胞 PME 模型发现 **712 个随 SMC 向 FMC 表型转换而动态变化的 caQTL**（其中 8 个为 CAD 风险变异）。例如 CAD 风险变异 rs658956（T 等位基因）通过破坏核心 AP-1（JUN/FOS）结合基序降低增强子可及性，并特异性抑制长链非编码 RNA *FGGY-DT* 的表达，而这种抑制效应在 SMC 向 FMC 去分化过程中被显著放大。
2. **等位基因特异性的三维染色质环化**：组织 Hi-C 鉴定出 5,130 个染色质互作网络（Mosaics），含 CAD 变异的网络结构复杂度显著更高（平均 25 个环 vs 14 个环，$P = 1.7 \times 10^{-17}$）。在 *ADAMTS7* 位点，rs4887091（T>C）产生了一个新的 CTCF 结合位点，以等位基因剂量依赖的方式增强 CTCF 结合及 800-kb 边界染色质环（boundary loop）的强度。
3. **远端致病基因 *AMOTL2* 的发现与功能验证**：通过 Hi-C 与 Hi-ChIP 将 CAD 变异 rs9876658 远端连接到非最近邻基因 *AMOTL2*。该增强子仅在 SMC（而非内皮细胞）中具有 H3K27ac 活性与染色质环连接；敲低 *AMOTL2* 会使 SMC 丧失收缩标志物（ACTA2、CNN1）并显著加速增殖。
4. **CAD 增强子扰动的收敛基因程序**：阵列式 Perturb-seq 证明，抑制增强子在转录和增殖表型上都能重现（phenocopy）靶基因 TSS 敲低的效果；跨不同 CAD 位点的扰动最终收敛于**细胞外基质（ECM）重塑**（下调 *COL3A1*、*COL4A1*、*COL5A1*、*COL6A1–A3*、*TIMP2*）与炎症通路。

### 关键数据指标

- 冠状动脉 Multi-ome 图谱：**44 例患者、126,804 个高质控细胞核、11 种细胞类型、143,743 个细胞类型特异性开放染色质峰**。
- 整合后的 caQTL Meta-map：**88 例样本、245,562 个细胞核**。
- scV2E2G 图谱：将 1,360 个含 CAD GWAS 变异的 ATAC 峰映射到 SMC 中的 **883 个增强子和 325 个靶基因**（其中 56 个基因同时获得 sc-caQTL 支持）。
- seq2PRINT 预测：峰内的 caQTL 变异比非 caQTL SNP 具有极显著更高的转录因子结合概率（$P = 8.2 \times 10^{-40}$）。

### 关键图表

| Figure | Description & Takeaway |
| :--- | :--- |
| **Fig 1** | **人冠状动脉单核多组学图谱构建**：展示 44 例冠状动脉 Multi-ome 与 15 例 Hi-C 的研究设计；126,804 个细胞核的 UMAP 聚类（11 种细胞类型）；用 scE2G 预测各主要细胞类型的增强子-基因连接数（各约 5 万条）；LDSC 证实 CAD 与血压（SBP/DBP）遗传力显著富集于 SMC 与内皮细胞的特异性染色质开放区。 |
| **Fig 2** | **单细胞与细胞状态动态 caQTL 发现**：在 88 例整合队列中用 RASQUAL 鉴定出 11,269 个 caQTL；以 rs658956 为例，结合 GTEx eQTL、seq2PRINT 足迹预测与 EMSA 实验，证明其替代等位基因（T）破坏 AP-1 基序并抑制 SMC 中 *FGGY-DT* 的表达；进一步用单细胞 PME 模型证明 rs658956 的负向调控效应随 SMC 向 FMC 去分化评分升高而显著增强。 |
| **Fig 3** | **CAD scV2E2G 图谱与阵列式 Perturb-seq 验证**：展示从含 CAD 变异的 ATAC 峰到细胞特异性增强子、scE2G 靶基因及 caQTL 重叠的逐层筛选漏斗（在 SMC 中锁定 325 个基因）；CRISPRi 验证 rs7246865 增强子调控 *MYO9B*；对 8 个 CAD 位点（TSS vs 增强子）做阵列式 Perturb-seq 与活细胞增殖成像，通过 cNMF 与 RRA 揭示不同位点扰动共同收敛于胶原/ECM 重塑、EMT 与 TNF-$\alpha$/NF-$\kappa$B 炎症基因程序。 |
| **Fig 4** | **CAD 变异的三维染色质网络与 rs4887091 环化调控**：介绍组织 Hi-C 的固有归一化（inherent normalization）与 “Mosaics” 染色质网络构建；发现在 mosaic-1664（含 *ADAMTS7*）中，SMC 增强子内的 rs4887091（T>C）产生新的 CTCF 结合基序；单倍型解析 Hi-C 与 CTCF ChIP-seq/qPCR 证实 C 等位基因以剂量依赖方式增强 CTCF 结合并显著提高 800-kb 边界环的接触强度。 |
| **Fig 5** | **远端映射锁定 rs9876658 特异性调控 SMC 中的 *AMOTL2***：利用全部 15 例 Hi-C 样本中保守的染色质环，将 CAD 变异连接到 11 个远端基因（6 个为非最近邻基因，包括 *AMOTL2*）；结合 H3K27ac Hi-ChIP 与 CRISPRi 证明含 rs9876658 的增强子仅在 HCASMC（而非 HCAEC）中与 *AMOTL2* 启动子成环并调控其表达；在 HCASMC 中敲低 *AMOTL2* 会下调收缩基因（*ACTA2*、*CNN1*、*TAGLN*、*LMOD1*）、上调细胞周期通路并显著促进 SMC 增殖。 |

### 临床意义

该工作揭示了血管壁（尤其是平滑肌细胞表型转换、ECM 重塑以及 Hippo/YAP 通路支架蛋白 *AMOTL2*）在动脉粥样硬化中的独立遗传驱动机制，为开发非降脂类的血管壁靶向抗 CAD 疗法，提供了一批经过人类遗传学与原代细胞功能验证的高优先级靶点库。

## 4. 批判性分析

> **创新点**
>
> 1. **概念层面**：提出了完整的单细胞疾病遗传学解码范式——“scV2E2G + 动态 QTL + 3D Mosaics + 阵列式 Perturb-seq”。它不只在静态细胞类型水平映射变异，还把平滑肌细胞连续的表型转换轨迹（Contractile SMC → FMC）引入单细胞泊松混合效应模型（PME），首次在人类心血管组织中揭示了**细胞状态依赖的动态遗传调控效应（dynamic caQTL）**；同时揭示了非编码 GWAS 变异通过创造 CTCF 位点、按等位基因剂量重塑 3D 拓扑结构边界环（TAD boundary loop）的致病新机制。
> 2. **技术层面**：
>     - 首次在 44 例人冠状动脉中应用同一细胞核的双模态 Multi-ome，并结合新型监督模型 scE2G，克服了以往单模态 snATAC-seq 仅靠距离或跨数据集相关性推断靶基因的局限。
>     - 采用**阵列式（arrayed）而非混合池（pooled）的 Perturb-seq**，并结合活细胞成像表型监测，避免了混合共培养体系中细胞间旁分泌信号（paracrine signaling）对非细胞自主性转录特征（尤其是 ECM 与炎症因子）的干扰。

> **局限与质疑**
>
> - **核 RNA 分辨率与转录后调控缺失**：单核测序（snRNA-seq）相比全细胞测序捕获的胞质转录本较少，对精细细胞亚群的分辨率受限（作者不得不借助外部全细胞 CITE-seq/scRNA-seq 做参考映射）；也完全无法评估可变剪接（splicing QTL）或 RNA 稳定性等转录后调控机制。
> - **样本量与跨血统群体分层限制**：尽管整合了 88 例样本，对稀有细胞类型（如神经元、淋巴内皮、B 细胞）和低频变异而言，caQTL 统计检验效能依然不足；多血统队列中残余的群体分层（population stratification）也可能引入假阳性。
> - **Bulk Hi-C 的细胞分辨率瓶颈与因果闭环缺失**：15 例冠状动脉 Hi-C 是在大块组织（bulk tissue）上完成的，无法在全基因组范围内直接区分细胞类型特异性的染色质环（仅在局部用体外培养细胞的 Hi-ChIP 做了补充）。此外在 *ADAMTS7* 位点，虽然证明了 rs4887091 改变 CTCF 结合与环强度，但尚未通过单碱基编辑（base editing）直接证明“环强度改变”本身就是导致 *ADAMTS7* 表达变化的直接因果机制。
> - **缺乏体内（in vivo）基因编辑动物模型验证**：所有功能验证（包括 *AMOTL2* 与增强子 Perturb-seq）均在体外二维培养的原代 HCASMC/HCAEC 中完成，尚缺动脉粥样硬化小鼠模型中的体内表型验证。

## 5. 原文摘录

- "Although population-scale GWAS offer great opportunity for target discovery, most identified variants lie within non-coding regions of the genome, making it difficult to dissect the causal cell types and molecular pathways."
- "Capturing paired gene expression and chromatin accessibility from the same nucleus allows for more robust peak-gene linkage and represents an important milestone for regulatory biology of the human vasculature."
- "Traditional pseudobulk QTL discovery lacks the ability to discriminate between molecular traits that are influenced by disease state. Here we used single-cell genomics to define cell-state dynamics in one of the most fluid cell types in the atherosclerotic plaque."
- "Critically, the arrayed format preserves non-cell-autonomous transcriptional effects that can be obscured in pooled screens where shared culture conditions confound intrinsic regulatory responses through paracrine signalling..."
- "Collectively, we provide a disease agnostic framework to apply human genetic findings to nominate pathologic cell states and genes driving disease, constructing a comprehensive GWAS variant-to-gene map with genetic- and tissue-level convergence for future mechanistic and therapeutic studies."

## 6. 相关文献

- **Related Papers**：
    - Aragam et al., 2022, *Nature Genetics*（百万级人群 CAD GWAS，本文核心遗传变异来源）
    - Turner et al., 2022, *Nature Genetics*（人冠状动脉 snATAC-seq 图谱，本文整合构建 88 例 caQTL Meta-map 的另一半数据源）
    - Nathan et al., 2022, *Nature*（提出单细胞动态 eQTL 泊松混合效应模型 PME 的奠基工作，本文动态 caQTL 模型的直接参考）
    - Sheth et al., 2026, *Nature Genetics*（本文所用单细胞增强子-基因预测模型 scE2G 的方法学论文）
    - Schnitzler et al., 2024, *Nature*（内皮细胞中 CAD 变异到基因到程序 V2G2P 的研究，与本文在平滑肌细胞中的发现互补）
    - Wirka et al., 2019, *Nature Medicine*（定义动脉粥样硬化中 SMC 向 FMC 表型转换及标记基因的经典文献）
- **Cited By**：N/A
