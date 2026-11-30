---
title: scBaseCount：一个由 AI Agent 整理、标准化、自动更新的单细胞数据仓库（Cell, 2026）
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
  - sc-seq
  - single-cell
  - AI
date: 2026-11-30 18:40:00
keywords:
  - scBaseCount
  - SRAgent
  - scRecounter
  - scRNA-seq
  - AI agent
  - foundation model
description: Cell 2026 论文笔记：用 AI agent（SRAgent）自动挖掘 SRA 元数据、用统一流程（scRecounter）重处理，构建 5.02 亿细胞、27 物种、75 组织的单细胞数据仓库，并证明统一处理能让下游细胞状态模型训练得更好。
photos:
---

## 一句话

从 SRA（Sequence Read Archive）里用 AI agent 自动挖数据、统一重处理，做出一个 **5.02 亿细胞、27 个物种、75 种组织**的单细胞转录组仓库——而且它还在自动更新。

> Youngblut ND, Carpenter C, Nayebnazar A, et al. *scBaseCount: An AI agent-curated, standardized, auto-updated single-cell data repository.* **Cell**. 2026. doi:10.1016/j.cell.2026.08.025

## 为什么值得关注

SRA 是公开测序数据的金矿，但元数据出了名地混乱：同一件事十种写法，细胞类型、疾病、组织标签经常缺失或错位。人工整理不可能跟上数据增长速度，于是多数"整合图谱"只能在少数精心挑选的数据集上做。

scBaseCount 的思路是把这条链路自动化：

1. **挖掘与标注**：`SRAgent` 这个 agent 框架去查 NCBI 工具、读摘要、生成结构化元数据；
2. **统一处理**：`scRecounter` 用同一套 Nextflow + `STARsolo` 流程重新定量，而不是直接使用各研究自己提交的矩阵；
3. **持续更新**：新数据进来就重跑，而不是发布一个静态快照。

对写计算生物学代码的人来说，这比"又一个图谱"更有参考价值：它把**数据工程**当成主要贡献，而不是模型的附属品。

## 数据与流程

- **来源**：SRA，目前以 10x Genomics 平台的数据为主。
- **规模**：超过 5.02 亿个细胞，27 个物种、75 种组织，包含人与小鼠。
- **`SRAgent`**：基于 `LangGraph` 组织的层级 agent，围绕 LLM 调用 NCBI 的 eSearch、eFetch、BigQuery 等工具，把非结构化的摘要与记录变成可查询的元数据表。
- **`scRecounter`**：基于 `Nextflow` 的流程，用 `STARsolo` 做基因表达定量，并把单细胞与单核数据统一到一起。
- **对照**：CZ CELLxGENE 与 Human Cell Atlas 作为基准；`State`（1 亿参数的 encoder-decoder Transformer）作为下游评测模型。

一个容易忽略的细节：流程保留了**内含子读段**。这既提高了定量灵敏度，也让 RNA velocity、转录动态这类分析能在全库尺度上做。

## 主要结果

| 指标 | 结果 | 对照 |
| :--- | :--- | :--- |
| 微扰分类（AUROC/PR） | 提升约 **23.9%** | 用 CZ CELLxGENE 训练的模型 |
| 感染状态分类 | 提升约 **2.24%** | 同上 |
| 元数据一致性（silhouette） | 更高 | CZ CELLxGENE |

作者的核心论点是：**统一处理本身就是一种信号**。同样的 `State` 模型，用 scBaseCount 训练比用异质处理的公开数据训练，在下游表型分类上明显更好——技术批次效应被压下去之后，模型学到的是生物学差异，而不是"这份数据是谁处理的"。

## 批判性阅读

几个明显的边界：

- **平台局限**：目前基本是 10x Genomics，其他平台（如 Smart-seq、BD）还没覆盖。
- **注释依赖参考图谱**：细胞类型分类仍需要参考图谱，对研究较少的物种或稀有状态可能引入偏差。
- **元数据来自摘要**：agent 抽的是论文摘要层面的信息，疾病标签可能过宽或传播错误，做疾病相关分析时要回查原始研究。
- **持续更新的成本**：SRA 是指数增长的，"自动更新"背后的算力开销没有在正文里展开。

作者自己提出的开放问题也很实在：`SRAgent` 迁移到非 10x 平台有多难？持续更新机制在数据量翻倍后还撑不撑得住？

## 对做计算的人

三点可以直接拿走：

1. **先修数据，再调模型**：这篇的增益主要来自统一处理，不是新架构。手上有多个来源的 scRNA-seq 时，先把定量与注释流程统一，往往比换模型划算。
2. **Agent 适合做"苦力活"**：`SRAgent` 做的是检索、抽取、核对这类规则明确但量大的任务，正好是 LLM agent 的舒适区；这类工作可以复用它的思路与代码。
3. **警惕标签的二手性**：从摘要到元数据再到训练标签，每一层都可能丢信息。做疾病或干预相关建模时，最好保留原始记录以便回溯。

## 参考文献

- Youngblut ND, Carpenter C, Nayebnazar A, Adduri A, Shah R, Ricci-Tam C, Prashar J, Ilango R, Teyssier N, Konermann S, Hsu PD, Dobin A, Burke DP, Goodarzi H, Roohani YH. scBaseCount: An AI agent-curated, standardized, auto-updated single-cell data repository. *Cell*. 2026. doi:10.1016/j.cell.2026.08.025
