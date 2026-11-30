---
title: AlphaGenome 2 predicts regulatory activity and variant effects across cell states
author: 研精极锐
avatar: /images/faceicon.png
authorLink: https://github.com/Landau1994
authorAbout: https://github.com/Landau1994
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - genomics
tags:
  - note
  - AIVC
  - deep-learning
date: 2026-11-29 12:00:00
keywords:
  - AlphaGenome 2
  - variant effect prediction
  - regulatory genomics
  - single-cell
description: AlphaGenome 2 预印本笔记：以单细胞图谱为条件的序列到功能模型，预测细胞状态特异的调控活性与非编码变异效应。
photos:
---

> **2026 · Preprint · Google DeepMind** ｜ 代码：[google-deepmind/alphagenome](https://github.com/google-deepmind/alphagenome)

> **TL;DR (Executive Summary)**
> **One-sentence summary**: AlphaGenome 2 (AG2) is a conditional, deep-learning sequence-to-function model that integrates multi-modal single-cell data to predict cell-type-specific regulatory activity and causal non-coding variant effects with high precision and zero-shot generalization capabilities.

## 1. Context & Rationale

- **Research Question**: How can we accurately predict the functional consequences of non-coding genetic variants in a cell-type-specific manner across a wide range of human tissues and cell states?
- **The Gap**: Most trait-associated genetic variants reside in non-coding DNA, but current Deep Learning models for sequence-to-function prediction generally rely on bulk tissue data, struggle to distinguish between closely related cell states, and require extensive fine-tuning to generalize to new datasets.
- **Hypothesis**: By conditioning a sequence-to-function model on cell-state-specific embeddings (derived from scRNA-seq), the model can leverage cross-modality learning to resolve cell-type-specific regulatory activity and better prioritize causal variants at GWAS loci.

## 2. Methodology (Bio + Comp)

### 💻 Dry Lab (In Silico)

- **Algorithm/Model**: The model uses a U-Net-style backbone integrating a Transformer tower. It utilizes FiLM (Feature-wise Linear Modulation) layers for condition-specific representation modulation. It features a four-stage training process: pre-training, condition refinement, distillation, and post-training via a cell encoder.
- **Datasets**: Organism-wide human and mouse single-cell atlases (scRNA-seq, scATAC-seq), bulk functional genomics (ENCODE, GTEx), and CpG methylation data.
- **Key Parameters**: 1-Mb DNA sequence input, 256-dimensional condition embedding.
- **Code Availability**: [https://github.com/google-deepmind/alphagenome](https://github.com/google-deepmind/alphagenome)

### 🧪 Wet Lab (In Vitro/Vivo)

- **Samples**: Public datasets from CZ CELLxGENE, GTEx, and independent disease cohorts (e.g., Parkinson’s disease brain tissue, SARS-CoV-2 vaccination PBMC study).
- **Key Assays**: scRNA-seq, scATAC-seq, CRISPRi screens.
- **Validation**: Computational performance validated against CRISPRi benchmarks (K562 cells, astrocytes) and eQTL/caQTL benchmarks (TenK10K, IBDverse).

## 3. Key Results

### Main Findings

1. **Biological Insight**: AG2 effectively resolves bulk eQTL signals into cell-type-specific mechanisms, successfully separating opposing variant effects in different cell populations (e.g., *IL20RA* variant acting differently in epithelial vs. endothelial cells).
2. **Technical Metric**: Achieved a doubling of recall for causal single-cell eQTLs at 90% precision compared to fine-tuned predecessors (AG1-sc).
3. **Clinical Relevance**: Successfully prioritized causal variants at complex trait loci (e.g., *SCUBE3* in height, *CXCR6* in COVID-19 severity) and constructed a genome-wide atlas of 7 million variant scores.

### Key Figures

| Figure | Description & Takeaway |
| :--- | :--- |
| **Fig 1** | Model architecture: Condition-specific modulation via FiLM and multi-modal predictive capabilities. |
| **Fig 2** | Performance benchmarks: AG2 outperforms previous models in gene expression LFC prediction and eQTL causality/sign prediction. |
| **Fig 3** | Generalization to unseen cell states via expression conditioning (e.g., Parkinson's cohort, SARS-CoV-2 T-cell vaccination study). |

## 4. Critical Analysis

> **Limitations & Critiques**
>
> *Where can I improve upon this?*
>
> - High precision recall for fine-mapped eQTLs remains relatively low.
> - Potential underestimation of variant effects outside accessible chromatin.
> - Relies on steady-state observational data; limited ability to model dynamic transitions or responses to acute perturbations (e.g., drug treatment).

## 5. Manuscript Snippets

- "AG2 provides a blueprint for turning observational atlases into variant effect maps."
- "Conditioning enables AG2 to impute unmeasured epigenomic tracks and predict multimodal variant effects across cell types."
- "Inferring this condition directly from gene expression extends AG2 to unseen datasets and cell states without fine-tuning."

## 6. References

- **Related Papers**:
    - Avsec et al., 2026 (AlphaGenome 1) — 本站笔记：[AlphaGenome 简介](/2026/02/25/AlphaGenome/)
    - Cuomo et al., 2026 (TenK10K)
    - Sigalova et al., 2026 (Parkinson's cohort)
- **Cited By**:
    - N/A
