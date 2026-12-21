---
title: 'Gemma 模型家族全景：从 Gemma 1 到 Gemma 4，以及生物医学专线'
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
  - gemma
  - llm
  - biology
date: 2026-12-21 21:45:00
keywords:
  - Gemma
  - Gemma 4
  - MedGemma
  - MedGemma 2
  - CellGemma
  - EmbeddingGemma
  - TxGemma
  - 开放模型
  - 生物医学
description: Google DeepMind 的 Gemma 是开放权重模型家族：Gemma 1 到 Gemma 4 构成通用主线，PaliGemma、EmbeddingGemma、ShieldGemma 等变体各自负责专项任务；MedGemma、EmbeddingGemma for Biomedicine、CellGemma 则把这条路线延伸到医疗与生命科学。本文按主线、变体、生物医学三条脉络梳理整个家族。
photos: /figure/posts/gemma-family-2026/cover.webp
---

![](/figure/posts/gemma-family-2026/cover.webp)

> **一句话** ｜ Gemma 是 Google DeepMind 的**开放权重模型家族**：Gemma 1–4 构成通用主线，PaliGemma、EmbeddingGemma、ShieldGemma 等变体负责专项任务；MedGemma、EmbeddingGemma for Biomedicine、CellGemma 则把这条路线延伸到医疗与生命科学。

> 本文信息截至 2026-12-21，主要依据 [Gemma Models](https://gemma.ai/models/)、[Gemma Releases](https://gemma.ai/models/releases/) 和 Google Health AI Developer Foundations（HAI-DEF）的模型卡整理；2026-12-21 更新：补充 EmbeddingGemma for Biomedicine 官方 GitHub 仓库的 notebook 与许可证信息。题图与图 1 是本文根据官方模型文件绘制的示意图。

## 先看全局：一条主线，加上一群“专才”

Gemma 的权重是公开的，可以下载后在自己的笔记本、手机或集群上运行；默认情况下，数据不会发送到服务器。这一点决定了它和闭源 API 模型的使用方式很不一样：适合私有化、离线或成本敏感的部署，也方便研究者做微调。

官网把家族分成两半：

1. **主线模型**：Gemma 1 → Gemma 2 → Gemma 3 → Gemma 4，是大多数场景应该优先看的通用模型；
2. **变体**：围绕某一代主线重新训练或改造的专用模型，例如做嵌入的 EmbeddingGemma、做安全分类的 ShieldGemma、做视觉问答的 PaliGemma，以及做单细胞扰动预测的 CellGemma。

每个变体都归属于明确的一代基座。例如 Gemma 3 下面挂着 Gemma 3n、FunctionGemma、EmbeddingGemma、ShieldGemma 2 等，Gemma 4 下面挂着 DiffusionGemma、EmbeddingGemma 2 和 CellGemma。

许可方面，Gemma 4 使用 Apache 2.0 许可证，较早的 Gemma 系列适用 Gemma Terms of Use；生物医学模型大多另有 HAI-DEF 的使用条款，使用前要分别查看模型卡。

![图 1｜Gemma 家族一图看懂：主线、专能变体与生物医学模型](/figure/posts/gemma-family-2026/fig01.webp)

## 主线：Gemma 1 到 Gemma 4

| 代际 | 首发时间 | 尺寸 | 输入 | 主要特点 |
|---|---|---|---|---|
| **Gemma 1** | 2024-02 | 2B、7B | 文本 | 第一代开放文本模型，主要面向英文；提供预训练和指令微调版本 |
| **Gemma 2** | 2024-06/07 | 2B、9B、27B | 文本 | 延续纯文本路线，继续提升质量与部署效率 |
| **Gemma 3** | 2025-03 | 270M、1B、4B、12B、27B | 文本；4B 及以上支持图像 | 首次走向多模态；128K 上下文（1B/270M 为 32K），支持 140+ 语言；270M 于 2025-08 补上 |
| **Gemma 3n** | 2025-06 | E2B、E4B | 文本、图像、音频 | 面向手机和平板的端侧模型：MatFormer、PLE 缓存、条件参数加载、MobileNet-V5 视觉编码器，32K 上下文 |
| **Gemma 4** | 2026-03；12B Unified 2026-06 | E2B、E4B、12B、26B A4B、31B | 文本、图像、视频；E2B/E4B/12B 额外支持音频 | 当前主力：推理、工具调用、长上下文、MoE、端侧部署全面升级 |

Gemma 1 和 Gemma 2 主要解决的是“把 Gemini 同源技术做成可下载的开放文本模型”。Gemma 3 是一个明显的转折点：从纯文本扩展到图像理解，上下文拉到 128K，尺寸也从 1B 一直铺到 27B。Gemma 3n 则专门面向端侧，把模型拆成可嵌套、可按需加载的组件，让手机、平板和笔记本也能跑多模态模型。

### Gemma 4：当前主力

Gemma 4 是目前的默认起点。完整规格见 [Gemma 4 模型卡](https://gemma.ai/models/gemma-4/model-card/)：

| 型号 | 参数 | 输入 | 上下文 | 目标平台 |
|---|---|---|---|---|
| **E2B** | 2.3B effective（含嵌入约 5.1B） | 文本、图像、音频、视频 | 128K | 手机 / 端侧 |
| **E4B** | 4.5B effective（含嵌入约 8B） | 文本、图像、音频、视频 | 128K | 手机、笔记本 |
| **12B Unified** | 11.95B | 文本、图像、音频、视频 | 256K | 笔记本、工作站 |
| **26B A4B** | 25.2B 总参数，约 3.8B 激活，MoE | 文本、图像、视频（逐帧） | 256K | 桌面、服务器 |
| **31B** | 30.7B Dense | 文本、图像、视频（逐帧） | 256K | 服务器 |

几个值得理解的设计：

- **E 是 effective，不是名义参数量。** E2B、E4B 使用 Per-Layer Embeddings（PLE），每个解码层有自己的一组小嵌入表；这些表很大，但只做快速查表，所以实际计算和内存开销远小于总参数量。
- **A 是 active。** 26B A4B 是 Mixture-of-Experts：128 个专家中每次激活 8 个，再加 1 个共享专家。虽然只有约 4B 参数参与每个 token 的计算，但完整的 25.2B 权重仍然需要载入内存。
- **12B Unified 没有独立的多模态编码器。** 它直接把图像 patch 和音频波形投影到语言模型的嵌入空间，减少多模态延迟，也方便整体微调。
- **全系支持可配置的 thinking 模式、原生 system prompt、function calling 和多模态输入。** 图像支持可变宽高比、可变分辨率以及 70/140/280/560/1120 等视觉 token budget；视频按帧处理；音频只由 E2B、E4B 和 12B 原生支持。
- 全系还提供用于投机解码的 MTP（Multi-Token Prediction）draft model，在不损失生成质量的前提下加速推理。

## 围绕主线的专能变体

### 视觉-语言：PaliGemma / PaliGemma 2

PaliGemma 由 SigLIP 视觉编码器和 Gemma 语言模型组成，处理“图像 + 文本”输入，做图像描述、视觉问答、目标检测、OCR 等任务。PaliGemma 2 有 3B、10B、28B 三个尺寸，分别基于 Gemma 2 的 2B、9B、27B。需要注意：预训练版通常需要针对具体任务微调，才能得到稳定的结果。

### 内容安全：ShieldGemma / ShieldGemma 2

ShieldGemma 基于 Gemma 2，提供 2B、9B、27B 三个尺寸，用于评估文本输入和输出是否符合安全政策。ShieldGemma 2 是 4B 的图像安全模型，用来给图像打安全标签。两者都是安全分类器，不是通用聊天助手。

### 嵌入模型：EmbeddingGemma / EmbeddingGemma 2

- **EmbeddingGemma**：308M 文本嵌入模型，基于 Gemma 3，支持 100+ 语言和 2K 上下文；输出 768 维向量，可通过 MRL 截断到 512/256/128 维。量化后可以在不到 200 MB 内存的设备上运行。
- **EmbeddingGemma 2**：740M 多模态嵌入模型，基于 Gemma 4，把文本、代码、图像、视频、音频统一到同一个 768 维向量空间；8K 上下文，支持 128/256/512/768 维截断。它由 270M 文本主干、170M 视觉编码器和 300M 音频编码器组成，可以只加载需要的模态。

它们主要用于搜索、RAG、分类、聚类和语义相似度，而不是生成文本。

### 端侧工具调用：FunctionGemma

FunctionGemma 基于 Gemma 3 270M 微调，专门把自然语言转换成可执行的 API 调用。它适合本地智能体、智能家居、媒体控制、导航等“API 面明确、对延迟和隐私敏感”的场景；官方建议把它作为进一步微调的基础，而不是零样本直接使用。

### 文本扩散：DiffusionGemma

DiffusionGemma 是实验性模型，基于 Gemma 4 的 26B A4B MoE 架构，采用离散文本扩散：一次并行去噪一整块 token，而不是一个 token 接一个 token 地自回归生成。它支持文本、图像和视频输入，不支持音频；主要面向单机低并发的本地高速生成，而不是高并发的云端服务。

### 研究型变体

- **Gemma APS**：把文本切分成独立的命题或事实，适合事实核查、检索和生成评估，提供 2B 和 7B。
- **Gemma Scope / Gemma Scope 2**：可解释性工具，提供稀疏自编码器（SAE）和 Transcoder，用来检查模型各层的内部特征。Scope 2 面向 Gemma 3。
- **DataGemma**：2024 年的研究项目，探索用 Data Commons 的统计数据约束生成。RIG 和 RAG 两个 27B 变体的权重仍可下载，但托管端点和配套 Colab 已退役。
- **RecurrentGemma**：基于 Griffin 混合架构，将门控线性递归与局部滑动窗口注意力结合，目标是比同规模 Transformer 更低的内存和更高的长序列吞吐。

[Gemma Releases](https://gemma.ai/models/releases/)还记录了 CodeGemma（代码专用）、T5Gemma / T5Gemma v2（编码器-解码器架构）、TranslateGemma（4B/12B/27B 翻译模型）和 VaultGemma（1B 差分隐私模型）等发布。它们不在模型总览的主树里，但属于 Gemma 生态的一部分。

## 生物医学专线：MedGemma 与 HAI-DEF

阅读 `gemma.ai/models` 时容易忽略一点：**模型主树里只列了 CellGemma**。真正面向医疗的 MedGemma、MedSigLIP、MedASR、TxGemma、EmbeddingGemma for Biomedicine 等，属于 Google Health AI Developer Foundations（HAI-DEF）集合，使用各自的 HAI-DEF 条款。HAI-DEF 里也有并非 Gemma 架构的模型，不能一概称为“Gemma 变体”。

### MedGemma：从医疗多模态到临床工作流

**MedGemma 1**（2025-05；27B 于 2025-07 发布）是 Gemma 3 的医疗微调版本：

- 4B 多模态版，提供预训练版（`-pt`）和指令微调版（`-it`）；
- 27B 文本版，只训练医疗文本；
- 27B 多模态版，覆盖医疗图像、医疗记录与医疗文本理解；
- 视觉部分使用在去标识化医疗数据上预训练的 MedSigLIP 编码器，覆盖胸片、皮肤科、眼科和病理图像。

它面向医疗问答、报告生成、医学影像理解、EHR 和医学文档处理等需要文本生成的任务。

**MedGemma 1.5 4B**（2026-01）在 4B 多模态模型上继续增强：

- 3D CT / MRI 体积影像；
- 全切片病理图像（WSI）；
- 纵向胸片对比；
- 胸片解剖结构和病灶的 bounding box 定位；
- 化验单等非结构化医疗 PDF 的结构化提取；
- 医疗 EHR 文本理解；
- 医疗文本推理和 2D 图像性能的提升。

**MedGemma 2**（2026-12-03）是基于 Gemma 4 的最新一代，发布两个指令微调尺寸，架构上不改动 Gemma 4：

| 型号 | 参数 | 输入 | 上下文 | 定位 |
|---|---|---|---|---|
| **MedGemma 2 4B (E4B)** | 约 8B（含 PLE），4.5B effective | 文本、图像/体积影像/视频、音频 | 验证至 128K | 端侧、移动、本地开发 |
| **MedGemma 2 26B MoE (A4B)** | 25.2B 总参数，约 3.8B 激活 | 文本、图像/体积影像/视频 | 验证至 128K；架构支持 256K | 医院本地服务器、私有云 |

MedGemma 2 的重点，是从“多模态问答”转向**能够接入临床工作流的推理模型**：

- **原生 tool calling**：可生成 FHIR API 查询、SQL 查询和 Python 代码，用于多步骤 EHR 检索与医学计算；
- **临床 grounding / RAG**：可基于提供的临床指南和生物医学文献作答并给出引用；
- **医疗语音**：4B 版本支持医疗语音输入和听写转写（26B 不支持音频）；
- **长上下文 EHR 和医疗文档理解**：支持 FHIR 数据、临床记录、化验单和处方等；
- 改用 Gemma 4 原生视觉编码器，不再使用 MedSigLIP。

模型卡给出的几个直观数字：MedGemma 2 4B 在 MedQA（4 选 1）上达到 82.3，高于 MedGemma 1.5 4B 的 69.1；MedAgentBench 成功率为 53.3（26B A4B 为 86.3）；在内部的 Grounded Clinical QA 上，两个尺寸分别为 94.8 和 95.6，而 MedGemma 1.5 4B 为 13.1。这些数字来自各自的评测设置，不能直接外推到真实临床场景，但能看出代际差异。

### EmbeddingGemma for Biomedicine：生物医学多模态检索底座

2026-12-17 发布的 EmbeddingGemma for Biomedicine 是 HAI-DEF 中的**领域专用开放权重多模态嵌入模型**，基于 EmbeddingGemma 2 和 Gemma 4 架构。官方仓库把它定位在**非生成式**的医疗与生命科学开发工作流：多模态搜索、临床检索增强生成（RAG）、零样本分类和线性探测；如果需要生成式医疗应用，官方推荐使用 MedGemma。

- 总计 740M 参数；文本 + 图像模式约 440M 活跃参数，纯文本约 270M；
- 将临床文本、纵向 EHR、临床指南、生物医学文献、2D/多视角医学图像和序列化的单细胞 RNA-seq 表达谱映射到同一个 768 维空间；
- 支持 8K 上下文和 Matryoshka 维度截断（768/512/256 维经过训练；128 维可用，但不在 MRL 训练范围内，效果会明显下降）；
- 典型用途包括医学图文检索、临床 RAG、指南检索、零样本分类、线性探测和细胞聚类；
- 可与 MedGemma 2 搭配做私有化部署的临床 RAG；
- 其音频编码器继承自 EmbeddingGemma 2，但没有针对生物医学音频做适配或评估。
- **许可证分两部分**：模型权重适用 HAI-DEF Terms of Use；GitHub 仓库中的代码和 notebook 使用 Apache 2.0。

#### 官方 GitHub 仓库里有什么

[Google-Health/embeddinggemma-biomed](https://github.com/Google-Health/embeddinggemma-biomed) 提供了 10 个可直接运行的 notebook，覆盖从推理到微调的完整流程：

| 类别 | Notebook | 内容 |
|---|---|---|
| 快速上手 | [quick_start_with_hugging_face](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/quick_start_with_hugging_face.ipynb) | 用 Hugging Face + Sentence Transformers 在本地计算医学图像与文本嵌入，包含任务前缀和 768/512/256 维截断 |
| 分类 | [zero_shot_classification](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/zero_shot_classification.ipynb) | 无需标注数据，通过比较图像嵌入与文本提示做单标签/多标签医学图像分类 |
| 分类 | [multi_image_classification](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/multi_image_classification.ipynb) | 把一个皮肤科病例的多张照片编码为一个输入，并与单图、平均嵌入或平均分数对比 |
| 检索 | [image_text_and_literature_retrieval](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/image_text_and_literature_retrieval.ipynb) | 从生物医学文章中检索图表和图注，以及用不同任务前缀检索能回答生物医学问题的 PubMed 摘要 |
| 检索 | [clinical_guideline_retrieval](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/clinical_guideline_retrieval.ipynb) | 用患者病历或简短问题检索临床实践指南的相关章节 |
| 检索 | [ehr_retrieval](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/ehr_retrieval.ipynb) | 把合成患者的 FHIR 资源转换成文本，再检索与问题相关的医疗记录 |
| 线性探测 | [linear_probe_image_classification](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/linear_probe_image_classification.ipynb) | 在冻结的图像嵌入上训练线性分类器，并评估所需标注样本量 |
| 线性探测 | [single_cell_linear_probe](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/single_cell_linear_probe.ipynb) | 将单细胞 RNA-seq 过滤到 18,080 个训练用 canonical genes，写成文本后嵌入，用 UMAP 可视化并训练癌细胞系线性分类器 |
| 微调 | [fine_tune_with_hugging_face](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/fine_tune_with_hugging_face.ipynb) | 用 Hugging Face 对图像-文本对做对比式微调 |
| 微调 | [fine_tune_for_image_classification](https://github.com/Google-Health/embeddinggemma-biomed/blob/main/notebooks/fine_tune_for_image_classification.ipynb) | 加分类头进行多标签图像分类微调 |

仓库还包含 `notebooks/canonical_genes.tsv`。官方单细胞 notebook 给出了训练时的预处理细节：先把基因过滤到 18,080 个 canonical human genes（训练集排除了 `MALAT1` 等高丰度非信息转录本），再把保留的 counts 归一化到 10,000 并做 `log1p`；随后按表达量从高到低排序，同值基因归为一组，写成“表达基因数 + 0.5 宽度的表达直方图 + 最多 2,048 个高表达基因”的文本；单细胞输入不做任务前缀，最大序列长度设为 6,400。跳过这一步基因过滤会让归一化和基因排序失真。

实践上，quick start 建议在支持 `bfloat16` 的 GPU（如 NVIDIA L4、A100）上运行，也可以在 CPU 上用 `float32`，但会慢很多；纯文本或单细胞输入可以只加载文本编码器，跳过视觉编码器。做维度截断后，需要在 `float32` 中重新归一化向量。

### CellGemma：细胞扰动预测

CellGemma 是 Gemma 4 E4B 在单细胞扰动数据上的微调版本，也是 `gemma.ai/models` 模型中直接列出的生物模型：

- 非对话模型，词表扩展了约 20K 个人类蛋白编码基因符号，每个基因用一个 token；
- 输入包括基线表达谱、扰动信息和数据集级别的 mean-shift 基线；
- 模型预测的是**残差差异表达基因的排序列表**：`+GENE` 表示上调，`-GENE` 表示下调；
- 第二阶段用数据集特定的 ExpressionDecoder 把基因排序还原成连续表达量和 log-fold change；
- 训练覆盖小分子、CRISPR、细胞因子和临床队列等 10 个公共扰动数据集，评估包含未见扰动、未见机制、未见供体和未见细胞系等泛化拆分；
- 上下文长度 16K，适合做小分子筛选、靶点优先级排序、机制探索和组合扰动假设生成；
- 只面向研究使用，不能用于临床诊断或治疗决策，预测结果仍需实验验证。

### TxGemma：治疗学与药物发现

TxGemma 基于 Gemma 2，提供 2B、9B、27B 三个尺寸，使用 Therapeutics Data Commons 的 66 个治疗学任务进行指令微调。它擅长性质预测、药物-靶点相互作用、临床 trial 结果预测等任务；9B 和 27B 还有 Chat 版本，可以用自然语言解释预测理由。

### MedSigLIP 与 MedASR：配套组件

- **MedSigLIP**：基于 SigLIP-400M 的医学图像-文本双塔编码器，视觉和文本编码器各 400M，支持 448×448 图像输入，适合零样本分类、线性探测和医学图文检索。它是 MedGemma 1 和 1.5 的视觉编码器。它本身不是生成模型。
- **MedASR**：105M 参数的医疗语音识别模型，基于 Conformer 架构，用超过 5,000 小时去标识化医生口述数据训练，覆盖放射科、家庭医学和内科听写；当前仅支持英文。它不是 Gemma 架构，但可以作为 MedGemma 的前端：先转写语音，再交给 MedGemma 做问答或摘要。

### 一张表汇总生物医学模型

| 模型 | 基座 / 架构 | 主要用途 | 备注 |
|---|---|---|---|
| MedGemma 1 | Gemma 3 | 医疗文本与图像理解 | 4B 多模态、27B 文本、27B 多模态 |
| MedGemma 1.5 | Gemma 3 | 3D 影像、WSI、纵向胸片、文档与 EHR | 4B 多模态 |
| MedGemma 2 | Gemma 4 | 临床推理、工具调用、RAG、EHR、医疗语音 | 4B E4B 与 26B A4B |
| EmbeddingGemma for Biomedicine | EmbeddingGemma 2 / Gemma 4 | 生物医学多模态检索与嵌入 | 740M 总参数，768 维；代码 Apache 2.0 |
| CellGemma | Gemma 4 E4B | 单细胞扰动预测 | 非对话模型，研究用途 |
| TxGemma | Gemma 2 | 治疗学性质预测与对话 | 2B / 9B / 27B |
| MedSigLIP | SigLIP-400M | 医学图像-文本检索与分类 | 非 Gemma 解码器 |
| MedASR | Conformer | 医疗听写语音识别 | 非 Gemma 架构，仅英文 |

## 实际该怎么选

- **通用本地助手 / 端侧应用**：优先 Gemma 4 E2B、E4B；需要更强推理时用 12B、26B A4B 或 31B。
- **纯文本搜索、分类、聚类、RAG**：用 EmbeddingGemma；需要图文音视频统一检索时用 EmbeddingGemma 2。
- **医疗文本与图像问答、报告生成**：MedGemma 1.5 4B 或 MedGemma 2。
- **需要工具调用、FHIR / EHR 推理、医疗语音或指南接地**：MedGemma 2 4B（端侧）或 26B A4B（服务器）。
- **医学图像分类和检索，不生成文本**：MedSigLIP 或 EmbeddingGemma for Biomedicine。
- **单细胞扰动预测**：CellGemma。
- **药物发现与治疗学性质预测**：TxGemma。
- **医疗听写**：MedASR。
- **内容安全审核**：ShieldGemma（文本）或 ShieldGemma 2（图像）。

## 几个容易踩的坑

1. **通用 Gemma 4 不等于医疗模型。** 如果任务涉及医学知识、EHR、医学影像或临床指南，应优先评估 MedGemma 系列；反过来，MedGemma 2 也不应未经适配与验证就直接进入临床。
2. **MedSigLIP、MedASR 不是 Gemma 架构。** 它们是 HAI-DEF 中与 MedGemma 配套的专用组件，只是经常一起使用。
3. **参数名称要看清。** E2B / E4B 是 effective parameters，`26B A4B` 是总参数 25.2B、激活约 3.8B 的 MoE；`4B` 和 `4.5B` 也并非简单等价。
4. **上下文长度的“架构支持”和“已验证”可能不同。** 例如 MedGemma 2 26B 的 Gemma 4 架构支持 256K，但模型卡当前验证到 128K。
5. **许可证不是统一的。** Gemma 4 是 Apache 2.0，较早的 Gemma 系列是 Gemma Terms of Use，HAI-DEF 模型使用 HAI-DEF 条款；EmbeddingGemma for Biomedicine 的权重是 HAI-DEF Terms，而仓库代码是 Apache 2.0。商用或二次分发前要逐个确认。
6. **生物医学模型的输出需要验证。** MedGemma、CellGemma、MedASR 都明确说明预测可能出错，不能替代实验验证或临床判断。

## 参考链接

- [Gemma Models 总览](https://gemma.ai/models/)
- [Gemma Releases](https://gemma.ai/models/releases/)
- [Gemma 4 模型卡](https://gemma.ai/models/gemma-4/model-card/)
- [Gemma 3 模型卡](https://gemma.ai/models/gemma-3/)
- [Gemma 3n 总览](https://gemma.ai/models/gemma-3n/)
- [CellGemma 模型卡](https://gemma.ai/models/cellgemma/model-card/)
- [EmbeddingGemma 2 模型卡](https://gemma.ai/models/embeddinggemma/model-card-v2/)
- [Health AI Developer Foundations 文档](https://developers.google.com/health-ai-developer-foundations/overview)
- [MedGemma 2 模型卡](https://developers.google.com/health-ai-developer-foundations/medgemma/model-card)
- [MedGemma 1.5 模型卡](https://developers.google.com/health-ai-developer-foundations/medgemma/model-card-v1.5)
- [EmbeddingGemma for Biomedicine 模型卡](https://developers.google.com/health-ai-developer-foundations/embeddinggemma-biomed/model-card)
- [EmbeddingGemma for Biomedicine GitHub 仓库](https://github.com/Google-Health/embeddinggemma-biomed)
- [EmbeddingGemma for Biomedicine Notebooks](https://github.com/Google-Health/embeddinggemma-biomed/tree/main/notebooks)
- [TxGemma 模型卡](https://developers.google.com/health-ai-developer-foundations/txgemma/model-card)
- [MedSigLIP 模型卡](https://developers.google.com/health-ai-developer-foundations/medsiglip/model-card)
- [MedASR 模型卡](https://developers.google.com/health-ai-developer-foundations/medasr/model-card)
