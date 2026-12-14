---
title: Epigenome_track_plot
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
  - ChIP-seq
  - ATAC-seq
  - HiC
  - R
  - Python
date: 2021-10-27 19:06:50
updated: 2026-12-14 11:30:00
keywords:
  - epigenome track
  - bigWig
  - Hi-C
  - ggplot2
  - ChromSkills
description: 表观基因组轨道图与 3D 基因组可视化：从 R/ggplot2 实践到 2023–2026 新工具盘点，兼谈 ChromSkills。
photos:
---

# Epigenome track 可视化：从 R/ggplot2 到 3D 基因组与 agent 工具（2026 更新）

> **导语**：2021 年写这篇时，正文只有两句话和一个仓库链接。五年过去，“把多条量纲不同的信号对齐到同一条基因组坐标轴上”这件事没变，变的是工具链：R 端多了更省事的封装，Hi-C 分析被 cooler/cooltools 统一，而 ChromSkills 这类“给 agent 用的领域 Skill 库”开始把老手的默认参数写成可审计的规则。以下是一次迟到的更新。

## 一、轨道图难在哪

- **坐标**：BED 是 0-based half-open，GFF/IGV 显示按 1-based 计，差一位；跨工具拼图时最容易出错。
- **量纲**：y 轴是 RPM/CPM 还是相对 input 的 fold-change，log 还是不 log，多条轨道要不要共享 y 轴范围，都会改变读者对“强/弱”的判断。
- **平滑与降采样**：rolling mean（常见 100 bp 窗口）会改变 peak 的胖瘦；为了出图快而 down-sample，弱信号可能直接消失。
- **版式**：所有 panel 必须共享 x 轴、宽度像素级一致，否则基因模型和信号条对不齐——这正是 IGV 截图 + Illustrator 的痛点。

所以出版级轨道图的本质，是一个**受约束的多面板布局问题**，不是“画一条曲线”。

## 二、2021 年的方案：PlotEpiTrackByR

仓库：[Landau1994/PlotEpiTrackByR](https://github.com/Landau1994/PlotEpiTrackByR)，MIT，R。当时的动机很直接：把 IGV 截图后在 Adobe Illustrator 里反复对齐、改字体、调色块的时间省下来。

两个核心函数改编自 [Signac](https://doi.org/10.1038/s41592-021-01282-5)（Stuart et al., *Nature Methods* 2021）里的 `AnnotationPlot()` 与 `BigwigTrack()`：

- `myGenePlot()`：从 TxDb/org.db 取转录本，画带链方向箭头的基因模型；
- `myBigwigTrack()`：按区域读 bigWig，支持平滑、log 归一、bar/面积样式、y 轴范围与降采样；
- 辅助函数负责 bedGraph → bigWig（依赖 `bedGraphToBigWig` 与 `chrom.sizes`），以及把 TxDb 展开成绘图用的 data.frame。

骨架大致是这样（参数以仓库 readme 为准）：

```r
source("myfunction_lib.R")
region <- "chr10:128222630-128407404"

p_gene <- myGenePlot(annotation = mm9.tx, region = region,
                     arrow_sbreaks = 600, font_size = 18, label_size = 3)

p_bw <- myBigwigTrack(region = as(region, "GRanges"),
                      bigwig = "data/ENCODE_mESC_DNaseI.bw",
                      smooth = 100, lognorm = FALSE, type = "bar",
                      y_label = "DNase-seq", track.color = "#446195",
                      max.downsample = 3000, downsample.rate = 0.1)

library(patchwork)
p_gene / p_bw
```

示例里复现了 *Nature* 2016 小鼠植入前胚胎 ATAC-seq 的 Fig 1b、ENCODE mESC DNaseI 轨道；Hi-C 用 `GENOVA::pyramid()` 画三角，多张图用 `patchwork`/`cowplot` 拼。

![多阶段 ATAC-seq 信号轨道与基因模型](/figure/posts/epigenome-track-plot/atac-seq-track-r.webp)

*图 1：用 `myBigwigTrack()`/`myGenePlot()` 画出的多轨道图——2-cell 到 ICM 各两个重复、不同细胞数的 mESC、ENCODE DNase-seq 与基因模型共享同一条坐标轴（mm9，chr10:128,222,630–128,407,404）。*

局限也明显：

1. 函数靠 `source()` 加载，不是包：没有文档、版本号与测试；
2. 直接改编 Signac 1.4.0 的实现（而不是调用其 API），上游升级后容易坏；
3. Hi-C 只覆盖三角热图，没有 TAD/loop 叠加与 P(s) 曲线；
4. 仓库自 2021 年后没有新提交。

所以下面这半篇，基本是“如果今天重做，会选什么”。

## 三、2022–2026：可以换上的新工具

严格按“最近三年”算是 2023 年起；下面把几个更早发布、但现在仍是默认选项或仍在活跃维护的工具（如 trackViewer、plotgardener）也放进来，年份栏保留真实年份，方便判断。

### 3.1 静态轨道图

| 工具 | 语言 | 年份 | 特点 |
|---|---|---|---|
| trackplot | Python | 2023 | 组合多组学：RNA-seq sashimi、ATAC/ChIP 信号、单细胞 ATAC+RNA 同图；可编程，也能出交互网页 |
| ggcoverage | R | 2023 | BAM/BigWig/bedGraph/TSV 输入，多分组多组学 coverage，峰值叠加，纯 ggplot2 定制 |
| tidyCoverage | R/Bioc | 2024 | 先把 coverage 抽成 CoverageExperiment，按 feature 聚合后画 TSS/peak 热图与曲线，与 plyranges 工作流打通 |
| pyGenomeTracks 3.8+ | Python | 2023+ | ini 配置式轨道：bigWig、narrowPeak、Hi-C/mcool、TAD、arcs；R 端可用 rGenomeTracks 包一层 |
| plotgardener | R | 2022 | 坐标式多面板排版，支持 Hi-C 三角/方阵；做出版级多 panel 仍是首选之一 |
| trackViewer | R/Bioc | 2019 | 轨道层叠 + `browseTracks()` 交互浏览（htmlwidget）；`lolliplot()`/`dandelionPlot()` 画密集变异与甲基化；能画 Hi-C 交互弧；至今仍在维护 |
| Gviz | R/Bioc | 长期维护 | 经典 Track 对象体系；更新慢，胜在稳定、示例多 |

- **trackplot** 的卖点是把“同一区域、不同 assay”放进一张图，并生成可交互网页；给合作者看时比静态 PDF 省事。
- **ggcoverage** 与 **tidyCoverage** 代表 R 端两种思路：前者“输入文件→成图”一条龙，后者“先整理成 tidy 数据结构，再自己用 ggplot2 画”，更适合嵌进已有的 SummarizedExperiment/Seurat 工作流。
- **pyGenomeTracks** 仍是“不想写代码时最快出图”的答案：一个 ini 描述全部轨道，命令行一次渲染；新版支持 `mcool` 方阵与 `vhighlight` 区域高亮，Hi-C 场景更顺手。
- **trackViewer** 是老包里最值得补上的一条：`browseTracks()` 把整组轨道变成可在浏览器里缩放、开关的 htmlwidget，`lolliplot()`/`dandelionPlot()` 专治密集的变异与甲基化点位，`importGInteractions()` 还能直接读 `.hic`/`.cool`。如果只想要“一个包从基因模型、信号到变异和交互弧全包”，它仍然很省事。
- 甲基化/修饰碱基是另一条线：nanopore 数据常用 **methylartist**（2022）配合 IGV 看单读段甲基化，与 bigWig 轨道的思路不同。

### 3.2 交互式浏览器

| 工具 | 年份 | 适合 |
|---|---|---|
| JBrowse 2 | 2023 | 模块化浏览器，结构变异（SV）与共线性视图强，适合做项目内共享入口 |
| igv.js | 2023 | 把 IGV 嵌进网页/补充材料，API 简单 |
| Gosling.js | 2022 | 语法化的基因组可视化，适合自定义视图与大规模轨道 |
| Chromoscope | 2023 | 多尺度看 SV，轨道与矩阵联动 |
| HiGlass | 2018 起 | Hi-C/轨道的 tile 服务，多尺度缩放的事实标准 |

选择逻辑很简单：**投稿图**用静态（R 或 pyGenomeTracks），**探索与分享**用浏览器。两者不冲突——常见做法是先用 HiGlass 找区域，再用 pyGenomeTracks 出终稿。

### 3.3 Hi-C / 3D 基因组

Hi-C 这五年最大的变化不是“又出了个新包”，而是**格式与工具链收敛**：`cooler`（HDF5、多分辨率 mcool）几乎成了事实标准，Python 侧围绕它长出一整套分析工具。

| 工具 | 语言 | 年份 | 用途 |
|---|---|---|---|
| cooltools | Python | 2024 | insulation/boundary、TAD、loop、P(s)、saddle、compartment；命令行 + API |
| HiCool | R/Bioc | 2023 | fastq → mcool 的 R 接口，附 QC 报告 |
| HiContacts | R/Bioc | 2022 | ggplot2 风格的 Hi-C 矩阵、P(s)、compartment/TAD/loop |
| scGHOST | Python | 2024 | 单细胞 subcompartment 注释（图嵌入 + 约束随机游走） |
| scNanoHi-C | 实验+分析 | 2023 | 长读长单细胞 Hi-C，看单细胞内 multiway 互作 |
| C.Origami | Python | 2023 | 序列 + 细胞类型表观信号 → 预测 3D 接触图，可做 in silico 扰动 |
| HiCFoundation | Python | 2026 | Hi-C 基础模型（ViT 式 masked autoencoder，1,015 套 Hi-C、300+ 物种），做分辨率增强、loop 检测与跨物种/多组学 |
| BandHiC | Python | 2025（预印本） | 带状存储把内存压下来，目标亚 kb 分辨率 Hi-C |

静态出图方面，R 端除了 HiContacts，也可以用 trackViewer 的 `importGInteractions()` 读 `.hic`/`.cool`，把交互弧叠在基因模型和信号轨道旁边；要做矩阵层面的定量分析，还是 cooler/cooltools 这条线更合适。

![Hi-C 三角热图与 ATAC-seq 轨道混排](/figure/posts/epigenome-track-plot/hic-pyramid-genova.webp)

*图 2：`GENOVA::pyramid()` 画的 Hi-C 三角热图（ICM），下方叠 2-cell 到 ICM 的 ATAC-seq 轨道与基因模型（chr10:94–97 Mb）；矩阵与线性轨道共享横轴，这是“矩阵 + 轨道”混排的典型版式。*

再往上一层是“从序列直接预测”的模型：**AlphaGenome**（Nature 2026）把 3D 接触图谱和 5,930 条功能轨道一起预测（站内已有[一篇笔记](/2026/02/25/AlphaGenome/)），**Borzoi** 预测 RNA-seq coverage，**EpiGePT** 预测跨细胞系的染色质状态。它们的输出可以直接当成“预测轨道”画进 track 图，与实验 bigWig 并排比较——这是 2021 年时还不太现实的用法。

> **这份列表肯定不全。** 只挑了“近期活跃 + 解决具体痛点”的一小部分；Sushi、ggbio、coolbox 等更早或更垂直的工具没有展开，IGV/UCSC/WashU 这类浏览器也不在比较范围内。欢迎到[博客源码仓库](https://github.com/Landau1994/landau1994.github.io)提 issue 或 PR，补充你常用的包和使用场景。

## 四、ChromSkills：把“分析套路”写成 agent 的 Skill

2026 年比较值得单独说的一篇，是 Genome Biology 上的 **ChromSkills**：

> **Yuxuan Zhang, Yiman Wang, Yang Tan, Yong Zhang.** *ChromSkills enables interpretable and domain-guided agentic chromatin data analysis.* **Genome Biology** 2026, 27:370. <https://doi.org/10.1186/s13059-026-04263-z>

一句话：它把染色质分析的专家决策逻辑与参数选择规则，写成了一组**模块化、人可读的 Skill**，绑定到结构化的工具接口上，让支持 Skills 的 coding agent（Claude Code 等）按自然语言任务去组合执行。

- **覆盖范围**：ChIP-seq、ATAC-seq、WGBS、Hi-C，以及多组学整合；以 Docker 环境分发。
- **设计取向**：不是把完整流程写死成 pipeline，而是把“该用哪个工具、参数怎么选”拆成可组合的 Skill，每个 Skill 通过 MCP 暴露的工具接口落地。
- **和轨道图直接相关的**：`track-generation` —— 从 BAM 生成归一化 bigWig（RPM 或 fold-change），ATAC 自动做 Tn5 offset 校正；还能算 TSS/target region 附近的 signal profile（deepTools 的 computeMatrix/plotProfile 那套）。
- **论文结论**：在若干代表性分析上，相对不受约束的 LLM 分析，工具与参数选择的一致性、执行稳定性、token 效率都有改善。

我的看法（这部分是个人判断）：

- 它的价值不在“模型更聪明”，而在**把默认参数显式化**——归一化方式、peak 合并距离、TAD 分辨率这类“老手凭经验”的选择，变成了可以 review、可以版本管理的文本；
- 代价是环境约束（Docker、支持 Skills 的平台）和与具体工具版本的绑定；
- 对非常规物种或 assay，Skill 里的默认值未必适用，需要自己改；
- 输出仍然要人审。自动选出的参数是否匹配你的生物学问题，Agent 不会替你判断。

通用型的 skill 库（如 BioSkills 一类）覆盖更广，ChromSkills 则只做染色质、做得更深。如果只是偶尔画一张图，没必要上 agent；但如果是“几十个样本、同一套流程反复跑”，这种把流程固化成 Skill 的思路，比每次重写脚本更可持续。

## 五、今天的选型建议

1. **单区域、论文终稿、要精确控制** → R 的 `ggplot2` + `patchwork`（或 `plotgardener`）；密集变异/甲基化点位用 `trackViewer` 的 lollipop/dandelion；Hi-C 三角/方阵用 `HiContacts` 或 `pyGenomeTracks`。
2. **多样本/多组学快速出图** → `pyGenomeTracks`（ini）或 `trackplot`；R 用户选 `ggcoverage`。
3. **按 feature 聚合**（TSS、peak 中心）→ `tidyCoverage` + `ggplot2`。
4. **交互探索/共享** → `JBrowse 2`、`igv.js`、`HiGlass`；看 SV 用 `Chromoscope`。
5. **Hi-C 分析** → `cooler`/`mcool` + `cooltools`；R 端 `HiCool` → `HiContacts`。
6. **批量、可复现、少写胶水代码** → 容器 + `ChromSkills` 一类 skill，并把 skill 版本与镜像一起钉住。
7. **无论走哪条路**：把归一化方式、平滑窗口、分箱大小写进 Methods；保存中间 bigWig/mcool，别只留 PDF。

## 参考

- 仓库与旧文
  - PlotEpiTrackByR：<https://github.com/Landau1994/PlotEpiTrackByR>
  - Signac：Stuart et al., *Nat Methods* 2021, <https://doi.org/10.1038/s41592-021-01282-5>
- 轨道与浏览器
  - trackplot：<https://doi.org/10.1371/journal.pcbi.1011477>
  - ggcoverage：<https://doi.org/10.1186/s12859-023-05438-2>
  - tidyCoverage：<https://bioconductor.org/packages/tidyCoverage>
  - pyGenomeTracks：<https://github.com/deeptools/pyGenomeTracks>
  - plotgardener：<https://doi.org/10.1093/bioinformatics/btac057>
  - JBrowse 2：<https://doi.org/10.1186/s13059-023-02914-z>
  - igv.js：<https://doi.org/10.1093/bioinformatics/btac830>
  - Gosling.js：<https://doi.org/10.1109/TVCG.2021.3114876>
  - Chromoscope：<https://doi.org/10.1038/s41592-023-02056-x>
  - methylartist：<https://doi.org/10.1093/bioinformatics/btac292>
  - trackViewer：<https://doi.org/10.1038/s41592-019-0430-y>
- 3D 基因组
  - cooltools：<https://doi.org/10.1371/journal.pcbi.1012067>
  - HiCool：<https://bioconductor.org/packages/HiCool>
  - HiContacts：<https://bioconductor.org/packages/HiContacts>
  - scGHOST：<https://doi.org/10.1038/s41592-024-02230-9>
  - scNanoHi-C：<https://doi.org/10.1038/s41592-023-01978-w>
  - C.Origami：<https://doi.org/10.1038/s41587-022-01612-8>
  - HiCFoundation：<https://doi.org/10.1038/s41592-026-03097-8>
  - BandHiC（预印本）：<https://doi.org/10.1101/2025.10.16.682752>
- 预测模型
  - [AlphaGenome 笔记](/2026/02/25/AlphaGenome/)
  - Borzoi：<https://doi.org/10.1038/s41588-024-02053-6>
  - EpiGePT：<https://doi.org/10.1186/s13059-024-03449-7>
- Agent / Skill
  - ChromSkills：<https://doi.org/10.1186/s13059-026-04263-z>
  - 代码：<https://github.com/TongjiZhanglab/ChromSkills>
