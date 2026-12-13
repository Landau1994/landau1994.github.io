---
title: CNS 论文汉化：把论文译成中文，也排成期刊的样子
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: 'https://github.com/Landau1994'
authorAbout: 'https://github.com/Landau1994'
authorDesc: An apprentice in bioinformatics
mathjax: false
categories:
  - implementation
tags:
  - note
  - codex
  - xelatex
  - paper-translation
date: 2026-12-13 16:45:00
keywords:
  - CNS 论文汉化
  - 论文翻译
  - XeLaTeX 模板
  - Codex 技能
  - 期刊排版
description: 一个面向 Codex 的论文汉化技能：按原刊版式把英文论文、综述与指南译成中文，交付可编辑的 XeLaTeX 与 PDF。24 本期刊、27 套样板、89 页演示。
photos:
---

> **项目** ｜ 仓库：[Landau1994/cns-paper-translation](https://github.com/Landau1994/cns-paper-translation) ｜ 24 本期刊 · 27 套样板 · 89 页演示 ｜ MIT

把一篇英文论文翻成中文，常见的流程是：PDF → 复制 → 翻译 → 贴进 Word。译文也许一字不差，版面却全丢了——双栏变单栏，图注和图片分家，摘要、正文、方法挤成一片，参考文献编号也对不上。读者得先在脑子里把论文重新搭一遍。

**CNS 论文汉化**是一个面向 Codex 的技能，处理的就是后半件事：读原刊的版式，把中文译文按同样的结构重新排出来，交付可编辑的 XeLaTeX 源文件与 PDF。它不替你判断译文好坏，校对仍然要人来；但它把「译稿看起来像论文」这件事做成了可复用的流程。

![九本期刊各取一张首页的总览，演示页均为中性占位内容](/figure/posts/cns-paper-translation/overview.webp)

## 先分清版面，再谈翻译

Cell、Nature、Science 是三种不同的阅读节奏，不是三种字体。

- **Cell** 用蓝色通栏摘要和红色层级；Review 用作者—年份引文，Article 换成数字上标，并在正文前插一页独立的图形摘要。
- **Nature** 是黑白衬线，首页把日期与作者摘要分成窄宽两栏，作者单位压在页脚；Review 与提前在线 Article 的首页结构也不一样。
- **Science** 在正文之前先给一页研究摘要：红色学科标签、示意图和要点清单都在这一页，正文从左边栏起题名。

![Cell 样板页：蓝色 SUMMARY、红色小标题与双栏正文](/figure/posts/cns-paper-translation/cell.webp)

同一本刊，不同年代、不同文章类型，版式还会变。所以技能里没有「万能模板」，而是一套一套的样板：每套保留题名层级、摘要形式、栏结构、图注位置和引文方式，再按中文长度重新分页。

## 27 套样板，覆盖 24 本期刊

按家族分：

- **Cell 家族**：Cell、Immunity、Neuron、Developmental Cell、Med
- **Science 家族**：Science、Science Immunology
- **Nature 家族**：Nature、Nature Genetics、Nature Biotechnology、Nature Methods、Nature Machine Intelligence、Nature Cardiovascular Research
- **Nature Reviews**：Cardiology、Neuroscience、Genetics
- **医学四大刊**：NEJM、The Lancet、JAMA、The BMJ
- **心血管**：Circulation、Circulation Research、Cardiovascular Research、European Heart Journal
- **指南变体**：Circulation 指南、EHJ／ESC 指南，各自保留推荐等级与证据体系
- **预印本**：A4 单栏

覆盖范围也不只是首页：结构化或非结构化的摘要、双栏正文、图注与图的相对位置、跨页表、框文、方法、各类声明与文末原文信息，都在样板里。这些页面是从已核验文章的版式里提炼的中性演示，用占位文字和原创示意图拼成，不是期刊官方模板；真的拿去排某一篇论文时，仍要按原稿逐页核对。

![Science Immunology 样板页：左侧宽栏连续摘要、右侧版权窄栏与同页双栏开篇](/figure/posts/cns-paper-translation/science-immunology.webp)

## 从原文到译稿

技能的主体不是模板，而是流程。`SKILL.md` 把一次全文汉化拆成六步：

1. **先建内容清单**：区分 PDF 物理页与原刊页码，列出摘要、正文各节、方法、图注、参考文献与各类声明；独立研究摘要页、编辑摘要、框文也算内容。没有提供的补充材料，不当作已经翻译。
2. **按阅读顺序取文**：双栏按栏抽取，用页面图像复核跨页续段、连字符、上下标与希腊字母；扫描页先 OCR，再对照图像校核。
3. **统一术语再翻译**：基因与蛋白名、数值、单位、样本量、统计阈值、图表编号保持可追溯；否定、比较方向、因果强度与不确定性不能丢。原文有疑点时，区分排印错误与实质矛盾，不静默改数据。
4. **排版**：沿用原刊的纸张比例、栏结构、题名层级、引文方式与图注位置，按中文长度重新分页。图内英文默认保留，图注完整翻译，并附上图内文字的中文释义；只有明确要求时才替换图内文字。
5. **清理下载来源**：不靠遮白或裁边了事——标记可能藏在嵌套对象或注释里。先找到承载它的对象，确认只含下载信息再删；作者单位、坐标轴、版权与正常页眉都保留。
6. **交付**：中文 PDF、可编辑源文件，以及文末的原文引用与 DOI。只删一个引用框、只补原文信息这类局部修订，只动指定范围，不重译全文。

两个只读脚本负责验收：`scripts/audit_pdf.py` 检查译文 PDF 里有没有漏掉的下载词条、失效的内部链接和编译日志；`scripts/output_names.py` 生成统一的文件命名，并检查重名。

## 安装与调用

把仓库放进 Codex 的技能目录，文件夹名保持 `cns-paper-translation`。Windows PowerShell：

```powershell
$skillRoot = if ($env:CODEX_HOME) { Join-Path $env:CODEX_HOME 'skills' } `
  else { Join-Path $HOME '.codex/skills' }
git clone https://github.com/Landau1994/cns-paper-translation.git `
  (Join-Path $skillRoot 'cns-paper-translation')
```

macOS / Linux：

```bash
git clone https://github.com/Landau1994/cns-paper-translation.git \
  "${CODEX_HOME:-$HOME/.codex}/skills/cns-paper-translation"
```

在对话里附上原文，然后：

```text
$cns-paper-translation 完整汉化这篇论文，参照原刊版式，
去除右侧下载信息，并在文末附原文引用和 DOI。
```

也可以把范围说窄一点：

```text
用 CNS 论文汉化处理这篇 Nature Letter，图中的英文也直接替换为中文。
```

```text
这篇译文只去掉顶部 in-press 引用框，其他内容和版式保留。
```

交付目录固定为 `output/pdf/{期刊标识}-{简短主题}-{原文年份}-zh/`，文件名保留完整英文原题再加 `_zh`，修订版在语言标记后加 `_v02`。完整规则在 `references/output-naming.md`。

## 边界

- 它是一套技能和样板，不是无需校对的自动翻译服务；科学内容与措辞仍要逐段核对。
- 仓库不含论文全文、原图、官方 logo 或个人下载信息；演示页是中性占位，不是真实实验数据。
- 编译需要 XeLaTeX 与 ctex、TikZ 等常见 TeX 包；字体优先 Noto CJK，缺少时回退 Fandol，换机后要重新渲染核对。
- 译稿供学术交流，原出版物版权归原作者与出版商；本仓库的原创说明、脚本与样板按 MIT 许可开放。

相关链接：

- 仓库：[Landau1994/cns-paper-translation](https://github.com/Landau1994/cns-paper-translation)
- 样板目录：[assets/templates](https://github.com/Landau1994/cns-paper-translation/tree/main/assets/templates)
- 演示 PDF：[assets/previews](https://github.com/Landau1994/cns-paper-translation/tree/main/assets/previews)
- 流程与边界：[SKILL.md](https://github.com/Landau1994/cns-paper-translation/blob/main/SKILL.md)
