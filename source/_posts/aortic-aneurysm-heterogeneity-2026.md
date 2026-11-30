---
title: 主动脉瘤与夹层中的细胞异质性：分子机制与治疗机遇（Circulation Research, 2026）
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
  - immunology
  - macrophage
  - single-cell
  - vascular-biology
date: 2026-11-30 17:00:00
keywords:
  - aortic aneurysm
  - aortic dissection
  - cellular heterogeneity
  - macrophage
  - single-cell
  - smooth muscle cell
description: Circulation Research 2026 综述导读：主动脉瘤与夹层里的细胞异质性——平滑肌细胞谱系与表型转换、免疫细胞（尤以巨噬细胞亚群为主）与内皮/成纤维细胞的相互作用，以及据此设计的细胞靶向治疗。
photos:
---

## 为什么把这篇放进这个系列

前面几篇讲的都是动脉粥样硬化里的巨噬细胞与胞葬作用。这一篇换到了另一个血管疾病场景——**主动脉瘤与夹层（AAD）**，但它讨论的核心问题一样：**同一类细胞在不同疾病、不同阶段、不同空间位置上，是不是同一种东西**。

> Song T, Han Y, Xie L, Ji Y. *Cellular Heterogeneity in Aortic Aneurysm and Dissection: Molecular Mechanisms and Therapeutic Opportunities.* **Circulation Research**. 2026;138:e327197. doi:10.1161/CIRCRESAHA.125.327197

这是一篇 28 页、六幅图的系统综述，作者来自南京医科大学与哈尔滨医科大学。它的主线是"细胞异质性"，巨噬细胞是其中免疫一侧的重点——正好补上系列里"巨噬细胞不只在斑块里"这块拼图。

## 一、AAD 的病理底色

AAD 包括主动脉瘤（AA）与主动脉夹层（AD）。AA 按部位分母：腹主动脉瘤（AAA）、胸主动脉瘤（TAA）。AD 是内膜撕裂后血液进入中膜、形成真假腔的急性事件，常被视为动脉瘤疾病的终末阶段，但也可能发生在没有明显扩张的主动脉里。

一个值得记住的差异：**AAA 与动脉粥样硬化密切相关**（腔内血栓、动脉壁免疫浸润、血脂异常等危险因素），而 **TAA 在 GWAS 上是一个遗传上独特的、非动脉粥样硬化的疾病**，与脂质性状缺乏显著遗传关联。这提醒我们，别把"血管壁炎症"当成一个统一的机制——它在不同节段的驱动因素不同。

AD 还有明确的时间结构：急性期（14 天内）、亚急性期（15–90 天）、慢性期（90 天以上）。免疫景观随之改变：急性期髓系与 T 细胞显著激活，慢性期转向 ECM 重塑与纤维化修复。这种"阶段特异性"是后面讨论细胞状态时反复出现的主题。

## 二、异质性从哪来

综述把成因归为四类：遗传易感、表观遗传修饰、临床危险因素、壁面切应力。它们共同作用于同一套细胞，让不同区域、不同个体的细胞走向不同的表型。

底层方法是单细胞多组学与谱系示踪：scRNA-seq 给出状态图谱，scATAC-seq 给出调控层，谱系追踪（如双重组酶交叉策略）回答"这些细胞从哪里来"。这也是本文与这个博客的计算视角最贴近的部分。

## 三、平滑肌细胞：来源决定命运

这是全篇篇幅最大、也最有意思的部分。

**胚胎来源不同。** 胸主动脉 SMC 来自第二心场（SHF）、心脏神经嵴（CNC）和体节中胚层；腹主动脉 SMC 来自内脏中胚层。标志物分别是 *Isl1*（SHF）、*Wnt1*（CNC）、*Meox1*（轴旁中胚层）。不同来源在管壁里呈**镶嵌分布**：升主动脉中，SHF 来源偏内层、CNC 来源偏外层，并沿近端—远端轴渐变。

**来源塑造区域易感性。** 马凡综合征（MFS）模型中，SHF 与 CNC 来源的 SMC 都发生表型调节，但转录反应不同：SHF 来源上调胶原与小富亮氨酸蛋白聚糖，CNC 来源激活软骨形成基因。Loeys–Dietz 综合征里，两种谱系的 TGF-β/SMAD 信号失调方向也不同。更耐人寻味的是，**AD 优先发生在不同胚胎来源 SMC 的交界处**。

**表型状态谱。** 除了经典的收缩型/合成型二分，综述列出了一整套状态：成纤维细胞样、纤维肌细胞、增殖型、巨噬细胞样、成骨软骨型、应激型、脂肪细胞样。它们各有标志物（如成纤维细胞样 SMC 的 *BGN*、*DCN*、*FN1*、*LUM*；巨噬细胞样 SMC 的 *LGALS3* 加 CD11b/CD68 等），也各有驱动通路（KLF4、OXPHOS→糖酵解、mTOR/β-catenin/MITF 等）。

**时空维度。** 表型转换在 AD 的急性/亚急性期最明显，随后随阶段演变。这一点与第一篇导读里"细胞状态是动态的"完全呼应。

## 四、免疫细胞：巨噬细胞是主力，但不是全部

**单核细胞**按 CD14/CD16 分三群（经典型、非经典型、中间型）。AD 中还发现 **BASP1^+ 单核细胞**，通过 ACTN1/GSN 调控运动，促进募集、向巨噬细胞分化并释放 MMP 与炎症因子。

**巨噬细胞**是这一段的核心：

- 来源上，多数来自循环单核细胞，部分来自组织驻留群；
- M1/M2 二分被明确认为不够用——不同细胞因子谱、表面标志与转录特征构成连续谱；
- 场景举例：MFS 中 CCR2 依赖募集的 **CX3CR1^+ 巨噬细胞**通过 TNF-α 与 IGF1 诱导 SMC 炎症；氯化钙 AAA 中分出 MΦ-1/2/3 三群；弹性蛋白酶 AAA 中驻留与骨髓来源亚群此消彼长；Ang II AAA 中 **GPNMB^+ 巨噬细胞**紧邻受损弹力板，经 CD44 促 SMC 表型转换；
- AD 中则看到 FCGR3A^+ 炎症型、S100A8/9/12^+ 髓源抑制细胞样、OLR1^+ 泡沫样等亚群，通过 CXCL3/CXCR2 轴招中性粒细胞、促 NETs；**IL1B^+ 巨噬细胞**在 AD 中富集，经 IL-17、TNF、NF-κB 推动炎症。

**其他免疫细胞**同样参与：嗜酸性粒细胞通过 IL-4 与 mEar1 保护 AAA（促 SMC 增殖、推动 M2 极化）；2 型 ILC 经 IL-5 依赖机制支持这一保护；Treg 通过抑制 COX-2、提升 SMC 存活、促巨噬细胞抗炎表型减轻 AAA；主动脉驻留 Treg 分泌 Tff1；AD 中 CD8^+ 效应 T 细胞在亚急性期选择性克隆扩增。

这里能看到一个与动脉粥样硬化共享的模式：**巨噬细胞的"状态"比"是否巨噬细胞"更重要**，而状态又由来源、阶段与空间位置共同决定。

## 五、内皮与成纤维细胞：与巨噬细胞的对话

- **内皮**：AD 中 ACKR1^hi 内皮经 ACKR1/NF-κB/SPP1 增强巨噬细胞浸润，阿米卡星被鉴定为靶向该轴的候选药；紧密连接、黏着连接与黏着斑的破坏是早期事件，可作为成像标志与治疗靶点。
- **成纤维细胞**：AAA 中成纤维细胞显著扩增，与 SMC 存在明显转录重叠；空间转录组显示 fibroblast_Mgp 紧邻 GPNMB^+ 巨噬细胞，而表达 Ctsb 的巨噬细胞与 fibroblast_Col 扩增正相关——**免疫细胞与基质细胞在空间上成对出现**，这已经不是单纯"谁分泌了什么"的问题。

## 六、治疗：按细胞亚群下药

综述把治疗分成四条线，每条都绑定了具体亚群：

1. **靶向 SMC**：来那度胺（RUNX1/SLC44A2）抑制表型转换；defactinib 减少合成型 SMC；雷帕霉素阻断收缩型向巨噬细胞样转变；α-酮戊二酸、辅酶 Q10、AP-1 抑制剂 T-5224 改善线粒体功能；工程化细胞外囊泡（NAMPT、GMRSP）靶向 SMC 代谢。
2. **恢复内皮**：AT-1001 修复紧密连接；Calpeptin 抑制 calpain 保护黏着斑；仿生纳米囊泡递送洋川芎内酯 I，同时抑制髓系募集。
3. **调节免疫募集**：抗 CXCL9 抑制 γδ T 细胞募集；清除 CX3CR1^+ 巨噬细胞或中和其 TNF-α/IGF1；抗 BASP1^+ 单核细胞；用 mL12 阻断 Trem1，靶向 Il1rn^+/Trem1^+ 巨噬细胞，可预防 AD 破裂。
4. **挑战**：脱靶（雷帕霉素全身抑制 mTOR 的代价）、递送与亚细胞靶向、宿主防御与自身免疫样反应、模型与人群异质性——这些与前面几篇里"促胞葬治疗的坑"几乎同构。

## 七、放回这个系列里看

四篇动脉粥样硬化的导读，加上这一篇 AAD，能拼出一条更完整的线：

- **死亡与清除**（胞葬作用）是巨噬细胞的一种状态；
- **分类**（单细胞）是认清这些状态的方法；
- **上游**（危险因素→骨髓）决定进入组织的细胞；
- **场景**（AAD）说明同一类细胞在不同疾病里会走出不同的状态谱，且空间位置常常决定功能。

对做计算的人，这篇的提示很具体：**跨疾病比较巨噬细胞状态**（比如 GPNMB^+、TREM2^+、IL1B^+ 这些标签在不同疾病中的含义）可能比在单一疾病里继续细分更有价值；而要做到这一点，scRNA-seq、空间转录组与谱系示踪需要一起用。

## 参考文献

- Song T, Han Y, Xie L, Ji Y. Cellular Heterogeneity in Aortic Aneurysm and Dissection: Molecular Mechanisms and Therapeutic Opportunities. *Circulation Research*. 2026;138:e327197. doi:10.1161/CIRCRESAHA.125.327197

## 本系列

- *Circulation* 2017 — [胞葬作用在动脉粥样硬化中的作用](/2026/11/30/efferocytosis-2017/)
- *Cardiovascular Research* 2023 — [基于整合单细胞分析的小鼠与人类动脉粥样硬化血管单核吞噬细胞分类](/2026/11/30/mononuclear-phagocytes-2023/)
- *Nature Reviews Cardiology* 2024 — [动脉粥样硬化中的胞葬作用](/2026/11/30/efferocytosis-2024/)
- *Immunity* 2025 — [动脉粥样硬化中的炎症：启示与治疗意义](/2026/11/30/atherosclerosis-inflammation-2025/)
- *Circulation Research* 2026 — [主动脉瘤与夹层中的细胞异质性：分子机制与治疗机遇](/2026/11/30/aortic-aneurysm-heterogeneity-2026/)（本篇）
