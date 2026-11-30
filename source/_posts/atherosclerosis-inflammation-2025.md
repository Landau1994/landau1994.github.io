---
title: 动脉粥样硬化中的炎症：启示与治疗意义（Immunity, 2025）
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
  - atherosclerosis
  - inflammation
date: 2026-11-30 16:55:00
keywords:
  - inflammation
  - atherosclerosis
  - CANTOS
  - IL-1beta
  - colchicine
  - NETs
description: Immunity 2025 综述导读（Libby & Soehnlein）：危险因素如何在骨髓汇聚、髓系细胞如何进入斑块、巨噬细胞平衡与炎症小体，以及 CANTOS、IL-6 与秋水仙碱的临床启示。
photos:
---

## 从"炎症假说"到可干预的通路

前面三篇分别讲了胞葬作用的机制、单核吞噬细胞的单细胞分类，以及 2024 年对胞葬作用的系统更新；这一篇换到更宏观的层面：**把炎症当作一条可干预的通路来读**。

> Libby P, Soehnlein O. *Inflammation in atherosclerosis: Lessons and therapeutic implications.* **Immunity**. 2025;58:2365–2384. doi:10.1016/j.immuni.2025.09.012（Open Access, CC BY 4.0）

Petter Libby 是"动脉粥样硬化是炎症病"这一假说最主要的推动者之一，这篇综述的写法也很有他的风格：从 19 世纪的病理观察一路讲到 2025 年的临床试验，中间每一步都挂着具体证据。

## 一、病变的生命周期

病变不是随机长的，而是长在动脉分支与弯曲处——那里是**血流动力学紊乱**（低幅振荡剪切应力）的地方。紊乱血流让内皮"失能"：屏障与舒张功能受损、促凝、黏附分子与趋化因子上调，髓系细胞被招进血管壁。

接下来的剧本大致是：脂质条纹 → 泡沫细胞 → 持续炎症 → 坏死核心上覆纤维帽 → 纤维帽变薄、破裂或内皮侵蚀 → 血栓。

一个值得注意的临床观察：过去几十年，急性心梗的构成从 **STEMI**（完全闭塞）转向 **NSTEMI**（部分闭塞）。原因之一是长期他汀治疗降低了病变内脂质、增加了胶原，让斑块更"偏 NSTEMI"。GLP-1 受体激动剂这类肠促胰岛素药物的普及，可能还会继续改变这套临床表现。

## 二、危险因素汇聚在骨髓

这是全篇最有结构的一段：传统危险因素并不只在血管壁局部起作用，它们会**在骨髓层面会师**，改变造血输出。

- **急性感染**：流感、脓毒症会触发"应激性髓系造血"，髓系细胞加速生成、淋系与 DC 被牺牲，未成熟中性粒细胞提前出现——这可能是感染后心血管事件激增的纽带。
- **代谢**：高胆固醇与高血糖让造血干/祖细胞增殖、髓系偏移；严重时造血"外包"到脾脏，即**髓外造血**。
- **训练免疫**：一次高脂饮食刺激可以让造血干/祖细胞发生表观遗传重编程，之后即使恢复正常饮食仍保持高反应性；牙周炎的"中枢免疫训练"也能跨疾病增强对关节炎的炎症反应。
- **衰老与 CHIP**：衰老让平衡型 HSC 转向髓系偏向型；克隆性造血（CHIP）里的 *TET2* 与 *JAK2* 突变分别通过 NLRP3、Aim2 炎症小体放大 IL-1β 与 NETs——这解释了"年龄本身就是炎症驱动力"。

这一段的价值在于：**危险因素不是背景噪音，而是通过造血系统写进了细胞状态**。

## 三、髓系细胞怎么进斑块

内皮细胞靠一组机械力感受器感知剪切力：PIEZO1、NOTCH1、GPR68、YAP/TAZ。层流促进抗炎，紊乱血流激活 NF-κB、上调黏附分子与趋化因子。

募集环节的主角是 **CCL2–CCR2 轴**，再叠加昼夜节律（不同时间点黏附活性不同）、血小板（CCL5/CXCL4）与中性粒细胞（HNP1、LL37、NETs 组蛋白）的协同。后面提到的"时间药理学"就来自这里。

## 四、斑块内的巨噬细胞平衡

这一段与前三篇直接对话：

- **来源**：早期病变的巨噬细胞主要来自浸润的单核细胞；但晚期病变中超过 80% 的内膜巨噬细胞来自**原位增殖**。
- **状态**：单细胞数据推翻了"含脂越多越促炎"的直觉——**贫脂巨噬细胞**更高表达 *Il1b*、*TNF*、*Ccl2*，而**泡沫巨噬细胞**（TREM2^+）更多表达脂质处理基因。TREM2 激动抗体还能减少坏死核心、增加纤维帽厚度。
- **炎症小体**：NLRP3 被 oxLDL、NETs、胆固醇结晶等启动，释放 IL-1β/IL-18 并诱导焦亡；Aim2 则在糖尿病与 *JAK2*^V617F 背景下起作用。
- **胞葬**：晚期病变 MERTK 表达下降、切割它的 ADAM17 上升；凋亡细胞表面 CD47 上调；补体因子 H 也参与调节。这条线索把这一篇和前面三篇缝在了一起。
- **消退**：CCR7 依赖的巨噬细胞迁出是斑块消退的关键，高胆固醇会通过 netrin-1、semaphorin 3E 抑制迁出；降脂之后迁出恢复、募集减少、增殖受抑。

## 五、细胞因子给出的临床教训

**IL-1β → CANTOS**：卡那单抗在 10,000 多名既往心梗、已接受标准治疗且 hsCRP 仍偏高的人群中，使主要终点事件下降约 16%；hsCRP 降幅超过中位数的亚组，心血管与全因死亡下降 30% 以上。代价是感染风险轻微上升（致死性感染每年 +0.13%），以及一个常被忽略的观察：癌症死亡率下降。

**IL-6 → RESCUE / ZEUS**：IL-1 位于 IL-6 上游，IL-6R 功能减弱的遗传变异与更低的心血管风险相关；ziltivekimab 在慢性肾病人群中把 hsCRP 压低 90% 以上，ZEUS 等三项大型试验正在推进。

**秋水仙碱**：LoDoCo、COLCOT、LoDoCo2 三项试验支持 20%–30% 的事件下降，并已获监管批准；但 **CLEAR-Synergy** 在 STEMI 超急性期未能复现获益，留下争议（试验在 COVID 期间进行，可能有干扰因素）。

这三条线的共同教训是：**抗炎有效，但要付宿主防御的代价**；如何在不削弱抗感染能力的前提下给药，是下一步的核心问题。

## 六、新兴策略

综述最后列了三类前沿（表 1 收得很全）：

1. **抑制募集**：CCR2 拮抗剂有效但会减少循环单核细胞；替代方案是**时间药理学**——在活动期向休息期过渡的时段递送短效拮抗剂，既减少病变又不耗竭单核细胞。还有拆散 CCL5/CXCL4 异二聚体的小分子肽。
2. **NETs**：PAD4 抑制剂（Cl-amidine、GSK484）、gasdermin D 阻断（双硫仑）、DNase（dornase alfa）、组蛋白中和抗体或干扰肽。
3. **促胞葬**：CD47 抗体有效但引起贫血，于是有装载 SHP1 抑制剂的单壁碳纳米管（在巨噬细胞富集）；递送针对 *Camk2g* 的 siRNA 可提高 MERTK 表达、改善清除并增加纤维帽厚度；他汀也能逆转 TNF 驱动的 CD47 上调。

## 七、读完这四篇，能带走什么

把这四篇摆在一起，线索其实是一条：

- 2017 与 2024 两篇讲**清除端**：死细胞清不掉 → 坏死核心 → 易损斑块；
- 2023 那篇讲**分类端**：单细胞数据里，这些巨噬细胞到底有哪几群、人鼠是否保守；
- 2025 这篇讲**上游与干预**：危险因素如何在骨髓写进细胞状态、抗炎与促胞葬如何落地。

对做计算的人，最实际的启发是：**巨噬细胞的"状态"是可测量、可命名、也可被上游因素改写的**。危险因素（感染、代谢、衰老、CHIP）改变的是造血输出，而造血输出决定了进入斑块的是哪一群细胞——这条链上的每一环，都需要单细胞与空间层面的测量来验证。

## 参考文献

- Libby P, Soehnlein O. Inflammation in atherosclerosis: Lessons and therapeutic implications. *Immunity*. 2025;58:2365–2384. doi:10.1016/j.immuni.2025.09.012
- Zernecke A, et al. Integrated single-cell analysis-based classification of vascular mononuclear phagocytes in mouse and human atherosclerosis. *Cardiovasc Res*. 2023;119:1676–1689. doi:10.1093/cvr/cvac161
- Kojima Y, Weissman IL, Leeper NJ. The Role of Efferocytosis in Atherosclerosis. *Circulation*. 2017;135:476–489. doi:10.1161/CIRCULATIONAHA.116.025684
- Adkar SS, Leeper NJ. Efferocytosis in atherosclerosis. *Nat Rev Cardiol*. 2024;21:762–779. doi:10.1038/s41569-024-01037-7

## 本系列

- *Circulation* 2017 — [胞葬作用在动脉粥样硬化中的作用](/2026/11/30/efferocytosis-2017/)
- *Cardiovascular Research* 2023 — [基于整合单细胞分析的小鼠与人类动脉粥样硬化血管单核吞噬细胞分类](/2026/11/30/mononuclear-phagocytes-2023/)
- *Nature Reviews Cardiology* 2024 — [动脉粥样硬化中的胞葬作用](/2026/11/30/efferocytosis-2024/)
- *Immunity* 2025 — [动脉粥样硬化中的炎症：启示与治疗意义](/2026/11/30/atherosclerosis-inflammation-2025/)（本篇）
- *Circulation Research* 2026 — [主动脉瘤与夹层中的细胞异质性：分子机制与治疗机遇](/2026/11/30/aortic-aneurysm-heterogeneity-2026/)
