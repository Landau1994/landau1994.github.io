---
title: 基于整合单细胞分析的小鼠与人类动脉粥样硬化血管单核吞噬细胞分类（Cardiovascular Research, 2023）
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
  - atherosclerosis
date: 2026-11-30 16:45:00
keywords:
  - scRNA-seq
  - Trem2 macrophage
  - mononuclear phagocytes
  - cross-species
  - atherosclerosis
description: Cardiovascular Research 2023 论文导读：整合 12 套小鼠与 2 项人类 scRNA-seq 数据，给动脉粥样硬化血管的单核吞噬细胞重新命名，并检验小鼠与人类病变中的巨噬细胞/DC 状态是否保守。
photos:
---

## 为什么夹在中间读这一篇

较早那篇（2017 *Circulation*）讲的是胞葬作用的机制框架，讲"为什么死细胞清不掉"；这一篇换了个方向——**在单细胞数据里，动脉粥样硬化的巨噬细胞到底有哪几群，它们叫什么名字，小鼠和人类对不对得上**。

> Zernecke A, Erhard F, Weinberger T, Schulz C, Ley K, Saliba AE, Cochain C. *Integrated single-cell analysis-based classification of vascular mononuclear phagocytes in mouse and human atherosclerosis.* **Cardiovascular Research**. 2023;119:1676–1689. doi:10.1093/cvr/cvac161

这是一篇"整合 + 命名"的工作，方法本身比结论更值得看——尤其对做单细胞的人来说。

## 一、问题：同一群细胞，叫法一团乱麻

动脉粥样硬化里的单核吞噬细胞（mononuclear phagocytes）包括单核细胞、巨噬细胞和树突状细胞（DC）。十年来 scRNA-seq 积累了大量数据，但命名一直没统一：有人叫"炎症性巨噬细胞"，有人叫"泡沫细胞"或"Trem2^hi 巨噬细胞"，DC 与巨噬细胞的边界也经常糊在一起。

这篇论文的目标很具体：

1. 用大规模整合把小鼠动脉中的单核吞噬细胞**重新分类并命名**；
2. 在人类病变中**找回**这些状态，看看哪些是保守的。

## 二、方法：两张网，一层层收

- **小鼠**：整合 12 套 scRNA-seq 数据集，都是健康或动脉粥样硬化小鼠主动脉里分出的免疫细胞。
- **人类**：两项研究共 11 名患者——4 个冠状动脉样本、7 份颈动脉内膜剥脱标本。
- **策略**：先在小鼠数据内部建立分群与命名，再把人类细胞投影上去；同时做**直接跨物种整合**作为第二层证据。

"先并列、再整合"这两层设计是全文的方法骨架：并列比较回答"人类有没有类似的状态"，直接整合回答"这些状态在联合嵌入里是否重叠"。

## 三、主要发现

**1. 三大巨噬细胞群内部还有亚群。** 作者把小鼠巨噬细胞放在此前描述的 Lyve1（主动脉驻留）、Il1b（炎症性）和 Trem2^hi（泡沫样）三个群内部分析，识别出不同转录特征的亚群。其中 Trem2^hi 里分出三个簇：此前报道的 MAC-AIR，以及本文新命名的 **Trem2^hi-Slamf9** 与 **Trem2^hi-Gpnmb**。

**2. 驻留 vs 泡沫，有了可区分的特征。** 驻留/驻留样巨噬细胞用一组经典基因定义（*Timd4*、*Lyve1*、*Folr2*、*Sepp1*、*F13a1*、*Pf4*、*Cd163*），与 Trem2^hi 泡沫巨噬细胞能分开。表达模式提示 MAC-AIR 带的是"内膜生态位"特征（由浸润的单核细胞获得），而病变相关泡沫巨噬细胞在此之上又叠加了疾病特异的表达。

**3. DC 也分了类。** 检出 *Xcr1*^+ 的 1 型经典 DC（cDC1）、*Cd209a*^+ 的 cDC2，以及具有 mreg-DC 特征（*Ccr7*、*Fscn1*）的成熟 DC 群。

**4. 人类有对应物。** 人类巨噬细胞与 DC 的表达模式与小鼠相似；最关键的证据是泡沫样/Trem2^hi 特征的核心转录本——**TREM2、SPP1、GPNMB、CD9**——映射到人类病变中的一个特定巨噬细胞群。作者还在颈动脉内膜剥脱标本的斑块里检出了 LYVE1^+ 巨噬细胞，支持"驻留样群体也存在于人类内膜病变"的判断。

**5. 保守性有两层证据。** 人鼠数据并列比较与直接整合都提示：小鼠和人类的巨噬细胞、DC 存在转录相似的状态。这正是本文题目里"cross-species"的分量所在——它给了小鼠模型一个可迁移性的凭据。

## 四、和胞葬作用的连接

讨论里有一句值得划出来：**参与脂质稳态的转录枢纽（如 LXR 通路）也会在胞葬应答中被激活**，作者因此提出，具有高胞葬活性的巨噬细胞也可能获得泡沫样/Trem2^hi 的表达特征。这把前一篇的主题（清除死细胞）与这一篇的主题（泡沫巨噬细胞的状态）接上了：**"吃掉死细胞"和"处理脂质"在转录程序上有重叠**。

另一个有意思的横向对照：Trem2^hi 泡沫样巨噬细胞与神经退行性疾病的 DAM、脂肪组织的 LAM、肝纤维化的 SAM 共享一组富集脂质代谢通路的基因。也就是说，这可能是**组织损伤与脂质负荷共同诱导的一种通用状态**，动脉粥样硬化只是它的一个场景。

## 五、局限：作者自己列得很清楚

- 人类样本只有 11 例、两个血管床，单核吞噬细胞数从 2 到 1,058 个不等——统计效能有限；
- 组织酶消化会丢失部分细胞（泡沫细胞尤其难回收），还会诱导即刻早期基因；
- 单核 RNA-seq（snRNA-seq）对 APOE、SPP1 等关键基因检出较差，做人类样本时要小心；
- 跨物种的"细粒度差异"仍是未解决的计算问题：并列与整合能证明"相似"，但难以严格比较"人类与小鼠的 TREM2^+ 泡沫巨噬细胞到底差在哪"。

作者提出的折中方案很务实：**同时做单细胞与单核 RNA-seq，再整合**，目前看是构建健康与病变组织图谱的"金标准"。

## 六、对做计算的人，这篇能学什么

1. **命名是一等公民。** 同一群细胞在不同论文里有不同叫法，整合的第一步往往是重建一套可复用的 marker 集合——这篇文章的价值一半在数据，一半在"给出了可复用的标签"。
2. **两层验证**：并列映射 + 联合嵌入，比单做一次整合更稳。
3. **绑定到空间**：作者反复强调"这些群在病变里到底在哪个位置"仍待空间转录组回答——这也提示纯计算的分类需要空间或谱系示踪来收口。
4. **警惕技术偏差**：消化、测序方式（sc vs sn）、细胞回收率，都会改变"细胞组成"这类结论。

接下来是 2024 年 *Nature Reviews Cardiology* 的系统更新，把细胞死亡的形式与心梗、糖尿病这些场景补进框架。

## 参考文献

- Zernecke A, Erhard F, Weinberger T, Schulz C, Ley K, Saliba AE, Cochain C. Integrated single-cell analysis-based classification of vascular mononuclear phagocytes in mouse and human atherosclerosis. *Cardiovasc Res*. 2023;119:1676–1689. doi:10.1093/cvr/cvac161
- Kojima Y, Weissman IL, Leeper NJ. The Role of Efferocytosis in Atherosclerosis. *Circulation*. 2017;135:476–489. doi:10.1161/CIRCULATIONAHA.116.025684

## 本系列

- *Circulation* 2017 — [胞葬作用在动脉粥样硬化中的作用](/2026/11/30/efferocytosis-2017/)
- *Cardiovascular Research* 2023 — [基于整合单细胞分析的小鼠与人类动脉粥样硬化血管单核吞噬细胞分类](/2026/11/30/mononuclear-phagocytes-2023/)（本篇）
- *Nature Reviews Cardiology* 2024 — [动脉粥样硬化中的胞葬作用](/2026/11/30/efferocytosis-2024/)
- *Immunity* 2025 — [动脉粥样硬化中的炎症：启示与治疗意义](/2026/11/30/atherosclerosis-inflammation-2025/)
- *Circulation Research* 2026 — [主动脉瘤与夹层中的细胞异质性：分子机制与治疗机遇](/2026/11/30/aortic-aneurysm-heterogeneity-2026/)
