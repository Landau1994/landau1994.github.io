---
title: '2026年 AI for Biology 十大科研进展（转载）'
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: 'https://github.com/Landau1994'
authorAbout: 'https://github.com/Landau1994'
authorDesc: An apprentice in bioinformatics
mathjax: false
categories:
  - others
tags:
  - note
  - AI
  - biology
  - ai-for-science
  - drug-discovery
  - medical-ai
  - virtual-cell
  - ai-agent
date: 2027-01-02 20:00:00
keywords:
  - AI for Biology
  - 生物世界
  - 2026 年度盘点
  - AI 药物发现
  - 医疗 AI
  - 虚拟细胞
  - 自动化实验室
  - AI 科学家
description: 转载《生物世界》2026 年 AI for Biology 十大科研进展，并在文首汇总十个方向、29 项代表性研究及其核心看点；涵盖药物发现与设计、疾病诊断、自动化实验室、AI 科学家、合成生物学、虚拟细胞、数字病理、临床智能体和长寿研究工具。
photos:
---

> **转载** ｜ 原文：[2026年 AI for Biology 十大科研进展](https://mp.weixin.qq.com/s/CoYop9DokX5Q1hEufbZ8Ng) ｜ 公众号：生物世界 ｜ 撰文：王聪 ｜ 编辑：王多鱼 ｜ 排版：水成文 ｜ 2027-01-02

原文文字与配图版权归「生物世界」、原作者及原权利人所有，本文仅作学习存档；如涉版权问题请联系删除。

## 十大方向速览

下表为本站根据原文整理的十个方向速览，具体研究、数据与验证条件见后文。

| 方向 | 代表工作 | 核心看点 |
| :--- | :--- | :--- |
| 01 药物筛选、发现与生成 | DrugCLIP、PocketXMol、GPS、ORIDTP | 全基因组虚拟筛选压缩至 24 小时内；原子级生成、转录组指导发现与双靶点多肽从头设计 |
| 02 疾病诊断与预测 | DeepRare、Oncoformer、RADAR、DxO | 从罕见病、癌症到腹部 CT；多模态纵向数据与序列诊断系统在基准测试中表现突出 |
| 03 自动化实验室 | LUMI-lab、AutoDNA | 十轮闭环实验发现新型可电离脂质；AI 智能体自主完成逾 11000 步 DNA 相关实验 |
| 04 AI 科学家 | Co-Scientist、Robin、Biomni | 多智能体连接文献、假说、实验设计与数据分析，部分候选药物经过湿实验验证 |
| 05 生命分子与基因组设计 | Evo 2、Ec19、噬菌体设计、RNA 假结、Pinal | 全基因组尺度建模与生成；19 种氨基酸密码的工程细胞；RNA 与功能蛋白从头设计 |
| 06 虚拟细胞 | RegVelo、UniPert-G2CP、ProteinTalks、State | 联合调控网络、扰动响应与蛋白质动态，预测药物反应和细胞命运 |
| 07 病理研究 | Path2Space、ULTRA、乳腺癌边界数字病理 | 从 H&E 预测空间表达、30 分钟术中三维病理，到侵袭边界生态系统 |
| 08 临床 AI 医生 | MIRA、AMIE | 模拟完整诊疗流程与多轮疾病管理，在受控评测中达到或超过人类医生水平 |
| 09 CAR-T 靶点发现 | GPNMB CAR-T | AI 优先筛选出新靶点，多种小鼠肿瘤模型验证抗肿瘤活性 |
| 10 长寿研究开源工具 | LongevityBench、Longevity-LLM、Longevity Claw | 开放评测基准、轻量开源语言模型与可调用专业工具的智能体平台 |

> **为什么转这篇**
> 这篇年度盘点把 2026 年 AI for Biology 的进展按十个方向排在一起。与其只记单项指标，更值得看到的是三条共同线索：建模对象从原子、分子一路扩展到细胞和人群；AI 从被动工具变成能提出假说、设计实验并读取反馈的合作者；以及真正有分量的工作，大多带着湿实验、临床数据或严格基准的验证。原文也说明只统计 2026 年经同行评议正式发表的研究；文中“超越人类医生”等结论多来自模拟或基准测试，阅读时仍需回到具体任务与验证条件。

![2026 年 AI for Biology 十大科研进展题图](/figure/posts/ai-for-biology-2026/fig01.webp)

*原文题图（来源：生物世界）*

2026 年的生命科学进展，AI 的含量高得吓人。AI 已经远不止帮我们预测结构，清华团队的 DrugCLIP 把全基因组规模的虚拟筛选压缩到 24 小时；西湖大学的 Pinal 让设计蛋白变得像“文生图”；Arc 研究所利用基因组语言模型设计出噬菌体病毒……另一端，AI 已开始走进临床：DeepRare 在罕见病诊断上首次超过有十年以上经验的临床专家。LUMI-lab、AutoDNA 已经实现了 AI 自主设计方案、安排实验、操作仪器；AI 科学家 Co-Scientist、Robin、Biomni 开始把检索文献、提出假说、实验与图表连成闭环。

2026 年底，《生物世界》评选了“2026 年 AI for Biology 十大科研进展”（排名不分先后，仅统计在 2026 年经同行评议正式发表的研究成果），在这份榜单里，清华、北大、上海交大、复旦、浙大、西湖大学、腾讯、阿里达摩院等中国团队高频出现，这也体现了中国团队在 AI for Biology 领域的领先地位。

## 01 AI 筛选、发现及生成药物

2026 年 1 月 8 日，清华大学智能产业研究院（AIR）兰艳艳教授、清华大学生命科学学院张伟副教授、闫创业副教授及化学系刘磊教授作为共同通讯作者（贾寅君、高博文、谭佳鑫、郑济青和洪鑫为论文共同第一作者），在 Science 期刊发表了题为：*Deep contrastive learning enables genome-wide virtual screening* 的研究论文。

该研究推出了 AI 驱动的超高通量药物虚拟筛选平台——**DrugCLIP**，首次实现全基因组规模的虚拟筛选，将传统方法需数年的计算任务压缩至 24 小时内，效率提升最高达 1000 万倍，为后 AlphaFold 时代的创新药物发现提供新范式。

![DrugCLIP 论文首页](/figure/posts/ai-for-biology-2026/fig02.webp)

2026 年 2 月 18 日，清华大学马剑竹、首都医科大学宣武医院王子华、北京大学国际癌症研究院韩传辉、清华大学王新泉作为共同通讯作者（北京大学彭新港为论文第一作者），在 Cell 期刊发表了题为：*Unified modeling of 3D molecular generation via atomic interactions with PocketXMol* 的研究论文。

该研究推出了一个统一的原子级生成模型——**PocketXMol**，统一了蛋白质口袋相互作用相关的生成任务，通过使用原子提示作为任务规范，PocketXMol 支持包括小分子和多肽的结构预测以及从头设计，无需针对特定任务进行微调。PocketXMol 像一个精通“原子乐高”的万能设计师，为 AI 辅助药物发现提供了一个通用平台。

![PocketXMol 论文首页](/figure/posts/ai-for-biology-2026/fig03.webp)

2026 年 3 月 17 日，密歇根州立大学陈斌教授、李小鹏教授，密歇根大学周家雨教授等作为共同通讯作者（邢婧、谭明典、孙梦莹等人为论文共同第一作者），在 Cell 期刊发表了题为：*Deep-learning-based de novo discovery and design of therapeutics that reverse disease-associated transcriptional phenotypes* 的研究论文，论文第一作者邢婧博士已回国加入临港实验室。

该研究开发了一种基于深度学习的药物发现与设计平台——**GPS**（基于化学结构的基因表达谱预测器），其以转录组特征为指导，对大型化合物库进行筛选并优化先导分子。通过“结构-基因-活性关系（SGAR）”，研究团队从转录组数据中揭示了药物机制，并在多种疾病中评估了 GPS 的应用——在肝细胞癌中，研究团队利用 GPS 平台发现了两个具有良好细胞选择性和体内疗效的独特化合物系列。在特发性肺纤维化中，研究团队利用 GPS 平台确定了一个老药新用和一个新型抗纤维化化合物。这些发现为基于 AI 的从头发现和设计药物开创了全新范式。

![GPS 论文首页](/figure/posts/ai-for-biology-2026/fig04.webp)

2026 年 11 月 25 日，腾讯 AI for Life Sciences Lab 姚建华/何冰团队联合深圳理工大学李婷、成都中医药大学鲁军等，在 Nature 期刊发表了题为：*De novo design of high-potency dual-target therapeutic peptides with ORIDTP* 的研究论文。

该研究开发了一个 AI 赋能的高活性双靶点多肽设计平台——**ORIDTP**，通过整合单靶点知识迁移、双靶点强化学习及实验反馈优化，实现了高活性双靶点治疗性多肽的从头设计。研究团队将 ORIDTP 成功应用于靶向 GLP-1R 和 GCGR 的双靶点共激动剂的设计，成功实现了安全有效的体重减轻和血糖改善的效果。ORIDTP 还展现出泛化能力，成功零样本设计了靶向 PD-1 和 CTLA-4 的双靶点共抑制剂，实现了强效肿瘤生长抑制。这些发现共同确立了 ORIDTP 作为从头双靶点肽发现的一种强大且可泛化的平台。

![ORIDTP 论文首页](/figure/posts/ai-for-biology-2026/fig05.webp)

## 02 AI 诊断、预测疾病

2026 年 2 月 18 日，上海交通大学人工智能学院/上海人工智能实验室谢伟迪，上海交通大学医学院附属新华医院孙锟、余永国，上海交通大学人工智能学院/上海人工智能实验室张娅作为共同通讯作者（Zhao Weike、Wu Chaoyi、Fan Yanjie 为论文共同第一作者），在国际顶尖学术期刊 Nature 上发表了题为：*An agentic system for rare disease diagnosis with traceable reasoning* 的研究论文。

该研究针对罕见病“确诊难、漏诊率高”的全球性难题，开发了全球首个 AI 智能体罕见病循证推理诊断系统——**DeepRare**，首次在罕见病诊断的准确性上，超越了拥有十年以上经验的临床专家。该研究不仅推进了罕见病诊断的发展，为全球三亿罕见病患者带来了实实在在的希望，更是 AI 在医疗领域的一个里程碑，展示了大语言模型驱动的 AI 智能体系统如何重塑当前的临床工作流程。

![DeepRare 论文首页](/figure/posts/ai-for-biology-2026/fig06.webp)

2026 年 7 月 27 日，温州医科大学附属第一医院/澳门科技大学张康教授团队在 Cell 期刊发表了题为：*Advancing cancer detection and treatment using longitudinal routine clinical data* 的研究论文。

该研究开发了一种多模态 Transformer 模型——**Oncoformer**，其能够利用常规诊疗中收集的临床数据支持多种癌症相关预测任务，通过整合超过 367 万名个体的纵向健康记录和医学影像数据，Oncoformer 模型能够检测癌症、提前一年预测癌症发生、推断肿瘤分期，并对治疗响应和复发风险进行分层。这些发现表明，纵向的常规诊疗数据可能有助于指导基于风险的癌症检测和治疗策略，从而为基于常规临床数据的风险适应性肿瘤学工作流程提供了一条可行路径。

![Oncoformer 论文首页](/figure/posts/ai-for-biology-2026/fig07.webp)

2026 年 9 月 18 日，浙江大学医学院附属第一医院梁廷波教授、章琦教授、肖文波教授联合阿里巴巴达摩院算法专家张灵、张建鹏等人，在 Science 期刊发表了题为：*An expert-level generalist AI for abdominal CT diagnosis* 的研究论文。

该研究开发了一款专家级通用医疗影像 AI 模型——**RADAR**，这是一种视觉-语言模型，在无需人工标注的情况下表现出色，即使面对训练过程中未曾见过的异常情况也能有效识别。论文显示，该模型用于腹部增强 CT 诊断，可一次性识别超过 146 种病症，其准确性首次达到影像科专家级水平，此外，RADAR 的辅助可使影像科专家的诊断敏感性提升了约 10%。这些结果表明，RADAR 为腹部 CT 提供了一种可扩展、多功能且可解释的解决方案，证明了通用医疗 AI 能够在一般性和复杂性的放射学任务中与人类专家相媲美。

![RADAR 论文首页](/figure/posts/ai-for-biology-2026/fig08.webp)

2026 年 10 月 22 日，微软的研究人员在 Science 期刊发表了题为：*Sequential diagnosis with language models* 的研究论文。

该研究开发了一个交互式基准测试——SDBench，和一个 AI 诊断系统——**DxO**，该系统模拟一组医生，持续修订鉴别诊断并选择具有成本效益的检查项目。结果显示，DxO 在《新英格兰医学杂志》临床病理会议病例中的诊断准确率达到 83.2%，在 MIMIC-IV-ED 急诊科入院病例中达到 80.3%，显著优于人类医生（准确率分别为 36.1% 和 46.8%）。在诊断准确性和检测成本的综合考量下，DxO 具有更高性价比。这项研究凸显了 AI 模型在支持更准确、更低成本诊断方面的巨大潜力。

![DxO 论文首页](/figure/posts/ai-for-biology-2026/fig09.webp)

## 03 AI 自动化实验室

2026 年 2 月 24 日，多伦多大学李博文、王波团队合作（许跃、崔昊天为论文共同第一作者），在 Cell 期刊发表了题为：*LUMI-lab: A foundation model-driven autonomous platform enabling discovery of ionizable lipid designs for mRNA delivery* 的研究论文。

该研究开发了一个 AI + 机器人驱动的“全自动实验室”——**LUMI-lab**，它仅用十轮实验，就自主发现了能够显著提升肺部 mRNA 递送效率的全新可电离脂质分子，甚至找到了人类专家从未想过的设计秘诀。这项研究表明了 LUMI-lab 是一个强大的、数据高效的平台，可用于分子的自主发现和优化，突显了 AI 驱动的机器人系统在推进下一代 RNA 递送技术方面的巨大潜力。

![LUMI-lab 论文首页](/figure/posts/ai-for-biology-2026/fig10.webp)

2026 年 11 月 4 日，上海交通大学陈海波、樊春海、王飞、王肇国、吴明瑜及嘉善祥符实验室王佳斌等，在 Nature 上发表了题为：*An AI-native experimental laboratory for autonomous biomolecular operations* 的研究论文。

该研究开发了一个 AI 原生自主生物分子实验平台——**AutoDNA**。这是一个由 AI 智能体（AI Agent）规划并执行涉及 DNA 的分子生物学实验的实验室，其通过将自然语言需求转化为可执行的实验流程，自主协调 20 余种仪器，在超过 11000 个步骤中执行核酸的合成、扩增、转录与测序等核心操作，并能根据实验反馈自主调整方案，整个过程中，人工干预仅限于试剂和实验耗材补充等硬件维护任务。研究团队展示了 AutoDNA 在四项代表性应用中的能力，包括核酸检测、酶促 DNA 合成优化、DNA 数据存储和读取，以及肿瘤相关突变检测，研究团队表示，AutoDNA 为“科学即服务”树立了蓝图，能够加速生物发现，并推动合成生物学和信息存储等领域的多种应用发展。

![AutoDNA 论文首页](/figure/posts/ai-for-biology-2026/fig11.webp)

## 04 AI 科学家

2026 年 5 月 19 日，谷歌 DeepMind、谷歌研究院及谷歌云的研究人员合作，在国际顶尖学术期刊 Nature 上发表了题为：*Accelerating scientific discovery with Co-Scientist* 的研究论文。

科学发现是由科学家针对复杂问题提出新颖假说，并经过严格的实验验证所推动的。为了增强这一过程，研究团队推出了 **Co-Scientist**，这是一个基于 Gemini 构建的多智能体人工智能系统（multi-agent AI system），用于结构化科学思维和假说生成，它就像一个不知疲倦、博闻强识的“AI 科学家”，旨在帮助人类科学家加速科学发现。研究团队重点在三个生物医学应用中验证了 Co-Scientist 的能力：老药新用、新靶点发现以及解释抗生素耐药性的机制。Co-Scientist 帮助确定了急性髓系白血病（AML）的老药新用候选药物和协同组合疗法，并在体外实验中得到了验证。这些真实世界的验证实验证实了 Co-Scientist 加速科学发现的潜力，开启了 AI 赋能科学家的新时代。

![Co-Scientist 论文首页](/figure/posts/ai-for-biology-2026/fig12.webp)

2026 年 5 月 19 日，非营利研究机构 FutureHouse 在国际顶尖学术期刊 Nature 上发表了题为：*A multi-agent system for automating scientific discovery* 的研究论文。

该论文正式报道了全球首个能够实现全自动科学发现的多智能体 AI 系统——**Robin**（其于 2025 年 5 月在预印本平台发布）。

该研究开发了一个多智能体系统——Robin，能够实现科学发现的“全闭环自动化”。它不仅拥有超强大脑，能在半小时内阅读并消化数百篇文献，还能自主设计实验、分析数据，甚至发现了治疗致盲眼病干性年龄相关黄斑变性（dAMD）的潜在新药并解析了作用机制。该论文正文中的所有假设、实验方向、数据分析以及数据图表均由 Robin 完成，作为首个在迭代的“实验室-闭环”框架内自主发现并验证新型治疗候选药物的 AI 系统，Robin 为 AI 驱动的科学发现树立了新范式。

![Robin 论文首页](/figure/posts/ai-for-biology-2026/fig13.webp)

2026 年 7 月 9 日，斯坦福大学黄柯鑫、Serena Zhang、王瀚宸、屈元昊、陆荧洲等人联合 Genentech、Arc Institute、加州大学旧金山分校及普林斯顿大学等多个顶尖研究机构，在 Nature 期刊发表了题为：*Autonomous biomedical research with an artificial intelligence agent* 的研究论文。

该研究推出了一款通用型生物医学 AI 智能体——**Biomni**，该智能体能够自主完成多个生物医学分支领域的复杂研究任务（其于 2025 年 6 月在预印本平台发布）。

系统性基准测试表明，Biomni 在多种异质任务上具有强大的泛化能力——包括因果基因优先排序、药物再利用、罕见病诊断、微生物组分析和分子克隆——且无需针对特定任务进行调优。真实案例研究表明，Biomni 能够解析多模态数据集，优化蛋白质稳定性，协调湿实验仪器，并生成可进行实验验证的方案。研究团队表示，Biomni 的愿景是 AI 能够增强人类科学家的能力，加速科学发现。

![Biomni 论文首页](/figure/posts/ai-for-biology-2026/fig14.webp)

## 05 AI 设计生命分子及生命

2026 年 3 月 4 日，Arc 研究所的 Patrick Hsu 和 Brian Hie 团队联合斯坦福大学、加州大学伯克利分校、加州大学旧金山分校以及英伟达的科学家，在 Nature 期刊发表了题为：*Genome modelling and design across all domains of life with Evo 2* 的研究论文。

该研究正式推出并开源了有史以来最大的生物学人工智能模型（AI model for biology）——**Evo-2**。该模型训练了从病毒到单细胞的细菌、古菌，再到真核生物以及多细胞的植物以及人类的生命之树中的 12.8 万个基因组的 9.3 万亿个核苷酸，从而能够实现对所有生命域的理解、建模和设计遗传密码，从头开始编写整个染色体，甚至从头设计生命，还能准确预测所有类型的基因突变（包括编码基因和非编码基因）的影响。

![Evo 2 论文首页](/figure/posts/ai-for-biology-2026/fig15.webp)

2026 年 5 月 1 日，哥伦比亚大学 Harris H. Wang 团队（Liu Liyuan 等人为论文第一作者）在 Science 期刊发表了题为：*Toward life with a 19–amino acid alphabet through generative artificial intelligence design* 的研究论文。

该研究利用生成式人工智能，系统性替换了大肠杆菌核糖体中的所有 382 个异亮氨酸（Ile），并将 21 个重新设计的不含异亮氨酸的核糖体亚基整合到了大肠杆菌基因组中，从而生成了一个可行且在进化上稳定的细胞——**Ec19**。这项研究为自早期进化以来创建首个 19 种氨基酸的生物体提供了路线图。研究团队表示，这项研究为设计出具备超越自然界细胞能力的细胞提供了蓝图，同时也暗示了进化早期生命依赖更有限的构建模块。

![Ec19 论文首页](/figure/posts/ai-for-biology-2026/fig16.webp)

2026 年 8 月 6 日，Arc 研究所/斯坦福大学 Brian L. Hie 团队在 Science 期刊发表了题为：*Generative design of bacteriophages with genome language models* 的研究论文。

该研究首次利用基因组语言模型实现了完整噬菌体基因组的生成式设计。以天然噬菌体 ΦX174 为设计模板，研究团队成功生成了多种具有目标宿主特异性和不同适应性特征的可存活噬菌体，冷冻电镜证实，其中一种生成的噬菌体在其衣壳中使用了一种进化上相距较远的 DNA 包装蛋白。此外，多种生成的噬菌体混合物能够快速克服对天然噬菌体 ΦX174 具有抗性的大肠杆菌菌株，展示了 AI 生成噬菌体疗法应对快速进化的细菌病原体的可行路径。更重要的是，这项研究为在基因组尺度上设计多样化的合成噬菌体及实用生物学系统提供了蓝图。

![生成式噬菌体设计论文首页](/figure/posts/ai-for-biology-2026/fig17.webp)

2026 年 8 月 27 日，斯坦福大学医学院 Rhiju Das 团队在 Science 期刊发表了题为：*De novo design of RNA pseudoknots with deep learning* 的研究论文。该研究表明，当前已可以利用 AI 可靠地从头设计一种名为“假结”（Pseudoknot）的复杂 RNA 结构。在公民科学平台 Eterna 上进行的为期一年的竞赛中，AI 成功解决了 57 项设计挑战中的 95% 以上，表现与人类专家相当，进一步冷冻电镜结构解析显示，这些设计的 RNA “假结”有序折叠成了全新的三维构象，有时甚至呈现出 AI 并未被要求构建的复杂相互作用。这为从头开始自动设计基于 RNA 的治疗药物、传感器以及催化剂开辟了新途径。这项研究表明，某些复杂的 RNA 设计任务或许无需先解决 RNA 的 3D 结构预测问题即可实现，这也标志着 RNA 设计已迈入 AI 时代。

![RNA 假结从头设计论文首页](/figure/posts/ai-for-biology-2026/fig18.webp)

2026 年 10 月 21 日，西湖大学原发杰团队、香港科技大学（广州）卢泓远团队、西湖大学刘建明团队、中国科学院深圳先进技术研究院司同团队合作（戴枫源、游世洋为论文共同第一作者），在 Nature 期刊发表了题为：*Programmable design of functional proteins from natural language* 的研究论文。

该研究开发了一个 160 亿参数的生成式蛋白质基础模型——**Pinal**，它能够根据对期望功能的自然语言描述来设计候选蛋白质。也就是说，Pinal 把 AI 设计蛋白变得几乎像“文生图”一样简单——只需一句话描述，例如“设计一个可能降解 PET 塑料的酶”，就能得到一批候选蛋白质。在计算评估中，Pinal 生成的候选蛋白质兼具高预测折叠能力、与功能描述的一致性以及序列多样性，为筛选出适合实验验证的设计方案提供了依据。研究团队将 Pinal 应用于四种不同的蛋白质设计任务——绿色荧光蛋白、PET 塑料降解酶、醇脱氢酶和 H 蛋白，并在实验中观察到了每种设计任务下预期的功能表现。这些发现支持将自然语言作为蛋白质设计中候选结构生成的高级接口，从而实现可编程探索，并减少对人工指定的结构或序列约束的依赖。

![Pinal 论文首页](/figure/posts/ai-for-biology-2026/fig19.webp)

## 06 AI 虚拟细胞

2026 年 5 月 11 日，亥姆霍兹慕尼黑中心计算健康研究中心计算生物学研究所 Fabian J. Theis 团队与牛津大学 Tatjana Sauka-Spengler 团队合作（汪伟旭博士及武汉大学胡致远教授为论文共同第一作者），在 Cell 期刊发表了题为：*RegVelo: Gene-regulatory-informed dynamics of single cells* 的研究论文。

该研究推出了一个端到端生成式框架——**RegVelo**（Regulatory Velocity），其作为一个可操作的“虚拟细胞”，能够同时推断基因调控网络与细胞发育动态。研究团队将 RegVelo 应用于斑马鱼神经嵴发育研究，并利用全长 Smart-seq3 以及共享的基因表达和染色质可及性测量数据，描绘了命运决定背后的调控程序。通过计算机模拟扰动，并通过 CRISPR-Cas9 基因敲除和单细胞 Perturb-seq 验证，确定了 tfec 是色素细胞形成的早期驱动因子，而 elf1 是色素细胞命运的调控因子。这些结果表明，RegVelo 构建了一个连接基因调控与细胞命运决定的定量框架，对于发育障碍、肿瘤生长及再生医学等具有重要意义。

![RegVelo 论文首页](/figure/posts/ai-for-biology-2026/fig20.webp)

2026 年 7 月 24 日，腾讯 AI for Life Sciences Lab 姚建华研究员、杨帆研究员及中南大学计算机学院李敏教授作为共同通讯作者（李一鸣为论文第一作者），在 Cell 期刊发表了题为：*UniPert-G2CP bridges genetic and chemical screens from molecular representation to phenotype modeling* 的研究论文。

该研究构建了一个名为 **UniPert-G2CP** 的全新 AI 框架，通过整合多模态分子扰动因子（原因）表征，并实现从遗传到化学扰动表型（结果）的迁移学习，从而连接遗传筛选与化学筛选，从而更准确地预测扰动、发现作用机制，并实现高效的计算机辅助药物筛选。UniPert-G2CP 推动了通用生物学因果建模的发展，加速了人工智能虚拟细胞（AIVC）的实现，并拓展了 AI 驱动的精准医学的应用潜力。

![UniPert-G2CP 论文首页](/figure/posts/ai-for-biology-2026/fig21.webp)

2026 年 9 月 9 日，西湖大学医学院/生命科学学院/西湖实验室郭天南教授、西湖实验室朱怡研究员，北京科学智能研究院温翰研究员，北京大学周沛劼研究员作为共同通讯作者（西湖大学医学院助理研究员孙瑞博士、西湖大学医学院助理研究员钱鎏佳博士、深势科技算法工程师李永歌博士和哈尔滨医科大学刘通教授为论文共同第一作者），在 Nature 期刊发表了题为：*An operational perturbation proteomics-based virtual cell model* 的研究论文。

该研究开发了一款具有可操作性的虚拟细胞模型——**ProteinTalks**，用于三阴性乳腺癌（TNBC）的药物疗效预测、肿瘤耐药靶点挖掘并个性化精准治疗指引。该研究展示了一条不同于单纯扩大数据和模型规模的新路径：以真实、连续的蛋白质动态为基础，构建了一个具有一定临床应用潜力的虚拟细胞垂类模型。

![ProteinTalks 论文首页](/figure/posts/ai-for-biology-2026/fig22.webp)

2026 年 8 月 31 日，Arc 研究所 Yusuf Roohani 团队在 Cell 期刊发表了题为：*Predicting cellular responses to perturbation across diverse contexts with State* 的研究论文。

该研究正式推出了虚拟细胞模型——**State**（其于 2025 年 6 月在预印本平台发布），该虚拟细胞模型基于 1.67 亿个细胞的观察数据以及超过 1 亿个细胞的扰动数据进行训练，这些数据涵盖了 70 种细胞系，旨在预测各类干细胞、癌细胞和免疫细胞对药物、细胞因子或基因扰动的响应。此外，该研究还提出了一个全面的评估框架——Cell-Eval，可用于对虚拟细胞模型的性能评估。

![State 论文首页](/figure/posts/ai-for-biology-2026/fig23.webp)

## 07 AI 赋能病理研究

2026 年 5 月，美国国立癌症研究所的研究人员在 Cell 期刊发表了题为：*AI-predicted spatial transcriptomics unlocks breast cancer biomarkers from pathology* 的研究论文。

该研究开发了一款 AI 模型——**Path2Space**，能够直接从常规的 H&E 染色病理切片中预测空间基因表达。在大量的乳腺癌空间转录组数据上进行训练的 Path2Space 能够稳健地预测上万个基因的空间表达，其表现优于已有的 21 种方法。Path2Space 还能准确推断细胞类型丰度，并识别出三个具有不同生存结局的空间定义的乳腺癌亚组。此外，基于 Path2Space 的低成本空间肿瘤微环境景观还能够更准确地预测患者对化疗和曲妥珠单抗的治疗响应。Path2Space 提供了一种可扩展、快速且经济高效的分子检测替代方案，为大规模队列治疗生物标志物的发现以及肿瘤生物学的转化相关见解开辟了新道路，有望应用于多种癌症适应症。

![Path2Space 论文首页](/figure/posts/ai-for-biology-2026/fig24.webp)

2026 年 8 月 3 日，复旦大学施立雪团队与季敏标团队合作（刘至杰、李盈盈、陈灵朝为论文共同第一作者），在 Cell 期刊发表了题为：*Ultrarapid deep 3D histology enables intraoperative mapping of glioma infiltration* 的研究论文。

该研究构建了一种面向术中诊断的快速三维（3D）病理平台——**ULTRA**（Ultrarapid cLeared sTimulated Raman with AI），将受激拉曼散射（SRS）显微镜与 AI 技术结合，把传统的二维病理切片升级为超快速三维数字病理，在人类手术神经胶质瘤样本中，实现了 30 分钟术中时间窗口内对胶质瘤三维浸润特征的快速解析，真正实现了“术中实时导航”般的肿瘤边界判断，填补了关键临床空白，为医生提供更完整的三维空间病理信息，使手术室中的外科决策更有依据。

![ULTRA 论文首页](/figure/posts/ai-for-biology-2026/fig25.webp)

2026 年 11 月 27 日，复旦大学附属肿瘤医院邵志敏教授、江一舟教授、肖毅教授作为共同通讯作者（张航博士、杨帆博士为论文共同第一作者），在 Science 期刊发表了题为：*AI-based digital pathology defines spatial border ecosystems in triple-negative breast cancer* 的研究论文。

该研究将人工智能数字病理（AI-based digital pathology）与空间多组学（spatial multi-omics）深度融合，首次系统性构建了三阴性乳腺癌侵袭边界的生态系统研究框架，实现了从边界精准识别、复发风险预测到潜在治疗靶点发现的完整链条。

![三阴性乳腺癌数字病理论文首页](/figure/posts/ai-for-biology-2026/fig26.webp)

## 08 AI 医生开始超越人类医生

2026 年 6 月 17 日，海德堡大学医院的研究人员在 Nature 期刊发表了题为：*Towards autonomous medical artificial intelligence agents* 的研究论文。

该研究开发了一种自主医疗 AI 智能体系统——**MIRA**（Medical Intelligence for Reasoning and Action），并在超过 500 个真实患者病例的模拟测试中，让这个 AI 医生与真正的人类医生进行了一场“同台竞技”，结果显示，这个 AI 医生不仅能问诊、开检查单、做诊断，还能制定治疗方案、安排手术，更重要的是，其在完整诊疗流程中超越了人类医生。

![MIRA 论文首页](/figure/posts/ai-for-biology-2026/fig27.webp)

2026 年 6 月 17 日，谷歌 DeepMind 和谷歌研究院的研究人员在 Nature 期刊发表了题为：*Towards Conversational AI for Disease Management* 的研究论文。

当前用于诊断推理的 AI 系统在多次就诊疾病管理方面的能力（例如跨多次临床就诊监测疾病进展和治疗反应以及安全用药处方）仍探索不足。该研究推出了基于医疗 AI 系统 AMIE 的新型智能体系统，该系统包含一个用于同步文本聊天患者对话的共情对话智能体（Dialogue Agent），以及一个执行更深入推理并交叉参考最新临床实践指南和药物目录的管理推理智能体（Mx Agent），展示了其作为多次就诊疾病管理工具的巨大潜力，在疾病的管理推理任务中的表现可与人类医生相当，甚至更优。

![AMIE 疾病管理论文首页](/figure/posts/ai-for-biology-2026/fig28.webp)

## 09 AI 发现 CAR-T 细胞治疗新靶点

2026 年 6 月 25 日，CAR-T 细胞治疗先驱、宾夕法尼亚大学的 Carl June 教授等，在 Cell 期刊发表了题为：*AI-driven discovery of GPNMB CAR T cells as a multi-cancer therapy* 的研究论文。

该研究开发了一种由人工智能（AI）驱动的 CAR-T 细胞靶点发现方法，用于优先筛选并提名具有治疗潜力的靶点，由此发现了新靶点——**GPNMB**，并进一步验证了靶向 GPNMB 的 CAR-T 细胞在白血病、黑色素瘤和结直肠癌等小鼠模型中表现出显著的抗肿瘤活性，有效清除体内肿瘤细胞，延长生存期。研究团队表示，这项工作凸显了 AI 如何以系统化和数据驱动的方式，释放出日益增长的生物信息学数据的巨大潜力，而这仅仅是个开始，因为自主型 AI 正迅速崛起。

![GPNMB CAR-T 论文首页](/figure/posts/ai-for-biology-2026/fig29.webp)

## 10 开源 AI 长寿研究工具包

2026 年 9 月 17 日，英矽智能（Insilico Medicine）联合 Liquid AI、巴克衰老研究所、哈佛医学院及布莱根妇女医院的研究人员，在 Cell 期刊发表了题为：*An open benchmark and language models for AI in aging biology* 的研究论文。

该研究推出了一套开放式 AI 工具包，包括——**LongevityBench**（用于评估 AI 在多维度衰老生物学中推理能力的开放基准测试）；**Longevity-LLM**（基于临床和多组学衰老数据训练的一系列轻量级开源大语言模型）；**Longevity Claw**（可自主调用专业长寿研究工具的开源 AI 智能体平台，用于加速衰老生物学研究和长寿疗法开发，支持科研人员发现并评估潜在衰老干预靶点）。

![长寿研究 AI 工具包论文首页](/figure/posts/ai-for-biology-2026/fig30.webp)

把这些进展并排看，我们会看到三条清晰的主线——

一是尺度：从原子级分子生成，到基因组、噬菌体、虚拟细胞，再到 367 万人份的纵向病历，AI 建模的对象从“一个蛋白”扩展到“人类群体”。二是身份：AI 从被调用的工具，变成能提出假说、设计实验、读取反馈并自我修正的合作者。三是最容易被忽略的验证闭环——这一年真正有分量的工作，几乎都带有湿实验验证，AI 提出猜想被放进真实世界接受检验。

但 2026 仍只是起点。这一年留给科研人员的真问题，不是“AI 能不能做生物学”，而是“我们把哪一步交给 AI，又由谁为结果负责”。会提出好问题、会设计关键验证、会与智能体协作，正在变成和移液枪一样基础的手艺。

2027 年，AI 在生命科学领域中会取得像数学领域那样的颠覆性突破吗？AI 机器人会接管实验室吗？我们拭目以待。
