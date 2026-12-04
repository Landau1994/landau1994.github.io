---
title: 解散诺奖AlphaFold团队的120天，谷歌在AI for Science的打法完全变了（转载）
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
  - ai-agent
  - ai-for-science
date: 2026-12-04 18:30:00
keywords:
  - Google DeepMind
  - AlphaFold
  - AI for Science
  - Antigravity
  - Isomorphic Labs
  - MedGemma 2
description: 转载智药局对谷歌 AI for Science 一个月密集发布的梳理：AlphaFold 团队解散后的 128 天里，专用模型如何被降为工具、通用模型如何升到调度层，以及开源与封闭之间的边界划在哪里。
photos:
---

> **转载** ｜ 原文：[解散诺奖AlphaFold团队的120天，谷歌在AI for Science的打法完全变了](https://mp.weixin.qq.com/s/D6OS_5XgSA_IIghFrYe15Q) ｜ 公众号：智药局 ｜ 文字与图片版权归原作者所有，如涉版权请联系删除。

> **为什么转这篇**
> 这篇稿子真正给出来的不是排期表，而是一次层级重排的判断：专用模型降到工具层，通用模型升到调度层，中间用智能体平台把工具、数据库和实验串成工作流。与之配套的是开源边界——基础模型和工具尽量开放，能直接产出药物价值的那一段则完全封闭。几条线索合在一起，比单个模型的指标更值得留存。

今年7月，谷歌AI4S的团队被曝进行了重大调整，尤其是解散了获得了诺贝尔化学奖的AlphaFold团队。

外界一度认为，谷歌正在收缩AI for Science布局。现在看来，它并没有离开这场竞争，只是换了打法。

11月8日晚，Google DeepMind副总裁、Google Cloud首席科学家 Pushmeet Kohli发帖称：

**DeepMind各个项目正在经历科学发现速度的「相变」（phase transition），未来几周的发布就会让外界看到变化。**

所谓相变，是指物理意义上的状态改变，可以理解为质变。

![Pushmeet Kohli 在 X 上谈科学发现速度「相变」的帖子截图](/figure/posts/gdm-ai4s-2026/fig01.webp)

当时，笔者还在期待，谷歌到底会拿出什么大招？

此后的近一个月里，谷歌在AI医疗和AI生命科学领域接连出手。

基因组模型AlphaGenome2、虚拟细胞模型 CellGemma、科研智能体平台Antigravity、以及昨天发布的医疗开源大模型MedGemma2.....

**这些动作涵盖平台、智能体、技能、融资、合作、科研成果、开源模型等......**

![谷歌 AI 生命科学动作时间轴 1/3：11 月 3 日至 11 月 11 日的发布（图源：智药局）](/figure/posts/gdm-ai4s-2026/fig02.webp)

![谷歌 AI 生命科学动作时间轴 2/3：11 月 12 日至 11 月 19 日的发布（图源：智药局）](/figure/posts/gdm-ai4s-2026/fig03.webp)

![谷歌 AI 生命科学动作时间轴 3/3：11 月 25 日至 12 月 3 日的发布（图源：智药局）](/figure/posts/gdm-ai4s-2026/fig04.webp)

**上个月，谷歌母公司孵化的的Isomorphic Labs更是完成50亿美元C轮融资，刷新生物科技行业单轮私募融资纪录。**

过去128天后，谷歌在AI4S上的布局逐渐显露出完整轮廓。

## 诺奖团队散了，科研方式变了

要理解Kohli所说的转变，得先了解DeepMind内部这一年的调整。

7月，据英国《金融时报》报道，DeepMind今年拆分了AlphaFold团队，原论文作者中近四分之一已经离职。

诺奖得主John Jumper跳槽到了Anthropic，留下的成员被分配到Gemini、基因组学、核聚变等项目，也有人转去了Isomorphic。

**以往研究模式下的领导者，Demis Hassabis也卸任Google DeepMind的首席执行官，退出日常管理一线，核心人员集体洗牌。**

![](/figure/posts/gdm-ai4s-2026/fig05.webp)

（拓展阅读：[刚刚，谷歌把诺奖Alphafold团队解散了，全面转向AI4Science](https://mp.weixin.qq.com/s?__biz=MzkzMDQyNTY0Mw==&mid=2247525566&idx=1&sn=97e22cc31a8ba3d09966b13617392ee1&scene=21#wechat_redirect)）

**Kohli当时承认，DeepMind正在放弃过去九年「一个难题配一个Alpha模型」的做法，转向由Gemini驱动、协助科学家开展研究的系统。**

过去，DeepMind为不同科学问题开发专用模型，现在它希望用通用模型统筹任务，再通过智能体调用专业模型、工具和数据库。

谷歌终于意识到，科学家需要的不是更好的蛋白质结构预测模型，而是一整套工作流。

**更重要的是，专用模型很难赚钱，基本就是赔本赚吆喝。AlphaFold拿了诺奖，但模型和数据库都是免费开放的，DeepMind没从中直接获利。**

**AI科学工作台Antigravity的更新正是这一转变的体现，对打Claude Science（Anthropic）和Rosalind Workbench（OpenAI)。**

![图：Antigravity](/figure/posts/gdm-ai4s-2026/fig06.webp)

一个月内，Antigravity接连上线化学信息学、质谱分析和科学文献等功能，并引入多智能体协作。

**谷歌的重点不是推出新模型，而是把科研工具和数据库接入同一工作流。**

谷歌给出的数据显示，核磁谱图解析首选答案正确率达95%，质谱未知分子识别准确率从不足4%提升至约97%；原本需要数天的药物化学分析，演示中一小时便完成。

11月底，Gemini还与AI化学公司Molecule.one 合作，用31天近乎自主地完成了一轮新反应的发现与验证。

原有的专用模型并没有被放弃，而是被纳入新的工作流。AlphaFold、AlphaGenome如今都能由Antigravity中的智能体直接调用，从科学家使用的独立模型，变成AI智能体手中的专业工具。

平台背后还接入了30多个数据库，包括UniProt、PubChem和ChEMBL。

**总结下来，DeepMind不再只做专用模型，而是让AI整合工具、数据与实验，完成更多科研任务。**

## 基础模型开源，除了药物研发

科研方式变了，谷歌开放模型和工具的逻辑也就逐渐清晰：

**通过开源扩大科研生态，但药物研发的核心能力留在自己手中。**

12月1日，谷歌开源虚拟细胞模型CellGemma，可预测细胞对药物和基因干预的反应，辅助药物筛选。

另一款模型AlphaGenome2则提升了致病基因变异识别能力，在一项免疫细胞数据集测试中，识别率达到30%，接近上一代模型的两倍。

工具层面，谷歌也在扩大开放范围。

10月起，公司向最多1万名科学家开放Antigravity高级功能，提供六个月免费使用额度；11 月17日，计划又接入最新的Gemini 4 Carbon。

![Pushmeet Kohli 介绍 Antigravity for Science 积分计划的帖子截图](/figure/posts/gdm-ai4s-2026/fig07.webp)

科学家在平台上积累的研究数据、操作习惯和工作流程，也会逐渐沉淀为平台生态的一部分。

但免费乃至开源都是有限度的。

AlphaGenome2的API仅对非商业研究免费，商业用户需要申请Google Cloud私有预览。

**而在直接能够产出价值的药物研发上，谷歌DeepMind孵化的Isomorphic Labs则把能力完全封闭起来。**

11月17日，Isomorphic Labs宣布完成50亿美元C轮融资，由 Greenoaks 和红杉联合领投，公司两轮融资总额已达71亿美元，估值约为500亿美元

**两天后，Isomorphic宣布与医药巨头默沙东达成抗肿瘤靶点研究合作。与开源模型不同，其研发平台IsoDDE目前只服务于Isomorphic自身管线和合作项目，并未对外开放。**

对谷歌而言，科研基础模型可以开源，工具可以免费，但直接面向药物研发的核心引擎仍掌握在自己手中。

**不过，巨额融资背后还有一项重要提示：截至目前，Isomorphic尚无分子进入人体临床试验。**

Isomorphic能否交出第一份临床答卷，将成为检验这套AI制药模式的关键一步。

## AI医疗，开始做减法

同样是提供AI能力，谷歌在医疗端的选择却截然不同。

**11月10日，Google Cloud重磅推出Gemini for Healthcare，首批客户包括美国最大的营利性医院集团HCA、Northwell、Optum、斯坦福医学院和马萨诸塞州蓝十字蓝盾。**

平台还可以对接 Epic、Oracle Health 等主流病历系统。

![Gemini for Healthcare 的医疗技能与连接器界面动图](/figure/posts/gdm-ai4s-2026/fig08.webp)

更有意思的是，它并不局限于谷歌自家模型，还支持Anthropic 和 OpenAI 的模型，并根据任务难度在不同模型之间调度。

谷歌想做的不是一家只提供医疗模型的公司，而是医院AI系统的调度平台。

**昨天发布的MedGemma 2，则把重点放到了可部署性上。**

![Google Research 发布 MedGemma 2 的帖子截图](/figure/posts/gdm-ai4s-2026/fig09.webp)

它基于Gemma 4构建，原生支持工具调用，可以通过SQL 和FHIR 标准查询电子病历、计算临床评分，并根据指南回答问题。

其中，26B版本面向服务器部署，E4B小模型则可以完全离线运行在手机上，患者数据无需离开本地。

在 MedAgentBench测试中，26B 版本的任务成功率为 86.3%，高于同尺寸 Gemma 4的81.3%。

但是，MedGemma 2表现不及 Claude Opus 5、GPT-5.6 Sol 等前沿模型，主要优势在于能够在本地离线运行。

**谷歌首席健康官 Michael Howell表态：“谷歌不提供临床服务，也不生产药物，提供的是开放模型、云服务和AI平台。”**

此前，谷歌在医疗服务和硬件领域曾投入不少资源，但 Verily 于 2025 年裁撤了整个医疗器械项目，今年3月融资后，Alphabet也不再拥有其控股权。

相比直接经营医疗业务，谷歌如今更愿意提供底层技术和平台，避开临床服务与硬件制造的重资产模式。

在诊疗端，谷歌退到平台和工具的位置，尽量不直接承担临床责任；在制药端，它却通过 Isomorphic 亲自参与药物研发。

前者追求平台规模，后者押注药物研发的商业回报。

## 三巨头的分野

把视野放大，几家前沿AI公司在生命科学领域的路径已经逐渐分化。

谷歌选择三层布局：上层开放模型和工具，中间以Antigravity和Google Cloud建立平台，下层通过Isomorphic自主推进药物研发。

Anthropic则吸纳了AlphaFold 团队的核心成员，自建湿实验室，重点强化通用模型的生物学能力。OpenAI也在押注通用模型的科研能力。

**而Kohli所说的转变，恐怕不只是科学发现速度变快，而是科研的组织方式正在改变。**

**这意味着专用模型降到工具层，通用模型升到调度层。**

AlphaFold、AlphaGenome、Boltz等前沿模型，能在科研平台里被智能体直接调用，专业模型已经从「科学家用的模型」变成了「AI用的模型」。

而通用大模型的科学能力也在不断提升，例如此前GPT-6展现了在蛋白质设计领域的能力，尽管无法和专业能力媲美，但其进化能力已经相当惊人。

![2026 年通用模型的蛋白质结构预测成绩与 2023 年专业模型对比（图源：智药局）](/figure/posts/gdm-ai4s-2026/fig10.webp)

未来，科学家不再只是使用某个模型，而是调度多个AI智能体，由它们调用工具、分析数据，甚至推进实验。

**这指向的不再是更强的专业模型，而是从模型、数据到实验的完整科研系统。**

---

本文为学习存档的转载，文中时间线、数据与表态均以谷歌及原作者发布为准。
