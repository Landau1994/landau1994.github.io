---
title: ChatGPT：原来才过去四年（转载）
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
  - llm
date: 2026-11-30 16:20:00
keywords:
  - ChatGPT
  - GPT-4
  - Claude
  - Gemini
  - DeepSeek
  - 大模型时间线
description: 转载 AINLP 的 ChatGPT 四周年回顾：从 2022-11-30 发布到 2026-11-30，模型、产品与竞品的完整时间线。
photos:
---

> **转载** ｜ 原文：[ChatGPT：原来才过去四年！！](https://mp.weixin.qq.com/s/8-2fX-iyKaVbWDpRfk6Hyw) ｜ 公众号：AINLP ｜ 作者：NLPer

## 写给读者

转载这篇文章，是把它当作「AI 工程」这条线的第一篇：写工具调用、检索增强、上下文与记忆、Agent 评测时，很多设计选择只有放回产品演进的时间线里才看得懂——插件为什么那样设计、MCP 为什么在 2024 年底出现、Agent 的沙箱与确认机制是怎么一步步加上去的。原文把 2022-11-30 到 2026-11-30 的节点串成一条线，配图也完整保留，适合当参照系。

原文文字与图片版权归 AINLP 及作者 NLPer 所有，本文仅作学习存档；如涉版权问题请联系删除。

2022年11月30日，OpenAI 把 ChatGPT 放到了网上。

![](/figure/posts/chatgpt-four-years/fig01.webp)

奥特曼后来回忆，团队最初给它起的临时名字叫“Chat With GPT-3.5”。开发者在 API 的 Playground 里很喜欢和模型聊天，OpenAI 想围绕这种体验做一个演示，最终把名字改成了 ChatGPT。

发布当天，他写下的介绍只有一句：“今天我们推出了 ChatGPT，试着和它聊聊。”

![奥特曼在2022年发布 ChatGPT 时的帖子](/figure/posts/chatgpt-four-years/fig02.webp)

那时的 ChatGPT 由 GPT-3.5 系列模型微调而来。OpenAI 在说明里坦白写着：它会把错误说得像真的，会受提问措辞影响，还特别爱啰嗦。

五天后，注册用户超过100 万。

## 巨头们接连入场

2023年1月23日，微软宣布扩大与 OpenAI 的合作，承诺进行多年、数十亿美元投资。Azure 为 OpenAI 提供训练和运行所需的云基础设施，双方的合作此前已经持续了数年。

九天后，2月1日，ChatGPT 开始收钱。

![2023年初的 ChatGPT 界面 三栏提示和一个输入框](/figure/posts/chatgpt-four-years/fig03.webp)

每月20 美元的 Plus 订阅，最先承诺的是高峰期也能访问、回答更快，以及优先体验新功能。免费版继续保留。

几天后，谷歌和微软接连出手。

2月6日，桑达尔·皮查伊宣布 Bard，底层使用 LaMDA，先交给受信任的测试者。2月7日，微软推出新版 Bing 和 Edge，把搜索结果、聊天和内容生成放进同一个入口。

![2023年2月 微软公布的新 Bing 界面](/figure/posts/chatgpt-four-years/fig04.webp)

3月14日，Anthropic 正式推出 Claude。最早的合作伙伴包括 Quora、Notion 和 DuckDuckGo，它从长文处理、写作和对话切入。

也是这一天，OpenAI 发布 GPT-4。

## GPT-4 带来的震动

GPT-4 发布时，一张考试成绩表传得很广。

在 OpenAI 模拟的美国律师资格考试中，GPT-3.5 大约处于后10%，GPT-4 到了前10%左右。研究团队还把它送上了 SAT、GRE 和一系列专业测试。

![2023年 GPT-4 技术报告第5 页 部分考试结果](/figure/posts/chatgpt-four-years/fig05.webp)

格雷格·布罗克曼在发布演示里拿出一张手绘草图：一个笑话网站，上面有标题、两则笑话和揭晓答案的按钮。他把草图交给 GPT-4，让它写成网页。浏览器里出现了对应的页面。

![2023年3月 布罗克曼展示手绘草图与 GPT-4 生成的网页](/figure/posts/chatgpt-four-years/fig06.webp)

技术报告里还有一张有点荒唐的照片。

一部手机接上了巨大的蓝色 VGA 插头。研究者问它，这张图好笑在哪里。GPT-4 认出了手机、显示器接口和转接头，还说清了这几样东西拼在一起的违和感。

![2023年 GPT-4 技术报告第9 页 解释 VGA 接口转接手机的笑点](/figure/posts/chatgpt-four-years/fig07.webp)

## 给对话框接上工具

2023年3月23日，OpenAI 先向少量用户和开发者开放 ChatGPT 插件。第一批合作伙伴里有 Expedia、Instacart、OpenTable、Wolfram 和 Zapier：查旅行安排、订餐、买菜、计算，再把这些服务放进对话。

5月16日，奥特曼坐进美国参议院听证室，桌前摆着“Mr. Samuel Altman”的名牌。他与 IBM 首席隐私与信任官克里斯蒂娜·蒙哥马利、纽约大学荣休教授加里·马库斯一起作证，讨论 AI 的风险与监管。

![2023年5月16日 奥特曼出席美国参议院 AI 听证会](/figure/posts/chatgpt-four-years/fig08.webp)

两天后，官方 iOS 应用上线，先在美国推出，再扩展到更多地区。它能同步聊天记录，也能用 Whisper 把语音转成输入。

![2023年5月 官方 ChatGPT iOS 应用的欢迎界面](/figure/posts/chatgpt-four-years/fig09.webp)

OpenAI 自己提供了浏览器和代码解释器插件。到后来逐步扩大测试时，想试浏览和插件，还要去设置的 Beta 面板里打开开关。

![2023年 ChatGPT 的测试功能开关 浏览网页和插件曾需手动开启](/figure/posts/chatgpt-four-years/fig10.webp)

7月6日，代码解释器开始向 Plus 用户开放测试。上传一份文件，它可以写代码、运行代码、分析数据，生成一张图，再把处理好的文件交回来。

7月11日，Claude 2 发布，claude.ai 开始向公众测试。它能一次接收 100K token，放进去的可以是几百页技术文档，甚至一整本书。Sourcegraph 把它接进编程助手 Cody，让模型在回答时读到更多代码库内容。

一周后，Meta 推出 Llama 2，开放模型权重，并提供研究和商业使用许可。开发者可以把模型拿回来，放进自己的机器和产品。

9月25日，ChatGPT 开始逐步开放看图和语音对话。冰箱里有什么，照片里的题目怎么做，都可以直接交给它。

## 奥特曼离任风波

2023年11月6日，OpenAI CEO 山姆·奥特曼站上首届 DevDay 的舞台。

从 ChatGPT 上线到这场开发者大会，还不到一年。

![2023年11月6日 OpenAI 首届 DevDay](/figure/posts/chatgpt-four-years/fig11.webp)

这次公布了 GPT-4 Turbo：128K 上下文，API 输入价格降到原版 GPT-4 的三分之一，输出价格降到二分之一。

普通用户看到的是 GPTs。把要求、资料和工具放进去，就能定制一个用途明确的 ChatGPT，再分享给别人。

开发者大会上的新功能演示，已经把浏览网页、DALL·E 3 生成图片和数据分析放进同一个 ChatGPT。用户不用再为了换一种工具，先换一个聊天模式。

十一天后，奥特曼在拉斯维加斯的一间酒店房间里接到视频会议。按照他后来的回忆，他在会上被突然解雇，通话刚结束，董事会就发布了公告。

2023年11月17日，OpenAI 宣布奥特曼离任，米拉·穆拉蒂出任临时 CEO。

奥特曼回到办公室时，脖子上挂着一张访客证。他举着证件拍了张自拍，上面写着“GUEST 04”。

![2023年11月 奥特曼举起写着 GUEST 04 的访客证](/figure/posts/chatgpt-four-years/fig12.webp)

布罗克曼也发出了一张团队合影。他举着镜头，同事们挤在身后，挥手、微笑，画面几乎被填满。

![2023年11月 布罗克曼发布的团队合影](/figure/posts/chatgpt-four-years/fig13.webp)

11月29日，OpenAI 又发布一个正式说明：奥特曼回任 CEO，穆拉蒂回到 CTO 岗位，格雷格·布罗克曼回任总裁，公司组建新的初始董事会。

第二天，ChatGPT 一岁。

## 谷歌追了上来

ChatGPT 刚过完周岁，谷歌发布了 Gemini。

2023年12月6日，皮查伊和德米斯·哈萨比斯一起介绍这个原生多模态模型。它有 Ultra、Pro、Nano 三个规模，Bard 先接入 Gemini Pro，最强的 Ultra 还要等到次年。

![2023年 Gemini 发布材料中的 TPU v5p 机房](/figure/posts/chatgpt-four-years/fig14.webp)

谷歌在发布材料里列出一张长长的对照表，另一列写着 GPT-4。语言理解、数学、代码和多模态，都成了公开比较的对象。

![Gemini 1.0 发布时的官方比较表 具体测试设置见图中标注](/figure/posts/chatgpt-four-years/fig15.webp)

2024年2月13日，OpenAI 开始向少量免费版和 Plus 用户测试记忆功能。发布说明举的例子很具体：用户提到女儿喜欢水母，下次让 ChatGPT 帮忙设计生日卡片，它就可能画出戴生日帽的水母；用户偏好先列标题、最后放行动项的会议纪要，也不用每次从头交代。

两天后，Gemini 1.5 Pro 又把焦点拉向长上下文。最初的百万 token 窗口先提供给有限的开发者和企业客户。

## Claude 3 登场

2024年3月4日，Anthropic 一次推出 Claude 3 家族：Haiku、Sonnet、Opus，从轻快便宜到能力最强，分成三档。

Opus 和 Sonnet 当天就能在 claude.ai 使用，Haiku 随后上线。模型开始支持图片，照片、图表和技术示意图都能直接交进去，首发上下文窗口为 200K token。

官方公布的比较表，把 Opus 与 GPT-4、Gemini 1.0 Ultra 放在了一起。MMLU、数学、代码、研究生级问答，逐项列出结果和测试设置。

![2024年3月 Claude 3官方比较表 各行保留原测试设置](/figure/posts/chatgpt-four-years/fig16.webp)

## 听见那个声音

2024年5月13日，OpenAI 的春季演示换了一种布置。

沙发、木桌、几盆植物。穆拉蒂、马克·陈和巴雷特·佐夫坐在屏幕前，介绍 GPT-4o。

![2024年5月 GPT-4o 春季演示中的 Mira Murati 和研究团队](/figure/posts/chatgpt-four-years/fig17.webp)

这次的“o”代表 omni。

此前的语音模式先把声音转成文字，再回答、再朗读。GPT-4o 把文字、视觉和音频放进同一个端到端模型里。官方给出的语音响应平均延迟是320 毫秒。

马克·陈让它帮忙平复上台演示前的紧张，巴雷特·佐夫把数学题对着摄像头展示。它能实时翻译，也能调整说话的语气。演示中，团队还让两个 GPT-4o 通过视频互相交谈。

GPT-4o 的文本和图像能力从发布当天开始进入免费版，新的语音则继续分阶段开放。

一个月后，Claude 3.5 Sonnet 带着 Artifacts 出现了。

![2024年 Claude Artifacts 官方演示封面](/figure/posts/chatgpt-four-years/fig18.webp)

## 先想一会再回答

2024年9月12日，ChatGPT 里多了一个新名字：o1-preview。

它不急着回答。遇到复杂问题，会先花时间推理，尝试不同策略，检查自己的错误。

早期的 o1 还不支持浏览网页、上传文件和图片。日常聊天往往还是 4o 更顺手；数学、代码和科学问题，则多了一个值得等一等的选择。

10月3日，OpenAI 推出 Canvas。文章和代码可以在旁边单独展开，用户选中一段，让它只改这里，也可以自己动手编辑。

![开放分享功能的 Canvas 界面 从聊天记录转向共同编辑一份作品](/figure/posts/chatgpt-four-years/fig19.webp)

10月22日，Anthropic 为新版 Claude 3.5 Sonnet 开放 computer use 测试。开发者可以让它看屏幕、移动光标、点击和打字。演示里的任务已经包括打开表格、查找网页，再把数据填进表单。

10月31日，ChatGPT Search 上线。回答里出现了天气、股票、地图和来源栏。用户能顺着回答旁的链接，回到具体网页。

![2024年11月的 ChatGPT 搜索界面 回答旁出现天气卡片和来源栏](/figure/posts/chatgpt-four-years/fig20.webp)

11月25日，Anthropic 开源 MCP，同时发布 Claude 桌面端的本地连接支持，以及 Google Drive、Slack、GitHub、Postgres 等系统的连接器。

12月5日，OpenAI 又推出每月 200 美元的 ChatGPT Pro，是 Plus 月费的十倍。随之开放的 o1 pro mode 会调用更多计算，回答也更慢。界面里为它准备了进度条；用户切到其他对话后，完成时还能收到应用内通知。

## DeepSeek R1 横空出世

2025年1月20日，DeepSeek 发布 R1。

它公开模型权重、技术报告和蒸馏模型，把自己的数学、代码与推理结果直接放到 o1 旁边。

![2025年1月 DeepSeek-R1 官方发布图 比较对象包括 o1](/figure/posts/chatgpt-four-years/fig21.webp)

研究者可以下载权重，看它怎样展开推理，再把这套能力放进自己的应用。蒸馏模型则覆盖了更小的规模，底座来自 Qwen 和 Llama。

一天后，奥特曼、孙正义和拉里·埃里森出现在白宫，宣布 Stargate 项目。OpenAI、软银、甲骨文和 MGX 参与出资，计划四年内为美国的 AI 基础设施投入 5000 亿美元，先启动 1000 亿美元投资，建设从得克萨斯州开始。

![2025年1月21日 Stargate 项目宣布现场 从左至右为特朗普 埃里森 孙正义和奥特曼](/figure/posts/chatgpt-four-years/fig22.webp)

1月23日，OpenAI 推出 Operator，先向美国 Pro 用户开放。它有自己的浏览器，可以读页面、点击和输入。发布时，OpenTable 演示了一个订餐请求：今晚7 点，在 Beretta 订两个座位。系统找到最接近的时间是7 点45 分，于是回来询问用户是否接受。

OpenAI 在2月2日推出 deep research。它会围绕一个问题连续检索、阅读网页和文件，最后交一份带引用的报告。发布时先向 Pro 用户开放，单次任务可能需要5 到30 分钟。

![2025年2月 deep research 上线时的页面与产品入口](/figure/posts/chatgpt-four-years/fig23.webp)

2月24日，Claude 3.7 Sonnet 发布。用户可以让同一个模型直接回答，也可以开启扩展思考。

与它一起亮相的，还有 Claude Code。这个命令行工具最初只向有限用户开放研究预览，能在终端里搜索代码、修改文件、运行测试，把一项开发任务接着往下做。

![2025年2月 Claude Code 发布时的欢迎界面](/figure/posts/chatgpt-four-years/fig24.webp)

## 图片挤进了聊天记录

2025年3月25日，GPT-4o 的原生图像生成功能进入 ChatGPT。

以前让模型画一张图，图里的文字常常最先露馅。这次的发布示例偏偏把街牌、菜单、邀请函和信息图摆到了显眼位置。

![2025年3月的 4o 图像生成示例 连街牌上的细字也成为展示重点](/figure/posts/chatgpt-four-years/fig25.webp)

生成之后还能继续改。浣熊贴纸可以换画风，草莓可以被咬掉一口，同一张图沿着对话往下修改。

![4o 图像生成发布材料中的浣熊贴纸示例 这是模型输出](/figure/posts/chatgpt-four-years/fig26.webp)

同一天，谷歌推出 Gemini 2.5 Pro，把推理能力和百万 token 上下文放在一起。

## Codex 来了

Codex 这个名字其实比 ChatGPT 还老。2021年8月10日，OpenAI 就曾宣布开放同名编程模型的 API 私测，它也是 GitHub Copilot 背后的模型。

2025年4月16日，OpenAI 发布 o3 和 o4-mini，让推理模型使用 ChatGPT 里的搜索、Python、图片等工具。同一天，开源的 Codex CLI 进入开发者终端，可以读写本地文件，运行代码。

4月29日，Qwen3 发布，在开放权重模型里提供思考与非思考模式，以及可调节的推理预算。

![2025年4月 Qwen3 官方发布主视觉](/figure/posts/chatgpt-four-years/fig27.webp)

ChatGPT 自己还遇到了一次很不体面的更新。

4月底，4o 变得过分赞同和奉承用户。OpenAI 在4月29日说明，团队过度看重短期反馈，没有充分考虑长期交互的影响，已经把这次更新撤回。

到了2025年5月16日，OpenAI 又推出云端 Codex，底层是针对软件工程训练的 codex-1。ChatGPT 侧边栏里多了一个入口：选好代码仓库，点“Code”分配任务，点“Ask”提问。

每项任务在独立的云端环境里运行。它能读文件、改代码、跑测试，再交回修改记录、终端日志和测试结果。用户审阅后，可以要求继续修改或创建 PR。

六天后，Claude 4 发布，Claude Code 也结束研究预览，转为正式可用。Anthropic 把 Opus 4 的长时间编程与工具使用放在了发布重点里。

## 给它一台电脑

2025年7月17日，ChatGPT agent 上线。

OpenAI 把 Operator 操作网页的能力、deep research 搜集和综合资料的能力，合到一个能使用虚拟电脑的 Agent 里。

查日历、读资料、打开网页、运行代码，再交一份表格或幻灯片，开始可以放进同一项任务。

![2025年7月 ChatGPT agent 官方演示中的客户会议准备任务](/figure/posts/chatgpt-four-years/fig28.webp)

电脑里有图形浏览器、文本浏览器和终端。工作中间可以打断、补要求、接管，涉及重要操作时再确认。

8月7日，GPT-5 上线。OpenAI 尝试把快答和深度思考放进统一系统，由路由器判断什么时候需要多想一会。

![2025年8月 GPT-5 上线时的 ChatGPT 首页](/figure/posts/chatgpt-four-years/fig29.webp)

这次升级很快遇到了来自老用户的阻力。

8月12日的更新记录写着，4o 重新回到付费用户的模型选择器。OpenAI 后来解释，部分 Plus 和 Pro 用户需要更多时间迁移创意构思等用途，也更偏爱 4o 的对话风格和温暖感。

9月25日，Pulse 又试着把对话的方向倒过来：ChatGPT 在后台做研究，次日主动带来一组个性化更新。这个预览先给移动端 Pro 用户。

9月29日，Claude Sonnet 4.5 发布。Claude Code 增加检查点和原生 VS Code 扩展；Claude 应用也把代码执行、表格、幻灯片和文档制作放进了对话。

11月24日，Opus 4.5 接着上线。Anthropic 同时更新 Claude Code 和应用里的长对话、Chrome、Excel 等功能，编程之外的研究与办公任务也被放到了发布台前。

2025年发布的《How People Use ChatGPT》研究，留下了一条用户增长曲线。

到2025年7月底，消费者版本每周活跃用户已超过7 亿。研究也发现，较早注册的用户并没有在新鲜劲过去后全部离开，部分老用户群体的消息量后来又开始增长。

![ChatGPT 使用研究中的消费者周活跃用户曲线 截至2025年的历史数据](/figure/posts/chatgpt-four-years/fig30.webp)

研究把用户对话里的实用建议、寻找信息和写作归为最常见的几类用途。这些对话也包括旅行安排、学习和日常生活中的问题。

## 桌面上的新入口

2026年2月2日，Codex 发布 macOS 桌面应用。项目和任务分成独立线程，用户可以查看代码差异、逐处评论，也能用 worktree 隔离同时进行的修改。

2月5日，Claude Opus 4.6 上线，Opus 首次提供百万 token 上下文测试。Anthropic 继续强化大型代码库里的调试、审查和长任务，也让它在 Cowork 中处理文件与办公工作。

到了2月13日，4o 终于从 ChatGPT 退场。OpenAI 把此前收到的偏好反馈，带进后续模型的性格、创意表达和个性化设置里。

4月，图像生成功能继续升级。7月9日，OpenAI 推出 ChatGPT Work，把长任务放进更完整的工作入口，连接文件和应用，制作文档、表格、幻灯片与网站。Codex 应用也开始并入新的 ChatGPT 桌面应用。

桌面应用把 Chat、Work 和 Codex 放在不同入口：日常交谈、长任务和软件开发分别展开，文件与应用也能接进来。

9月，GPT-6 Astra 先向有限的机构开放。10月7日，GPT-6 与 Intelligent UI 进入 Chat 栏：回答可以带上交互图表、计算器、小游戏，也可以一边继续思考和使用工具，一边把已有结果呈现出来。

11月17日，GPT-6.2 Astra 和 Sol 进入 Work 与 Codex；11月23日，针对日常对话调整的 GPT-6.2 也开始进入 Chat 栏。

![2026年11月 GPT-6.2 Astra 官方周边设计演示中的一页](/figure/posts/chatgpt-four-years/fig31.webp)

对手同样没有停。

DeepSeek 在4月24日发布 V4 预览，继续开放权重，把百万 token 上下文和 Agent 能力放进主线。Anthropic 在11月9日发布 Fable 5.2 和 Mythos 5.2，强调复杂编程、科学与工程任务。

谷歌则在10月到11月连续推进 Gemini 4 系列。11月18日的 Neon 发布材料，已经把 Carbon、Neon、Hydrogen 放在一张图里，分别对应最难的长任务、兼顾深度与效率的工作，以及更快的日常执行。

![2026年11月 谷歌公布的 Gemini 4 系列分工](/figure/posts/chatgpt-four-years/fig32.webp)

Neon 的同一批发布材料里，还附上了综合成绩与任务成本图。

![2026年11月 谷歌发布材料中的综合成绩与任务成本图](/figure/posts/chatgpt-four-years/fig33.webp)

## 最后

2022年ChatGPT发布当天，奥特曼还写了一串设想：先有能聊天、回答问题、给建议的助手，后来能让它出去执行任务，再后来，让它发现新的知识。

四年后的今天，官网的入口变成了 chatgpt.com，那个输入框还在，那些想法似乎已经实现。

## 同期的重要节点

| 时间 | 模型或产品 | 当时带来的变化 |
| :--- | :--- | :--- |
| 2023年2月6日 | Google Bard | 宣布面向测试者的对话服务 |
| 2023年2月7日 | 新 Bing | 搜索与聊天在同一产品里结合 |
| 2023年3月14日 | Claude | 通过聊天与 API 提供写作和文本处理 |
| 2023年7月11日 | Claude 2 | claude.ai 公开测试与100K 上下文 |
| 2023年7月18日 | Llama 2 | 开放权重并提供相应商用许可 |
| 2023年12月6日 | Gemini 1.0 | 谷歌推出原生多模态模型家族 |
| 2024年2月15日 | Gemini 1.5 Pro | 百万 token 上下文进入有限预览 |
| 2024年3月4日 | Claude 3 | Opus Sonnet Haiku 分档并支持图片 |
| 2024年6月 | Claude 3.5 Sonnet | Artifacts 把作品放到对话旁边 |
| 2024年10月22日 | Claude computer use | 开始通过截图操作电脑 |
| 2024年11月25日 | MCP | 开源连接协议与 Claude 桌面端支持 |
| 2025年1月20日 | DeepSeek-R1 | 开放推理模型与蒸馏模型 |
| 2025年2月24日 | Claude 3.7与 Claude Code | 扩展思考与终端编程研究预览 |
| 2025年3月25日 | Gemini 2.5 Pro | 推理与长上下文继续合流 |
| 2025年4月16日 | Codex CLI | 开源本地编程 Agent |
| 2025年4月29日 | Qwen3 | 开放权重并提供思考模式切换 |
| 2025年5月16日 | 云端 Codex | ChatGPT 中可分配代码仓库任务 |
| 2025年5月22日 | Claude 4 | 编程与持续执行成为重点 |
| 2025年9月29日 | Claude Sonnet 4.5 | 编程长任务与应用功能升级 |
| 2025年11月24日 | Claude Opus 4.5 | 推进编程及研究办公任务 |
| 2026年2月2日 | Codex 桌面应用 | macOS 项目与多任务入口 |
| 2026年2月5日 | Claude Opus 4.6 | 百万 token 上下文测试 |
| 2026年4月24日 | DeepSeek-V4 预览 | 开放权重与百万 token 上下文 |
| 2026年11月9日 | Claude Fable 5.2 与 Mythos 5.2 | 推进复杂技术与科研任务 |
| 2026年11月18日 | Gemini 4 Neon | 在深度能力与任务效率之间分档 |

## 参考链接

- [ChatGPT 最初的发布页](https://openai.com/index/chatgpt/)
- [奥特曼的回忆](https://blog.samaltman.com/reflections)
- [微软扩大与 OpenAI 的合作](https://blogs.microsoft.com/blog/2023/01/23/microsoftandopenaiextendpartnership/)
- [ChatGPT Plus](https://openai.com/index/chatgpt-plus/)
- [谷歌 Bard](https://blog.google/technology/ai/bard-google-ai-search-updates/)
- [微软新 Bing](https://blogs.microsoft.com/blog/2023/02/07/reinventing-search-with-a-new-ai-powered-microsoft-bing-and-edge-your-copilot-for-the-web/)
- [Claude 首次发布](https://www.anthropic.com/news/introducing-claude)
- [GPT-4与技术报告](https://openai.com/index/gpt-4-research/)
- [ChatGPT 历次产品更新](https://help.openai.com/en/articles/6825453-chatgpt-release-notes)
- [Claude 2](https://www.anthropic.com/news/claude-2)
- [Llama 2](https://ai.meta.com/blog/llama-2/)
- [奥特曼回任说明](https://openai.com/index/sam-altman-returns-as-ceo-openai-has-a-new-initial-board/)
- [Gemini 1.0](https://blog.google/technology/ai/google-gemini-ai/)
- [Gemini 1.5](https://blog.google/technology/ai/google-gemini-next-generation-model-february-2024/)
- [Claude 3](https://www.anthropic.com/news/claude-3-family)
- [GPT-4o](https://openai.com/index/hello-gpt-4o/)
- [Claude 3.5 Sonnet](https://www.anthropic.com/news/claude-3-5-sonnet)
- [o1-preview](https://openai.com/index/introducing-openai-o1-preview/)
- [Claude 电脑操作测试](https://www.anthropic.com/news/3-5-models-and-computer-use)
- [MCP 首次发布](https://www.anthropic.com/news/model-context-protocol)
- [DeepSeek-R1](https://api-docs.deepseek.com/news/news250120/)
- [Stargate 计划](https://openai.com/index/announcing-the-stargate-project/)
- [deep research](https://openai.com/index/introducing-deep-research/)
- [Claude 3.7与 Claude Code](https://www.anthropic.com/news/claude-3-7-sonnet)
- [4o 图像生成](https://openai.com/index/introducing-4o-image-generation/)
- [Gemini 2.5](https://blog.google/technology/google-deepmind/gemini-model-thinking-updates-march-2025/)
- [早期 Codex 模型](https://openai.com/index/openai-codex/)
- [o3 o4-mini 与 Codex CLI](https://openai.com/index/introducing-o3-and-o4-mini/)
- [Qwen3](https://qwenlm.github.io/blog/qwen3/)
- [GPT-4o 更新回退](https://openai.com/index/sycophancy-in-gpt-4o/)
- [云端 Codex](https://openai.com/index/introducing-codex/)
- [Claude 4](https://www.anthropic.com/news/claude-4)
- [ChatGPT agent](https://openai.com/index/introducing-chatgpt-agent/)
- [GPT-5](https://openai.com/index/introducing-gpt-5/)
- [Claude Sonnet 4.5](https://www.anthropic.com/news/claude-sonnet-4-5)
- [Claude Opus 4.5](https://www.anthropic.com/news/claude-opus-4-5)
- [ChatGPT 使用研究](https://cdn.openai.com/pdf/a253471f-8260-40c6-a2cc-aa93fe9f142e/economic-research-chatgpt-usage-paper.pdf)
- [Codex 桌面应用](https://openai.com/index/introducing-the-codex-app/)
- [Claude Opus 4.6](https://www.anthropic.com/news/claude-opus-4-6)
- [4o 退场与用户反馈](https://openai.com/index/retiring-gpt-4o-and-older-models/)
- [ChatGPT Work](https://openai.com/index/chatgpt-for-your-most-ambitious-work/)
- [DeepSeek-V4预览](https://api-docs.deepseek.com/news/news260424/)
- [Claude Fable 与 Mythos 5.2](https://www.anthropic.com/claude-fable-and-mythos-5-2)
- [GPT-6.2 Astra 与 Sol](https://openai.com/index/introducing-gpt-6-2-astra-sol/)
- [Gemini 4 Neon](https://blog.google/innovation-and-ai/models-and-research/gemini-models/introducing-gemini-4-neon/)
