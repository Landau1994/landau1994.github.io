---
title: 'DeepSeek V4.1 Flash 进阶更新：自主执行，一步到位（转载）'
author: 夏目沉吟
avatar: /images/faceicon.png
authorLink: 'https://github.com/Landau1994'
authorAbout: 'https://github.com/Landau1994'
authorDesc: An apprentice in bioinformatics
mathjax: true
categories:
  - others
tags:
  - note
  - AI
  - llm
  - deepseek
  - agent
date: 2026-12-14 20:50:00
keywords:
  - DeepSeek
  - DeepSeek V4.1 Flash
  - V4.1-Flash-1214
  - CUA
  - Computer Use Agent
  - Agent
description: 转载 DeepSeek《DeepSeek V4.1 Flash 进阶更新：自主执行，一步到位》：V4.1-Flash-1214 在 Agent 与 CUA 能力、并行工具调用、3D 建模及自训练基础设施任务上的更新。
photos: /figure/posts/deepseek-v4-1-flash-2026/cover.webp
---

![](/figure/posts/deepseek-v4-1-flash-2026/cover.webp)

> **转载** ｜ 原文：[DeepSeek V4.1 Flash 进阶更新：自主执行，一步到位](https://mp.weixin.qq.com/s/kp59x8zx02tD3MjdFRezfw) ｜ 公众号：DeepSeek ｜ 2026-12-14

原文文字与图片版权归公众号「DeepSeek」所有，本文仅作学习存档；如涉版权问题请联系删除。

DeepSeek V4.1 Flash 通过英伟达 GPU 和昇腾 950DT 联合训练，现已迭代至最新版本 **V4.1-Flash-1214**，官方网页端、APP 与 API 模型已同步变更为新模型，API 调用方式保持不变。

新版本针对前代模型遗留的若干痛点问题进行了系统性优化。基准测试数据显示，V4.1-Flash-1214 的整体性能已媲美参数规模为其数倍的其他开源模型，但仍与海外顶尖模型存在差距。

![DeepSeek V4.1-Flash-1214 与竞品在多项基准测试上的对比](/figure/posts/deepseek-v4-1-flash-2026/fig01.webp)

此外，相比 1017 版本，V4.1-Flash-1214 在总输出长度相近的情况下，借助并行工具调用，显著压缩了模型等待工具返回结果的次数与时间，将端到端任务耗时极大缩短。

![DeepSWE v1.1 与 Terminal-Bench 4.1 上的性能—墙钟时间帕累托前沿](/figure/posts/deepseek-v4-1-flash-2026/fig02.webp)

如图所示，在 Coding 任务（DeepSWE v1.1）与长程任务（Terminal-Bench 4.1）上，性能—墙钟时间帕累托前沿显著优化。

V4.1-Flash-1214 在 Agent 能力全面提升的基础上，着重强化了**模型自主使用电脑执行长程复杂任务的 CUA（Computer Use Agent）能力**。通过一定的 Agent 框架，用户只需提供对应权限和明确指令，模型即可通过后台使用电脑、读取屏幕信息并完成一系列操作行为，替用户达成实际任务目标、节省大量时间精力。

新模型的 CUA 能力在 DeepSeek Harness（需升级至 0.3.0-rc2 版本）、Codex、Claude Code 以及 OpenCode 等框架中均支持调用，并适配了 DSH CUA、Trycua、Codex CUA 等各类 Computer Use 后端组合，具体配置方法可参考官方 API 文档：API 指南 - 自动电脑操作。

以下是 V4.1-Flash-1214 模型在多种工作任务与生活场景内操作电脑执行复杂任务的展示：

![在 Codex 中提出购物需求](/figure/posts/deepseek-v4-1-flash-2026/fig03.webp)

![模型根据需求搜索商品，浏览评论区分类查看各类真实评价](/figure/posts/deepseek-v4-1-flash-2026/fig04.webp)

![模型主动与客服沟通确认商品性能细节](/figure/posts/deepseek-v4-1-flash-2026/fig05.webp)

![选定商品后加入购物车，等待用户确认付款](/figure/posts/deepseek-v4-1-flash-2026/fig06.webp)

![在 DSH 中输入投递要求并提供简历](/figure/posts/deepseek-v4-1-flash-2026/fig07.webp)

![模型根据指令要求和简历信息，搜索确定合适的企业岗位](/figure/posts/deepseek-v4-1-flash-2026/fig08.webp)

![注册企业招聘网站，提交简历文件](/figure/posts/deepseek-v4-1-flash-2026/fig09.webp)

![依据简历内容，在招聘网站内自动填写个人信息](/figure/posts/deepseek-v4-1-flash-2026/fig10.webp)

![给模型提供一张室内家居场景的静态照片，要求进行建模](/figure/posts/deepseek-v4-1-flash-2026/fig11.webp)

![模型在 Blender 中对照片内容进行还原建模](/figure/posts/deepseek-v4-1-flash-2026/fig12.webp)

![对建模进行渲染](/figure/posts/deepseek-v4-1-flash-2026/fig13.webp)

![利用建模结果，在 PS 中进行平面海报设计制图](/figure/posts/deepseek-v4-1-flash-2026/fig14.webp)

![在 DSH 中输入修改要求并提供原始版本的 PPT 文档](/figure/posts/deepseek-v4-1-flash-2026/fig15.webp)

![模型主动搜索插图素材、编辑替换并逐页添加动画效果](/figure/posts/deepseek-v4-1-flash-2026/fig16.webp)

![修改前后的 PPT 展示效果对比](/figure/posts/deepseek-v4-1-flash-2026/fig17.webp)

DeepSeek-V4.1-Flash-1214 模型在 3D 建模等从零开始构建完整项目方面的能力也得到了进阶提升，能够通过较少的指令提示和素材参照对一些复杂的视频动态场景进行建模还原。

![利用 three.js 和自定义 GLSL shader 制作的金属鹈鹕骑钻石自行车 3D 模型](/figure/posts/deepseek-v4-1-flash-2026/fig18.webp)

![建模复刻机械手解魔方的视频片段](/figure/posts/deepseek-v4-1-flash-2026/fig19.webp)

V4.1-Flash-1214 对算子编写、框架设计等模型自我训练所需的能力进行了增强。为此，我们构造了两个内部评测集：Internal-RSI-Infra-Bench 涵盖分布式并行与通信、强化学习基础设施、Agent Harness 开发、容错存储以及大规模集群故障与性能排查等核心工程能力；Internal-Ascend-Kernel-Bench 专门评测在昇腾 950DT 计算卡上编写复杂算子的能力。以下是 V4.1-Flash-1214 模型在自我训练相关任务内部评测集上的表现：

![V4.1-Flash-1214 在自我训练相关任务内部评测集上的表现](/figure/posts/deepseek-v4-1-flash-2026/fig20.webp)

DeepSeek-V4.1-Flash-1214 模型权重下载地址：

- **Hugging Face:** <https://huggingface.co/deepseek-ai/DeepSeek-V4.1-Flash-1214>

- **ModelScope:** <https://modelscope.cn/models/deepseek-ai/DeepSeek-V4.1-Flash-1214>

![DeepSeek 招聘二维码](/figure/posts/deepseek-v4-1-flash-2026/fig21.webp)
