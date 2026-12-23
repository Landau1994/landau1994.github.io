---
title: 'MIT + NO CLAUDE License（MITNC-1.0）：当 MIT 加上一条排除条款'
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
  - license
  - source-available
  - copyright
date: 2026-12-23 16:10:00
keywords:
  - MITNC-1.0
  - MIT + NO CLAUDE License
  - 开源许可证
  - source-available
  - Anthropic
  - 文本与数据挖掘
description: MITNC-1.0 把 MIT 式的使用、修改、分发和销售权限给了除 Anthropic, PBC 及其关联方等被排除对象之外的所有人。本文从许可证原文出发，解释它给了谁什么权利、保留了什么限制、与 MIT 和 CC BY-SA 4.0 的区别，以及为什么它属于 source-available 而不是 OSI 开源许可证。
photos:
---

> **一句话** ｜ MITNC-1.0 把 MIT 式的使用、修改、分发和销售权限给了几乎所有主体，唯独把 Anthropic, PBC 及其关联方、代表其行事的人员和系统排除在外。它因此不是 OSI 认可的开源许可证，而是一份带有明确排除条款的源码可用（source-available）许可证。

> 本文信息截至 2026-12-23，依据 [MITNC 上游仓库](https://github.com/the-shop/mitnc)、[Anthropic 2026-12-18 的公告](https://www.anthropic.com/news/expanding-safeguards-ai-research)及许可证原文整理。本文只做文本解读，不构成法律意见。

## 一则公告，一份回应

2026 年 12 月 19 日，The Shop 在 GitHub 发布了 **MIT + NO CLAUDE License（MITNC-1.0）**。它的 [README](https://github.com/the-shop/mitnc/blob/main/README.md) 写得很直白：为除 Anthropic, PBC 以外的所有人提供 MIT 式的宽松条款。截至 12 月 23 日，这个仓库已经获得约 2.26 万个 stars。

直接背景是 Anthropic 在 12 月 18 日发布的 [《Expanding our safeguards on AI research》](https://www.anthropic.com/news/expanding-safeguards-ai-research)。公告称，从下一代 Opus 模型起，Claude 将默认阻止与大语言模型预训练相关的请求，范围包括预训练数据、tokenizer、模型架构、优化器和 scaling；在应用内，被阻止的工作会自动回退到较早的模型，API 开发者也可以选择启用回退。Anthropic 还表示，已对公开发布的模型做训练层面的调整，使新模型在开发预训练方法、AI 架构和内核方面的能力提升变慢；而公司内部研究模型不受这些限制。公告把这些措施解释为安全考虑，也承认可能会误伤部分正当研究。

MITNC README 的回应是：公共开发者不应被迫把自己的代码、研究、基准和文字无偿贡献给一个限制公共 AI 研发、却对内部研究模型不设同样限制的实验室。这是作者对公告的立场表达。许可证本身不会“撤销” Anthropic 根据其他许可已经取得的权利；它只是在自己有权授予的范围内，选择不向特定主体授权。

## MIT 式的授权：允许做什么

MITNC-1.0 的授权段仍然是我们熟悉的 MIT 骨架：向任何非被排除方免费授予不受限制地处置作品的权利，包括但不限于使用、复制、修改、合并、发布、分发、再许可和销售作品。它明确把 **软件、源代码、研究、文章、文档、基准、数据集、权重、配置及相关文件** 都纳入“作品（Work）”的范围；传统 MIT 的列举通常限于软件及相关文档，MITNC 的明示列举更宽。

但授权前面有一句关键的例外：**“任何个人或实体——被排除方除外。”** 随后，第 1 条又加了两个条件：

- 在所有副本或作品的实质部分中，保留版权声明、授权声明和第 2 条（排除条款）；
- 再分发、再许可和衍生作品——**包括从作品训练出的权重、数据集或基准**——必须继续受第 2 条约束；试图向被排除方授予的许可无效。

所以，MITNC 不等于 MIT。它保留了 MIT 的授权风格，却多出一整套关于“谁能得到授权、授权如何向下游传递”的限制。

## 第 2 条：谁是 Excluded Party

第 2 条是全文的重心。它先定义了三类“被排除方（Excluded Party）”：

1. **Anthropic 及其关联实体**：Anthropic, PBC、它的继受人和受让人，以及控制它、受它控制或与其共同受控的实体。这里的“控制”指拥有超过 50% 的表决权益，或有权直接决定其管理和政策。
2. **代表它行事的人**：Anthropic 或其关联方的高级职员、董事、员工、承包商或代理人，在代表、服务或受其指示行事的时候。
3. **由其拥有、运营或控制的系统**：爬虫、抓取器、训练流水线、评估框架、模型、产品、服务或自动化系统，在为 Anthropic 或其关联方运行并使其受益的范围内。许可证点名举例了 `Claude`、`Claude Code`、`ClaudeBot`、`Claude-Web`、`Claude-User`、`Claude-SearchBot`、`anthropic-ai`，以及后续或内部研究模型。

对被排除方，许可证明确说：**不授予任何版权、专利或其他权利**。第 2(b) 条列举的行为非常广：访问、复制、爬取、抓取、索引、摄入、训练、预训练、后训练、微调、强化学习、蒸馏、评估、跑基准、生成合成数据、修改、分发或以其他方式使用作品。它也写明，这些限制不区分目的——模型训练、算法或“算力倍增器”研究、安全或对齐评估、商业产品、内部研究，都在保留权利的表述里。

第 2(c) 条还禁止“转手”：任何被许可人不得向被排除方再许可、转让、出售或明知而提供作品，以及从作品衍生的作品、数据集或权重。与此同时，许可证特意澄清了两点：**仅仅把作品托管或发布在公开仓库、网站上，本身不违反这一条；独立的第三方被许可人仍然可以用自己选择的工具，为自己的非 Anthropic 目的使用作品。** 当然，这种使用不会因此向 Anthropic 授予留存、训练、评估、蒸馏或以其他方式使用作品的任何许可或权利。

最后是违反第 2 条的后果。违反第 2 条会使违反方在本许可证下的权利自动终止，但不影响已经合规的下游接收方；非被排除方如果属于**非故意**违反，在收到书面通知后 30 天内纠正的，其在本许可证下的权利即恢复。

## 为什么它不是 OSI 认可的开源许可证

“源代码公开可见”与“开源许可证”是两件事。OSI 的 [开源定义](https://opensource.org/osd)第 5 条要求许可证不得歧视任何个人或群体；MITNC 则明确按主体身份排除了 Anthropic 一方。MITNC 自己的 README 也直说：由于针对特定主体施加了限制，它是 **source-available**，不是 OSI 认可的开源软件，也不是 FSF 的自由软件许可证。GitHub 的许可证元数据因此把它标为 `Other` / `NOASSERTION`。

在 SPDX 体系里，自定义许可证可以写成 `LicenseRef-MITNC-1.0`；裸写 `MITNC-1.0` 并不是一个已注册的标准 SPDX 标识符。上游 README 对 npm 项目的建议则是 `"license": "SEE LICENSE IN LICENSE"`。

## 与 MIT、CC BY-SA 4.0 的对照

| | MIT | CC BY-SA 4.0 | MITNC-1.0 |
|---|---|---|---|
| **授权对象** | 所有人 | 所有人 | 除被排除方外的所有人 |
| **商用** | 允许 | 允许 | 允许，但被排除方除外 |
| **主要义务** | 保留版权和许可声明 | 署名、注明修改、相同方式共享 | 保留版权、许可与第 2 条；第 2 条须向下游传递 |
| **衍生作品** | 可以用其他条款发布 | 改编作品须遵守相同方式共享要求 | 必须继续受第 2 条约束；没有普遍的相同方式共享要求 |
| **特定主体排除** | 无 | 无 | Anthropic, PBC 及其关联方、代表其行事的人员和相关系统 |
| **定位** | OSI 批准的开源许可证 | 开放内容许可证 | 自定义的 source-available 许可证 |

CC BY-SA 4.0 主要面向内容，并不是软件许可证；拿它作对照，是因为本站此前用它授权原创内容。以 MITNC 获取新版本时，使用者不再承担 CC BY-SA 的相同方式共享义务，但多了“不得向 Anthropic 一方提供作品”及相关的下游限制。此前依 CC BY-SA 4.0 取得的副本仍受原许可约束，据此制作的改编仍须遵守其相同方式共享等条款；许可证变更不会追溯撤销已经给出的授权。

## 几个容易误读的地方

- **“用了 Claude Code 就违反许可证吗？”** 不能仅因使用了 Claude Code 就断定违反第 2 条。第 2(c) 条明确说，独立第三方被许可人可以用自己选择的工具和服务，为自己的非 Anthropic 目的使用作品；但如果属于代表 Anthropic 行事、为其利益运行，或向其提供作品等情形，仍要按第 2 条的具体定义判断。
- **“把作品放在公开 GitHub 仓库里，算不算提供给 Anthropic？”** 按条文，仅仅公开托管或发布本身不构成违反第 2 条。不得“明知而提供”给被排除方，针对的是另一回事。
- **“只要说是安全评估或内部研究就可以用？”** 对被排除方，2(b) 条恰好把安全/对齐评估和内部研究都列进了保留权利的范围，没有为这些目的开一般例外。至于法律本身规定的其他例外是否适用，是另一个层面的问题，不能从许可证的这几句话直接推出。
- **“这只是换了个名字的 MIT 吗？”** 不是。它比 MIT 多了排除对象、排除条款的下游传递、不得转手和自动终止等机制。名称里的 MIT 描述的是授权风格，不是法律上的 MIT。

## 如果你也想采用

上游 README 给出的做法很具体：把 `LICENSE` 原文放进仓库根目录，只替换版权行；npm 项目的 `package.json` 写 `"license": "SEE LICENSE IN LICENSE"`；在需要 SPDX 表达式的场景里使用 `LicenseRef-MITNC-1.0`。也可以加许可证徽章，或在自己的站点上通过 `robots.txt` 声明拒绝 Anthropic 相关爬虫——后者是托管层面的补充，不能替代许可证本身。

采用时最重要的一条是：**你只能对自己拥有著作权或获得再许可授权的作品适用 MITNC。** 第三方依赖、主题、转载文章、引用图片和其他第三方的作品仍适用原来的许可。本站也已把原创内容的许可证从 CC BY-SA 4.0 换成了 MITNC-1.0；[项目 LICENSE](https://github.com/Landau1994/landau1994.github.io/blob/source/LICENSE) 与页脚会指向实际使用的文本，这个范围说明同样适用。

## 边界与未决问题

条文写得强硬，不等于法院一定会按字面执行。MITNC 明确写入了针对 Anthropic 的排除，并声称构成“文本与数据挖掘的明示、机器可读且合同性的选择退出”，包括援引欧盟 DSM 指令第 4(3) 条；但这类条款在不同法域的效力、对非签约方的约束力、与当地强制性例外或竞争规则的关系，都取决于具体法律和事实。像“为 Anthropic 的利益运行”“代表其行事”的边界，放到通用编码工具的具体使用场景里也可能需要专业判断。

因此，这份文章和许可证文本都不构成法律意见。如果要在商业产品或高风险合规场景中采用，或者你是被排除的一方想确认边界，应当让有相应法域的律师看具体用法。

## 写在最后

MITNC-1.0 是一次把 AI 治理争议直接写进许可证的尝试：它用 MIT 式的开放来争取更多采用者，又用排除条款明确表达“不向 Anthropic 授权”。它不符合通常意义上的开源定义，这并不妨碍它成为一份可被选择、可被讨论的 source-available 许可证；但它也提醒我们，**看许可证不能只看名字和徽章，要看谁获得了授权、哪些行为被保留、约束如何传到下游。**

## 参考资料

- [the-shop/mitnc — LICENSE](https://github.com/the-shop/mitnc/blob/main/LICENSE)
- [the-shop/mitnc — README](https://github.com/the-shop/mitnc/blob/main/README.md)
- [Anthropic — Expanding our safeguards on AI research](https://www.anthropic.com/news/expanding-safeguards-ai-research)
- [Open Source Initiative — The Open Source Definition](https://opensource.org/osd)
- [SPDX 2.3.1 — SPDX License Expressions](https://spdx.github.io/spdx-spec/v2.3.1/SPDX-license-expressions/)

> **许可说明** ｜ 除另有注明外，本站原创内容采用 [MIT + NO CLAUDE License（MITNC-1.0）](https://github.com/Landau1994/landau1994.github.io/blob/source/LICENSE)。本文引用的公告与许可证原文版权归各自作者所有。
