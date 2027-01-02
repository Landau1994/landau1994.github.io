# Coding for Life Sciences

> 中文 | [English](README.en.md)

## 建站信息

- **初建时间**: 2018年8月
- **重建时间**: 2020年4月
- **建站工具**: [Hexo](https://hexo.io/)
- **主题**: 基于 [jsimple](https://github.com/SumiMakito/hexo-theme-jsimple) 主题，并进行了自定义修改。

---

## 维护指南

> 发布流程、脱敏红线与仓库卫生要求见 [AGENTS.md](AGENTS.md)（Claude Code 通过 `CLAUDE.md` 导入同一份规范）。

### 主题修改与同步
若要保留对主题的修改，请先删除主题目录下的 `.git` 文件夹，然后运行：
```shell
git rm --cached themes/jsimple
git add themes/jsimple
git commit -m "Save modified theme"
```

### 依赖包更新
#### 常规更新
```shell
npm update
npm audit fix
git add .
git commit -m "update depend package"
git push origin source
```

> Windows 上 `npm.ps1` 会被 PowerShell 执行策略拦住，用 `npm.cmd` 调用。
> 每周六的写作定时任务会按本节顺带检查一次依赖：`npm.cmd outdated`、`npm.cmd audit`，有补丁/安全更新就更新，构建验证通过后再随文章一起发布。
> `@mathjax/src` 固定为 4.1.2（与 `hexo-filter-mathjax` 配套，且必须在顶层 `node_modules`），不要单独跳版。

#### 交互式升级 (推荐)
使用 `npm-upgrade` 交互式选择并升级 `package.json` 中的依赖版本：
```shell
npm install -g npm-upgrade
npm-upgrade
```

### 时间线自动更新
`source/timeline/index.md` 里的 `{% timeline_since 2026 %}` 会在构建时按 `site.posts` 生成 2026 年起的年份/月份清单（实现在 `scripts/timeline.js`）。新文章发布后无需再手工补录；要改起始年份，改标签里的数字即可。

### 常见问题 (Troubleshooting)
- **RMarkdown 支持 (2020-04-10)**: 使用 blogdown 时，code trunk 的图片和缓存路径可能需要手动调整（推测为原主题 Bug）。
- **`spawnSync pandoc ETIMEDOUT` 错误 (2026-02-25)**: 由于 `hexo-renderer-pandoc` 默认超时时间较短（5000ms），在渲染包含大量复杂 LaTeX 公式的 Markdown 文件时易触发超时中断。解决方案：在根目录 `_config.yml` 中显式配置 `pandoc: \n  timeout: 60000` 将超时时间延长至 60 秒。
- **行首带空格的标题不渲染 (2026-11-30)**: Pandoc 不把 ` ## 标题`（行首有空格）识别为 ATX 标题，会当作段落文本原样输出；标题需顶格写，且与前文之间留空行。

### 中英双语页面约定
- 英文页在 front matter 写 `lang: en`，并用 `alt: <中文路径>` 指向中文版；中文页用 `alt: <英文路径>` 指向英文版。
- 目前英文页为 `/home-en/`、`/about-en/`、`/publications-en/`；文章正文仍只有中文，文章页切换按钮回落到 `/home-en/`。
- 界面文案走 `themes/jsimple/languages/en.yml`；分类英文名在主题配置 `menu_en` 中维护。

---

## 使用方法

### 发布新博文
```shell
hexo n post "title"
hexo g -d
git add . 
git commit -m 'publish new'
git push origin source
```

### 本地调试
如需使用本地安装的 Hexo：
```shell
./node_modules/hexo/bin/hexo g
```

---

## 许可证

[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](LICENSE)

本仓库中由项目作者拥有著作权的原创源代码和内容，自本次变更起采用 [MIT + NO CLAUDE 许可协议（MITNC-1.0）](LICENSE) 授权（SPDX：`LicenseRef-MITNC-1.0`）。该协议以 MIT 条款为基础，允许使用、复制、修改、分发、再许可和销售，但排除 Anthropic, PBC 及其关联方，并保留针对它们的文本与数据挖掘等权利；它属于源码可用（source-available）许可，不是 OSI 认定的开源许可证。许可证正文取自 [the-shop/mitnc](https://github.com/the-shop/mitnc)，仅替换了版权行。

第三方依赖、JSimple 主题、转载文章、引用的图片及其他第三方素材仍归各自权利人所有，适用其原有许可和条款，不因本项目更换许可证而被重新授权。此前已按 CC BY-SA 4.0 发布的副本继续适用原授权；本次变更不撤销既有的 CC BY-SA 4.0 授权。

---

## 更新日志

- **2027-01-02**: 发布 UDL 第 4 章习题笔记（二）4.7–4.11（第 4 章收尾）：ReLU 表示恒等映射、四段折叠函数与 $4^n$ 自复合、两单元/四单元的满幅往返能力、等宽深层网络参数公式、同参数量浅网与深网的区域数和速度比较（286 参数；96 vs $6^{10}$ 区域；含 3 张图）。依赖：`npm.cmd outdated` 仅 `@mathjax/src` 4.1.3 可升（按约定保持 4.1.2），无需更新；`npm audit` 为 0。
- **2026-12-31**: 依赖安全更新：通过 npm `overrides` 将全部 `domutils`（含 `htmlparser2` 7/9/10 的传递依赖）升级并固定到 4.1.2，修复深层嵌套或宽文档触发 `removeSubsets()` CPU 占用过高的问题（GHSA-42h4-gpjh-8xhf / CVE-2026-145165）。同时 `npm update` 更新 `glob`、`minimatch`、`nunjucks`、`rimraf` 等传递依赖；`@mathjax/src` 保持 4.1.2。`npm audit` 为 0 漏洞，全量构建通过（506 个文件），公式页无 `data-mjx-error`。
- **2026-12-26**: 发布 UDL 第 4 章习题笔记（一）4.1–4.6：两个折线网络的复合、四个结构超参数、两层 ReLU 的尺度重分配、三层隐藏网络的矩阵方程与维数、深度/宽度读法、加深与加宽的权重代价（含 3 张图）。依赖：`npm update` 更新 `underscore` 1.13.8 → 1.13.9（仅 lockfile，构建通过、无 `data-mjx-error`）；`@mathjax/src` 保持 4.1.2，`npm audit` 仍有 3 个 moderate（stylus 链）。
- **2026-12-19**: 发布 UDL 第 3 章习题笔记（三）3.13–3.18（第 3 章收尾）：二维七种激活模式、三维最多 8 个区域、Zaslavsky 公式的 7 与 16、两个网络的方程与作图、参数公式 $P=(D_i+1)D+(D+1)D_o$（含 3 张图）。依赖：`npm update` 更新 `highlight.js` 11.12.0 → 11.13.0（仅 lockfile，构建通过、公式页无 `data-mjx-error`）；`@mathjax/src` 保持 4.1.2，`npm audit` 仍有 3 个 moderate（stylus 链）。
- **2026-12-14**: LUNA 导读（*Nature Methods* 2026，空间重建）补入 4 张原文插图（Fig. 1、2、5、6，WebP 151–264 KB，注明出处），文末加版权说明与更新时间。周末写作任务的定时提醒加入依赖维护：每周六先按 README「依赖包更新」检查 `outdated` 与 `audit`，依赖改动须经构建验证（公式页 `mjx-container` > 0、无 `data-mjx-error`）后才随文章发布。当日检查：仅 `@mathjax/src` 4.1.3 可选（按约定保持 4.1.2），`npm audit` 有 3 个 moderate（stylus 链）待上游修复。
- **2026-12-12**: 发布 UDL 第 3 章习题笔记（3.7–3.12）：最小二乘下参数不唯一、Heaviside/tanh/矩形函数三种激活的逐层计算图、线性区域的斜率关系与退化条件、两个网络的参数计数（含 6 张图）。
- **2026-12-06**: 修复访问统计。原 `busuanzi.simple.js` 只把 PV/UV 记在访客自己的 `localStorage` 里，页脚「本站总访问量 / 本站访客数」对每个浏览器都从 0 开始，文章页「您是第 N 位看到它们的小伙伴」恒为 1。改为页脚加载 Vercount（不蒜子兼容接口，服务端共享计数），容器失败时保持隐藏、不再回退到本地假数字；文章页的浏览量也一并纳入容器控制。同步重写 `themes/jsimple/BUSUANZI.md`。
- **2026-12-05**: 时间线页改为半自动：新增 `scripts/timeline.js` 的 `timeline_since` 标签，2026 年起的月份清单在构建时按 `site.posts` 生成，新文章无需手工补录。发布 UDL 第 3 章习题笔记（3.1–3.6，含教材原图与重画的计算图三张）。
- **2026-11-30**: 站点结构与内容的一次集中更新。
  - 主题与页面：修复置顶（`top` 在首页优先、分类/标签页不受影响）与分类 tab 的高亮；分类「编程实践」更名为「AI工程」；标签页按「领域与主题 / 方法与技术 / 主题与系列」分组、按使用次数排序，`tags-bg.png` 改为淡背景；`/timeline/` 由占位页改为按阶段的时间线；新增「论文发表」页（`/publications/`，按一作 / 共同一作 / 合作分列，数据来自 Google Scholar）。
  - 中英切换：新增英文页 `/home-en/`、`/about-en/`、`/publications-en/`（`lang: en` + `alt` 互指，见上节约定），全站左侧导航/页脚提供切换入口，成对页面加 `hreflang`；修复 `<title>` 被整体小写的问题。
  - 内容：发布 ζ 与 L 函数一览、CAD scV2E2G、ChatGPT 四年回顾（转载）、CASP17 结果解读（转载）、巨噬细胞与免疫五篇综述导读、三篇 Cell 2026 笔记（scBaseCount、Tahoe-100M、虚拟细胞世界模型）；扩充 Artin《Algebra》书评。
  - 修复：清理旧文的引用块塌缩与 `[!` callout 残留（AlphaGenome-2、nmi_2026_flowmatching、cursor与cline）；删除 Dobrow-chap3 中导致表格吞文的私有元数据；修复《几个重要假设检验的推导》开头标题未渲染、F 分布标题缩进问题，并补更新时间。
  - 「待完成系列博文清单」更名为「博客写作与完成计划」并置顶，补齐「已上线（索引）」链接、AIVC 分组与“其他→归档”入口；新增每周六 20:00 的写作提醒任务。
- **2026-04-26**: 移除冗余的 `mermaid` 依赖，修复 `npm audit` 报出的安全漏洞（含 `dompurify` 漏洞）。
- **2026-04-01**: 统一 `@xmldom/xmldom` 版本至 `0.9.9` 以解决潜在的版本冲突并修复漏洞。
- **2026-03-18**: 移除冗余开发依赖 `grunt`。发布新文章《多智能体对话》。
- **2026-02-25**: 升级依赖包，修复 `minimatch`。引入 `npm-upgrade` 管理依赖。修复 `hexo-renderer-pandoc` 的 `spawnSync pandoc ETIMEDOUT` 超时构建问题。集成 `busuanzi.simple.js` 实现基于本地存储的 PV/UV 访问统计功能。发布 2026 年系列博文（AlphaGenome, LUMI-lab, Bioinformatics Resources 2026）。
- **2025-01-12**: 增加本地 Hexo 调用方式说明。
- **2022-06-21**: 手动修复 `package.json` 和 `package-lock.json` 版本冲突。
