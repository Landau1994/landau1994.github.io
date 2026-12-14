# 博客发布与隐私规范

本文件是本仓库（Hexo 博客 `landau1994.github.io`）的强制规范，适用于人工与 AI 的所有改动。子目录可以放更具体的 `AGENTS.md`，但不得放宽这里的隐私红线。

> 关键前提：`hexo deploy` 会把内容推到公开站点，`git push origin source` 会把源码推到公开仓库。**任何进入仓库的内容都视为已公开。**

## 1. 隐私红线（最高优先级）

发布前默认按"最坏情况"脱敏。以下内容禁止出现在文章、图片名、文件名、提交信息和站点配置中：

- **本地路径与身份**：绝对路径（`C:\`、`E:\`、`/Users/`、`/home/`）、用户名、云盘目录（OneDrive 等）。
- **私有笔记元数据**：Obsidian/私有库 front matter 中的 `aliases`、`status`、`project`、`created`、`data_accession` 等字段。
- **机构与项目信息**：实验室、项目代号、基金/项目申请视角的段落、未公开的数据集/队列/合作方名称。
- **个人研究计划**：例如"这个方法可以用到我的某个课题""哪里可以改进作为我的创新点"这类段落。
- **个人联系方式**：私人邮箱、电话、住址。署名统一使用笔名（夏目沉吟 / 研精极锐）；是否调整站点配置中已有的作者名，由用户决定。
- **凭据**：任何 token、密钥、密码、Cookie、私有 API 地址。

### 转换与发布顺序

**先脱敏 → 再入库 → 本地验证 → 最后发布。** 不要"先发布后修改"：部署提交会进入公开 Git 历史。

### 敏感内容已推送时的处置

1. 立即改稿并重新构建，确认页面已无敏感内容；
2. 在 `.deploy_git` 中回退到敏感提交之前，重新部署（deployer 默认 force push），把敏感提交从部署历史移除；
3. 源分支如已提交，评估是否需要 `git filter-repo` 改写历史——**必须说明风险并取得用户确认**后再做；
4. 到线上页面与仓库搜索关键词复核（基金/项目名、路径前缀、真实姓名等）。

## 2. 文章准入

- 只发布可公开的论文笔记、教程、随笔；测试与占位内容放 `source/_drafts`。
- `source/_drafts` 同样在公开源码仓库里，含隐私的草稿不要放进来。
- 分类固定 5 个：`genomics`、`implementation`、`reference`、`math`、`others`。新增分类必须同步修改主题菜单（`themes/jsimple/_config.yml` 的 `menu`）与 `_config.yml` 的 `category_map`。
- 标签优先复用 `_config.yml` 中 `tag_map` 已有的标签；新增标签用英文小写短横线。
- front matter 沿用 `scaffolds/post.md` 模板：`title`、`author`、`avatar`、`authorLink`、`authorAbout`、`authorDesc`、`mathjax`、`categories`、`tags`、`date`、`keywords`、`description`、`photos`。
- 文章发布日使用实际发布当天，便于首页排序。

## 3. 私有笔记 → 博客的转换规则

- 丢弃笔记自己的 front matter，只保留/映射：`title`、`tags`（取 `note` + 主题标签）、`date`（发布日）。
- `[[双链]]` → 纯文本或站内绝对路径链接，严禁残留 `[[`。
- Obsidian callout（`> [!abstract]`、`[!success]`、`[!failure]`、`[!tip]` 等）→ `> **小标题**` 普通引用块，严禁残留 `[!`。
- 图片：转 WebP、长边 ≤ 1408 px、放入 `source/figure/` 或主题 `source/images/`；不要引用云盘或本地目录。
- 公式直接用 `$...$` / `$$...$$`，构建期统一转 SVG；不需要为单篇文章改主题数学配置。
- 逐段对照原笔记做一次"公开性审查"：只保留论文本身的事实、方法、结果与局限，删掉个人研究计划与基金视角的内容。

## 4. 构建与发布流程

- 使用仓库内的 Hexo：`node .\node_modules\hexo\bin\hexo clean`，再 `node .\node_modules\hexo\bin\hexo generate`。
- 依赖变更后必须重新构建验证，再发布。
- **发布前检查清单**：
  - [ ] 新页面 200，无 `[[`、`[!`、裸 `\(`/`\[` 或未渲染的 `$$` 残留
  - [ ] 分类只落在 5 个之内，分类页与标签页已包含新文章
  - [ ] 图片可访问，体积合理（单图建议 < 300 KB）
  - [ ] `sitemap.xml` 与 `search.json` 已更新，首页/归档排序正确
  - [ ] 全文搜索隐私关键词（路径、项目代号、真实姓名、邮箱）结果为 0
- 发布命令：`hexo generate --deploy`（force push 到 `master`），随后提交并推送源码：`git add -A && git commit && git push origin source`。
- **发布是生产操作：仅在用户明确要求时执行。**
- **自动发布授权（2026-12-14 用户指示）**：用户要求以后新增或修改文章在完成上述检查后直接部署并推送 `source` 分支，无需逐次确认；若检查失败或发现隐私、版权风险，仍须停下并告知用户。

## 5. 仓库卫生

- 不提交：`public/`、`db.json`、`node_modules/`、`.deploy_git/`、`.claude/`、`.Rhistory`、`.RData`、`.Rproj.user`。
- 不改写 Git 历史，隐私事故除外；改写前必须说明风险并取得确认。
- 提交信息只描述改动，不写入本地路径、私有项目名或个人信息。

## 6. 已知坑（Hexo 8.1.2 / Pandoc 3.8）

- Pandoc 3.8 会把正文中的 `---` 分隔线当作 YAML 元数据块并报错，已通过 `pandoc.args: [-f, markdown-yaml_metadata_block]` 规避，不要删除。
- Hexo 8.1.2 的高亮选项读取 `highlight:` 块，不读 `syntax_highlighter_opts:`；`syntax_highlighter: highlight.js` 仅用于选择引擎。
- 页脚 `/sitemap.xml` 由 `hexo-generator-sitemap` 生成，不要删除页脚链接。
- 分类 tab 高亮按 slug 比较（`page.categories.first().name == theme.menu[name]`），不要改回按中文 label 比较。
- `hexo generate` 是增量的；怀疑产物过期时先 `hexo clean`。
- hexo-filter-mathjax 0.11（MathJax 4）的 LiteParser 只把 `\n` 当作标签内部的空白：正文带 CRLF 时，跨行的 `<a\r\nhref="...">` 会被切错，构建报 `Error: Can't find handler for document`。`scripts/normalize-newlines.js` 在 `after_post_render`（优先级 4，早于 mathjax 的 5）把正文行尾归一为 LF，不要删除。Pandoc 输出的正文就是 CRLF。
- `@mathjax/src` 必须在顶层 `node_modules` 且与插件声明一致（当前由 package.json 显式固定 4.1.2）。只留在 `hexo-filter-mathjax/node_modules` 下时，顶层 `@mathjax/mathjax-mhchem-font-extension` 解析不到它，插件加载失败。
- 插件加载失败时 `hexo generate` 仍返回退出码 0，公式会以 `\(...\)` 原样漏进页面。构建后必须抽查公式页：页面里 `mjx-container` 数量为 0 就是渲染没跑。
- MathJax 4 默认只加载 `require` + `autoload`，AMS 等宏包不会自动补上：`\operatorname`、`\tfrac`、`\tag`、`\lvert`、`\Box`、`aligned`/`cases`/`pmatrix` 等会变成 merror 红框。`_config.yml` 的 `mathjax.extension_options.packages` 必须保留 `ams`、`mathtools`、`boldsymbol`、`newcommand`、`physics`，站点自用宏（如 `\argmax`）写在 `macros` 里。
- 构建后除了看 `mjx-container`，还要扫一遍 merror：`data-mjx-error` 出现在页面里就说明有公式没渲染对（旧版插件把未定义命令渲染成红字，新版会直接报错，所以升级后要重扫一次）。一行检查：`Get-ChildItem public -Recurse -Filter index.html | Select-String 'data-mjx-error'`。
