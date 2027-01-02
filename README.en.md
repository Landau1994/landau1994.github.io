# Coding for Life Sciences

> [中文](README.md) | English

## Site info

- **First built**: August 2018
- **Rebuilt**: April 2020
- **Generator**: [Hexo](https://hexo.io/)
- **Theme**: based on [jsimple](https://github.com/SumiMakito/hexo-theme-jsimple), with local modifications.

---

## Maintenance guide

> Publishing workflow, privacy rules and repository hygiene are documented in [AGENTS.md](AGENTS.md) (Chinese). Claude Code imports the same rules via `CLAUDE.md`.

### Theme modification and sync
To keep local modifications to the theme, remove the `.git` folder inside the theme directory first, then run:
```shell
git rm --cached themes/jsimple
git add themes/jsimple
git commit -m "Save modified theme"
```

### Dependency updates
#### Regular updates
```shell
npm update
npm audit fix
git add .
git commit -m "update depend package"
git push origin source
```

> On Windows, `npm.ps1` is blocked by the PowerShell execution policy, so use `npm.cmd`.
> The weekly Saturday writing reminder also runs this check (`npm.cmd outdated`, `npm.cmd audit`); dependency changes ship together with the post only after the build is verified.
> `@mathjax/src` is pinned to 4.1.2 (paired with `hexo-filter-mathjax`, must live at the top-level `node_modules`) — do not bump it alone.

#### Interactive upgrade (recommended)
Use `npm-upgrade` to choose and bump dependency versions in `package.json`:
```shell
npm install -g npm-upgrade
npm-upgrade
```

### Troubleshooting
- **RMarkdown support (2020-04-10)**: when using blogdown, image and cache paths in code chunks may need manual adjustment (likely a bug in the original theme).
- **`spawnSync pandoc ETIMEDOUT` (2026-02-25)**: `hexo-renderer-pandoc` has a short default timeout (5000 ms) and can abort when rendering Markdown with many complex LaTeX formulas. Fix: set `pandoc: \n  timeout: 60000` in `_config.yml`.
- **Indented headings are not rendered (2026-11-30)**: Pandoc does not treat ` ## Heading` (leading space) as an ATX heading and prints it as paragraph text; headings must start at column 0 and be preceded by a blank line.

### Bilingual page conventions
- An English page sets `lang: en` and `alt: <Chinese path>`; the Chinese counterpart sets `alt: <English path>`.
- Current English pages: `/home-en/`, `/about-en/`, `/publications-en/`. Posts remain Chinese-only; the language switch on a post falls back to `/home-en/`.
- UI strings live in `themes/jsimple/languages/en.yml`; English category names are kept in the theme's `menu_en` config.

---

## Usage

### Publish a new post
```shell
hexo n post "title"
hexo g -d
git add . 
git commit -m 'publish new'
git push origin source
```

### Local debugging
To use the locally installed Hexo:
```shell
./node_modules/hexo/bin/hexo g
```

---

## License

[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](LICENSE)

Original source code and content in this repository for which the project author holds copyright are licensed, from this revision onward, under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE) (SPDX: `LicenseRef-MITNC-1.0`). Based on MIT, it allows use, copying, modification, distribution, sublicensing, and sale, but excludes Anthropic, PBC and its affiliates and reserves rights against them, including for text and data mining. It is source-available, not an OSI-approved open-source license. The license text is taken from [the-shop/mitnc](https://github.com/the-shop/mitnc), with only the copyright line changed.

Third-party dependencies, the JSimple theme, republished articles, quoted figures, and other third-party materials remain with their respective owners under their own licenses and terms; this project's license does not relicense them. Copies previously distributed under CC BY-SA 4.0 remain under that grant; the change does not revoke rights already granted under CC BY-SA 4.0.

---

## Changelog

- **2027-01-02**: Published UDL chapter 4 exercise notes, part 2 (4.7–4.11, finishing chapter 4): a ReLU network for the identity map, the four-segment folding function and its $4^n$ self-composition, oscillation with two versus four hidden units, the parameter formula for equal-width deep networks, and the linear-region and speed comparison of equal-parameter shallow versus deep networks (286 parameters; 96 vs $6^{10}$ regions; with 3 figures). Dependencies: `npm.cmd outdated` shows only `@mathjax/src` 4.1.3 available (kept at 4.1.2 by convention), nothing to update; `npm audit` reports 0 vulnerabilities.
- **2026-12-31**: Dependency security update: pinned all `domutils` copies (including transitive ones under `htmlparser2` 7/9/10) to 4.1.2 via npm `overrides`, fixing excessive CPU use in `removeSubsets()` on deeply nested or wide documents (GHSA-42h4-gpjh-8xhf / CVE-2026-145165). `npm update` also refreshed transitive dependencies including `glob`, `minimatch`, `nunjucks`, and `rimraf`; `@mathjax/src` stays at 4.1.2. `npm audit` reports 0 vulnerabilities, and the full clean build passes with no `data-mjx-error` (506 files generated).
- **2026-12-26**: Published UDL chapter 4 exercise notes, part 1 (4.1–4.6): composing two piecewise-linear networks, the four structural hyperparameters, rescaling a two-layer ReLU network, matrix equations and dimensions for a three-hidden-layer network, reading depth and width, and the weight cost of adding depth versus width (with 3 figures). Dependencies: `npm update` bumped `underscore` 1.13.8 → 1.13.9 (lockfile only; build passed, no `data-mjx-error`); `@mathjax/src` stays at 4.1.2 and `npm audit` still reports 3 moderate issues in the stylus chain.
- **2026-12-19**: Published UDL chapter 3 exercise notes, part 3 (3.13–3.18, finishing chapter 3): seven activation patterns in 2D, at most 8 regions in 3D, Zaslavsky's formula giving 7 and 16, equations and drawings for two networks, and the parameter formula $P=(D_i+1)D+(D+1)D_o$ (with 3 figures). Dependencies: `npm update` bumped `highlight.js` 11.12.0 → 11.13.0 (lockfile only; build passed, no `data-mjx-error` on formula pages); `@mathjax/src` stays at 4.1.2 and `npm audit` still reports 3 moderate issues in the stylus chain.
- **2026-12-14**: The LUNA note (*Nature Methods* 2026) got 4 original figures (Fig. 1, 2, 5, 6; WebP 151–264 KB) with attribution and a copyright note. The weekly writing reminder now also maintains dependencies: each Saturday it runs `outdated` and `audit` per the README, and dependency changes are published together with the post only after build verification (`mjx-container` > 0, no `data-mjx-error`). Today's check: only `@mathjax/src` 4.1.3 available (kept at 4.1.2 by convention); `npm audit` reports 3 moderate issues in the stylus chain, pending upstream.
- **2026-12-12**: Published UDL chapter 3 exercise notes (3.7–3.12): non-unique least-squares parameters, per-layer computation graphs for Heaviside/tanh/rect activations, slopes and degeneracies of linear regions, and parameter counts for two networks (with 6 figures).
- **2026-12-06**: Fixed the visitor counter. `busuanzi.simple.js` stored PV/UV only in each visitor's `localStorage`, so the footer totals restarted at 0 for every browser and the per-post "you are the Nth friend" line was always 1. The footer now loads Vercount (busuanzi-compatible IDs, server-side shared counts); containers stay hidden when the API fails instead of falling back to local fake numbers, and the per-post view count is inside a container too. Rewrote `themes/jsimple/BUSUANZI.md`.
- **2026-11-30**: A concentrated update of site structure and content.
  - Theme & pages: fixed sticky ordering (`top` now applies to the home page only) and category-tab highlighting; renamed the "Programming practice" category to "AI Engineering"; regrouped the tags page (Domain & topics / Methods & techniques / Themes & series) and sorted by usage, turned `tags-bg.png` into a faint background; rebuilt `/timeline/` as a phase-based timeline; added a Publications page (`/publications/`, split into first author, co-first author and co-authored; data from Google Scholar).
  - Bilingual switch: added English pages `/home-en/`, `/about-en/`, `/publications-en/` (`lang: en` + `alt` cross-links), a site-wide language switch in the left nav and footer, and `hreflang` on paired pages; fixed the all-lowercase `<title>`.
  - Content: published notes on ζ and L-functions, CAD scV2E2G, a ChatGPT four-year retrospective (repost), CASP17 results (repost), a five-part macrophage/immunology review series, and three Cell 2026 notes (scBaseCount, Tahoe-100M, virtual-cell world model); expanded the Artin *Algebra* review.
  - Fixes: removed collapsed blockquote lists and `[!` callout leftovers (AlphaGenome-2, nmi_2026_flowmatching, cursor与cline); dropped private metadata in Dobrow-chap3 that swallowed content into a table; fixed unrendered headings and the indented F-distribution heading in the hypothesis-testing post, and added an update note.
  - Renamed the to-do list to "Blog writing and completion plan" and pinned it; completed the index links, the AIVC group and the "others → archives" entry; added a weekly Saturday 20:00 writing reminder.
- **2026-04-26**: removed the redundant `mermaid` dependency and fixed security issues reported by `npm audit` (including `dompurify`).
- **2026-04-01**: pinned `@xmldom/xmldom` to `0.9.9` to avoid a version conflict and fix vulnerabilities.
- **2026-03-18**: removed the redundant dev dependency `grunt`; published the post "多智能体对话" (multi-agent dialogue).
- **2026-02-25**: upgraded dependencies and fixed `minimatch`; introduced `npm-upgrade`; fixed the `spawnSync pandoc ETIMEDOUT` build issue in `hexo-renderer-pandoc`; integrated `busuanzi.simple.js` for local-storage-based PV/UV stats; published the 2026 series (AlphaGenome, LUMI-lab, Bioinformatics Resources 2026).
- **2025-01-12**: documented how to invoke a locally installed Hexo.
- **2022-06-21**: manually resolved a version conflict between `package.json` and `package-lock.json`.
