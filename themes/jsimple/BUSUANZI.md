# 访问统计（PV / UV）说明

## 现状：Vercount 公共计数器

页脚（`layout/_partial/footer.ejs`）在 `window.load` 之后注入：

```html
<script>
window.addEventListener('load', function () {
    var s = document.createElement('script');
    s.src = 'https://events.vercount.one/js';
    document.body.appendChild(s);
});
</script>
```

这样第三方脚本的网络延迟不会拖住页面的 `load` 事件。Vercount 脚本会检查
`document.readyState`，此时已经不是 `loading`，所以会立即初始化并填充计数元素。

Vercount（<https://www.vercount.one>，GPL-3.0，Go + Redis 后端）兼容不蒜子的元素 id，
所以模板里不需要改 id，只保留：

| 元素 id | 含义 | 出现位置 |
| --- | --- | --- |
| `busuanzi_container_site_pv` / `busuanzi_value_site_pv` | 全站总浏览量 | 页脚 |
| `busuanzi_container_site_uv` / `busuanzi_value_site_uv` | 全站访客数 | 页脚 |
| `busuanzi_container_page_pv` / `busuanzi_value_page_pv` | 当前文章浏览量 | 文章页 `_widget/common-article.ejs` |

计数是**全站共享**的：数字存在服务端，所有访客看到同一个值。

## 为什么删掉了 `busuanzi.simple.js`

2026-02 集成过一版纯前端计数器：数据只写当前浏览器的 `localStorage`，没有任何跨访客共享。
后果是页脚的「本站总访问量 / 本站访客数」其实是「这个浏览器看过几次」：

- 每个新访客、每台设备都从 0 开始，首屏永远显示 `1 次 / 1 人`；
- 清缓存或换浏览器即归零；
- 文章页「您是第 N 位看到它们的小伙伴」永远是 1；
- UV 用 cookie 记身份、PV 用 localStorage 记数字，两边不同步，清其中一个就会错位。

所以 2026-12 移除该脚本，改用真正的共享计数。

## 失败时的行为

- 三个容器默认 `display: none`，脚本拿到数据后才显示；接口失败时保持隐藏，**不会用假数字兜底**。
- Vercount 脚本自己会把上次成功的数据缓存在 `localStorage.visitorCountData`，接口短暂失败时用它兜底。
- 首次访问会写第一方 cookie `vercount_uv_<host>=1`（1 年），只用于 UV 去重；不采集个人身份信息。
- 请求体只包含当前页 URL（`https://events.vercount.one/api/v2/log`，POST）。

## 排查

1. 浏览器控制台 Network 里看 `api/v2/log` 是否 200、返回是否 `{"status":"success",...}`。
2. 容器仍然隐藏 → 说明脚本没加载（被拦截）或接口报错，先确认网络可达。
3. 想临时屏蔽本地调试的计数，可在页脚注释掉注入 Vercount 的 `addEventListener` 代码块，或用一个本地代理。

## 备选方案

- 不蒜子官方：`//busuanzi.ibruce.info/busuanzi/2.3/busuanzi.pure.mini.js`，id 完全一致，直接替换 src 即可（历史上稳定性一般）。
- 自建：任意 serverless（Cloudflare Workers + KV）实现 `POST {url}` 返回 `{site_pv, page_pv, site_uv}`，前端换成自己的 script。
