/* eslint-disable */
/**
 * 时间线页自动更新标签。
 *
 * 用法（Markdown 页面内）：
 *   {% timeline_since 2026 %}
 *
 * 会按年份、月份倒序列出 site.posts 中不早于给定年份的全部文章，
 * 新文章发布后无需再手工编辑 timeline 页面。
 *
 * 注意：Hexo 会在 Markdown 渲染之后才展开标签，因此这里直接输出 HTML。
 */
hexo.extend.tag.register('timeline_since', function (args) {
  const since = parseInt(args[0], 10) || new Date().getFullYear();
  const posts = hexo.locals.get('posts') || [];
  const selected = posts
    .filter(function (post) {
      return post.date && post.date.year() >= since;
    })
    .sort('-date');

  if (!selected.length) {
    return '<p><em>暂无文章。</em></p>';
  }

  const esc = function (s) {
    return String(s)
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  };

  const byYear = new Map();
  selected.forEach(function (post) {
    const y = post.date.year();
    const m = post.date.month() + 1;
    if (!byYear.has(y)) byYear.set(y, new Map());
    const months = byYear.get(y);
    if (!months.has(m)) months.set(m, []);
    months.get(m).push(post);
  });

  const html = [];
  Array.from(byYear.keys()).sort(function (a, b) { return b - a; }).forEach(function (y) {
    const months = byYear.get(y);
    Array.from(months.keys()).sort(function (a, b) { return b - a; }).forEach(function (m) {
      html.push('<h3>' + y + ' 年 ' + m + ' 月</h3>');
      html.push('<ul>');
      months.get(m).forEach(function (post) {
        const path = post.path.charAt(0) === '/' ? post.path : '/' + post.path;
        const day = post.date.format('MM-DD');
        const cats = post.categories && post.categories.length
          ? ' · ' + post.categories.map(function (c) { return esc(c.name); }).join(' / ')
          : '';
        html.push('<li><a href="' + esc(path) + '">' + esc(post.title) + '</a>（' + day + cats + '）</li>');
      });
      html.push('</ul>');
    });
  });

  return html.join('\n');
});
