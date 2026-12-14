/* eslint-disable */
/**
 * 把文章正文的行尾统一成 LF。
 *
 * 背景：hexo-filter-mathjax 0.11（MathJax 4）在解析 HTML 时，标签内部的空白
 * 只认 `[ \n]+`，遇到 CRLF 会把 `<a\r\nhref="...">` 这类跨行标签切错，
 * 随后抛 `Cannot read properties of undefined`，表现为
 * `Error: Can't find handler for document`，整个构建中断。
 *
 * Pandoc（hexo-renderer-pandoc）输出的正文带 CRLF，所以这里在 mathjax 过滤器
 * （after_post_render，优先级 5）之前先做一次行尾归一。
 */
hexo.extend.filter.register('after_post_render', function (data) {
  if (typeof data.content === 'string') {
    data.content = data.content.replace(/\r\n?/g, '\n');
  }
  return data;
}, 4);
