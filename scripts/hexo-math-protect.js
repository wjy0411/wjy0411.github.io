/* global hexo */
'use strict';

/**
 * Keep TeX math away from the Markdown renderer.
 *
 * hexo-renderer-kramed turns underscores inside $...$ into <em> and wraps
 * $$...$$ blocks in <script type="math/tex"> tags (a MathJax 2 convention
 * that hexo-filter-mathjax / MathJax 4 does not understand). Swap every math
 * span for a plain-text placeholder before Markdown runs, then restore the
 * original TeX with MathJax's \(...\) / \[...\] delimiters right before
 * hexo-filter-mathjax typesets the HTML.
 */

const store = new Map();
let nextId = 0;

function hide(tex, display) {
  nextId += 1;
  const key = 'HEXOMATHPLACEHOLDER' + nextId + 'END';
  store.set(key, { tex: tex, display: display });
  return key;
}

function hideInline(text) {
  let out = '';
  let i = 0;
  while (i < text.length) {
    const ch = text[i];
    if (ch === '`') {
      // leave inline code spans untouched
      let n = 1;
      while (text[i + n] === '`') n += 1;
      const run = '`'.repeat(n);
      const close = text.indexOf(run, i + n);
      if (close !== -1) {
        out += text.slice(i, close + n);
        i = close + n;
        continue;
      }
      out += ch;
      i += 1;
      continue;
    }
    if (ch === '$') {
      let escaped = false;
      let k = i - 1;
      while (k >= 0 && text[k] === '\\') { escaped = !escaped; k -= 1; }
      if (!escaped) {
        if (text[i + 1] === '$') {
          const close = text.indexOf('$$', i + 2);
          if (close !== -1) {
            out += hide(text.slice(i + 2, close), true);
            i = close + 2;
            continue;
          }
        } else {
          let j = i + 1;
          while (j < text.length) {
            if (text[j] === '$' && text[j - 1] !== '\\') break;
            j += 1;
          }
          if (j < text.length && j > i + 1) {
            out += hide(text.slice(i + 1, j), false);
            i = j + 1;
            continue;
          }
        }
      }
    }
    out += ch;
    i += 1;
  }
  return out;
}

function protect(content) {
  const lines = content.split('\n');
  const out = [];
  let inFence = false;
  let fenceChar = '';
  let i = 0;

  while (i < lines.length) {
    const line = lines[i];
    const fence = line.match(/^ {0,3}(`{3,}|~{3,})/);
    if (fence) {
      if (!inFence) {
        inFence = true;
        fenceChar = fence[1][0];
      } else if (fence[1][0] === fenceChar) {
        inFence = false;
      }
      out.push(line);
      i += 1;
      continue;
    }
    if (inFence) {
      out.push(line);
      i += 1;
      continue;
    }

    if (line.trim() === '$$') {
      let j = i + 1;
      while (j < lines.length && lines[j].trim() !== '$$') j += 1;
      if (j < lines.length) {
        out.push(hide(lines.slice(i + 1, j).join('\n'), true));
        i = j + 1;
        continue;
      }
    }

    out.push(hideInline(line));
    i += 1;
  }

  return out.join('\n');
}

function restore(html) {
  return html.replace(/HEXOMATHPLACEHOLDER(\d+)END/g, function (match) {
    const item = store.get(match);
    if (!item) return match;
    store.delete(match);
    return item.display ? '\\[\n' + item.tex + '\n\\]' : '\\(' + item.tex + '\\)';
  });
}

hexo.extend.filter.register('before_post_render', function (data) {
  if (typeof data.content === 'string') data.content = protect(data.content);
  return data;
}, 1);

// Priority 4: restore before hexo-filter-mathjax (priority 5) typesets the page.
hexo.extend.filter.register('after_post_render', function (data) {
  if (typeof data.content === 'string') data.content = restore(data.content);
  return data;
}, 4);
