// Adds R-specific highlighting on top of Rouge's output:
// pkg:: (namespace), name = (argument), name <- function (definition), fun( (call).
(function () {
  var IDENT = /^[A-Za-z.][A-Za-z0-9._]*$/;
  function run() {
    var blocks = document.querySelectorAll(
      '.language-r pre code, .language-R pre code, pre.language-r code, code.language-r');
    blocks.forEach(function (code) {
      // Split operator spans like "::" or "<-" kept together; collect non-blank tokens.
      var toks = [];
      code.childNodes.forEach(function (n) {
        var t = n.textContent;
        if (t.trim() !== '') toks.push(n);
      });
      var depth = 0;
      for (var i = 0; i < toks.length; i++) {
        var el = toks[i], txt = el.textContent.trim();
        // track parentheses depth (punctuation may hold several chars)
        if (el.nodeType === 1 && !/^(c|s)/.test(el.className)) {
          for (var k = 0; k < txt.length; k++) {
            if (txt[k] === '(') depth++;
            else if (txt[k] === ')') depth = Math.max(0, depth - 1);
          }
        }
        if (el.nodeType !== 1) continue;
        if (txt === '=' || txt === ',') { el.classList.add('r-plain-op'); }
        if (!IDENT.test(txt) || /^(k|c|s|m)/.test(el.className)) continue;
        var nxt = toks[i + 1] ? toks[i + 1].textContent.trim() : '';
        var nxt2 = toks[i + 2] ? toks[i + 2].textContent.trim() : '';
        if (nxt.indexOf('::') === 0) {
          el.classList.add('r-ns');
          if (toks[i + 1].nodeType === 1) toks[i + 1].classList.add('r-ns-op');
        } else if ((nxt === '<-' || nxt === '=') && nxt2.indexOf('function') === 0) {
          el.classList.add('r-def');
        } else if (nxt.charAt(0) === '(') {
          el.classList.add('r-call');
        } else if (nxt === '=' && depth > 0) {
          el.classList.add('r-arg');
        }
      }
    });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', run);
  else run();
})();
