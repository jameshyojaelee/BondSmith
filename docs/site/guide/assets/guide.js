/* ============================================================================
   BondSmith Guide Book - Offline Interactive Client Script
   Zero external dependencies · works over https://, http://, file://, & Tauri.
   Features: Theme toggle, instant live search + <mark> highlighting, sticky
   scroll-spy + right outline, mobile drawer, 1-click copy, and Full PDF /
   1-Page Lab Cheat Sheet print modes.
   ============================================================================ */
(function () {
  'use strict';

  var THEME_KEY = 'bondsmith:theme';
  var LEGACY_THEME_KEY = 'bondsmith:guide-theme';
  var root = document.documentElement;
  var body = document.body;

  /* ------------------------------------------------------------------------
     1. Theme Persistence & Toggle
     ------------------------------------------------------------------------ */
  function getEffectiveTheme() {
    var attr = root.getAttribute('data-theme');
    if (attr === 'dark' || attr === 'light') return attr;
    return window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches
      ? 'dark'
      : 'light';
  }

  function applyTheme(theme, persist) {
    root.setAttribute('data-theme', theme);
    var btn = document.getElementById('theme-toggle');
    if (btn) {
      btn.textContent = theme === 'dark' ? 'Light Paper' : 'Obsidian Dark';
      btn.setAttribute('aria-pressed', theme === 'dark' ? 'true' : 'false');
    }
    if (persist) {
      try {
        localStorage.setItem(THEME_KEY, theme);
      } catch (_) {
        /* ignore storage restrictions */
      }
    }
  }

  var savedTheme = null;
  try {
    savedTheme = localStorage.getItem(THEME_KEY) || localStorage.getItem(LEGACY_THEME_KEY);
  } catch (_) {
    savedTheme = null;
  }
  applyTheme(savedTheme === 'dark' || savedTheme === 'light' ? savedTheme : getEffectiveTheme(), false);

  var themeToggleBtn = document.getElementById('theme-toggle');
  if (themeToggleBtn) {
    themeToggleBtn.addEventListener('click', function () {
      var next = getEffectiveTheme() === 'dark' ? 'light' : 'dark';
      applyTheme(next, true);
    });
  }

  /* ------------------------------------------------------------------------
     2. Mobile Sidebar Drawer (< 900px)
     ------------------------------------------------------------------------ */
  var sidebar = document.getElementById('guide-sidebar');
  var backdrop = document.getElementById('guide-backdrop');
  var mobileNavBtn = document.getElementById('mobile-nav-btn');

  function setDrawerOpen(open) {
    if (!sidebar || !backdrop || !mobileNavBtn) return;
    sidebar.classList.toggle('open', open);
    backdrop.classList.toggle('open', open);
    mobileNavBtn.setAttribute('aria-expanded', open ? 'true' : 'false');
  }

  if (mobileNavBtn) {
    mobileNavBtn.addEventListener('click', function () {
      setDrawerOpen(!sidebar.classList.contains('open'));
    });
  }
  if (backdrop) {
    backdrop.addEventListener('click', function () {
      setDrawerOpen(false);
    });
  }
  if (sidebar) {
    sidebar.addEventListener('click', function (e) {
      if (e.target && e.target.closest('a')) {
        setDrawerOpen(false);
      }
    });
  }

  /* ------------------------------------------------------------------------
     3. 1-Click Copy Buttons (Code Blocks + Inline Snippets)
     ------------------------------------------------------------------------ */
  function fallbackCopy(text) {
    var ta = document.createElement('textarea');
    ta.value = text;
    ta.setAttribute('readonly', '');
    ta.style.position = 'fixed';
    ta.style.opacity = '0';
    document.body.appendChild(ta);
    ta.select();
    try {
      document.execCommand('copy');
    } catch (_) {
      /* ignore */
    }
    document.body.removeChild(ta);
  }

  function copyText(text, btn) {
    var done = function () {
      var orig = btn.getAttribute('data-orig-label') || btn.textContent;
      if (!btn.getAttribute('data-orig-label')) {
        btn.setAttribute('data-orig-label', orig);
      }
      btn.textContent = 'Copied!';
      btn.classList.add('copied');
      window.clearTimeout(btn._copyTimer);
      btn._copyTimer = window.setTimeout(function () {
        btn.textContent = btn.getAttribute('data-orig-label') || 'Copy';
        btn.classList.remove('copied');
      }, 1700);
    };

    if (navigator.clipboard && typeof navigator.clipboard.writeText === 'function') {
      navigator.clipboard.writeText(text).then(done, function () {
        fallbackCopy(text);
        done();
      });
    } else {
      fallbackCopy(text);
      done();
    }
  }

  document.addEventListener('click', function (e) {
    var btn = e.target && e.target.closest('[data-copy-text], .bs-copy-btn');
    if (!btn) return;
    var text = btn.getAttribute('data-copy-text');
    if (!text) {
      var box = btn.closest('.bs-code-box');
      var pre = box ? box.querySelector('.bs-code-pre') : null;
      text = pre ? pre.textContent : '';
    }
    if (text) {
      copyText(text.trim(), btn);
    }
  });

  /* ------------------------------------------------------------------------
     4. Print Full Guide PDF & Print 1-Page Lab Cheat Sheet
     ------------------------------------------------------------------------ */
  function bindPrintButtons() {
    var printFullBtns = document.querySelectorAll('[data-action="print-full"]');
    var printCheatBtns = document.querySelectorAll('[data-action="print-cheatsheet"]');

    printFullBtns.forEach(function (btn) {
      btn.addEventListener('click', function () {
        body.classList.remove('print-cheatsheet');
        window.print();
      });
    });

    printCheatBtns.forEach(function (btn) {
      btn.addEventListener('click', function () {
        body.classList.add('print-cheatsheet');
        var cleanup = function () {
          body.classList.remove('print-cheatsheet');
          window.removeEventListener('afterprint', cleanup);
        };
        window.addEventListener('afterprint', cleanup);
        window.print();
        window.setTimeout(cleanup, 1200);
      });
    });
  }
  bindPrintButtons();

  /* ------------------------------------------------------------------------
     5. Scroll-Spy & Dynamic Right "On This Page" Outline
     ------------------------------------------------------------------------ */
  var chapters = Array.prototype.slice.call(document.querySelectorAll('.bs-chapter'));
  var tocLinks = Array.prototype.slice.call(document.querySelectorAll('.bs-toc-link'));
  var outlineContainer = document.getElementById('guide-outline-links');
  var currentActiveChapterId = chapters.length ? chapters[0].id : '';

  function rebuildOutline(chapterEl) {
    if (!outlineContainer || !chapterEl) return;
    var secs = Array.prototype.slice.call(chapterEl.querySelectorAll('.bs-section[id]'));
    outlineContainer.innerHTML = '';
    secs.forEach(function (sec, idx) {
      var heading = sec.querySelector('h3');
      if (!heading) return;
      var a = document.createElement('a');
      a.className = 'bs-outline-link' + (idx === 0 ? ' active' : '');
      a.href = '#' + sec.id;
      a.textContent = heading.textContent;
      a.setAttribute('data-sec-id', sec.id);
      outlineContainer.appendChild(a);
    });
  }

  function setActiveChapter(id) {
    if (!id || id === currentActiveChapterId && outlineContainer && outlineContainer.children.length) {
      return;
    }
    currentActiveChapterId = id;
    tocLinks.forEach(function (link) {
      var match = link.getAttribute('href') === '#' + id;
      link.classList.toggle('active', match);
      if (match) {
        link.setAttribute('aria-current', 'location');
      } else {
        link.removeAttribute('aria-current');
      }
    });
    var chEl = document.getElementById(id);
    if (chEl) rebuildOutline(chEl);
  }

  function updateScrollSpy() {
    var scrollY = window.scrollY || window.pageYOffset || 0;
    var threshold = scrollY + 120;
    var visibleChapters = chapters.filter(function (c) {
      return !c.classList.contains('search-hidden');
    });
    if (!visibleChapters.length) return;

    var chosen = visibleChapters[0];
    for (var i = 0; i < visibleChapters.length; i++) {
      if (visibleChapters[i].offsetTop <= threshold) {
        chosen = visibleChapters[i];
      }
    }
    setActiveChapter(chosen.id);

    if (outlineContainer) {
      var secs = Array.prototype.slice.call(chosen.querySelectorAll('.bs-section[id]'));
      var activeSecId = secs.length ? secs[0].id : '';
      for (var j = 0; j < secs.length; j++) {
        if (secs[j].offsetTop <= threshold + 20) {
          activeSecId = secs[j].id;
        }
      }
      var links = outlineContainer.querySelectorAll('.bs-outline-link');
      links.forEach(function (l) {
        l.classList.toggle('active', l.getAttribute('data-sec-id') === activeSecId);
      });
    }
  }

  var scrollTick = false;
  window.addEventListener(
    'scroll',
    function () {
      if (!scrollTick) {
        scrollTick = true;
        window.requestAnimationFrame(function () {
          scrollTick = false;
          updateScrollSpy();
        });
      }
    },
    { passive: true },
  );

  if (chapters.length) {
    setActiveChapter(chapters[0].id);
    updateScrollSpy();
  }

  /* ------------------------------------------------------------------------
     6. Instant Client-Side Search + Live Highlighting (<mark class="bs-mark">)
     ------------------------------------------------------------------------ */
  var searchInput = document.getElementById('guide-search');
  var searchWrap = document.getElementById('guide-search-wrap');
  var searchClear = document.getElementById('guide-search-clear');
  var searchBar = document.getElementById('guide-search-bar');
  var searchSummary = document.getElementById('guide-search-summary');
  var searchChips = document.getElementById('guide-search-chips');
  var searchResetBtn = document.getElementById('guide-search-reset');

  function clearMarks() {
    var marks = document.querySelectorAll('mark.bs-mark');
    marks.forEach(function (mark) {
      var parent = mark.parentNode;
      if (!parent) return;
      parent.replaceChild(document.createTextNode(mark.textContent || ''), mark);
      parent.normalize();
    });
  }

  function highlightElement(el, terms) {
    if (!terms.length) return 0;
    var count = 0;
    var escaped = terms.map(function (t) {
      return t.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
    });
    var regex = new RegExp('(' + escaped.join('|') + ')', 'gi');
    var walker = document.createTreeWalker(el, NodeFilter.SHOW_TEXT, {
      acceptNode: function (node) {
        if (!node.nodeValue || !node.nodeValue.trim()) return NodeFilter.FILTER_REJECT;
        var parentTag = node.parentNode && node.parentNode.nodeName;
        if (
          parentTag === 'SCRIPT' ||
          parentTag === 'STYLE' ||
          parentTag === 'BUTTON' ||
          parentTag === 'MARK'
        ) {
          return NodeFilter.FILTER_REJECT;
        }
        return regex.test(node.nodeValue) ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_REJECT;
      },
    });

    var nodes = [];
    var n;
    while ((n = walker.nextNode())) {
      nodes.push(n);
    }

    nodes.forEach(function (textNode) {
      var val = textNode.nodeValue;
      regex.lastIndex = 0;
      var frag = document.createDocumentFragment();
      var lastIdx = 0;
      var m;
      while ((m = regex.exec(val)) !== null) {
        if (m.index > lastIdx) {
          frag.appendChild(document.createTextNode(val.slice(lastIdx, m.index)));
        }
        var mark = document.createElement('mark');
        mark.className = 'bs-mark';
        mark.textContent = m[0];
        frag.appendChild(mark);
        count++;
        lastIdx = m.index + m[0].length;
        if (m.index === regex.lastIndex) regex.lastIndex++;
      }
      if (lastIdx < val.length) {
        frag.appendChild(document.createTextNode(val.slice(lastIdx)));
      }
      if (textNode.parentNode) {
        textNode.parentNode.replaceChild(frag, textNode);
      }
    });

    return count;
  }

  function runSearch(rawQuery) {
    clearMarks();
    var q = (rawQuery || '').trim();
    if (searchWrap) searchWrap.classList.toggle('has-query', q.length > 0);

    if (!q) {
      chapters.forEach(function (ch) {
        ch.classList.remove('search-hidden');
        ch.querySelectorAll('.bs-section').forEach(function (sec) {
          sec.classList.remove('search-dimmed');
        });
      });
      if (searchBar) searchBar.classList.remove('visible');
      updateScrollSpy();
      return;
    }

    var terms = q
      .toLowerCase()
      .split(/\s+/)
      .filter(function (t) {
        return t.length > 0;
      });

    var matchedChapters = [];
    var totalHighlights = 0;

    chapters.forEach(function (ch) {
      var chText = (ch.textContent || '').toLowerCase();
      var chMatch = terms.every(function (t) {
        return chText.indexOf(t) !== -1;
      });
      ch.classList.toggle('search-hidden', !chMatch);

      if (chMatch) {
        var matchedSections = [];
        var secs = Array.prototype.slice.call(ch.querySelectorAll('.bs-section'));
        secs.forEach(function (sec) {
          var secText = (sec.textContent || '').toLowerCase();
          var secMatch = terms.every(function (t) {
            return secText.indexOf(t) !== -1;
          });
          sec.classList.toggle('search-dimmed', !secMatch);
          if (secMatch) {
            var h3 = sec.querySelector('h3');
            matchedSections.push({
              id: sec.id,
              title: h3 ? h3.textContent : '',
            });
          }
        });
        totalHighlights += highlightElement(ch, terms);
        var h2 = ch.querySelector('h2');
        var num = ch.getAttribute('data-chapter-num') || '';
        matchedChapters.push({
          id: ch.id,
          num: num,
          title: h2 ? h2.textContent : ch.id,
          firstSection: matchedSections[0] || null,
        });
      }
    });

    if (searchBar && searchSummary && searchChips) {
      searchBar.classList.add('visible');
      if (matchedChapters.length === 0) {
        searchSummary.textContent = 'No chapters or shortcuts match “' + q + '”.';
        searchChips.innerHTML = '';
      } else {
        searchSummary.textContent =
          'Found ' +
          totalHighlights +
          ' match' +
          (totalHighlights === 1 ? '' : 'es') +
          ' across ' +
          matchedChapters.length +
          ' chapter' +
          (matchedChapters.length === 1 ? '' : 's') +
          ' for “' +
          q +
          '”:';
        searchChips.innerHTML = '';
        matchedChapters.forEach(function (hit) {
          var a = document.createElement('a');
          a.className = 'bs-search-chip';
          a.href = '#' + (hit.firstSection && hit.firstSection.id ? hit.firstSection.id : hit.id);
          a.textContent =
            hit.num +
            '. ' +
            hit.title +
            (hit.firstSection && hit.firstSection.title ? ' → ' + hit.firstSection.title : '');
          searchChips.appendChild(a);
        });
      }
    }

    updateScrollSpy();
  }

  if (searchInput) {
    searchInput.addEventListener('input', function () {
      runSearch(searchInput.value);
    });
  }

  function resetSearch() {
    if (searchInput) {
      searchInput.value = '';
      searchInput.focus();
    }
    runSearch('');
  }

  if (searchClear) searchClear.addEventListener('click', resetSearch);
  if (searchResetBtn) searchResetBtn.addEventListener('click', resetSearch);

  document.addEventListener('keydown', function (e) {
    var target = e.target;
    var inEditable =
      target &&
      (target.tagName === 'INPUT' || target.tagName === 'TEXTAREA' || target.isContentEditable);

    if (e.key === 'Escape') {
      if (sidebar && sidebar.classList.contains('open')) {
        setDrawerOpen(false);
        return;
      }
      if (searchInput && searchInput.value) {
        resetSearch();
        searchInput.blur();
        return;
      }
      if (window.parent && window.parent !== window) {
        try {
          window.parent.postMessage({ type: 'bondsmith:guide-escape' }, '*');
        } catch (_) {}
      }
      return;
    }

    if ((!inEditable && e.key === '/') || ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'k')) {
      if (searchInput) {
        e.preventDefault();
        searchInput.focus();
        searchInput.select();
      }
    }
  });
})();
