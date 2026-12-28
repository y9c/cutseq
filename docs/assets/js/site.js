/* cutseq static docs — interactive shell:
   search, theme toggle, reading progress, scroll reveal, code copy buttons,
   mobile nav drawer, animated diagram controls, and stat counters.
   Zero external dependencies. */
(function () {
  'use strict';

  /* ---- 1. Theme toggle (persisted, respects system default) ------------- */
  var root = document.documentElement;
  var savedTheme = null;
  try { savedTheme = localStorage.getItem('cs-theme'); } catch (e) {}
  if (savedTheme === 'light' || savedTheme === 'dark') {
    root.setAttribute('data-theme', savedTheme);
  }

  function currentTheme() {
    var attr = root.getAttribute('data-theme');
    if (attr === 'light' || attr === 'dark') return attr;
    return window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches
      ? 'dark' : 'light';
  }

  function updateThemeBtn(btn) {
    if (!btn) return;
    var isDark = currentTheme() === 'dark';
    btn.setAttribute('aria-label', isDark ? 'Switch to light theme' : 'Switch to dark theme');
    btn.setAttribute('title', isDark ? 'Light mode' : 'Dark mode');
    btn.innerHTML = isDark
      ? '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="4"/><path d="M12 2v2m0 16v2M4.93 4.93l1.41 1.41m11.32 11.32 1.41 1.41M2 12h2m16 0h2M4.93 19.07l1.41-1.41m11.32-11.32 1.41-1.41"/></svg>'
      : '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"/></svg>';
  }

  var themeBtn = document.getElementById('theme-toggle');
  if (themeBtn) {
    updateThemeBtn(themeBtn);
    themeBtn.addEventListener('click', function () {
      var next = currentTheme() === 'dark' ? 'light' : 'dark';
      root.setAttribute('data-theme', next);
      try { localStorage.setItem('cs-theme', next); } catch (e) {}
      updateThemeBtn(themeBtn);
    });
  }

  /* ---- 2. Mobile navigation drawer -------------------------------------- */
  var navToggle = document.getElementById('nav-toggle');
  var siteNav = document.querySelector('.site-nav');
  if (navToggle && siteNav) {
    navToggle.addEventListener('click', function () {
      var open = siteNav.classList.toggle('is-open');
      navToggle.setAttribute('aria-expanded', open ? 'true' : 'false');
    });
  }

  /* ---- 3. Reading progress bar ------------------------------------------ */
  var progressBar = document.getElementById('read-progress');
  function updateProgress() {
    if (!progressBar) return;
    var doc = document.documentElement;
    var max = doc.scrollHeight - window.innerHeight;
    var pct = max > 0 ? Math.min(100, Math.max(0, (window.scrollY / max) * 100)) : 0;
    progressBar.style.width = pct.toFixed(1) + '%';
  }
  if (progressBar) {
    window.addEventListener('scroll', updateProgress, { passive: true });
    updateProgress();
  }

  /* ---- 4. Client search (with keyboard nav & '/' shortcut) -------------- */
  var input = document.getElementById('site-search');
  var results = document.getElementById('site-search-results');
  var index = null;
  var activeIdx = -1;
  var INDEX_PATH = 'assets/js/search.json';

  function esc(s) {
    return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  }

  function loadIndex() {
    fetch(INDEX_PATH)
      .then(function (r) { return r.ok ? r.json() : Promise.reject(new Error('bad status')); })
      .then(function (data) {
        index = Array.isArray(data) ? data : (data.entries || []);
      })
      .catch(function () { index = []; });
  }

  function showMessage(msg) {
    if (!results) return;
    results.hidden = false;
    results.innerHTML = '<span class="search-results-empty">' + esc(msg) + '</span>';
    activeIdx = -1;
  }

  function highlightActive() {
    if (!results) return;
    var items = results.querySelectorAll('.search-result-item');
    items.forEach(function (el, i) {
      el.classList.toggle('is-active', i === activeIdx);
    });
  }

  function runSearch(query) {
    if (!results) return;
    query = (query || '').trim().toLowerCase();
    if (!query) {
      results.hidden = true;
      results.innerHTML = '';
      activeIdx = -1;
      return;
    }
    if (!index) {
      showMessage('Search index still loading…');
      return;
    }
    var terms = query.split(/\s+/).filter(Boolean);
    var found = index.filter(function (entry) {
      var hay = (entry.title + ' ' + (entry.text || '')).toLowerCase();
      return terms.every(function (t) { return hay.indexOf(t) !== -1; });
    }).slice(0, 12);

    if (!found.length) {
      showMessage('No matches.');
      return;
    }
    results.hidden = false;
    activeIdx = 0;
    results.innerHTML = found.map(function (entry, i) {
      var title = esc(entry.title || 'Untitled');
      var snippet = esc((entry.text || '').slice(0, 110));
      return '<a class="search-result-item' + (i === 0 ? ' is-active' : '') + '" href="' + esc(entry.url) + '">' +
        '<strong>' + title + '</strong>' +
        (snippet ? '<span class="sr-snippet">' + snippet + '</span>' : '') +
        '</a>';
    }).join('');
  }

  if (input) {
    input.addEventListener('input', function () { runSearch(input.value); });
    input.addEventListener('keydown', function (e) {
      if (e.key === 'Escape') {
        input.value = '';
        runSearch('');
        input.blur();
        return;
      }
      if (!results || results.hidden) return;
      var items = results.querySelectorAll('.search-result-item');
      if (!items.length) return;
      if (e.key === 'ArrowDown') {
        e.preventDefault();
        activeIdx = (activeIdx + 1) % items.length;
        highlightActive();
      } else if (e.key === 'ArrowUp') {
        e.preventDefault();
        activeIdx = (activeIdx - 1 + items.length) % items.length;
        highlightActive();
      } else if (e.key === 'Enter' && activeIdx >= 0 && items[activeIdx]) {
        e.preventDefault();
        window.location.href = items[activeIdx].getAttribute('href');
      }
    });
    document.addEventListener('click', function (e) {
      if (results && !results.contains(e.target) && e.target !== input) {
        results.hidden = true;
      }
    });
    document.addEventListener('keydown', function (e) {
      if ((e.key === '/' && document.activeElement.tagName !== 'INPUT' && document.activeElement.tagName !== 'TEXTAREA') ||
          ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'k')) {
        e.preventDefault();
        if (siteNav && !siteNav.classList.contains('is-open') && window.innerWidth <= 860) {
          siteNav.classList.add('is-open');
        }
        input.focus();
        input.select();
      }
    });
    loadIndex();
  }

  /* ---- 5. Copy helper --------------------------------------------------- */
  function copyText(text, onDone) {
    function fallback() {
      var ta = document.createElement('textarea');
      ta.value = text;
      ta.setAttribute('readonly', '');
      ta.style.position = 'fixed';
      ta.style.left = '-9999px';
      document.body.appendChild(ta);
      ta.select();
      try { document.execCommand('copy'); } catch (err) {}
      document.body.removeChild(ta);
      if (onDone) onDone();
    }
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(function () { if (onDone) onDone(); }, fallback);
    } else {
      fallback();
    }
  }

  /* Enhance all <pre><code> blocks with header bar + copy button */
  var pres = document.querySelectorAll('.site-content pre');
  pres.forEach(function (pre) {
    if (pre.closest('.code-wrap')) return;
    var code = pre.querySelector('code');
    if (!code) return;
    var lang = 'text';
    var m = (code.className || '').match(/language-([a-z0-9_+-]+)/i);
    if (m) lang = m[1];
    if (lang === 'plaintext') lang = 'scheme';

    var wrap = document.createElement('div');
    wrap.className = 'code-wrap';
    var bar = document.createElement('div');
    bar.className = 'code-wrap-bar';
    bar.innerHTML = '<span>' + esc(lang) + '</span>';
    var btn = document.createElement('button');
    btn.type = 'button';
    btn.className = 'code-copy-btn';
    btn.textContent = 'Copy';
    btn.addEventListener('click', function () {
      copyText(code.textContent, function () {
        btn.textContent = 'Copied!';
        btn.classList.add('is-copied');
        setTimeout(function () {
          btn.textContent = 'Copy';
          btn.classList.remove('is-copied');
        }, 1200);
      });
    });
    bar.appendChild(btn);
    pre.parentNode.insertBefore(wrap, pre);
    wrap.appendChild(bar);
    wrap.appendChild(pre);
  });

  /* Inline copy buttons (e.g., pip install cutseq in hero) */
  document.querySelectorAll('[data-quick-copy]').forEach(function (btn) {
    btn.addEventListener('click', function () {
      var val = btn.getAttribute('data-quick-copy');
      var old = btn.textContent;
      copyText(val, function () {
        btn.textContent = 'Copied!';
        setTimeout(function () { btn.textContent = old; }, 1100);
      });
    });
  });

  /* ---- 6. SVG Animation Play/Pause controls ----------------------------- */
  document.querySelectorAll('[data-toggle-anim]').forEach(function (btn) {
    btn.addEventListener('click', function () {
      var targetId = btn.getAttribute('data-toggle-anim');
      var target = document.getElementById(targetId);
      if (!target) return;
      var paused = target.classList.toggle('svg-paused');
      btn.textContent = paused ? 'Play' : 'Pause';
    });
  });

  /* ---- 7. Scroll-reveal animations -------------------------------------- */
  var reveals = document.querySelectorAll('.reveal');
  if (reveals.length && 'IntersectionObserver' in window) {
    var io = new IntersectionObserver(function (entries) {
      entries.forEach(function (entry) {
        if (entry.isIntersecting) {
          entry.target.classList.add('is-visible');
          io.unobserve(entry.target);
        }
      });
    }, { threshold: 0.08, rootMargin: '0px 0px -24px 0px' });
    reveals.forEach(function (el) { io.observe(el); });
  } else {
    reveals.forEach(function (el) { el.classList.add('is-visible'); });
  }

  /* ---- 8. Animated stat counters ---------------------------------------- */
  var counters = document.querySelectorAll('[data-count-to]');
  if (counters.length && 'IntersectionObserver' in window) {
    var reduced = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    var cio = new IntersectionObserver(function (entries) {
      entries.forEach(function (entry) {
        if (!entry.isIntersecting) return;
        var el = entry.target;
        cio.unobserve(el);
        var target = parseInt(el.getAttribute('data-count-to'), 10);
        var suffix = el.getAttribute('data-count-suffix') || '';
        if (reduced || isNaN(target)) {
          el.textContent = target + suffix;
          return;
        }
        var start = 0;
        var dur = 680;
        var t0 = performance.now();
        function tick(now) {
          var p = Math.min(1, (now - t0) / dur);
          var eased = 1 - Math.pow(1 - p, 3);
          el.textContent = Math.round(start + (target - start) * eased) + suffix;
          if (p < 1) requestAnimationFrame(tick);
        }
        requestAnimationFrame(tick);
      });
    }, { threshold: 0.3 });
    counters.forEach(function (el) { cio.observe(el); });
  }

  /* ---- 9. Back-to-top button -------------------------------------------- */
  var btt = document.getElementById('back-to-top');
  if (btt) {
    btt.addEventListener('click', function (e) {
      e.preventDefault();
      window.scrollTo({ top: 0, behavior: 'smooth' });
    });
  }
})();
