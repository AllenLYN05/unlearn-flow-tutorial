(function(){
'use strict';
var G = window.UF_G || {}, ORDER = window.UF_ORDER || [];
var NS = 'http://www.w3.org/2000/svg';
function $(s, r){ return (r || document).querySelector(s); }
function $$(s, r){ return Array.prototype.slice.call((r || document).querySelectorAll(s)); }
function S(tag, attrs, parent, text){
  var e = document.createElementNS(NS, tag), k;
  if (attrs) for (k in attrs) e.setAttribute(k, attrs[k]);
  if (text != null) e.textContent = text;
  if (parent) parent.appendChild(e);
  return e;
}
function H(tag, attrs, parent, html){
  var e = document.createElement(tag), k;
  if (attrs) for (k in attrs) e.setAttribute(k, attrs[k]);
  if (html != null) e.innerHTML = html;
  if (parent) parent.appendChild(e);
  return e;
}
function tex(node){
  if (!window.renderMathInElement) return;
  try {
    window.renderMathInElement(node, {
      delimiters: [{left:'$$', right:'$$', display:true}, {left:'$', right:'$', display:false}],
      throwOnError: false, strict: false, trust: true,
      macros: {'\\cF':'\\htmlClass{cF}{#1}', '\\cR':'\\htmlClass{cR}{#1}', '\\cN':'\\htmlClass{cN}{#1}'}
    });
  } catch (e) { if (window.console) console.warn(e); }
}
function fail(name, e){
  if (window.console) console.error('[' + name + ']', e);
  var box = document.getElementById('uf-errors');
  if (box) box.textContent += name + ': ' + (e && e.stack || e) + '\n';
}

/* ---------- hover / focus / tap explanations ---------- */
var tip = $('#tip'), tipT = $('.th b', tip), tipE = $('.th span', tip), tipH = $('.th', tip), tipB = $('.tb', tip);
var cur = null, pinned = false, timer = 0, cache = {};
function fill(k){
  var g = G[k];
  if (!g) return false;
  tip.classList.remove('chart');
  tipH.hidden = false;
  tipT.textContent = g.t; tipE.textContent = g.en || '';
  if (!cache[k]) { var d = document.createElement('div'); d.innerHTML = '<p>' + g.d + '</p>'; tex(d); cache[k] = d.innerHTML; }
  tipB.innerHTML = cache[k];
  return true;
}
function place(r){
  tip.hidden = false; tip.style.left = '0px'; tip.style.top = '0px';
  var b = tip.getBoundingClientRect(), vw = document.documentElement.clientWidth, vh = window.innerHeight;
  var x = r.left + r.width / 2 - b.width / 2;
  x = Math.max(12, Math.min(x, vw - b.width - 12));
  var y = r.bottom + 9;
  if (y + b.height > vh - 8 && r.top - b.height - 9 > 8) y = r.top - b.height - 9;
  tip.style.left = Math.round(x) + 'px'; tip.style.top = Math.round(y) + 'px';
}
function show(el){
  clearTimeout(timer);
  if (cur && cur !== el) cur.setAttribute('aria-expanded', 'false');
  if (!fill(el.getAttribute('data-k'))) return;
  cur = el; el.setAttribute('aria-expanded', 'true');
  place(el.getBoundingClientRect());
}
function hide(force){
  if (pinned && !force) return;
  clearTimeout(timer);
  tip.hidden = true;
  if (cur) { cur.setAttribute('aria-expanded', 'false'); cur = null; }
  pinned = false;
}
function later(){ clearTimeout(timer); timer = setTimeout(function(){ hide(false); }, 170); }
function wire(el){
  el.tabIndex = 0;
  el.setAttribute('role', 'button');
  el.setAttribute('aria-expanded', 'false');
  if (el.classList.contains('q')) el.setAttribute('aria-label', '補充說明');
  el.addEventListener('mouseenter', function(){ if (!pinned) show(el); });
  el.addEventListener('mouseleave', function(){ if (!pinned) later(); });
  el.addEventListener('focus', function(){ if (!pinned) show(el); });
  el.addEventListener('blur', function(){ if (!pinned) hide(false); });
  el.addEventListener('click', function(e){
    e.stopPropagation();
    if (pinned && cur === el) { hide(true); }
    else { pinned = false; show(el); pinned = true; }
  });
  el.addEventListener('keydown', function(e){
    if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); el.click(); }
  });
}
tip.addEventListener('mouseenter', function(){ clearTimeout(timer); });
tip.addEventListener('mouseleave', function(){ if (!pinned) later(); });
tip.addEventListener('click', function(e){ e.stopPropagation(); });
document.addEventListener('click', function(){ if (pinned) hide(true); });
document.addEventListener('keydown', function(e){ if (e.key === 'Escape') hide(true); });
window.addEventListener('scroll', function(){
  if (cur && !tip.hidden) place(cur.getBoundingClientRect());
}, {passive: true});
window.addEventListener('resize', function(){ if (!window.UF_KEEP_TIP) hide(true); });

/* small value tooltip for charts */
function ctip(html, cx, cy){
  if (pinned) hide(true);
  if (cur) { cur.setAttribute('aria-expanded', 'false'); cur = null; }
  tip.classList.add('chart');
  tipH.hidden = true;
  tipB.innerHTML = html;
  tip.hidden = false; tip.style.left = '0px'; tip.style.top = '0px';
  var b = tip.getBoundingClientRect(), vw = document.documentElement.clientWidth;
  var x = Math.max(8, Math.min(cx + 14, vw - b.width - 8));
  var y = cy - b.height - 12; if (y < 8) y = cy + 18;
  tip.style.left = Math.round(x) + 'px'; tip.style.top = Math.round(y) + 'px';
}
function ctipHide(){ if (tip.classList.contains('chart')) { tip.hidden = true; tip.classList.remove('chart'); } }

/* ---------- stat tiles ---------- */
function stat(host, label){
  var d = H('div', {class: 'stat'}, host);
  var k = H('div', {class: 'k'}, d, label);
  var v = H('div', {class: 'v'}, d, '—');
  var s = H('div', {class: 's'}, d, '');
  tex(k);
  return { set: function(val, sub){ v.textContent = val; s.textContent = sub || ''; } };
}
function sci(x){
  if (!isFinite(x)) return '∞';
  if (x === 0) return '0';
  var ax = Math.abs(x);
  if (ax >= 0.001 && ax < 10000) return String(parseFloat(x.toPrecision(3)));
  var e = Math.floor(Math.log10(ax)), m = x / Math.pow(10, e);
  var sup = String(e).replace(/-/g, '⁻').replace(/[0-9]/g, function(c){ return '⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]; });
  return m.toFixed(1) + '×10' + sup;
}

window.UF = {G: G, $: $, $$: $$, S: S, H: H, tex: tex, fail: fail, stat: stat, sci: sci, ctip: ctip, ctipHide: ctipHide, inits: []};

/* ---------- theme toggle ---------- */
function themeInit(){
  var btn = $('#theme-btn'); if (!btn) return;
  var root = document.documentElement, mq = window.matchMedia('(prefers-color-scheme: dark)');
  function eff(){ return root.getAttribute('data-theme') || (mq.matches ? 'dark' : 'light'); }
  function sync(){
    var d = eff() === 'dark';
    root.setAttribute('data-theme', d ? 'dark' : 'light');
    $('span', btn).textContent = d ? '淺色' : '深色';
    btn.setAttribute('aria-pressed', d ? 'true' : 'false');
    btn.title = d ? '切換到淺色模式' : '切換到深色模式';
  }
  sync();
  btn.addEventListener('click', function(){
    root.setAttribute('data-theme', eff() === 'dark' ? 'light' : 'dark');
    try { localStorage.setItem('uf-theme', root.getAttribute('data-theme')); } catch (e) {}
    sync();
  });
}

/* ---------- boot ---------- */
function boot(){
  try { themeInit(); } catch (e) { fail('theme', e); }
  try {
    var gl = $('#gloss');
    if (gl) ORDER.forEach(function(k){
      var g = G[k]; if (!g) return;
      var dt = H('dt', {id: 'g-' + k}, gl); dt.textContent = g.t;
      if (g.en) { var sp = H('span', null, dt); sp.textContent = g.en; }
      H('dd', null, gl, g.d);
    });
  } catch (e) { fail('glossary', e); }
  try { tex(document.body); } catch (e) { fail('math', e); }
  try { $$('.t,.q').forEach(wire); } catch (e) { fail('tips', e); }
  try {
    var det = $('nav.toc details');
    var mq = window.matchMedia('(min-width:1140px)');
    var sync = function(){ if (det) det.open = mq.matches; };
    sync(); if (mq.addEventListener) mq.addEventListener('change', sync);
    var links = $$('nav.toc a'), map = {};
    links.forEach(function(a){ map[a.getAttribute('href').slice(1)] = a; });
    links.forEach(function(a){ a.addEventListener('click', function(){ if (det && !mq.matches) det.open = false; }); });
    if ('IntersectionObserver' in window) {
      var seen = {};
      var io = new IntersectionObserver(function(es){
        es.forEach(function(en){ seen[en.target.id] = en.isIntersecting; });
        var act = null;
        $$('main section').forEach(function(sec){ var h2 = $('h2', sec); if (h2 && seen[sec.getAttribute('data-sid')]) act = act || h2.id; });
        if (act) links.forEach(function(a){ a.classList.toggle('on', a === map[act]); });
      }, {rootMargin: '-15% 0px -70% 0px'});
      $$('main section').forEach(function(sec){
        var h2 = $('h2', sec); if (!h2) return;
        sec.setAttribute('data-sid', 'sec-' + h2.id); sec.id = sec.id || 'sec-' + h2.id;
        io.observe(sec);
      });
    }
  } catch (e) { fail('toc', e); }
  window.UF.inits.forEach(function(f){ try { f[1](); } catch (e) { fail(f[0], e); } });
  document.documentElement.setAttribute('data-ready', '1');
}
if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot); else boot();
})();
