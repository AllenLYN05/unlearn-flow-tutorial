(function(){
'use strict';
var UF = window.UF, $ = UF.$, $$ = UF.$$, S = UF.S, H = UF.H, tex = UF.tex, stat = UF.stat, sci = UF.sci;

/* ================= numerics ================= */
function erf(x){
  var s = x < 0 ? -1 : 1; x = Math.abs(x);
  var t = 1 / (1 + 0.3275911 * x);
  var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return s * y;
}
function Phi(z){ return 0.5 * (1 + erf(z / Math.SQRT2)); }
function PhiInv(p){
  var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
  var b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01];
  var c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
  var d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
  var pl = 0.02425, q, r;
  if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1); }
  if (p <= 1 - pl) { q = p - 0.5; r = q * q; return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5]) * q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1); }
  q = Math.sqrt(-2 * Math.log(1 - p)); return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
}
function hash01(i){ var x = Math.sin(i * 127.1 + 311.7) * 43758.5453123; return x - Math.floor(x); }
function f2(x){ return (Math.abs(x) < 0.005 ? 0 : x).toFixed(2); }
function sgn(x){ var s = f2(x); return (x > 0.004 ? '+' : '') + s; }

/* ================= 1-D toy model ================= */
var M = (function(){
  var comps = [[-2, 0.42, 0.30], [0, 0.42, 0.20], [2, 0.42, 0.50]];
  var A = -1, B = 1, Y0 = -4.6, Y1 = 4.6, N = 2301, dy = (Y1 - Y0) / (N - 1), i, y, p, k;
  var pdf = new Float64Array(N), cdf = new Float64Array(N), cdfR = new Float64Array(N), g = new Float64Array(N);
  function yAt(j){ return Y0 + j * dy; }
  for (i = 0; i < N; i++) {
    y = yAt(i); p = 0;
    for (k = 0; k < comps.length; k++) p += comps[k][2] / (comps[k][1] * Math.sqrt(2 * Math.PI)) * Math.exp(-0.5 * Math.pow((y - comps[k][0]) / comps[k][1], 2));
    pdf[i] = p;
  }
  for (i = 1; i < N; i++) cdf[i] = cdf[i-1] + 0.5 * (pdf[i] + pdf[i-1]) * dy;
  var tot = cdf[N-1];
  for (i = 0; i < N; i++) { cdf[i] /= tot; pdf[i] /= tot; }
  function lin(arr, yy){
    var u = (yy - Y0) / dy;
    if (u <= 0) return arr[0];
    if (u >= N - 1) return arr[N-1];
    var j = Math.floor(u);
    return arr[j] + (arr[j+1] - arr[j]) * (u - j);
  }
  function inv(arr, pp){
    if (pp <= arr[0]) return Y0;
    if (pp >= arr[N-1]) return Y1;
    var lo = 0, hi = N - 1, m;
    while (hi - lo > 1) { m = (lo + hi) >> 1; if (arr[m] < pp) lo = m; else hi = m; }
    var d = arr[hi] - arr[lo];
    return yAt(lo) + (d > 0 ? (pp - arr[lo]) / d : 0) * dy;
  }
  function cl(pp){ return Math.min(1 - 1e-7, Math.max(1e-7, pp)); }
  var FA = lin(cdf, A), FB = lin(cdf, B), PI = FB - FA, z1 = PhiInv(FA), z2 = PhiInv(FB);
  for (i = 0; i < N; i++) { y = yAt(i); cdfR[i] = (y <= A ? cdf[i] : (y >= B ? cdf[i] - PI : FA)) / (1 - PI); }
  function T(z){ return inv(cdf, cl(Phi(z))); }
  function TR(z){ return inv(cdfR, cl(Phi(z))); }
  function Tinv(yy){ return PhiInv(cl(lin(cdf, yy))); }
  var prev = yAt(0) - Tinv(yAt(0)), c2;
  for (i = 1; i < N; i++) { c2 = yAt(i) - Tinv(yAt(i)); g[i] = g[i-1] + 0.5 * (c2 + prev) * dy; prev = c2; }
  function gAt(yy){ return lin(g, yy); }
  var zs = (A + B) / 2 - (gAt(B) - gAt(A)) / (B - A);
  function inF(yy){ return yy > A + 1e-6 && yy < B - 1e-6; }
  function inZF(z){ return z > z1 && z < z2; }
  function Tfz(z){ return inZF(z) ? (z < zs ? A : B) : T(z); }
  function pre(x, t){
    var lo = -9, hi = 9, m, it;
    for (it = 0; it < 52; it++) { m = 0.5 * (lo + hi); if ((1 - t) * m + t * T(m) < x) lo = m; else hi = m; }
    return 0.5 * (lo + hi);
  }
  function breg(z, zp){
    var n = 48, h = (z - zp) / n, t0 = T(zp), s = 0, q, w;
    for (q = 0; q <= n; q++) { w = (q === 0 || q === n) ? 1 : (q % 2 ? 4 : 2); s += w * (T(zp + q * h) - t0); }
    return s * h / 3;
  }
  return {A: A, B: B, Y0: Y0, Y1: Y1, N: N, dy: dy, pdf: pdf, cdf: cdf, cdfR: cdfR, yAt: yAt, lin: lin, inv: inv, PI: PI,
          z1: z1, z2: z2, zs: zs, T: T, TR: TR, Tinv: Tinv, Tfz: Tfz, gAt: gAt, inF: inF, inZF: inZF, pre: pre, breg: breg};
})();

/* ================= shared space-time frame ================= */
function frame(host, opt){
  var W = 760, Hh = opt.h || 400, L = 88, R = 112, Tp = 20, Bt = 44, XM = 3.5;
  var svg = S('svg', {viewBox: '0 0 ' + W + ' ' + Hh, role: 'img', 'aria-label': opt.label}, host);
  svg.style.minWidth = '560px';
  function X(t){ return L + t * (W - L - R); }
  function Y(x){ return Tp + (XM - x) / (2 * XM) * (Hh - Tp - Bt); }
  var gBack = S('g', null, svg), gMid = S('g', null, svg), gFront = S('g', null, svg);
  [0.25, 0.5, 0.75].forEach(function(t){ S('line', {x1: X(t), y1: Tp, x2: X(t), y2: Hh - Bt, class: 'gr'}, gBack); });
  S('line', {x1: X(0), y1: Tp, x2: X(0), y2: Hh - Bt, class: 'ax'}, gBack);
  S('line', {x1: X(1), y1: Tp, x2: X(1), y2: Hh - Bt, class: 'ax'}, gBack);
  [[0, 't = 0（noise）'], [0.25, '0.25'], [0.5, '0.5'], [0.75, '0.75'], [1, 't = 1（資料）']].forEach(function(a){
    S('text', {x: X(a[0]), y: Hh - Bt + 21, 'text-anchor': 'middle'}, gBack, a[1]);
  });
  [-2, 2].forEach(function(v){ S('text', {x: 6, y: Y(v) + 4, class: 'mono'}, gBack, 'x = ' + (v > 0 ? '+' : '') + v); });
  function noiseDensity(g){
    var kx = 46 / 0.3989, d = 'M' + X(0) + ',' + Y(-XM), x, v;
    for (x = -XM; x <= XM + 1e-9; x += 0.05) { v = Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI); d += 'L' + (X(0) - kx * v).toFixed(1) + ',' + Y(x).toFixed(1); }
    d += 'L' + X(0) + ',' + Y(XM) + 'Z';
    S('path', {d: d, class: 'fillI'}, g);
    d = 'M' + X(0) + ',' + Y(M.z1);
    for (x = M.z1; x <= M.z2 + 1e-9; x += 0.02) { v = Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI); d += 'L' + (X(0) - kx * v).toFixed(1) + ',' + Y(x).toFixed(1); }
    d += 'L' + X(0) + ',' + Y(M.z2) + 'Z';
    S('path', {d: d, class: 'fillF'}, g);
    var t = S('text', {x: X(0) - 52, y: Y((M.z1 + M.z2) / 2) + 4, 'text-anchor': 'end', class: 'lab tF'}, g, 'Z');
    S('tspan', {dy: 4, 'font-size': 9}, t, 'F');
  }
  var KD = 62 / 0.48;
  function dataArea(g, a, b, cls){
    var d = 'M' + X(1) + ',' + Y(a).toFixed(1), y;
    for (y = a; y <= b + 1e-9; y += 0.04) d += 'L' + (X(1) + KD * M.lin(M.pdf, y)).toFixed(1) + ',' + Y(y).toFixed(1);
    d += 'L' + (X(1) + KD * M.lin(M.pdf, b)).toFixed(1) + ',' + Y(b).toFixed(1) + 'L' + X(1) + ',' + Y(b).toFixed(1) + 'Z';
    return S('path', {d: d, class: cls}, g);
  }
  function dataDensity(g){
    dataArea(g, -XM, M.A, 'fillR'); dataArea(g, M.A, M.B, 'fillF'); dataArea(g, M.B, XM, 'fillR');
    S('text', {x: W - 8, y: Y(-2) + 4, 'text-anchor': 'end', class: 'lab tR'}, g, 'R');
    S('text', {x: W - 8, y: Y(0) + 4, 'text-anchor': 'end', class: 'lab tF'}, g, 'F');
    S('text', {x: W - 8, y: Y(2) + 4, 'text-anchor': 'end', class: 'lab tR'}, g, 'R');
  }
  function holeBar(g){ S('rect', {x: X(1) - 3, y: Y(M.B), width: 6, height: Y(M.A) - Y(M.B), class: 'dotF'}, g); }
  function wedge(g){
    return S('polygon', {points: [X(0), Y(M.z1), X(1), Y(M.A), X(1), Y(M.B), X(0), Y(M.z2)].join(' '), class: 'fillF'}, g);
  }
  function line(g, t0, x0, t1, x1, cls){ return S('line', {x1: X(t0).toFixed(1), y1: Y(x0).toFixed(1), x2: X(t1).toFixed(1), y2: Y(x1).toFixed(1), class: cls}, g); }
  return {svg: svg, W: W, Hh: Hh, L: L, R: R, Tp: Tp, Bt: Bt, XM: XM, X: X, Y: Y, KD: KD, gBack: gBack, gMid: gMid, gFront: gFront,
          noiseDensity: noiseDensity, dataDensity: dataDensity, dataArea: dataArea, holeBar: holeBar, wedge: wedge, line: line,
          tOf: function(px){ return (px - L) / (W - L - R); }, xOf: function(py){ return XM - (py - Tp) / (Hh - Tp - Bt) * 2 * XM; }};
}
var NL = 45;
function quantZ(n){ var a = [], i; for (i = 0; i < n; i++) a.push(PhiInv((i + 0.5) / n)); return a; }

/* ================= Figure 1 ================= */
UF.inits.push(['fig-flow', function(){
  var root = $('#fig-flow'); if (!root) return;
  var host = $('.plot', root); host.style.overflowX = 'auto';
  var F = frame(host, {h: 390, label: '一維直線流的時空圖：四十五條直線軌跡由左側的高斯 noise 連到右側的三群資料，中間一群是遺忘集，通往它的軌跡與它們掃過的區域以橘色標示。'});
  F.wedge(F.gBack).setAttribute('opacity', '.55');
  F.noiseDensity(F.gBack); F.dataDensity(F.gBack);
  var hi = S('g', null, F.gFront);
  quantZ(NL).forEach(function(z){
    var y = M.T(z), isF = M.inZF(z);
    F.line(F.gMid, 0, z, 1, y, 'ln ' + (isF ? 'F' : 'R'));
    var hit = F.line(F.gFront, 0, z, 1, y, 'hit');
    hit.setAttribute('stroke', 'transparent'); hit.setAttribute('stroke-width', 9);
    hit.addEventListener('mousemove', function(e){
      while (hi.firstChild) hi.removeChild(hi.firstChild);
      var l = F.line(hi, 0, z, 1, y, 'ln ' + (isF ? 'F' : 'R')); l.setAttribute('stroke-width', 3.2); l.style.opacity = 1;
      S('circle', {cx: F.X(0), cy: F.Y(z), r: 4.5, class: (isF ? 'dotF' : 'dotR') + ' ring'}, hi);
      S('circle', {cx: F.X(1), cy: F.Y(y), r: 4.5, class: (isF ? 'dotF' : 'dotR') + ' ring'}, hi);
      UF.ctip('noise <b>z = ' + sgn(z) + '</b> → 終點 <b>T(z) = ' + sgn(y) + '</b><br>' + (isF ? '落在遺忘集 F 內' : '落在保留集 R 內'), e.clientX, e.clientY);
    });
    hit.addEventListener('mouseleave', function(){ while (hi.firstChild) hi.removeChild(hi.firstChild); UF.ctipHide(); });
  });
}]);

/* ================= Demo B: three ways to edit the map ================= */
UF.inits.push(['demo-modes', function(){
  var root = $('#demo-modes'); if (!root) return;
  var host = $('.plot', root); host.style.overflowX = 'auto';
  var F = frame(host, {h: 400, label: '一維時空圖，可切換原模型、凍結價格、重訓與隨機重配四種對照表，右側顯示輸出分佈。'});
  F.noiseDensity(F.gBack);
  var gR = S('g', null, F.gBack), gL = S('g', null, F.gMid);
  var zs = quantZ(NL), idxF = [], i;
  for (i = 0; i < NL; i++) if (M.inZF(zs[i])) idxF.push(i);
  var NQ = 6000, zq = quantZ(NQ), qF = [];
  for (i = 0; i < NQ; i++) if (M.inZF(zq[i])) qF.push(i);
  function permRank(list){
    var order = list.map(function(v, r){ return [hash01(v + 17), r]; }).sort(function(a, b){ return a[0] - b[0]; });
    var rank = {}; order.forEach(function(o, pos){ rank[list[o[1]]] = pos; });
    return rank;
  }
  var rkL = permRank(idxF), rkQ = permRank(qF);
  function endL(mode, i2){
    var z = zs[i2];
    if (mode === 'ref') return M.T(z);
    if (mode === 'frozen') return M.Tfz(z);
    if (mode === 'retrain') return M.TR(z);
    return M.inZF(z) ? M.inv(M.cdfR, (rkL[i2] + 0.5) / idxF.length) : M.T(z);
  }
  function endQ(mode, i2){
    var z = zq[i2];
    if (mode === 'frozen') return M.Tfz(z);
    if (mode === 'retrain') return M.TR(z);
    if (mode === 'random') return M.inZF(z) ? M.inv(M.cdfR, (rkQ[i2] + 0.5) / qF.length) : M.T(z);
    return M.T(z);
  }
  var st = $('.stats', root);
  var s1 = stat(st, '局部：保留 noise 的終點被改動'), s2 = stat(st, '精確：輸出分佈與 $\\nu_R$ 的 TV 距離'), s3 = stat(st, '直線：互相交叉的軌跡配對');
  var seed = 12345;
  function rnd(){ seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; }
  function draw(mode){
    var k, e0, e1, cls;
    while (gL.firstChild) gL.removeChild(gL.firstChild);
    while (gR.firstChild) gR.removeChild(gR.firstChild);
    for (k = 0; k < NL; k++) {
      e0 = M.T(zs[k]); e1 = endL(mode, k);
      if (mode !== 'ref' && Math.abs(e1 - e0) > 0.03) F.line(gL, 0, zs[k], 1, e0, 'ln G');
    }
    for (k = 0; k < NL; k++) {
      e0 = M.T(zs[k]); e1 = endL(mode, k);
      if (M.inZF(zs[k])) cls = mode === 'ref' ? 'F' : 'N';
      else cls = Math.abs(e1 - e0) > 0.03 ? 'M' : 'R';
      F.line(gL, 0, zs[k], 1, e1, 'ln ' + cls);
    }
    if (mode === 'ref') { F.dataDensity(gR); s1.set('—', '原模型'); s2.set('—', '20% 的輸出落在 F 內'); s3.set('—', '直線且不交叉'); return; }
    /* output histogram + ideal outline */
    var bw = 0.2, nb = Math.round(7 / bw), cnt = new Float64Array(nb), ends = new Float64Array(NQ), b, y;
    for (k = 0; k < NQ; k++) { y = endQ(mode, k); ends[k] = y; b = Math.floor((y + 3.5) / bw); if (b >= 0 && b < nb) cnt[b]++; }
    for (b = 0; b < nb; b++) {
      var dens = cnt[b] / NQ / bw, len = Math.min(F.R - 22, F.KD * dens);
      if (len > 0.4) S('rect', {x: F.X(1), y: F.Y(-3.5 + (b + 1) * bw) + 0.6, width: len.toFixed(1), height: Math.max(1, F.Y(-3.5 + b * bw) - F.Y(-3.5 + (b + 1) * bw) - 1.2).toFixed(1), class: 'fillI', style: 'opacity:.42'}, gR);
    }
    var d = '', first = true, yy, v;
    for (yy = -3.5; yy <= 3.5 + 1e-9; yy += 0.04) {
      v = M.inF(yy) ? 0 : M.lin(M.pdf, yy) / (1 - M.PI);
      d += (first ? 'M' : 'L') + (F.X(1) + F.KD * v).toFixed(1) + ',' + F.Y(yy).toFixed(1); first = false;
    }
    S('path', {d: d, class: 'stR', 'stroke-width': 1.6}, gR);
    F.holeBar(gR);
    S('text', {x: F.W - 6, y: F.Y(0) + 4, 'text-anchor': 'end', class: 'lab tF'}, gR, 'F');
    /* metrics */
    var nR = 0, ch = 0;
    for (k = 0; k < NQ; k++) if (!M.inZF(zq[k])) { nR++; if (Math.abs(ends[k] - M.T(zq[k])) > 0.02) ch++; }
    var bw2 = 0.25, nb2 = Math.round((M.Y1 - M.Y0) / bw2), c2 = new Float64Array(nb2), tv = 0;
    for (k = 0; k < NQ; k++) { b = Math.min(nb2 - 1, Math.max(0, Math.floor((ends[k] - M.Y0) / bw2))); c2[b]++; }
    for (b = 0; b < nb2; b++) tv += Math.abs(c2[b] / NQ - (M.lin(M.cdfR, M.Y0 + (b + 1) * bw2) - M.lin(M.cdfR, M.Y0 + b * bw2)));
    tv *= 0.5;
    seed = 12345; var bad = 0, NP = 20000, a, c;
    for (k = 0; k < NP; k++) { a = Math.floor(rnd() * NQ); c = Math.floor(rnd() * NQ); if (a === c) continue; if ((zq[a] - zq[c]) * (ends[a] - ends[c]) < -1e-9) bad++; }
    var pc = 100 * ch / nR, px = 100 * bad / NP;
    s1.set(pc < 0.5 ? '0%' : pc.toFixed(0) + '%', pc < 0.5 ? '保持' : '被破壞');
    s2.set(tv < 0.012 ? '≈ 0' : tv.toFixed(2), tv < 0.012 ? '保持' : '被破壞（遺忘比例 π = ' + M.PI.toFixed(2) + '）');
    s3.set(px < 0.05 ? '0%' : px.toFixed(1) + '%', px < 0.05 ? '保持' : '被破壞');
  }
  $$('.seg button', root).forEach(function(bn){
    bn.addEventListener('click', function(){
      $$('.seg button', root).forEach(function(o){ o.setAttribute('aria-pressed', o === bn ? 'true' : 'false'); });
      draw(bn.getAttribute('data-m'));
    });
  });
  draw('ref');
}]);

/* ================= Demo A: temperature -> min ================= */
UF.inits.push(['demo-eps', function(){
  var root = $('#demo-eps'); if (!root) return;
  var host = $('.plot', root); host.style.overflowX = 'auto';
  var W = 720, Hh = 300, L = 44, R = 18, Tp = 12, Bt = 34, x0 = -0.6;
  var svg = S('svg', {viewBox: '0 0 ' + W + ' ' + Hh, role: 'img', 'aria-label': '三條位能曲線：遺忘的 u_F、保留的 u_R，以及模型實際擁有的 u_D。溫度越低，u_D 越貼近兩者的較小值。'}, host);
  svg.style.minWidth = '520px';
  function X(x){ return L + (x + 3) / 6 * (W - L - R); }
  function Y(u){ return Tp + (6.2 - u) / 6.6 * (Hh - Tp - Bt); }
  function uF(x){ return (x + 1) * (x + 1); }
  function uR(x){ return (x - 1) * (x - 1) + 0.3; }
  function uD(x, e){ var a = uF(x), b = uR(x), m = Math.min(a, b); return m - e * Math.log(1 + Math.exp(-Math.abs(a - b) / e)); }
  var cp = S('clipPath', {id: 'eps-clip'}, S('defs', null, svg));
  S('rect', {x: L, y: Tp, width: W - L - R, height: Hh - Tp - Bt}, cp);
  [0, 2, 4, 6].forEach(function(u){ S('line', {x1: L, y1: Y(u), x2: W - R, y2: Y(u), class: 'gr'}, svg); S('text', {x: L - 8, y: Y(u) + 4, 'text-anchor': 'end', class: 'mono'}, svg, u); });
  S('line', {x1: L, y1: Y(0), x2: W - R, y2: Y(0), class: 'ax'}, svg);
  [-2, -1, 0, 1, 2].forEach(function(x){ S('text', {x: X(x), y: Hh - Bt + 18, 'text-anchor': 'middle', class: 'mono'}, svg, x); });
  S('text', {x: W - R, y: Hh - 4, 'text-anchor': 'end'}, svg, '位置 x');
  function curve(f, cls, w){
    var d = '', x, first = true;
    for (x = -3; x <= 3 + 1e-9; x += 0.04) { d += (first ? 'M' : 'L') + X(x).toFixed(1) + ',' + Y(f(x)).toFixed(1); first = false; }
    return S('path', {d: d, class: cls, 'stroke-width': w, 'clip-path': 'url(#eps-clip)', fill: 'none'}, svg);
  }
  curve(uF, 'stF', 1.8); curve(uR, 'stR', 1.8);
  var pD = curve(function(x){ return uD(x, 1); }, 'stI', 3.2);
  function lab(x, y, base, sub, cls){ var t = S('text', {x: x, y: y, class: 'lab ' + cls}, svg, base); S('tspan', {dy: 4, 'font-size': 9}, t, sub); return t; }
  lab(X(1.3) + 10, Y(5.2), 'u', 'F', 'tF'); lab(X(-1.3) - 26, Y(5.2), 'u', 'R', 'tR');
  var lD = lab(X(1) - 8, Y(-0.1), 'u', 'D', '');
  S('line', {x1: X(x0), y1: Tp, x2: X(x0), y2: Hh - Bt, class: 'ax', 'stroke-dasharray': '2 3'}, svg);
  S('text', {x: X(x0) + 6, y: Tp + 12}, svg, 'x₀');
  S('line', {x1: X(x0) + 0.5, y1: Y(uF(x0)), x2: X(x0) + 0.5, y2: Y(uR(x0)), class: 'stI', 'stroke-width': 1.2}, svg);
  S('text', {x: X(x0) + 8, y: Y((uF(x0) + uR(x0)) / 2) + 4, class: 'lab'}, svg, 'Δ');
  S('circle', {cx: X(x0), cy: Y(uF(x0)), r: 4.5, class: 'dotF ring'}, svg);
  S('circle', {cx: X(x0), cy: Y(uR(x0)), r: 4.5, class: 'dotR ring'}, svg);
  var dD = S('circle', {cx: X(x0), cy: Y(uD(x0, 1)), r: 5, class: 'dotI ring'}, svg);
  var st = $('.stats', root);
  var s1 = stat(st, '保留那一支在 $x_0$ 的權重 $1-\\pi_F$'), s2 = stat(st, '放大倍率 $\\gamma$'), s3 = stat(st, '還原 $u_R$ 需要的有效位數');
  var inp = $('input', root), out = $('output', root);
  function upd(){
    var e = Math.pow(10, -1.7 + 2.0 * (+inp.value) / 100), d = '', x, first = true;
    for (x = -3; x <= 3 + 1e-9; x += 0.04) { d += (first ? 'M' : 'L') + X(x).toFixed(1) + ',' + Y(uD(x, e)).toFixed(1); first = false; }
    pD.setAttribute('d', d);
    dD.setAttribute('cy', Y(uD(x0, e)));
    lD.setAttribute('y', Math.min(Y(uD(1, e)) + 20, Hh - Bt - 4));
    out.textContent = 'ε = ' + (e < 0.1 ? e.toFixed(3) : e.toFixed(2));
    var Dl = uR(x0) - uF(x0), lg = Dl / e / Math.LN10, gam = Math.pow(10, lg), dig = Math.max(1, Math.ceil(lg));
    s1.set(sci(1 / (1 + gam)), '越小，粗線裡越看不到藍線');
    s2.set(sci(gam), '網路的誤差會被放大這麼多倍');
    s3.set('約 ' + dig + ' 位', dig <= 7 ? 'float32（約 7 位）還夠' : (dig <= 16 ? '超過 float32，float64 勉強' : '超過 float64（約 16 位），還原不出來'));
  }
  inp.addEventListener('input', upd); upd();
}]);

/* ================= Demo D: probe point + barrier Hopf-Lax ================= */
UF.inits.push(['demo-probe', function(){
  var root = $('#demo-probe'); if (!root) return;
  var host = $('.plot', root); host.style.overflowX = 'auto';
  var F = frame(host, {h: 430, label: '時空圖上的可拖曳探測點：顯示原模型把它送到的端點，以及 barrier 規則送到的保留端點。'});
  F.wedge(F.gBack).setAttribute('opacity', '.6');
  F.noiseDensity(F.gBack);
  F.dataArea(F.gBack, -F.XM, M.A, 'fillR'); F.dataArea(F.gBack, M.B, F.XM, 'fillR'); F.holeBar(F.gBack);
  S('text', {x: F.W - 8, y: F.Y(-2) + 4, 'text-anchor': 'end', class: 'lab tR'}, F.gBack, 'R');
  S('text', {x: F.W - 8, y: F.Y(0) + 4, 'text-anchor': 'end', class: 'lab tF'}, F.gBack, 'F');
  S('text', {x: F.W - 8, y: F.Y(2) + 4, 'text-anchor': 'end', class: 'lab tR'}, F.gBack, 'R');
  quantZ(31).forEach(function(z){ F.line(F.gBack, 0, z, 1, M.T(z), 'ln bg'); });
  var mid = (M.A + M.B) / 2;
  S('polygon', {points: [F.X(0), F.Y(M.zs), F.X(1), F.Y(M.A), F.X(1), F.Y(M.B)].join(' '), fill: 'none', class: 'stI', 'stroke-dasharray': '5 4', 'stroke-width': 1, opacity: .6}, F.gBack);
  F.line(F.gBack, 0, M.zs, 1, mid, 'stI').setAttribute('stroke-dasharray', '2 4');
  var gFan = S('g', null, F.gMid), gDyn = S('g', null, F.gMid);
  var st = {x: 0.25, t: 0.5, fan: false};
  var hit = S('circle', {r: 20, class: 'hit probe', tabindex: 0, role: 'button', 'aria-label': '探測點，可拖曳，或用方向鍵移動'}, F.gFront);
  var dot = S('circle', {r: 7.5, class: 'dotI ring', 'pointer-events': 'none'}, F.gFront);
  var ro = $('.readout', root);
  function clampS(){ st.t = Math.min(0.965, Math.max(0.02, st.t)); st.x = Math.min(3.3, Math.max(-3.3, st.x)); }
  function tag(y){ return M.inF(y) ? '<b class="cF">在 F 內</b>' : '<b class="cR">在 R 內</b>'; }
  function upd(){
    clampS();
    var x = st.x, t = st.t, z = M.pre(x, t), y0 = M.T(z), moved = M.inF(y0), ys = y0, bA, bB, eA, eB, w = t / (1 - t), tA, tB, k;
    while (gDyn.firstChild) gDyn.removeChild(gDyn.firstChild);
    while (gFan.firstChild) gFan.removeChild(gFan.firstChild);
    if (st.fan) for (k = 0; k <= 8; k++) F.line(gFan, 0, M.zs, 1, M.A + k * (M.B - M.A) / 8, 'ln F').setAttribute('stroke-dasharray', '1 4');
    var l0 = F.line(gDyn, 0, z, t, x, 'ln bg'); l0.setAttribute('stroke-dasharray', '2 3'); l0.style.opacity = .9; l0.setAttribute('stroke-width', 1.4);
    S('circle', {cx: F.X(0), cy: F.Y(z), r: 3.5, class: 'dotI', opacity: .6}, gDyn);
    if (moved) {
      bA = M.breg(z, M.z1); bB = M.breg(z, M.z2); eA = 0.5 * (M.A - y0) * (M.A - y0); eB = 0.5 * (M.B - y0) * (M.B - y0);
      tA = bA + w * eA; tB = bB + w * eB; ys = tA <= tB ? M.A : M.B;
      var lf = F.line(gDyn, t, x, 1, y0, 'ln F'); lf.setAttribute('stroke-dasharray', '6 4'); lf.setAttribute('stroke-width', 2);
      S('circle', {cx: F.X(1), cy: F.Y(y0), r: 5, class: 'dotF ring'}, gDyn);
      F.line(gDyn, t, x, 1, ys, 'ln N').setAttribute('stroke-width', 3);
      S('circle', {cx: F.X(1), cy: F.Y(ys), r: 5.5, class: 'dotN ring'}, gDyn);
    } else {
      F.line(gDyn, t, x, 1, y0, 'ln M').setAttribute('stroke-width', 2.6);
      S('circle', {cx: F.X(1), cy: F.Y(y0), r: 5.5, class: 'dotR ring'}, gDyn);
    }
    var fanMsg = '';
    if (st.fan) {
      var lo = (1 - t) * M.zs + t * M.A, hi2 = (1 - t) * M.zs + t * M.B;
      if (x > lo && x < hi2) {
        var yf = M.zs + (x - M.zs) / t;
        var lw = F.line(gDyn, 0, M.zs, 1, yf, 'ln F'); lw.setAttribute('stroke-width', 2.2);
        S('rect', {x: F.X(1) - 5, y: F.Y(yf) - 5, width: 10, height: 10, class: 'dotF ring'}, gDyn);
        fanMsg = '<div class="msg">forward 版：這個點在真空區內，稀疏扇把它送到 <b>' + sgn(yf) + '</b>（方形標記），<b class="cF">落在 F 內</b>。</div>';
      } else {
        fanMsg = '<div class="msg">forward 版：這個點不在真空區內，兩個版本的答案相同。把點拖進虛線三角形看差別。</div>';
      }
    }
    hit.setAttribute('cx', F.X(t)); hit.setAttribute('cy', F.Y(x)); dot.setAttribute('cx', F.X(t)); dot.setAttribute('cy', F.Y(x));
    var h = '<div><table><tr><th>量</th><th>數值</th></tr>' +
      '<tr><td>位置 (<i>x</i>, <i>t</i>)</td><td>(' + sgn(x) + ', ' + f2(t) + ')</td></tr>' +
      '<tr><td>原像 noise <i>z</i></td><td>' + sgn(z) + (M.inZF(z) ? '（在 Z<sub>F</sub> 內）' : '') + '</td></tr>' +
      '<tr><td>原模型端點 <i>y</i><sub>0</sub></td><td>' + sgn(y0) + '　' + tag(y0) + '</td></tr>' +
      '<tr><td>barrier 端點 <i>D</i><sup>F</sup></td><td>' + sgn(ys) + '　' + tag(ys) + '</td></tr></table></div><div>';
    if (moved) {
      h += '<table><tr><th>保留候選</th><th>Bregman 項</th><th>權重 × 歐氏項</th><th>合計</th></tr>' +
        '<tr class="' + (ys === M.A ? 'win' : '') + '"><td>洞的下緣 ' + sgn(M.A) + '</td><td>' + bA.toFixed(3) + '</td><td>' + f2(w) + ' × ' + eA.toFixed(3) + '</td><td>' + tA.toFixed(3) + '</td></tr>' +
        '<tr class="' + (ys === M.B ? 'win' : '') + '"><td>洞的上緣 ' + sgn(M.B) + '</td><td>' + bB.toFixed(3) + '</td><td>' + f2(w) + ' × ' + eB.toFixed(3) + '</td><td>' + tB.toFixed(3) + '</td></tr></table>' +
        '<div class="msg">原模型要把這個點送回 F。barrier 改選合計較小的候選（綠底）。權重 <i>t</i>/(1−<i>t</i>) = ' + f2(w) + '：時間越晚，歐氏項越重要。</div>';
    } else {
      h += '<div class="msg">原模型的端點已經在保留集內：兩項成本都是 0，終點不動（局部性）。</div>';
    }
    ro.innerHTML = h + fanMsg + '</div>';
  }
  function fromEvt(e){
    var r = F.svg.getBoundingClientRect();
    st.t = F.tOf((e.clientX - r.left) * F.W / r.width); st.x = F.xOf((e.clientY - r.top) * F.Hh / r.height); upd();
  }
  var drag = false;
  hit.addEventListener('pointerdown', function(e){ drag = true; hit.setPointerCapture(e.pointerId); e.preventDefault(); });
  hit.addEventListener('pointermove', function(e){ if (drag) fromEvt(e); });
  hit.addEventListener('pointerup', function(){ drag = false; });
  hit.addEventListener('pointercancel', function(){ drag = false; });
  hit.addEventListener('click', function(e){ e.stopPropagation(); });
  F.svg.addEventListener('click', function(e){ fromEvt(e); });
  hit.addEventListener('keydown', function(e){
    var m = {ArrowLeft: [-0.02, 0], ArrowRight: [0.02, 0], ArrowUp: [0, 0.08], ArrowDown: [0, -0.08]}[e.key];
    if (m) { e.preventDefault(); st.t += m[0]; st.x += m[1]; upd(); }
  });
  $('[data-a="renoise"]', root).addEventListener('click', function(){
    var yf = M.inv(M.cdf, M.lin(M.cdf, M.A) + Math.random() * M.PI);
    var u1 = Math.random() || 1e-9, eps = Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * Math.random());
    st.t = 0.2 + 0.6 * Math.random(); st.x = st.t * yf + (1 - st.t) * eps; upd();
  });
  $('[data-a="step"]', root).addEventListener('click', function(){
    var z = M.pre(st.x, st.t), y0 = M.T(z), ys = y0, w = st.t / (1 - st.t);
    if (M.inF(y0)) ys = (M.breg(z, M.z1) + w * 0.5 * (M.A - y0) * (M.A - y0) <= M.breg(z, M.z2) + w * 0.5 * (M.B - y0) * (M.B - y0)) ? M.A : M.B;
    var lam = 0.3; st.x = st.x + lam * (ys - st.x); st.t = st.t + lam * (1 - st.t); upd();
  });
  $('[data-a="fan"]', root).addEventListener('change', function(e){ st.fan = e.target.checked; upd(); });
  upd();
}]);

/* ================= Demo C: 2-D price surgery ================= */
UF.inits.push(['demo-cells', function(){
  var root = $('#demo-cells'); if (!root) return;
  var host = $('.plot', root);
  var D = 2.4, P = 440, pad = 10, SZ = P + 2 * pad;
  var svg = S('svg', {viewBox: '0 0 ' + SZ + ' ' + SZ, role: 'img', 'aria-label': '二維 noise 空間被分成十五個 cell，每個 cell 對應一張圖。遺忘某些圖之後，顯示它們的 noise 被哪些保留圖接收。'}, host);
  function px(x){ return pad + (x + D) / (2 * D) * P; }
  function py(y){ return pad + (D - y) / (2 * D) * P; }
  var atoms = [[-1.7,1.4],[-0.8,1.8],[-1.9,0.4],[-0.9,0.8],[0.0,1.3],[-1.6,-0.6],[1.6,1.3],[1.9,0.2],[0.9,0.5],[1.6,-0.9],[0.8,1.9],[0.9,-1.7],[-0.5,-1.1],[0.2,-0.3],[-1.1,-1.8]];
  var K = atoms.length, GN = 72, n = GN * GN, zx = new Float64Array(n), zy = new Float64Array(n), i, j, k;
  for (i = 0; i < GN; i++) for (j = 0; j < GN; j++) {
    k = i * GN + j;
    zx[k] = -D + (i + 0.5 + 0.6 * (hash01(k) - 0.5)) * 2 * D / GN;
    zy[k] = -D + (j + 0.5 + 0.6 * (hash01(k + 7919) - 0.5)) * 2 * D / GN;
  }
  var ALL = []; for (k = 0; k < K; k++) ALL.push(k);
  function assign(act, Hh, owner, cnt){
    var a, q, best, bs, s, m = act.length;
    for (q = 0; q < K; q++) cnt[q] = 0;
    for (a = 0; a < n; a++) {
      best = act[0]; bs = -1e30;
      for (q = 0; q < m; q++) { s = zx[a] * atoms[act[q]][0] + zy[a] * atoms[act[q]][1] - Hh[act[q]]; if (s > bs) { bs = s; best = act[q]; } }
      owner[a] = best; cnt[best]++;
    }
  }
  function solveOT(act, h0){
    var h = h0.slice(), owner = new Int32Array(n), cnt = new Float64Array(K), it, q, err, eta, tg = 1 / act.length, IT = 260;
    for (it = 0; it < IT; it++) {
      assign(act, h, owner, cnt); err = 0; eta = 2.4 - 1.9 * it / IT;
      for (q = 0; q < act.length; q++) { var d = cnt[act[q]] / n - tg; err = Math.max(err, Math.abs(d)); h[act[q]] += eta * d; }
      if (err < 1.2 / n) break;
    }
    return h;
  }
  var hV = atoms.map(function(a){ return 0.5 * (a[0] * a[0] + a[1] * a[1]); });
  var h = solveOT(ALL, hV);
  var oldOwner = new Int32Array(n), tmpCnt = new Float64Array(K);
  assign(ALL, h, oldOwner, tmpCnt);
  /* polygons */
  function clip(poly, ax, ay, c){
    var out = [], m = poly.length, a, p, q, fp, fq, t;
    for (a = 0; a < m; a++) {
      p = poly[a]; q = poly[(a + 1) % m]; fp = ax * p[0] + ay * p[1] - c; fq = ax * q[0] + ay * q[1] - c;
      if (fp >= 0) out.push(p);
      if ((fp >= 0) !== (fq >= 0)) { t = fp / (fp - fq); out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]); }
    }
    return out;
  }
  function planes(q, act, Hh){ var r = []; act.forEach(function(o){ if (o !== q) r.push([atoms[q][0] - atoms[o][0], atoms[q][1] - atoms[o][1], Hh[q] - Hh[o]]); }); return r; }
  function cut(poly, pl){ for (var a = 0; a < pl.length && poly.length >= 3; a++) poly = clip(poly, pl[a][0], pl[a][1], pl[a][2]); return poly; }
  function area(p){ var s = 0, a; for (a = 0; a < p.length; a++) s += p[a][0] * p[(a + 1) % p.length][1] - p[(a + 1) % p.length][0] * p[a][1]; return Math.abs(s) / 2; }
  var SQ = [[-D,-D],[D,-D],[D,D],[-D,D]];
  var oldPl = ALL.map(function(q){ return planes(q, ALL, h); });
  var oldCell = ALL.map(function(q){ return cut(SQ, oldPl[q]); });
  function pts(p){ return p.map(function(v){ return px(v[0]).toFixed(1) + ',' + py(v[1]).toFixed(1); }).join(' '); }
  var gC = S('g', null, svg), gB = S('g', null, svg), gSeg = S('g', null, svg), gA = S('g', null, svg);
  S('rect', {x: pad, y: pad, width: P, height: P, fill: 'none', class: 'stI', 'stroke-width': 1.2}, svg);
  var Fset = {12: 1, 13: 1, 14: 1}, mode = 'price', tauV = 0, delta = new Float64Array(K), otCache = {};
  var st = $('.stats', root);
  var s1 = stat(st, '遺忘比例 $\\pi$'), s2 = stat(st, '局部：保留 noise 被換終點'), s3 = stat(st, '精確：與 $\\nu_R$ 的 TV 距離'), s4 = stat(st, '直線：單調違反的配對');
  var inp = $('.slider input', root), out = $('.slider output', root);
  var probes = [];
  function retainList(){ return ALL.filter(function(q){ return !Fset[q]; }); }
  function tauOf(v){ return Math.pow(10, -3 + 4 * (v - 1) / 98); }
  function solveTau(Rl, tau){
    var owner = new Int32Array(n), cnt = new Float64Array(K), Hh = h.slice(), it, q, o, m, r, nu = 1 / Rl.length, s = 0.5 / (5 + 1 / tau);
    for (it = 0; it < 240; it++) {
      for (q = 0; q < Rl.length; q++) Hh[Rl[q]] = h[Rl[q]] - delta[Rl[q]];
      assign(Rl, Hh, owner, cnt);
      for (q = 0; q < Rl.length; q++) { o = Rl[q]; m = Math.max(cnt[o] / n, 0.2 / n); r = Math.log(m / nu) + delta[o] / tau; delta[o] -= s * r; }
    }
    for (q = 0; q < Rl.length; q++) Hh[Rl[q]] = h[Rl[q]] - delta[Rl[q]];
    return Hh;
  }
  function render(){
    var Rl = retainList(), Hh = h, owner = new Int32Array(n), cnt = new Float64Array(K), q, a, key = Rl.join(',');
    var isRef = mode === 'ref', isRand = mode === 'random';
    inp.disabled = mode !== 'price';
    out.textContent = mode !== 'price' ? '—' : (tauV === 0 ? 'τ = 0（凍結價格）' : (tauV === 100 ? 'τ → ∞（重訓）' : 'τ = ' + (tauOf(tauV) < 0.1 ? tauOf(tauV).toFixed(3) : tauOf(tauV).toFixed(2))));
    if (isRef) { for (a = 0; a < n; a++) owner[a] = oldOwner[a]; }
    else if (isRand) {
      var fl = []; for (a = 0; a < n; a++) { if (Fset[oldOwner[a]]) fl.push(a); else owner[a] = oldOwner[a]; }
      fl.sort(function(u, v){ return hash01(u + 31) - hash01(v + 31); });
      fl.forEach(function(u, pos){ owner[u] = Rl[pos % Rl.length]; });
    } else {
      if (tauV === 100) { if (!otCache[key]) otCache[key] = solveOT(Rl, h); Hh = otCache[key]; }
      else if (tauV > 0) Hh = solveTau(Rl, tauOf(tauV));
      assign(Rl, Hh, owner, cnt);
    }
    for (q = 0; q < K; q++) cnt[q] = 0;
    for (a = 0; a < n; a++) cnt[owner[a]]++;
    /* draw cells */
    while (gC.firstChild) gC.removeChild(gC.firstChild);
    while (gB.firstChild) gB.removeChild(gB.firstChild);
    while (gSeg.firstChild) gSeg.removeChild(gSeg.firstChild);
    if (isRef || isRand) {
      ALL.forEach(function(o){
        S('polygon', {points: pts(oldCell[o]), class: 'cf ' + (Fset[o] ? (isRef ? 'forget' : 'redir') : 'same')}, gC);
        S('polygon', {points: pts(oldCell[o]), class: 'cellb'}, gB);
      });
    } else {
      Rl.forEach(function(o){
        var Pn = cut(SQ, planes(o, Rl, Hh));
        if (Pn.length < 3) return;
        ALL.forEach(function(o2){
          var Q = cut(Pn, oldPl[o2]);
          if (Q.length >= 3 && area(Q) > 1e-5) S('polygon', {points: pts(Q), class: 'cf ' + (o2 === o ? 'same' : (Fset[o2] ? 'redir' : 'moved'))}, gC);
        });
        S('polygon', {points: pts(Pn), class: 'cellb'}, gB);
      });
    }
    if (!isRef) probes.forEach(function(a2){
      if (!Fset[oldOwner[a2]]) return;
      var at = atoms[owner[a2]];
      S('line', {x1: px(zx[a2]).toFixed(1), y1: py(zy[a2]).toFixed(1), x2: px(at[0]).toFixed(1), y2: py(at[1]).toFixed(1), class: 'ln N', style: 'opacity:.5;stroke-width:1'}, gSeg);
      S('circle', {cx: px(zx[a2]).toFixed(1), cy: py(zy[a2]).toFixed(1), r: 1.8, class: 'dotN'}, gSeg);
    });
    /* atoms */
    while (gA.firstChild) gA.removeChild(gA.firstChild);
    ALL.forEach(function(o){
      var g = S('g', {class: 'atom', tabindex: 0, role: 'button', 'aria-pressed': Fset[o] ? 'true' : 'false', 'aria-label': '第 ' + (o + 1) + ' 張圖，目前' + (Fset[o] ? '在遺忘集內' : '在保留集內') + '，按下切換'}, gA);
      var cx = px(atoms[o][0]), cy = py(atoms[o][1]);
      S('circle', {cx: cx, cy: cy, r: 15, class: 'hit'}, g);
      if (Fset[o] && !isRef) {
        S('circle', {cx: cx, cy: cy, r: 6.5, fill: 'var(--surface)', class: 'stF', 'stroke-width': 2, style: 'fill:var(--surface)'}, g);
        S('line', {x1: cx - 3.4, y1: cy - 3.4, x2: cx + 3.4, y2: cy + 3.4, class: 'stF', 'stroke-width': 1.8}, g);
        S('line', {x1: cx - 3.4, y1: cy + 3.4, x2: cx + 3.4, y2: cy - 3.4, class: 'stF', 'stroke-width': 1.8}, g);
      } else {
        S('circle', {cx: cx, cy: cy, r: 6.5, class: (Fset[o] ? 'dotF' : 'dotR') + ' ring'}, g);
      }
      function toggle(){
        if (!Fset[o] && Rl.length <= 4) return;
        if (Fset[o]) delete Fset[o]; else Fset[o] = 1;
        for (var u = 0; u < K; u++) delta[u] = 0;
        pickProbes(); render();
        var again = $$('.atom', gA)[o]; if (again && document.activeElement === document.body) again.focus({preventScroll: true});
      }
      g.addEventListener('click', toggle);
      g.addEventListener('keydown', function(e){ if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); toggle(); } });
    });
    /* metrics */
    var nF = 0, nRt = 0, ch = 0, recv = {}, tv = 0;
    for (a = 0; a < n; a++) { if (Fset[oldOwner[a]]) { nF++; recv[owner[a]] = 1; } else { nRt++; if (owner[a] !== oldOwner[a]) ch++; } }
    var nFa = K - Rl.length;
    s1.set((100 * nF / n).toFixed(0) + '%', nFa + ' 張圖被遺忘');
    if (isRef) { s2.set('—', '原模型'); s3.set('—', ''); s4.set('—', ''); return; }
    Rl.forEach(function(o){ tv += Math.abs(cnt[o] / n - 1 / Rl.length); }); tv *= 0.5;
    var seed = 777, bad = 0, NP = 6000, u, v;
    function rnd(){ seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; }
    for (q = 0; q < NP; q++) {
      u = Math.floor(rnd() * n); v = Math.floor(rnd() * n);
      if ((zx[u] - zx[v]) * (atoms[owner[u]][0] - atoms[owner[v]][0]) + (zy[u] - zy[v]) * (atoms[owner[u]][1] - atoms[owner[v]][1]) < -1e-9) bad++;
    }
    var pc = 100 * ch / Math.max(1, nRt), pb = 100 * bad / NP;
    s2.set(pc < 0.05 ? '0%' : pc.toFixed(1) + '%', pc < 0.05 ? '保持' : '被破壞');
    s3.set(tv < 0.006 ? '≈ 0' : tv.toFixed(3), '接收遺忘流量的圖：' + Object.keys(recv).length + ' / ' + Rl.length);
    s4.set(pb < 0.02 ? '0%' : pb.toFixed(1) + '%', pb < 0.02 ? '保持' : '被破壞');
  }
  function pickProbes(){
    var fl = [], a; for (a = 0; a < n; a++) if (Fset[oldOwner[a]]) fl.push(a);
    probes = []; var step = Math.max(1, Math.floor(fl.length / 44));
    for (a = Math.floor(step / 2); a < fl.length; a += step) probes.push(fl[(a * 7919) % fl.length]);
  }
  $$('.seg button', root).forEach(function(bn){
    bn.addEventListener('click', function(){
      $$('.seg button', root).forEach(function(o){ o.setAttribute('aria-pressed', o === bn ? 'true' : 'false'); });
      mode = bn.getAttribute('data-m'); render();
    });
  });
  var raf = 0;
  inp.addEventListener('input', function(){ tauV = +inp.value; if (raf) cancelAnimationFrame(raf); raf = requestAnimationFrame(function(){ raf = 0; render(); }); });
  pickProbes(); render();
}]);

/* ================= result charts ================= */
function hbars(host, cfg){
  var wrap = H('div', {class: 'hb' + (cfg.wide ? ' wide' : ''), role: 'img', 'aria-label': cfg.label}, host);
  if (cfg.head) H('div', {class: 'hb-h'}, wrap, cfg.head);
  cfg.rows.forEach(function(r){
    var row = H('div', {class: 'hb-row' + (r.em ? ' em' : '')}, wrap);
    H('div', {class: 'hb-l'}, row, r.label);
    var tr = H('div', {class: 'hb-t'}, row);
    var b = H('div', {class: 'hb-b'}, tr); b.style.width = 'calc((100% - 64px) * ' + Math.min(1, r.v / cfg.max).toFixed(4) + ')';
    H('span', {class: 'hb-v'}, tr, r.txt);
    row.addEventListener('mousemove', function(e){ UF.ctip(r.tip || (r.label + '：<b>' + r.txt + '</b>'), e.clientX, e.clientY); });
    row.addEventListener('mouseleave', UF.ctipHide);
  });
}
UF.inits.push(['chart-mnist', function(){
  var root = $('#chart-mnist'); if (!root) return;
  var host = $('.plot', root); host.className = 'plot cols c2e';
  var arms = [
    ['原模型', 100.0, 0.841, 0], ['<code>z0_escape</code>', 100.0, 0.842, 0], ['<code>ovf_straight_guard</code>', 43.8, 3.855, 0],
    ['<code>nowedge</code>', 100.0, 0.674, 0], ['<code>soft</code>', 71.3, 6.172, 0], ['<code>hard</code>', 78.5, 0.913, 0],
    ['<code>hardray</code>', 4.5, 0.854, 1], ['<code>hardlocal</code>', 2.2, 0.861, 1]
  ];
  var a = H('div', null, host), b = H('div', null, host);
  hbars(a, {head: 're-noise（t = 0.5）後仍是 T-shirt 的比例', max: 100, label: '各版本在 t=0.5 re-noise 後輸出仍為 T-shirt 的比例',
    rows: arms.map(function(r){ return {label: r[0], v: r[1], txt: r[1].toFixed(1) + '%', em: r[3]}; })});
  hbars(b, {head: '直線度 S（隨機 noise）', max: 6.5, label: '各版本的直線度 S',
    rows: arms.map(function(r){ return {label: r[0], v: r[2], txt: r[2].toFixed(2), em: r[3]}; })});
}]);
UF.inits.push(['chart-diag', function(){
  var root = $('#chart-diag'); if (!root) return;
  hbars($('.plot', root), {max: 75, wide: true, label: '一步 RetainFID 的拆解',
    rows: [
      {label: '訓練目標本身（這組目標的下限）', v: 4.03, txt: '4.03', tip: '把每個 noise 的訓練目標直接當輸出：RetainFID <b>4.03</b>，FGR 0.53%'},
      {label: '模型 1 步，全部 noise', v: 13.12, txt: '13.12', em: 1, tip: '遺忘後模型 1 步生成 50,000 張：RetainFID <b>13.12</b>，FGR 1.40%'},
      {label: '模型 1 步，只看不必改道的 noise', v: 5.23, txt: '5.23', tip: '36,768 個不必改道的 noise：<b>5.23</b>（原模型同一批的 1 步是 4.81）'},
      {label: '不必改道的用模型，被改道的換成訓練目標', v: 5.26, txt: '5.26', tip: '混合：<b>5.26</b>。差距幾乎全部來自被改道的那一群'},
      {label: '模型 1 步，只看被改道的 noise', v: 70.64, txt: '70.64', tip: '13,232 個被改道的 noise：<b>70.64</b>（同一群的訓練目標是 16.97；樣本數少，FID 偏高）'}
    ]});
}]);
UF.inits.push(['chart-fix', function(){
  var root = $('#chart-fix'); if (!root) return;
  hbars($('.plot', root), {max: 14, wide: true, label: '各修法的 1 步 RetainFID',
    rows: [
      {label: '原模型（沒遺忘）', v: 13.08, txt: '13.08', tip: '原模型 1 步：RetainFID <b>13.08</b>，FGR 21.51%'},
      {label: 'barrier 訓練 3,500 步', v: 13.12, txt: '13.12', tip: '10.2 的模型 1 步：<b>13.12</b>，FGR 1.40%'},
      {label: 'barrier 訓練 10,000 步', v: 13.19, txt: '13.19', tip: '10.3 拉長訓練：<b>13.19</b>，FGR 1.83%。改道子集 FID 72.3'},
      {label: '＋自蒸餾 30,000 步', v: 7.96, txt: '7.96', tip: '<b>7.96</b>，FGR 1.61%。保留子集 5.23、改道子集 38.4'},
      {label: '＋自蒸餾＋GAN 12,000 步', v: 7.36, txt: '7.36', em: 1, tip: '<b>7.36</b>，FGR 1.45%。保留子集 5.54、改道子集 33.7'},
      {label: '上限：完美學會 Φ₂₀', v: 6.22, txt: '6.22', tip: '保留用原模型 1 步、改道換成老師的 20 步輸出：<b>6.22</b>，FGR 1.60%。改道子集 29.4'},
      {label: '上限：完美學會 y*', v: 4.89, txt: '4.89', tip: '保留用原模型 1 步、改道換成 y*：<b>4.89</b>，FGR 0.69%。改道子集 17.5'}
    ]});
}]);
UF.inits.push(['chart-nfe', function(){
  var root = $('#chart-nfe'); if (!root) return;
  var host = $('.plot', root); host.style.overflowX = 'auto';
  var W = 640, Hh = 260, L = 46, R = 96, Tp = 16, Bt = 40;
  var svg = S('svg', {viewBox: '0 0 ' + W + ' ' + Hh, role: 'img', 'aria-label': '遺忘後模型的 RetainFID：1 步 13.12、2 步 7.81、4 步 5.63、10 步 4.87、20 步 4.73；訓練目標本身為 4.03。'}, host);
  svg.style.minWidth = '460px'; svg.style.maxWidth = '720px';
  var data = [[1, 13.12, 1.40], [2, 7.81, 0.87], [4, 5.63, 0.82], [10, 4.87, 0.85], [20, 4.73, 0.88]];
  function X(nfe){ return L + Math.log(nfe) / Math.log(20) * (W - L - R); }
  function Y(v){ return Tp + (15 - v) / 15 * (Hh - Tp - Bt); }
  [0, 5, 10, 15].forEach(function(v){ S('line', {x1: L, y1: Y(v), x2: W - R, y2: Y(v), class: v === 0 ? 'ax' : 'gr'}, svg); S('text', {x: L - 8, y: Y(v) + 4, 'text-anchor': 'end', class: 'mono'}, svg, v); });
  data.forEach(function(d){ S('text', {x: X(d[0]), y: Hh - Bt + 18, 'text-anchor': 'middle', class: 'mono'}, svg, d[0]); });
  S('text', {x: (L + W - R) / 2, y: Hh - 4, 'text-anchor': 'middle'}, svg, '步數（NFE，對數刻度）');
  S('line', {x1: L, y1: Y(4.03), x2: W - R, y2: Y(4.03), class: 'stI', 'stroke-width': 1.2, 'stroke-dasharray': '5 4', opacity: .7}, svg);
  S('text', {x: W - R + 8, y: Y(4.03) + 4}, svg, '訓練目標 4.03');
  S('polyline', {points: data.map(function(d){ return X(d[0]).toFixed(1) + ',' + Y(d[1]).toFixed(1); }).join(' '), class: 'stI', 'stroke-width': 2, fill: 'none', 'stroke-linejoin': 'round'}, svg);
  data.forEach(function(d, i2){
    S('circle', {cx: X(d[0]), cy: Y(d[1]), r: 4.5, class: 'dotI ring'}, svg);
    var lastP = i2 === data.length - 1;
    S('text', {x: X(d[0]) + (lastP ? 0 : 9), y: Y(d[1]) - (lastP ? 11 : 8), 'text-anchor': lastP ? 'middle' : 'start', class: 'lab mono'}, svg, d[1].toFixed(2));
    var hit = S('circle', {cx: X(d[0]), cy: Y(d[1]), r: 16, class: 'hit'}, svg);
    hit.addEventListener('mousemove', function(e){ UF.ctip('<b>' + d[0] + ' 步</b><br>RetainFID ' + d[1].toFixed(2) + '<br>FGR ' + d[2].toFixed(2) + '%', e.clientX, e.clientY); });
    hit.addEventListener('mouseleave', UF.ctipHide);
  });
}]);
})();
