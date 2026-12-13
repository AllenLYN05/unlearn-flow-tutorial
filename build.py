#!/usr/bin/env python3
"""Assemble the single-file tutorial page from src/. Usage: build.py [--test]"""
import base64, io, re, sys, pathlib
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "src"
THEORY = HERE.parent
CIFAR = pathlib.Path("/home/vam/derek/Unlearn-Flow-allen-push/repo/1209-exp/cifar10/rfpp_eval")
SURVEY = pathlib.Path("/home/vam/derek/Unlearn-Flow-1211-l30k/survey/figs")
C1 = pathlib.Path("/home/vam/derek/Unlearn-Flow-1212-c1/eval")
TEST = "--test" in sys.argv

def png_uri(im):
    buf = io.BytesIO(); im.save(buf, format="PNG", optimize=True)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()

def images():
    out = {}
    for name in ("nowedge", "hardlocal"):
        out["mnist_" + name] = png_uri(Image.open(THEORY / "toy" / "bp_runs" / f"dormant_t0.5_{name}.png").convert("RGB"))
    zf = Image.open(CIFAR / "rfpp_geodesic_c1_9_tau0.008_zF_redirect_ref_nfe20_nfe1.png").convert("RGB")
    assert zf.size == (274, 308), zf.size
    for i, key in enumerate(("ref", "20", "1")):
        out["cifar_zf_" + key] = png_uri(zf.crop((0, 102 * i, 274, 102 * (i + 1) + 2)))
    out["cifar_dormant"] = png_uri(Image.open(CIFAR / "rfpp_geodesic_c1_9_tau0.008_dormant_t0.5.png").convert("RGB"))
    c1 = Image.open(C1 / "rfpp_geodesic_c1_tau0.008_s10k_zF_redirect_ref_nfe20_nfe1.png").convert("RGB")
    assert c1.size == (274, 308), c1.size
    for i, key in enumerate(("ref", "20", "1")):
        out["c1_zf_" + key] = png_uri(c1.crop((0, 102 * i, 274, 102 * (i + 1) + 2)))
    # survey figures (matplotlib, white background)
    cells = Image.open(SURVEY / "explain_cells.png").convert("RGB")
    out["sv_cells_ab"] = png_uri(cells.crop((0, 0, 1705, 800)))
    out["sv_cells_c"] = png_uri(cells.crop((0, 800, 1705, 1260)))
    out["sv_a3"] = png_uri(Image.open(SURVEY / "A3_targets_N8192.png").convert("RGB").crop((0, 55, 790, 435)))
    out["sv_cont"] = png_uri(Image.open(SURVEY / "C1_continuity.png").convert("RGB"))
    out["sv_swap"] = png_uri(Image.open(SURVEY / "C4_pathswap.png").convert("RGB"))
    g = Image.open(SURVEY / "C_learned_grid.png").convert("RGB")
    assert g.size == (274, 512), g.size
    rows = (0, 1, 3, 13, 14)            # y0, y*, s=0.3 neighbourhood mean, L30k 10k 1-step, 10k 20-step
    lg = Image.new("RGB", (274, 34 * len(rows) + 2))
    for j, r in enumerate(rows):
        lg.paste(g.crop((0, 34 * r, 274, 34 * r + 34)), (0, 34 * j))
    out["sv_learned"] = png_uri(lg)
    return out

gloss_src = (SRC / "gloss.js").read_text()
keys = set(re.findall(r'^"([^"]+)":\s*\{t:', gloss_src, flags=re.M))
body = (SRC / "body_math.html").read_text() + (SRC / "body_impl.html").read_text()

order, used = [], set()
def term(m):
    k, txt = m.group(1), m.group(2)
    if k not in keys: raise SystemExit(f"unknown glossary key: {k}")
    used.add(k)
    if not k.startswith("n-") and k not in order: order.append(k)
    return f'<span class="t" data-k="{k}">{txt}</span>'
def note(m):
    k = m.group(1)
    if k not in keys: raise SystemExit(f"unknown note key: {k}")
    used.add(k)
    return f'<span class="q" data-k="{k}">?</span>'
body = re.sub(r"\[\[\?([a-z0-9-]+)\]\]", note, body)
body = re.sub(r"\[\[([a-z0-9-]+)\|([^\]]+)\]\]", term, body)
assert "[[" not in body, body[body.index("[["):][:80]
unused = sorted(keys - used)
if unused: print("unused glossary keys:", unused)

for k, uri in images().items():
    token = "{{IMG:" + k + "}}"
    assert token in body, token
    body = body.replace(token, uri)
assert "{{IMG:" not in body

def appendix():
    import html as H
    from markdown_it import MarkdownIt
    md = (THEORY / "1208-unified-theory.md").read_text(encoding="utf-8")
    cut = md.index("\n## 11. 檔案位置")
    md = md[:cut]
    first_nl = md.index("\n"); md = md[first_nl + 1:]          # drop the H1 title; the section has its own heading
    store = []
    def hold(prefix):
        def f(m):
            store.append(m.group(0)); return f"{prefix}{len(store) - 1:05d}Z"
        return f
    md = re.sub(r"`[^`\n]+`", hold("CODEPH"), md)
    md = re.sub(r"\$\$.+?\$\$", hold("MATHPH"), md, flags=re.S)
    md = re.sub(r"\$[^$\n]+?\$", hold("MATHPH"), md)
    md = re.sub(r"CODEPH(\d{5})Z", lambda m: store[int(m.group(1))], md)
    assert "$" not in re.sub(r"`[^`\n]+`", "", md), "unbalanced $ in appendix"
    out = MarkdownIt("commonmark", {"html": False}).enable("table").render(md)
    out = re.sub(r"MATHPH(\d{5})Z", lambda m: H.escape(store[int(m.group(1))], quote=False), out)
    assert "CODEPH" not in out and "MATHPH" not in out
    for a, b in (("<h4>", "<h5>"), ("</h4>", "</h5>"), ("<h3>", "<h4>"), ("</h3>", "</h4>"), ("<h2>", "<h3>"), ("</h2>", "</h3>")):
        out = out.replace(a, b)
    out = out.replace("<table>", '<div class="tw"><table class="d">').replace("</table>", "</table></div>")
    for bad in ("/home/", "/tmp/", "/mnt/"):
        assert bad not in out, bad
    note = ('<p class="appx-note">以下是 12 月 8 日推導文件 <code>1208-unified-theory.md</code> 的原文，只做了格式轉換，'
            '省略了最後一節「檔案位置」。它比正文精簡、記號一致（$t=0$ 是 noise），也包含正文沒有展開的證明、MNIST 完整表格、文獻對照與誠實缺口。'
            '文中提到的 <code>toy/</code> 腳本與 <code>1208-report.md</code> 是我們內部的檔案。數字以 12 月 8 日為準；CIFAR-10 的結果請看正文 §10。</p>')
    return ('<div class="partbar">附錄</div>\n<section class="appx">\n<h2 id="s13-appendix"><span class="num">附錄</span>原版推導：2-RF Unlearning 的統一數學原理</h2>\n'
            + note + "\n" + out + "\n</section>\n")

assert body.count("{{APPENDIX}}") == 1
body = body.replace("{{APPENDIX}}", appendix())

scripts = [
    '<script defer src="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9/katex.min.js"></script>',
    '<script defer src="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9/contrib/auto-render.min.js"></script>',
]
if TEST:
    scripts.insert(0, '<pre id="uf-errors" hidden></pre><script>window.addEventListener("error",function(e){var b=document.getElementById("uf-errors");if(b)b.textContent+="window.onerror: "+(e.message||e)+" @"+(e.lineno||"")+"\\n";});</script>')
inline = [gloss_src, "window.UF_ORDER = " + repr(order).replace("'", '"') + ";", (SRC / "core.js").read_text(), (SRC / "demos.js").read_text()]
if TEST:
    inline.append("""
window.addEventListener('load', function(){ setTimeout(function(){
  var solo = new URLSearchParams(location.search).get('solo');
  if (solo) { document.querySelectorAll('main > *').forEach(function(n){ if (!(n.tagName === 'SECTION' && n.querySelector('#' + solo))) n.style.display = 'none'; }); window.scrollTo(0, 0); }
  var foc = new URLSearchParams(location.search).get('focus');
  if (foc) { var fe = document.getElementById(foc); document.querySelectorAll('main > *').forEach(function(n){ if (!n.contains(fe)) n.style.display = 'none'; }); Array.prototype.forEach.call(fe.parentNode.children, function(n){ if (n !== fe) n.style.display = 'none'; }); window.scrollTo(0, 0); }
  var q = new URLSearchParams(location.search).get('do'); if (!q) return;
  window.UF_KEEP_TIP = true;
  q.split(';;').forEach(function(step){
    var p = step.split('|'), el = document.querySelector(p[0]); if (!el) { document.getElementById('uf-errors').textContent += 'no element ' + p[0] + '\\n'; return; }
    if (p[1] === 'click') el.dispatchEvent(new MouseEvent('click', {bubbles: true}));
    else if (p[1] === 'hover') el.dispatchEvent(new MouseEvent('mouseenter', {bubbles: false}));
    else if (p[1] === 'check') { el.checked = true; el.dispatchEvent(new Event('change', {bubbles: true})); }
    else if (p[1].indexOf('value=') === 0) { el.value = p[1].slice(6); el.dispatchEvent(new Event('input', {bubbles: true})); }
    else if (p[1] === 'scroll') el.scrollIntoView({block: 'start', behavior: 'instant'});
  });
}, 300); });
""")
for js in inline:
    assert "</script" not in js
    scripts.append("<script>\n" + js + "\n</script>")

html = (SRC / "head.html").read_text() + body + "\n" + "\n".join(scripts) + "\n</body>\n</html>\n"
out = HERE / ("test.html" if TEST else "unlearn-flow-tutorial.html")
out.write_text(html, encoding="utf-8")
print(f"wrote {out} ({len(html.encode())/1024:.0f} KB), glossary terms: {len(order)}, notes: {len([k for k in used if k.startswith('n-')])}")
