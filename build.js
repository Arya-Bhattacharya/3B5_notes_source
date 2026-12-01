// Build one or more notes to PDF.
//   node build.js 06          -> build/06.pdf (+ build/png/06_p1.png ... if --png)
//   node build.js 06 07 --png
//   node build.js all
// Notes live in notes/NN_*.html (body fragment). First line must be:
//   <!-- footer: Short title for footer -->
// Maths: inline \( ... \), display \[ ... \]  (KaTeX, rendered here, server side).
// Figures: <img src="figs/NN_name.svg"> (paths relative to this folder).
const fs = require('fs'), path = require('path'), { execFileSync } = require('child_process');
const TOOL = process.env.TOOL_DIR || 'C:/Users/aryab/AppData/Local/Temp/claude/851c23cd01f1841f/b0340ce8-13e2-4b65-b1f9-7ec8b097af5e/scratchpad/tool';
const req = m => { try { return require(m); } catch (e) { return require(path.join(TOOL, 'node_modules', m)); } };
const katex = req('katex'), puppeteer = req('puppeteer-core');
const ROOT = __dirname;
const OUT = process.env.OUT_DIR || path.join(TOOL, '..', 'build');
const CHROME = 'C:/Program Files/Google/Chrome/Application/chrome.exe';
const KATEX_CSS = path.join(TOOL, 'node_modules', 'katex', 'dist', 'katex.min.css');
fs.mkdirSync(path.join(OUT, 'png'), { recursive: true });

function renderMath(html, file) {
  const macros = { '\\Ec': 'E_C', '\\Ev': 'E_V', '\\EF': 'E_F', '\\kT': 'k_BT' };
  const r = (tex, display) => {
    tex = tex.replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&amp;/g, '&');
    try { return katex.renderToString(tex, { displayMode: display, throwOnError: true, macros, strict: false }); }
    catch (e) { console.error(`  KaTeX error in ${file}: ${e.message}\n    in: ${tex.slice(0, 120)}`); process.exitCode = 2;
      return `<span style="color:red;border:1px solid red">[TeX error: ${tex.replace(/</g,'&lt;')}]</span>`; }
  };
  html = html.replace(/\\\[([\s\S]+?)\\\]/g, (_, t) => r(t, true));
  // keep an opening bracket / closing punctuation on the same line as the inline maths it touches
  html = html.replace(/(\()?\\\(([\s\S]+?)\\\)([)\].,;:!?]*)/g, (_, pre, t, post) => {
    const m = r(t, false);
    return (pre || post) ? `<span style="white-space:nowrap">${pre || ''}${m}${post}</span>` : m;
  });
  return html;
}

async function build(browser, file, png) {
  const id = path.basename(file).slice(0, 2);
  let src = fs.readFileSync(file, 'utf8');
  const m = src.match(/<!--\s*footer:\s*(.*?)\s*-->/);
  const footer = m ? m[1] : id;
  const body = renderMath(src, path.basename(file));
  const katexCss = 'file:///' + KATEX_CSS.replace(/\\/g, '/');
  const html = `<!doctype html><html><head><meta charset="utf-8">
<link rel="stylesheet" href="${katexCss}"><link rel="stylesheet" href="style.css"></head><body>${body}</body></html>`;
  const tmp = path.join(ROOT, `_tmp_${id}.html`);
  fs.writeFileSync(tmp, html);
  const page = await browser.newPage();
  // lay out at the printed content width (A4 210mm - 2x15mm margins = 180mm = 680px) so overflow checks match the PDF
  await page.setViewport({ width: 680, height: 1000 });
  await page.emulateMediaType('print');
  await page.goto('file:///' + tmp.replace(/\\/g, '/'), { waitUntil: 'networkidle0' });
  // Fix/report overflow: a formula wider than its column would print over the note text beside it.
  const fixes = await page.evaluate(() => {
    const out = [], snip = el => el.textContent.replace(/\s+/g, ' ').trim().slice(0, 50);
    // 1. side-by-side formula boxes whose formula does not fit -> stack them (.wide)
    for (const fb of document.querySelectorAll('.fbox:not(.wide)')) {
      const f = fb.querySelector('.f');
      if (f && f.scrollWidth > f.clientWidth + 1) { fb.classList.add('wide'); out.push('stacked fbox: ' + snip(f)); }
    }
    // 2. any display formula still wider than its container -> shrink it to fit
    for (const d of document.querySelectorAll('.katex-display')) {
      const k = d.querySelector(':scope > .katex'), avail = d.clientWidth;
      if (k && k.scrollWidth > avail + 1) {
        const s = Math.max(0.6, (avail - 2) / k.scrollWidth);
        k.style.fontSize = (1.07 * s).toFixed(3) + 'em';
        out.push(`shrunk display maths to ${(s * 100).toFixed(0)}%: ` + snip(k));
        if (k.scrollWidth > avail + 1) out.push('  STILL OVERFLOWS: ' + snip(k));
      }
    }
    // 3. inline maths can't wrap inside a group: report any that runs past its block's right edge
    for (const k of document.querySelectorAll('.katex')) {
      if (k.closest('.katex-display')) continue;
      const blk = k.closest('.fnote, td, th, li, p, figcaption, .box, .f') || document.body;
      const cs = getComputedStyle(blk), right = blk.getBoundingClientRect().right - parseFloat(cs.paddingRight);
      for (const base of k.querySelectorAll('.katex-html > .base')) {
        if (base.getBoundingClientRect().right > right + 1.5) { out.push('INLINE MATHS OVERFLOWS: ' + snip(k) + '  | in: ' + snip(blk)); break; }
      }
    }
    // 4. report anything else that sticks out sideways
    for (const el of document.querySelectorAll('table, .box, figure, p, li, .cols > *')) {
      if (el.scrollWidth > el.clientWidth + 2) out.push(`overflow in <${el.tagName.toLowerCase()} class="${el.className}">: ` + snip(el));
    }
    return out;
  });
  for (const f of fixes) console.log(`  [${id}] ${f}`);
  const missing = await page.evaluate(() => [...document.images].filter(i => !i.complete || i.naturalWidth === 0).map(i => i.getAttribute('src')));
  if (missing.length) { console.error(`  MISSING images in ${id}: ${missing.join(', ')}`); process.exitCode = 2; }
  const pdf = path.join(OUT, `${id}.pdf`);
  await page.pdf({ path: pdf, format: 'A4', printBackground: true, preferCSSPageSize: true, displayHeaderFooter: true,
    headerTemplate: '<span></span>',
    footerTemplate: `<div style="font-family:Liberation Sans,Arial,sans-serif;font-size:7.5pt;color:#6b7280;width:100%;padding:0 15mm;display:flex;justify-content:space-between;">
      <span>3B5 exam notes · ${id} · ${footer.replace(/&/g,'&amp;')}</span><span><span class="pageNumber"></span> / <span class="totalPages"></span></span></div>` });
  await page.close(); fs.unlinkSync(tmp);
  console.log(`built ${pdf}`);
  if (png) execFileSync('py', ['-3.13', path.join(ROOT, 'tools', 'pdf2png.py'), pdf, path.join(OUT, 'png')], { stdio: 'inherit' });
}

(async () => {
  const args = process.argv.slice(2), png = args.includes('--png');
  let ids = args.filter(a => a !== '--png');
  const files = fs.readdirSync(path.join(ROOT, 'notes')).filter(f => /^\d\d_.*\.html$/.test(f)).sort();
  const sel = ids.includes('all') ? files : files.filter(f => ids.includes(f.slice(0, 2)));
  if (!sel.length) { console.error('no matching notes'); process.exit(1); }
  const browser = await puppeteer.launch({ executablePath: CHROME, args: ['--allow-file-access-from-files'] });
  for (const f of sel) await build(browser, path.join(ROOT, 'notes', f), png);
  await browser.close();
})();
