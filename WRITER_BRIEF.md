# Brief for writing a 3B5 exam note (rebuild v2)

You are rebuilding one or two topic notes of a student's revision notes for Cambridge IIA module 3B5
Semiconductor Engineering. The original (v1) PDF had errors; a review found them. The rebuild must:
(1) keep the original's style and structure, (2) fix every error listed for your note, (3) be MORE
INFORMATIVE: give every formula and the key derivation steps even if exams usually print them, and do not
tell the reader to skip examinable things, (4) match the lecture slides (the source of truth for notation),
(5) have correct diagrams computed from the physics. Target length: ~5–8 pages per note.

## Paths
- SOURCE folder (write here): `E:\Cambridge OneDrive\OneDrive - University of Cambridge\IIA\Courses\3B5 - Semiconductor engineering\3B5_notes_source`
  - `notes/NN_slug.html` — your note (body fragment only). **Reference note: `notes/06_pn_electrostatics.html` —
    read it fully first and copy its structure, components and tone.**
  - `figs_src/diag.py` — shared diagram kit (read it). Write your figures in `figs_src/NN_figs.py`
    (run from inside figs_src: `py -3.13 NN_figs.py`); they save to `figs/NN_name.svg`. See `figs_src/06_figs.py`.
  - `style.css`, `build.js` — do NOT edit (nor diag.py, nor other agents' notes). Put any helper you need in your own figs script.
  - Build: from the SOURCE folder run `node build.js NN --png` → `build/NN.pdf` and `build/png/NN_pK.png`
    where build = `C:\Users\aryab\AppData\Local\Temp\claude\851c23cd01f1841f\b0340ce8-13e2-4b65-b1f9-7ec8b097af5e\scratchpad\build`.
    It reports KaTeX errors and missing images; fix all.
- SCRATCHPAD = `C:\Users\aryab\AppData\Local\Temp\claude\851c23cd01f1841f\b0340ce8-13e2-4b65-b1f9-7ec8b097af5e\scratchpad`
  - Original v1 note page images: `SCRATCHPAD\pages\pNN.png` (PDF pages; page map below); text `SCRATCHPAD\text\pNN.txt`.
  - Text of every lecture, examples paper, solutions, past paper and crib: `SCRATCHPAD\sources\<file name>.txt`
    (with `=== PAGE n ===` markers). Grep these. Original PDFs are in the project folder (`Lecture Notes`,
    `Examples Papers`, `Past Papers`). To SEE a lecture figure, render the page:
    `py -3.13 -c "import pymupdf;d=pymupdf.open(r'<pdf>');d[i].get_pixmap(dpi=100).save(r'SCRATCHPAD\src_x.png')"` and Read it.
  - Review findings: project folder `3B5_exam_notes_REVIEW.md` (by v1 page number) and `SCRATCHPAD\verified_findings.md`.
    **Every item for your pages must be fixed or deliberately addressed.**
  - Datasheet: project folder `3B5_Data_Sheet.pdf` (images `SCRATCHPAD\datasheet_p1.png`, `_p2.png`).

v1 page map: 00 p1–6 · 01 p7–11 · 02 p12–15 · 03 p16–20 · 04 p21–25 · 05 p26–29 · 06 p30–34 · 07 p35–40 ·
08 p41–45 · 09 p46–51 · 10 p52–57 · 11 p58–62 · 12 p63–67 · 13 p68–71.

## Tags (only three)
- `<span class="tag sheet">ON SHEET</span>` — ONLY if the formula is printed on the datasheet, or is a one-line
  rearrangement of one. The sheet contains exactly: constants h, ħ, c, m_e, e, ε0, k_B · p = h/λ · E = ħω ·
  Bragg nλ = 2d sinθ · ΔxΔp ≥ ħ/2 · time-dependent and time-independent Schrödinger equations · Laplacian
  (Cartesian, spherical polar) · 3-D free-electron DOS g(E)dE = V/(2π²ħ³)(2m*)^{3/2}E^{1/2}dE (TOTAL, for volume V) ·
  Fermi–Dirac f(E) · np = n_i² · n = N_C exp(−(E_C−E_F)/k_BT), p = N_V exp((E_V−E_F)/k_BT) · J = σℰ ·
  σ = neμ_e + peμ_h · μ = qτ_scatt/m* · continuity equations for Δn and Δp (drift + diffusion + recombination,
  NO generation term) · Poisson ∇²V = −ρ/ε0εr · Einstein D = μk_BT/e · L = √(Dτ) · Debye length L_D = √(ε0εr k_BT/(e²n0)).
  NOTHING else (no diode equation, no MOSFET/BJT formulas, no Lorentz force, no A*).
- `<span class="tag mem">MEMORISE</span>` — must come from memory.
- `<span class="tag derive">DERIVE</span>` — the derivation is examined; give the steps (in a skeleton box).
Do NOT use DATABOOK / FROM SHEET / UNDERSTAND / USUALLY GIVEN. End each note with the one-line tag legend copied from note 06.

## Components (see style.css; copy markup from note 06)
Title `h1.note-title` "NN · Title", `p.subtitle` (lectures + topics), `.badges` (Exam frequency: X of 11 papers
(2015–2026) · Lectures · Priority). Sections `h2` "1 · …". Formula box `.fbox` > `.f` (display maths) + `.fnote`
(tags + short note); `.fbox.wide` stacks vertically; `.cols` for side by side. Boxes: `.box.examined` ("How it's
examined (most frequent first)"), `.box.skeleton` (derivations), `.box.intuition`, `.box.example` (ONE worked
example per note, from a past paper or examples paper; numbers checked against the crib/solutions or recomputed by
you with python), `.box.assume` ("Standard assumptions to state"), `.box.traps` ("Common traps"),
`.box.lowprio` ("Lower priority" — replaces v1 "You can skip"; only genuinely unexamined material, never things in
past papers, examples papers or lecture equation sheets), `.box.note` (amber, rarely). `figure` > `img` +
`figcaption`. Final `h2` "Formula summary" with `table.summary` (Formula · Source · Use).
Paper count: 11 papers = 2015, 2016, 2017, 2018, 2019, 2021, 2022, 2023, 2024, 2025, 2026 (no 2020). Recount for
your topic using the papers in sources (2026 = `3B5_EXAM_2026_FINAL.txt` + `Exam_3B5_2026_Crib_Final.txt`).

## Maths
KaTeX: inline `\( … \)`, display `\[ … \]`. Write `&lt;` `&gt;` for < > in HTML text (they are fine inside maths
too). Use `\mathcal{E}` for electric field (datasheet uses ε for field; say so once). Long display formulas
OVERFLOW the box — split with `\begin{aligned} … \\ … \end{aligned}` or use `.fbox.wide`. Check every page PNG for
overflow, clipped text and awkward page breaks.

## Diagrams (the most error-prone part — be careful)
- Generate with matplotlib via diag.py; compute curves from equations (parabolic depletion bending, exponential
  tails, Fermi function, actual E–k, actual I–V). Never hand-place a curve that has a known functional form.
- Before writing each figure, write down (in a comment) the physics it must satisfy: signs, which side is p/n,
  where E_F sits (flat in equilibrium; split by eV under bias, with the side biased positive going DOWN in
  energy), relative sizes, where slopes are zero/max. Then check the rendered figure against that list by
  viewing the built page PNG (zoom: render the figure region at higher dpi with pymupdf if needed).
- Captions must agree with the figure. Compare with the matching lecture figure and use the lecture's conventions.
- Size figures sensibly (`style="width:55–85%"`); labels must not overlap lines.

## Content rules
- Lecture slides are the source of truth for notation and definitions; where past papers/cribs use other
  notation, add a trap line saying so.
- Add the examined content the review says is missing. Include results on the lecture "equation sheets" /
  numbered equations. Prefer complete formulas + 1-line meaning over "usually given".
- Keep "How it's examined" lists, updated to include 2026.
- No claims about what papers ask unless you checked them in sources.
- Be economical with tokens: grep sources rather than reading whole files; view only the PNG pages you need.

## Budget rules (usage is tight — a previous run hit the limit)
- Your figure script `figs_src/NN_figs.py` and its SVGs in `figs/` ALREADY EXIST (written by an earlier agent that
  was cut off before writing the HTML). Read the script to learn the figure names and what each shows; reuse
  them. Only edit a figure if it is wrong or its label overlaps when you view the built page.
- WRITE THE HTML INCREMENTALLY: create the file with the title block + first sections early, then append/extend
  section by section, so partial work survives an interruption.
- Do not open lecture slides as images unless a figure needs checking. Grep the text sources; read only the
  pages you need. View the v1 page PNGs of your note (they are short), not other notes.
- View your built pages at the end once (they are at 100 dpi); re-view only pages you changed.

## When finished
Build cleanly, view EVERY page PNG of your note(s) once at the end, fix layout problems. Final message (≤250 words):
pages per note, figures made, list of review items fixed, anything you were unsure about.
