# 3B5 exam notes v2: review feedback

Reviewed: `3B5_exam_notes_ALL_v2.pdf` (130 pp) and the HTML sources in `notes/`, against Lectures 1 to 16 and the L13 addendum.
Method: four parallel reviewers (notes 01 to 03, 04 to 06, 07 to 09, 10 to 12), each re-deriving formulas and recomputing every worked example in Python, plus an overview pass (notes 00, 13, layout, cross-note consistency). Every item marked **[verified]** was re-checked against the source and lecture text before inclusion.

**Status (2026-12-07):** all items in sections A to E have been applied, except where noted: orphaned final pages (D3) were reduced but some notes still end on a short page; the 05_profiles short-diode curve is correct but visually cramped. Figures regenerated: 04_arrhenius (compensated curve added, range extended to 1000/T = 45), 05_profiles (W = 0.12L).

**Not checked:** exam-frequency counts and past-paper citations ("2019 Q4(b)" etc.). The past papers and cribs are not in the repo, so every "X of 11 papers" claim is unverified. They are at least internally consistent between note 00 and each note's badge.

---

## A. Errors (fix first)

| # | Note / location | Problem | Fix |
|---|---|---|---|
| A1 | 01 §4 (uncertainty fnote and Common traps); 13 row "Δx, Δp…" and §7 clash list | Claims "the lecture slides print $\Delta x\Delta p\ge\hbar$, sheet uses $\hbar/2$". False: L2 eq. (2.19) prints $\Delta x\Delta p\ge\hbar/2$, (2.20) $\Delta E\Delta t\ge\hbar/2$, and Worked Example 2.A uses $\hbar/2$. **[verified]** | Delete the "notation trap" in all three places. |
| A2 | 07 §3, diode equation fnote (`07_pn_bias.html:65`) | Rectification ratio "≈ 2×10⁷ at 0.5 V". $e^{0.5/0.0259}=2.5\times10^{8}$. The note's own `07_minority` caption says ~10⁸, so it contradicts itself. L11 Ex. 11.A uses $2.42\times10^8$. **[verified]** | "≈ 2.5×10⁸ at 0.5 V". |
| A3 | 08 §9, `08_iv_compare` caption and in-figure label | $J_{sT}=6\times10^{-6}$ A/cm². Correct value (L12 Ex. 12.B): $114\times300^2e^{-0.67/0.0259}=5.98\times10^{-5}$ A/cm². The plotted curve (`figs_src/08_figs.py:271`) already uses 5.98e-5, so the 0.34 V shift arrow is right but the text is wrong. **[verified]** | $6\times10^{-5}$ A/cm² in caption and label. Leakage ratio vs p-n ≈ $4.6\times10^5$ (say ~10⁵). |
| A4 | 12 §6, Early effect fnote of (16.18) | "To first order $V_A\approx W_B/\lvert dW_B/dV_{CB}\rvert$" sits next to "≈ 80 V for Example 16.A, where $W_B$ falls 3 % over 5 V". The formula gives ≈ 170 V, a factor 2 out. The formula is the fixed-$V_{BE}$ result ($I_C\propto1/W_B$). L16 measures at fixed $I_B$, and with recombination-limited gain $\beta\propto1/W_B^2$ (3 % in $W_B$ → 6 % in $\beta$, matching 143 → 151). **[verified]** | State the condition: fixed $V_{BE}$ gives $W_B/\lvert dW_B/dV_{CB}\rvert$; fixed $I_B$ (as in L16 Fig. 7) gives about half that. |
| A5 | 05 §1 (`05_transport.html:27`) | $v_e=-\mu_e\mathcal{E}$, $v_h=+\mu_h\mathcal{E}$ tagged ON SHEET. Not on the datasheet, and note 04 (`04_carriers.html:112`) correctly says "$v_d=\mu\mathcal{E}$ is **not** printed". **[verified]** | Retag MEMORISE; add $v_d=\mu\mathcal{E}$ to the 05 summary table. |
| A6 | 01 §6, fnote after the $E<V_0$ skeleton (`01_quantum.html:129`) | "Examples 1 Q3: $\kappa=1.02\times10^{10}$ m⁻¹, giving $x=0.225$ nm" under a formula headed $x_{1/e}$. The $1/e$ depth of $\lvert\psi\rvert^2$ is $1/2\kappa=0.049$ nm; 0.225 nm is $\ln100/2\kappa$ (probability down to 1 %). **[verified]** | Label it as the 1 % depth, or quote 0.049 nm. |
| A7 | 02 §1, after the quantum-number table | "$l<n$ and $\lvert m_l\rvert\le l$ come from requiring $\Theta$ finite". Finite $\Theta$ gives $\lvert m_l\rvert\le l$; $l\le n-1$ comes from the radial equation (normalisable $R(r)$, the same condition that quantises $E_n$). **[verified]** | Split the two origins. |

## B. Missing examinable content

| # | Note | What is missing |
|---|---|---|
| B1 | 09 | **The L13 addendum is barely used**, although the brief makes it source of truth. Missing: (i) the gate table (Al, n⁺ poly, p⁺ poly on p and n substrates, with $\phi_{ms}$, $V_{FB}$, $V_T$; e.g. p-sub: +0.54, +0.27, +1.39 V; n-sub: −1.21, −1.48, −0.36 V); (ii) p⁺ poly: $\phi_m=\chi+E_g/e$, $\phi_{ms}=E_g/2e-\phi_{fp}$ (p-sub), $E_g/2e+\phi_{fn}$ (n-sub); only n⁺ poly appears (line 86); (iii) the starred heavy-doping rows where $V_T$ changes sign (depletion mode); (iv) "why $V_T$ is a few tenths of a volt" ($CV^2$ power vs 60 mV/decade leakage); (v) $Q'_{ss}/C'_{ox}=0.046$ V for Ex. 13.A. Note 09 also lists poly-Si gates under "Lower priority", which contradicts the addendum. **[verified]** |
| B2 | 11 §7 | HEMT threshold figure says "drawn to scale for the example below", but no such example exists. The data ($\phi_B=0.85$ V, $\Delta E_C=0.32$ eV, $V_P=1.19$ V, $V_T=-0.66$ V) are the L15 appendix example ($N_d=10^{18}$ cm⁻³, $d=40$ nm, $C'_1=2.70\times10^{-7}$ F/cm², $n_s=1.1\times10^{12}$ cm⁻² at $V_{GS}=0$). This is the only numeric check of (15.15), (15.16) and $n_s=C'_1(V_{GS}-V_T)/e$. | 
| B3 | 06 | No reference to the band diagram under bias (L10 §5 Fig. 4), although "apply bias" is item 3 of the note's own "How it's examined" list. Note 07 has `07_bias_bands`: add two sentences (barrier $e(V_{bi}-V_a)$, $E_F$ split by $e\lvert V_a\rvert$, $W$ narrows or widens) and a pointer. |
| B4 | 10 | L14 Worked Example 14.C ($g_m=1.52$ mS, $C_G=6.92\times10^{-14}$ F, $f_T=3.49$ GHz) not reproduced; the note gives $f_T$ formulas with no numeric check. |
| B5 | 07 | L11 gives Ge ≈ 0.4 V less and GaAs ≈ 0.5 V more forward voltage than Si; the note quotes only Ge, and its own example gives 0.36 V. Add one reconciling line. |
| B6 | 10, 12 (low) | Body effect and Gummel plots are not in L14/L16; fine under "Lower priority", but say explicitly "not in lectures". MOSFET channel-length modulation $I_D=I_{D,sat}(1+\lambda V_{DS})$ is only qualitative. |

## C. Unclear or potentially misleading

- **01 §7:** the note uses $k,\kappa$ while L4 writes $k_I,k_{II}$ in the barrier $T$. Add a one-line notation bridge.
- **02 intuition box "Why ψ has this form":** calls the 1s exponential the classically forbidden solution; for $E=-13.6$ eV the electron is classically allowed for $r<2a$. Reword: "decays like a forbidden-region wave at large $r$".
- **02 LCAO caption:** "the protons repel and (with the electron joined to one of them) the bond is not formed" is garbled. Say: little charge between the protons, so they repel; this level lies above the isolated-atom energy.
- **03 §1 Mg example:** uses $3.92\times10^{28}$ m⁻³ (real Mg ≈ $4.31\times10^{28}$, giving ≈ 7.1 eV). Mark "as given in the question".
- **03 §2 and 02:** "two electrons per cell fill a band exactly (insulator)" is a 1-D, no-overlap statement; Mg ($Z=2$) is a metal by band overlap and is the note's own metal example. Add the caveat.
- **04 §4 tag box:** the ON SHEET box also contains $E_F-E_{Fi}=k_BT\ln(N_D/n_i)$, which notes 04 and 06 tag MEMORISE elsewhere. Split the box.
- **04 §5 compensated freeze-out:** the slope $-(E_C-E_D)/k_B$ holds only for $n\ll N_a$; the Arrhenius figure caption cites the compensated case but the curve is not drawn.
- **04 Hall worked example:** $p=7\times10^{24}$ against $N_V=10^{25}$ means $E_F-E_V\approx0.36k_BT$, so the Boltzmann form is invalid. The note admits this but still presents the result plainly; flag it as "the lecture/crib value; non-degenerate form fails here".
- **04 §7:** give the n-type $V_H=-IB/(net)$ too, with the sign convention stated once.
- **05 §1:** "$v=\mu\mathcal{E}$ holds up to ~3×10⁶ V/m" is loose ($\mu_e\mathcal{E}$ there would be 4×10⁵ m/s, above $v_{sat}$). Say it saturates by ~3×10⁶ V/m.
- **05 §4 slice derivation:** spell out flux in at $x$ minus flux out at $x+dx$ giving $D\,\partial^2\Delta n/\partial x^2$.
- **05 `05_profiles` figure:** the curve labelled "$W\ll L$ (straight line)" is drawn at $W=0.45L$ and is visibly bowed (`figs_src/05_figs.py:95`). Redraw at $W\approx0.1L$ or relabel.
- **06:** "$eV_{bi}$ cannot exceed $E_g$" → "$\lesssim E_g$" (degenerate doping). Graded-junction summary row should read $V_{bi}-V_a=eaW^3/12\varepsilon_s$. The graded figure has no caption, and the note should state that $k_BT\ln(N_aN_d/n_i^2)$ does not apply to it.
- **07 §8 heterojunction:** the caption says the hole barrier is "unchanged", the fnote says $\Delta E_V$ "lowers" it. State that the caption is the $\Delta E_V=0$ special case.
- **08 §4:** the $1/C'^2$ intercept is $-V_{bi}+k_BT/e$ strictly (26 mV); one line.
- **08 vs 09:** χ(Si) = 4.05 V is "2016–2024 papers" in note 08 (and note 00/13) but "2019–2025 papers" in note 09 (`09_mos_capacitor.html:136`). **[verified]** Reconcile against the papers.
- **09 2024 worked example (iii):** correctly says the data are over-determined ($C'_{min}$ route 29 nm vs doping route 380 nm), then uses the doping route without saying which the crib expects. Say so.
- **10 §11 flash:** $C_TV_{T0}/C_{CG}$ is the uncharged cell's threshold, not $V_{T0}$; say so.
- **11:** HEMT well $t\sim10$ nm gives $E_1\approx56$ meV, while the worked example derives $t=2.2$ nm ($E_1\approx1.1$ eV, deeper than the well). Add a line saying 2.2 nm is a crude uniform-layer estimate. Also: "shared equally, 0.151 V each side" is exact only because both sides have equal $N_d$ and similar $\varepsilon$; JFET depletion uses $V_{bi}-V_{GS}$, so "reverse bias is $-V_{GS}$" should say "applied"; $E_g$(GaAs) is 1.42 in §6 and 1.43 in the example.
- **12 §9 HBT:** the model raises the hole barrier by the full $\Delta E_g$, but the figure shows a hole step of only $\Delta E_V\approx\tfrac13\Delta E_g$ plus an electron spike. Say the model assumes the electron barrier is unchanged (spike graded or ignored). The "only below about 0.3 V" saturation statement belongs to the plotted model, not the lecture.
- **00 §5 (07 MEMORISE):** "$C_d\approx eI\tau/k_BT$ (long diode small-signal $eI\tau/2k_BT$)" reads as two competing answers. Say which one an exam expects, and when.

## D. Layout and rendering

- **D1 [verified] Broken badge on page 24 (note 03 p1).** The badge contains maths; the rule `.badges span` (`style.css:25`) applies the badge border and padding to every nested KaTeX `<span>`, producing overlapping boxes. Fix the selector to `.badges > span` (cures it everywhere), or remove maths from the badge.
- **D2 [verified] Box titles in capitals mangle maths.** `.box > .bt { text-transform: uppercase }` (`style.css:50`) prints "$k=n\pi/a$" as "K=NΠ/A" (03 p5) and "between $x$ and $x+dx$" as "X AND X+DX" (05 §4). Also affects 02 "Symmetry argument for $A=\pm B$". Either remove maths from titles or exempt `.katex` from the transform.
- **D3 Orphan pages.** Page 42 (end of 04) and page 113 (end of 11) contain only the tag legend. Page 7 (00) holds three bullets, page 57 (06) four table rows, and pages 88, 101 and 124 are under a third full. Let the legend follow the summary table directly, or tighten the preceding page.
- **D4 Half-empty first pages.** On pages 24 (03) and 79 (09) a large figure or box was pushed to the next page, leaving about half the page blank.
- **D5 Stranded headers.** 08 p77 and 09 p84: the "Formula summary" heading and table header row sit at the foot of the page with the rows overleaf. Add `break-inside: avoid` on the heading and the first row, or force a break.
- **D6 Minor.** 07 p64: the $V_{br}$ result is split from its skeleton box. 11 p104: the (15.3)/(15.4) `.cols` boxes have very narrow note columns that wrap heavily. 03: the $v(k)$, $m^*(k)$ figure at 50 % width makes the $m^*$ divergence hard to read.

## E. Tagging (minor)

- 07 §9: $\lambda[\text{nm}]=1240/E[\text{eV}]$ is tagged ON SHEET in 07 (as a rearrangement of $E=\hbar\omega$), while 13 says "not printed; derive from $h,c,e$" and 00 lists it under MEMORISE. Defensible either way, but make the three notes agree.
- 03: ON SHEET for the plane wave $\psi=Ae^{j\mathbf k\cdot\mathbf r}$ and $2a=n\lambda$ is defensible only as a one-line consequence of the TISE and Bragg; acceptable.

## F. What was checked and found correct

The physics is in good shape: no sign or factor errors were found in notes 03, 04, 05, 06, 10 or 11. All these worked examples recompute correctly: Mg $E_F$; Al; Bragg; Hall; Haynes–Shockley; 2026 Q1 p-n; Examples 4 Q5 and Q6; 14.B; 15.A/B; 16.A; HBT; 2025 and 2026 Schottky; 2024 MOS; and $C'_{FB}=0.72C'_{ox}$. Figures with correct physics: band diagrams ($E_F$ flat in equilibrium, split under bias, positive side down), $\rho$–$\mathcal{E}$–$V$ (including $V(0)=V_{bi}/3$ and the $\varepsilon_{ox}/\varepsilon_s$ field jump), C–V (LF, HF, deep depletion), MOSFET output and transfer curves, JFET pinch-off, BJT mode profiles and HBT bands. Typical values in notes 00 and 13 also check out ($E_1=0.376$ eV nm², $\lambda=1.23$ nm/√V, $L_D=41$ nm, $\phi_{fp}=0.36$ V, $A^*=1.2\times10^6$ A m⁻² K⁻², $E_{Fi}$ shift −13 meV).
