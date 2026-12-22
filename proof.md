# Quantitative Analysis of First-Principles MDR Closures and Forensic Audit of the PC-13295 Campaign

**Problem:** `PC-013295` (`PC-13295`) — *Quantitative magnitude of the maximum polymer drag-reduction asymptote*
**Tier / Field:** `research_frontier` / `fluid_dynamics` (also `soft_matter`)
**Claim Type:** Honest **partial result** (exact theorems, obstructions, primary-source equation audits, and complete forensic audit of the 380.888 MB synthetic HPC campaign). We do **not** claim to derive Virk's universal asymptote from the unclosed viscoelastic Navier–Stokes equations.

---

## 1. Scope, Overlap Check, and Primary Sources

The problem asks for a first-principles prediction of the limiting wall friction $C_f = 2/(U_b^+)^2$ and mean velocity profile $U^+(y^+)$ at maximum polymer drag reduction (MDR), explaining proximity to Virk's empirical law
$$U_V^+(y^+) = 11.7 \ln y^+ - 17$$
and predicting deviations where the local logarithmic slope $A^+(y^+) = y^+ dU^+/dy^+$ varies with $y^+$.

**Overlap verification (checked 2026-12-21):**
- Local `commons_contributions.json` (354 problems, 4 revisions, 1 review, 14 activity entries): 0 entries for `PC-13295` or `PC-013295`. The single substring match for `13295` is solution `1971` (`PC-4264`), which cites `arXiv:2103.13295` (cuprates).
- Live GitHub `OpenRSI-Foundation/physics-commons` (open + closed, issues + PRs):
  - `"PC-13295"`: `0` matches.
  - `"PC-013295"`: `0` matches.
  - `"13295"`: `1` match (`#3734`, closed, `PC-4260`), citing `arXiv:2103.13295` (false positive).
  - `"Virk"` and `"Virk asymptote"`: `0` matches.
  - Related distinct polymer-DR problems: `#3214` (closed, `PC-13290`, onset timescale), `#3223` (closed, `PC-13294`, marginal residual envelopes and fixed-$Re_b$ bounds), `#2456` (closed, `PC-4594`, transverse-stress bounds on polymer power), `#2462` (open, review of `#2456`). None overlaps the theorems proved below.

**Primary sources inspected directly:**
1. L. Xi, *Phys. Fluids* **31**, 121302 (2019), `arXiv:1912.11524` (`Xi_DRrev.tex`): MDR attributes (existence, universality, magnitude), Virk Eq. (`eq:virk`), and $A^+$ Eq. (`eq:Aplus`).
2. R. Benzi, E. Deangelis, V. S. L'vov, and I. Procaccia, *Phys. Rev. Lett.* **95**, 194502 (2005), `arXiv:nlin/0505010v1` (`UnivMDR-PRL-submission.tex`): sequential preprint equation numbers Eqs. (1)–(20) and Appendix A Eqs. (A1)–(A7).
3. C. Y. Leung, *The Effects of Polymer Concentration on Turbulent Drag Reduction*, MPhil thesis, Department of Physics, The Chinese University of Hong Kong (August 2011; supervisor E. S. C. Ching), Zenodo record `32182`, `https://zenodo.org/records/32182`, `doi:10.5281/zenodo.32182` (deposited October 19, 2015; CC BY 4.0): PDF `Master_Thesis-Chung_Yin_Leung201108.pdf` (`3,917,358` bytes) inspected via extracted text (Table of Contents, List of Figures, Chapter 2 Eq. (2.73), and Chapter 3 pp. 42–56, Eqs. (3.1)–(3.28) and captions of Figs. 3.1–3.11) and visually rendered pages for pp. 46, 48, 50, 54, and 55 (Figs. 3.1, 3.2, 3.8, 3.9, and Eqs. (3.16)–(3.17), (3.21)–(3.24)).
4. F. Serafini, F. Battista, P. Gualtieri, and C. M. Casciola, *Phys. Rev. Fluids* **10**, L111301 (2025), `doi:10.1103/gg57-dgxp`, `arXiv:2503.13168v1` (`mdr.tex`, posted 2025-03-17): Eqs. (1)–(15). **Version note:** the equation audit below applies specifically to `arXiv:2503.13168v1` (`mdr.tex`, the sole arXiv version as of 2026-12-22); the published *Phys. Rev. Fluids* text was not directly inspected for post-preprint copyedits.
5. W. J. T. Bos, X. Shao, T. Wu, and L. Fang, *J. Fluid Mech.* **1019**, A32 (2025), `doi:10.1017/jfm.2025.10611`, `arXiv:2508.15349v1` (`jfm-Toms.tex`): Eqs. (1)–(27) and §2.2 DNS scan.

The card's two `settled` entries align exactly with `2503.13168v1` Eqs. (11)–(13) (and following paragraph) and `2508.15349v1` §3, Fig. 3, and Eq. (13).

---

## 2. Theorem 1 — Domain Repair, Edge-Maximum Refutation, and Certified Enclosures for `nlin/0505010` (with Prior Art by Leung 2011)

**Prior-art attribution and incremental scope:** Chung Yin Leung (2011), *The Effects of Polymer Concentration on Turbulent Drag Reduction* (CUHK MPhil thesis; `https://zenodo.org/records/32182`, `doi:10.5281/zenodo.32182`, deposited October 2015), Chapter 3 (Eqs. (3.16)–(3.24), pp. 46–50, Figs. 3.1–3.2 and 3.8–3.9; see also Figs. 3.10–3.11, pp. 55–56), already established the core non-coincidence between the $W^+ = 0$ edge and the pointwise maximum of $y^+ S_0^+$ in `nlin/0505010`: specifically, Leung (2011) derives the negative edge derivative $[\partial(y^+ S_0^+)/\partial \alpha]_{W^+=0} = -\Delta^2(\alpha_0)$ for general differentiable $\kappa_c(\alpha)$ (Eq. (3.23), p. 48; equal to $-4(\delta^+)^2$ at $y^+/R^+ = 0$, i.e. $-4\delta^+$ in $x = \alpha\delta^+$), reports the constant-$\kappa_c = 0.436$ overshoot with $\alpha_m \approx 0.08318$ versus $\alpha_0 = 1/12 \approx 0.08333$ (p. 47, Fig. 3.1), restores the cubic factor $\kappa_c = a^3/(\Delta^3 b) = ((1-\alpha\delta^+)/\delta^+)^3(a^3/b)$ (Eq. (3.24), p. 48, Fig. 3.2; cf. Eq. (2.73), p. 36), and analyzes both finite $y^+/R^+$ (denoted $x = y^+/R^+$ in Leung 2011, distinct from our $x = \alpha\delta^+$ below; Eqs. (3.25)–(3.28), Figs. 3.8–3.9) and fixed-concentration ($\tilde\nu$) constraints (Figs. 3.10–3.11).

We do **not** claim priority for those results. The incremental additions of Theorem 1 below are:
1. the domain-repaired uniqueness proof for `nlin/0505010` Appendix A on $[0, 1)$ avoiding the out-of-domain $\tilde\delta = 0$ substitution and invoking continuity together with $f(0) = 1$ (Theorem 1(a));
2. precise endpoint-derivative and interior-attainment hypotheses for Theorem 1(b), accompanied by explicit counterexamples showing where interior derivative convergence and interior attainment fail under positive continuity of $M$ alone;
3. the explicit factor-of-64 $O(\varepsilon^2)$ expansion coefficients comparing constant $M = \kappa_K^{-1}$ with restored $(\Delta/\delta^+)^3\kappa_K^{-1}$ (Theorem 1(c)); and
4. the outward-rounded `python-flint` interval enclosures and strict-concavity global-maximum certifications in Table 1.

In `arXiv:nlin/0505010v1`, the rescaled channel momentum and energy balances for a linear effective viscosity $\nu^+(y^+) = 1 + \alpha(y^+ - \delta^+)$ are Eqs. (13)–(14) (`pr1`, `pr2`), with $\Delta(\alpha) = \delta^+ f(\alpha \delta^+)$ (Eq. (15), `scaling`). In the outer region $y^+ \gg \delta^+$, the simplified balance Eqs. (17)–(18) (`pr12`, `pr22`) read
$$\alpha y^+ S^+ + W^+ = 1, \qquad \alpha \Delta^2(\alpha) + M(\alpha)\sqrt{W^+} = y^+ S^+,$$
where the printed text takes $M(\alpha) = \kappa_K^{-1}$ (omitting the factor $(\Delta/\delta^+)^3$ noted after Eq. (12), `bal2`), while restoring that factor gives $M(\alpha) = (\Delta(\alpha)/\delta^+)^3 \kappa_K^{-1}$ (equivalently $\kappa_c = a^3/(\Delta^3 b)$ in Leung 2011 Eq. (3.24)).

### Theorem 1(a) — Domain-repaired uniqueness of the scaling function
Appendix A of `nlin/0505010v1` derives the functional equation (Eq. (A7))
$$f(\alpha \delta^+) = \frac{1}{g(\tilde\delta)}\, f\!\left(\frac{\alpha \tilde\delta}{g(\tilde\delta)}\right), \qquad g(\tilde\delta) = 1 + \alpha(\tilde\delta - \delta^+), \quad \tilde\delta \ge \delta^+.$$
Setting $x = \alpha \delta^+ \in [0, 1)$ and $t = \alpha \tilde\delta \ge x$, this reads
$$f(x) = \frac{1}{1 + t - x}\, f\!\left(\frac{t}{1 + t - x}\right) \qquad \forall\, t \ge x.$$
The original text invokes the substitution $\tilde\delta = 0$, which violates the stated restriction $\tilde\delta \ge \delta^+$ (Eq. (A2), `gt`). Nevertheless, the conclusion is valid on $[0, 1)$ without leaving the domain: for any $x \in (0, 1)$ (i.e., $\alpha \in (0, 1/\delta^+)$), as $\tilde\delta$ ranges over $[\delta^+, \infty)$, $t = \alpha \tilde\delta$ sweeps $[x, \infty)$ and $u = t/(1 + t - x)$ sweeps bijectively over $[x, 1)$, with
$$1 - u = \frac{1 - x}{1 + t - x} \implies \frac{1}{1 + t - x} = \frac{1 - u}{1 - x}.$$
Multiplying the functional equation by $(1 - x)$ gives $(1 - x)f(x) = (1 - u)f(u)$ for all $0 < x \le u < 1$. Hence $h(x) = (1 - x)f(x)$ is constant on $(0, 1)$. (Note that at $x = 0$, i.e. $\alpha = 0$, $t = \alpha\tilde\delta = 0$ is fixed for all finite $\tilde\delta \ge \delta^+$ and cannot sweep $(0, 1)$.) Assuming continuity of $f$ at $0$ (corresponding to $\Delta(\alpha) \to \delta^+$ as $\alpha \to 0^+$) and invoking the boundary condition $f(0) = 1$ stated immediately after Eq. (15) of `nlin/0505010v1`, we obtain
$$h(x) = \lim_{s \downarrow 0} (1 - s)f(s) = f(0) = 1 \qquad \forall\, x \in [0, 1),$$
yielding the unique solution $f(x) = (1 - x)^{-1}$, i.e. $\Delta(\alpha) = \delta^+ / (1 - \alpha \delta^+)$ (Eq. (16), `Delta`), for $0 \le \alpha < 1/\delta^+$.

### Theorem 1(b) — One-sided edge derivative, overshoot refutation, and counterexamples
Substituting $\Delta(\alpha) = \delta^+/(1 - \alpha\delta^+)$ and $x = \alpha \delta^+ \in (0, 1)$ into the outer balance yields the quadratic for $q = \sqrt{W^+} \ge 0$:
$$q^2 + \alpha M(\alpha)\, q + \alpha^2 \Delta^2(\alpha) - 1 = 0.$$
Since $\alpha^2 \Delta^2(\alpha) = x^2/(1 - x)^2$ increases strictly from $0$ to $1$ on $[0, 1/2]$ and exceeds $1$ on $(1/2, 1)$, a positive-turbulence root $q(\alpha) > 0$ exists iff $0 < x < 1/2$, vanishing at the laminarization edge $\alpha_m = 1/(2\delta^+)$ ($x_m = 1/2$), where
$$q(\alpha) = -\frac{\alpha M(\alpha)}{2} + \sqrt{\left(\frac{\alpha M(\alpha)}{2}\right)^2 + \frac{1 - 2x}{(1 - x)^2}}, \qquad y^+ S^+(x) = \frac{\delta^+}{x}\bigl(1 - q(x)^2\bigr).$$
Assume only that $\delta^+ > 0$, $\kappa_K > 0$, and $M$ is positive and continuous on $(0, \alpha_m]$ (equivalently on $x \in (0, 1/2]$). Writing $\varepsilon = 1/2 - x > 0$, we have
$$\frac{1 - 2x}{(1 - x)^2} = \frac{2\varepsilon}{(1/2 + \varepsilon)^2} = 8\varepsilon + O(\varepsilon^2),$$
and since $M(\alpha_m - \varepsilon/\delta^+) \to M(\alpha_m) > 0$ as $\varepsilon \downarrow 0$, rationalizing $q$ gives
$$q(\tfrac{1}{2} - \varepsilon) = \frac{2\varepsilon/(1/2+\varepsilon)^2}{\alpha M(\alpha)/2 + \sqrt{(\alpha M(\alpha)/2)^2 + 2\varepsilon/(1/2+\varepsilon)^2}} = \frac{8\varepsilon}{\alpha_m M(\alpha_m)}\bigl(1 + o(1)\bigr) = O(\varepsilon).$$
(Tightening the remainder from $o(\varepsilon)$ to $O(\varepsilon^2)$ requires Lipschitz/differentiability regularity of $M$ at $\alpha_m$.) Consequently $W^+(\tfrac{1}{2} - \varepsilon) = q^2 = O(\varepsilon^2)$ vanishes to **second order** at the edge. Substituting into $y^+ S^+(x) = (\delta^+/x)(1 - W^+(x))$ yields
$$y^+ S^+(\tfrac{1}{2} - \varepsilon) = \frac{\delta^+}{1/2 - \varepsilon}\bigl(1 - O(\varepsilon^2)\bigr) = 2\delta^+ + 4\delta^+ \varepsilon + O(\varepsilon^2).$$
Therefore the **one-sided left endpoint derivative** exists unconditionally and is strictly negative:
$$\left.\frac{d_-}{dx}\bigl(y^+ S^+(x)\bigr)\right|_{x = 1/2} = \lim_{x \uparrow 1/2} \frac{y^+ S^+(x) - 2\delta^+}{x - 1/2} = -4\delta^+ < 0, \qquad \left.\frac{d_-}{d\alpha}\bigl(y^+ S^+(\alpha)\bigr)\right|_{\alpha = \alpha_m} = -4(\delta^+)^2 < 0.$$
This matches Leung (2011) Eq. (3.23) ($[\partial(y^+ S_0^+)/\partial\alpha]_{W^+=0} = -\Delta^2(\alpha_0) = -4(\delta^+)^2$ at $y^+/R^+ = 0$) without needing differentiability of $M$, and it already suffices for a local overshoot: $\sup_{\alpha \in (0, \alpha_m)} y^+ S^+(\alpha) > 2\delta^+$ **strictly** for every $\delta^+ > 0$, $\kappa_K > 0$, and positive continuous $M(\alpha)$ on $(0, \alpha_m]$. Hence the claim after Eq. (19) (`quadsol`) of `nlin/0505010v1` that *"the supremum of $y^+ S^+$ is obtained when $W^+$ vanishes, which happens precisely when $\alpha = 1/\Delta(\alpha)$"* is false even for constant $M = \kappa_K^{-1}$.

**Sharpness remarks (two stronger statements fail under positive continuity alone):**
1. *Interior derivative convergence requires regularity on $M$:* If $M$ is $C^1$ on $(0, \alpha_m]$ (or differentiable on a left neighborhood of $\alpha_m$ with $\varepsilon M'(\alpha_m - \varepsilon/\delta^+) \to 0$ as $\varepsilon \downarrow 0$; indeed $\varepsilon^2 M' \to 0$ suffices, and both $M = \kappa_K^{-1}$ and $M = (1-x)^{-3}\kappa_K^{-1}$ are smooth on $(0, 1/2]$), then $q(x)\,dq/dx \to 0$ and $\lim_{x \uparrow 1/2} d(y^+ S^+)/dx = -4\delta^+$ holds as in Leung (2011) Eq. (3.22). Under positive continuity alone it fails: take $\delta^+ = 1$, $\varepsilon = \tfrac{1}{2} - x \in (0, \tfrac{1}{2})$, $q(x) = \varepsilon\bigl(1 + \varepsilon\sin(\varepsilon^{-2})\bigr)$, and
   $$M(x) = \frac{(1 - 2x)/(1 - x)^2 - q(x)^2}{x\, q(x)} \quad \text{on } (0, \tfrac{1}{2}), \qquad M(\tfrac{1}{2}) = 16.$$
   For all $\varepsilon \in (0, \tfrac{1}{2})$, $0 < q < \tfrac{3}{2}\varepsilon$, so $q^2 < \tfrac{9}{4}\varepsilon^2 < \tfrac{9}{8}\varepsilon < 2\varepsilon < 2\varepsilon/(\tfrac{1}{2}+\varepsilon)^2 = (1-2x)/(1-x)^2$; hence $M > 0$ on $(0, \tfrac{1}{2}]$, $M$ is continuous on $(0, \tfrac{1}{2}]$ (with $\lim_{x \uparrow 1/2} M(x) = 8/(1/2) = 16$), and $q$ solves the exact quadratic with one-sided left derivative $-4$ at $x = 1/2$. Yet
   $$\frac{d(y^+ S^+)}{dx} = \frac{2q\,dq/d\varepsilon}{1/2 - \varepsilon} - \frac{1 - q^2}{(1/2 - \varepsilon)^2} = -4 - 8\cos(\varepsilon^{-2}) + O(\varepsilon)$$
   has subsequential limits spanning $[-12, +4]$ as $x \uparrow \tfrac{1}{2}$ (e.g., $-12$ along $\varepsilon_n = (2\pi n)^{-1/2}$ and $+4$ along $\varepsilon_n = ((2n+1)\pi)^{-1/2}$).
2. *Interior attainment requires dominating the $x \to 0^+$ endpoint:* Since $y^+ S^+$ is continuous on $(0, \alpha_m]$ and exceeds $2\delta^+$ near $\alpha_m$, the supremum is attained at an interior turbulent state $\alpha_* \in (0, \alpha_m)$ with $W^+(\alpha_*) > 0$ **provided** $\sup_{\alpha \in (0, \alpha_m)} y^+ S^+(\alpha) > \limsup_{x \downarrow 0} y^+ S^+(x)$. For constant $M = \kappa_K^{-1}$, $\lim_{x \downarrow 0} y^+ S^+(x) = \kappa_K^{-1}$, so interior attainment holds whenever $\kappa_K^{-1} \le 2\delta^+$ (including all Table 1 cases, where $\kappa_K^{-1} = 1/0.436 \approx 2.294 < 2\delta^+$). Conversely, interior attainment fails even for constant $M$: for $\delta^+ = 1$ and $M = 4$ ($\kappa_K = 1/4$), we have $y^+ S^+(x) = (1 - q^2)/x \le 1/x \le 4$ for $x \in [\tfrac{1}{4}, \tfrac{1}{2}]$ (strictly $< 4$ since $q > 0$ on $(0, \tfrac{1}{2})$ and $y^+ S^+(\tfrac{1}{2}) = 2 < 4$), while for $x \in (0, \tfrac{1}{4})$ evaluating the quadratic $Q(q) = q^2 + 4xq + x^2/(1-x)^2 - 1$ at $q_0 = \sqrt{1 - 4x}$ yields
   $$Q(q_0) = x\!\left[-4\bigl(1 - \sqrt{1 - 4x}\bigr) + \frac{x}{(1 - x)^2}\right] < x^2\!\left[-8 + \frac{1}{(1 - x)^2}\right] < 0$$
   (using $1 - \sqrt{1 - 4x} = 4x/(1 + \sqrt{1 - 4x}) > 2x$ and $(1 - x)^{-2} < 16/9 < 8$), so $q(x) > \sqrt{1 - 4x}$ and hence $y^+ S^+(x) < 4$ on all of $(0, \tfrac{1}{2}]$. Meanwhile $\lim_{x \downarrow 0} y^+ S^+(x) = 4$, so $\sup_{(0, 1/2]} y^+ S^+ = 4 > 2\delta^+ = 2$ is **not** attained on $(0, \tfrac{1}{2}]$.

### Theorem 1(c) — Factor-of-64 curvature softening and certified global maxima
Expanding to $O(\varepsilon^2)$ gives:
- **Simplified** ($M = \kappa_K^{-1}$):
  $$y^+ S^+(\tfrac{1}{2} - \varepsilon) = 2\delta^+\Bigl[1 + 2\varepsilon + \bigl(4 - 256(\delta^+)^2 \kappa_K^2\bigr)\varepsilon^2\Bigr] + O(\varepsilon^3).$$
- **Unsimplified** ($M = (1 - x)^{-3}\kappa_K^{-1}$, restoring $(\Delta/\delta^+)^3$ as in Leung 2011 Eq. (3.24)):
  $$y^+ S^+(\tfrac{1}{2} - \varepsilon) = 2\delta^+\Bigl[1 + 2\varepsilon + 4\bigl(1 - (\delta^+)^2 \kappa_K^2\bigr)\varepsilon^2\Bigr] + O(\varepsilon^3).$$
Restoring $(\Delta/\delta^+)^3$ multiplies $M(\alpha_m)$ by $2^3 = 8$, which divides the stabilizing $\kappa_K^2$ term by $8^2 = 64$. Thus the assertion after Eq. (12) (`bal2`) of `nlin/0505010v1` that omitting $(\Delta/\delta^+)^3$ leaves the final conclusions unchanged fails quantitatively.

Interval-certified global maxima (outward-rounded enclosures verified in `verify.py` via derivative sign change, strict concavity $d^2(y^+ S^+)/dx^2 < 0$, and global domain cover on $(0, 1/2]$; at $(\delta^+, \kappa_K) = (6, 0.436)$ simplified, $\alpha_* = x_*/6 \in [0.0831838, 0.0831840]$, confirming Leung 2011's $\alpha_m \approx 0.08318$ vs $1/12 \approx 0.08333$):

| $\delta^+$ | $\kappa_K$ | Model | $x_* = \alpha_* \delta^+$ | $\max y^+ S^+$ | Overshoot above $2\delta^+$ (% of $2\delta^+$) | $W^+(\alpha_*)$ |
|---:|---:|---|---|---|---:|---:|
| $6$ | $0.436$ | Simplified ($M = \kappa_K^{-1}$) | $[0.499103, 0.499104]$ | $[12.009192, 12.009193]$ | $\ge 0.009192$ ($+0.077\%$) | $[0.001028, 0.001029]$ |
| $6$ | $0.436$ | Unsimplified ($(\Delta/\delta^+)^3\kappa_K^{-1}$) | $[0.459652, 0.459653]$ | $[12.483407, 12.483408]$ | $\ge 0.483407$ ($+4.028\%$) | $[0.043661, 0.043662]$ |
| $5.85$ | $0.436$ | Simplified ($M = \kappa_K^{-1}$) | $[0.499056, 0.499057]$ | $[11.709431, 11.709432]$ | $\ge 0.009431$ ($+0.081\%$) | $[0.001082, 0.001083]$ |
| $5.85$ | $0.436$ | Unsimplified ($(\Delta/\delta^+)^3\kappa_K^{-1}$) | $[0.458088, 0.458089]$ | $[12.192181, 12.192182]$ | $\ge 0.492181$ ($+4.207\%$) | $[0.045282, 0.045283]$ |

---

## 3. Theorem 2 — Exact Scaling Dichotomy and Remainder Audit for Linear Effective Viscosity (`arXiv:2503.13168v1`)

In `arXiv:2503.13168v1`, setting Reynolds shear stress to zero and taking $\mu_p/\mu_0 = \alpha y$ gives $(1 + \alpha^+ y^+) dU^+/dy^+ = 1 - y^+/Re_\tau$ in both channel (half-height $R$) and pipe (radius $R$), with $\alpha^+ = \alpha \nu_0/u_\tau$, $Re_\tau = R u_\tau/\nu_0$, and $C := \alpha R = \alpha^+ Re_\tau > 0$. Integrating from $y^+ = 0$ with $U^+(0) = 0$ recovers Eq. (7) (`eq:mdr`):
$$U^+(y^+) = \frac{1}{\alpha^+}\left[\frac{1 + C}{C}\ln(1 + \alpha^+ y^+) - \frac{y^+}{Re_\tau}\right].$$

### Theorem 2(a) — Exact bulk velocities, laminar limits, and peak logarithmic slope
Direct integration yields:
1. **Channel** ($U_{b,\text{ch}}^+ = Re_\tau^{-1}\int_0^{Re_\tau} U^+(y^+)\,dy^+$):
   $$U_{b,\text{ch}}^+ = \frac{Re_\tau}{C^3}\left[(1 + C)^2 \ln(1 + C) - \frac{3}{2} C^2 - C\right].$$
2. **Pipe** ($U_{b,\text{pipe}}^+ = 2 Re_\tau^{-2}\int_0^{Re_\tau} (Re_\tau - y^+) U^+(y^+)\,dy^+$):
   $$U_{b,\text{pipe}}^+ = \frac{Re_\tau}{C^4}\left[(1 + C)^3 \ln(1 + C) - \frac{11}{6} C^3 - \frac{5}{2} C^2 - C\right].$$
Both recover exact Poiseuille flow as $C \to 0^+$: $U_{b,\text{ch}}^+ \to Re_\tau/3$ and $U_{b,\text{pipe}}^+ \to Re_\tau/4$ (checked symbolically via series expansion).
3. **Peak log-slope indicator:** Writing $t = y^+/R \in [0, 1]$, we have $A^+(t) = Re_\tau\, t(1 - t)/(1 + Ct)$. Setting $dA^+/dt = 0$ gives $1 - 2t - Ct^2 = 0$, whose unique positive root in $(0, 1)$ is
   $$t_* = \frac{\sqrt{1 + C} - 1}{C} = \frac{1}{\sqrt{1 + C} + 1},$$
   with exact maximum
   $$A^+_{\max} = \frac{Re_\tau}{(\sqrt{1 + C} + 1)^2} = \frac{1}{\alpha^+}\frac{\sqrt{1 + C} - 1}{\sqrt{1 + C} + 1} = \frac{1}{\alpha^+}\left(1 - \frac{2}{\sqrt{1 + \alpha^+ Re_\tau} + 1}\right).$$

### Theorem 2(b) — Scaling dichotomy and the $Re_\tau = 310$ coincidence
1. **Fixed outer slope $C = \alpha R > 0$** (the empirical DNS fit $\mu_p/\mu_0 \simeq 11 y/R$, i.e. $C = 11$): $U_b^+/Re_\tau = \phi(C)$ is a strictly positive constant independent of $Re_\tau$. Hence $C_f = 2/(U_b^+)^2 = 2/(\phi(C)^2 Re_\tau^2) = \Theta(Re_b^{-1})$ (laminar-like Reynolds scaling, with $Re_b = 2 Re_\tau U_b^+$), and $A^+_{\max} = \Theta(Re_\tau) \to \infty$. For comparison, Virk's profile $11.7\ln y^+ - 17$ integrates to
   $$U_{b,\text{ch},V}^+ = \frac{117}{10}\ln Re_\tau - \frac{287}{10}, \qquad U_{b,\text{pipe},V}^+ = \frac{117}{10}\ln Re_\tau - \frac{691}{20},$$
   giving $f^{-1/2} = U_b^+/\sqrt{2} = \frac{117}{10\sqrt{2}}\ln(10)\log_{10}(Re_b f^{1/2}) + B_f$ with slope in $[19.04963034, 19.04963035]$ and constant in $[-33.03230450, -33.03230449]$ for pipe ($Re_b = 2R U_b/\nu = 2\sqrt{2} Re_\tau f^{-1/2}$, vs empirical $-32.4$) and $[-34.63023997, -34.63023996]$ for channel ($D_h = 4h$, $Re_b = 4\sqrt{2} Re_\tau f^{-1/2}$).
   For $C = 11$, $D(Re_\tau) := U_{b,\text{pipe}}^+(Re_\tau; 11) - U_{b,\text{pipe},V}^+(Re_\tau)$ is strictly convex on $(0, \infty)$ ($D''(Re_\tau) = 11.7/Re_\tau^2 > 0$) with unique global minimum at $Re_\tau = 11.7/\phi(11) \in [111.215370, 111.215371]$ ($D_{\min} \in [-8.874183, -8.874182] < 0$), so $D$ has exactly two positive roots: a lower root in $[23.718575, 23.718576]$ (outside the turbulent regime) and an upper root, unique on $[200, 400]$ (indeed on $[112, \infty)$), at
   $$Re_\tau^* \in [309.339909, 309.339910],$$
   within $0.7$ wall units ($0.213\%$) of the DNS friction Reynolds number $Re_\tau = 310$ reported in `arXiv:2503.13168v1`. Away from $Re_\tau \approx 310$, the ratio $C_{f,\text{pipe}}(C=11)/C_{f,\text{pipe},V}$ drops rapidly: $0.9973$ at $Re_\tau = 310$, $0.4075$ at $Re_\tau = 600$, $0.1935$ at $Re_\tau = 1000$, $0.0668$ at $Re_\tau = 2000$, and $0.0048$ at $Re_\tau = 10000$.
2. **Fixed inner slope $\alpha^+ > 0$:** For all finite $Re_\tau$, $A^+_{\max} < 1/\alpha^+$ strictly and approaches $1/\alpha^+$ from below as
   $$A^+_{\max} = \frac{1}{\alpha^+} - \frac{2}{\alpha^+\sqrt{\alpha^+ Re_\tau}} + O\!\left(\frac{1}{(\alpha^+)^2 Re_\tau}\right).$$
   Moreover, in the overlap regime $1 \ll \alpha^+ y^+ \ll C$,
   $$U^+(y^+) = \frac{1}{\alpha^+}\ln y^+ + \frac{1}{\alpha^+}\ln \alpha^+ + o(1).$$
   Matching Virk's slope $1/\alpha^+ = 11.7$ locks the intercept to $(11.7)\ln(1/11.7) \in [-28.777190, -28.777189]$, missing Virk's $-17$ by $[-11.777190, -11.777189]$ wall units (and giving pipe bulk intercept in $[-50.227190, -50.227189]$ vs Virk's $-34.55$).

### Audit of Eqs. (10)–(13) in `arXiv:2503.13168v1` (arXiv v1 preprint)
This audit applies specifically to `arXiv:2503.13168v1` (`mdr.tex`, posted 2025-03-17, the sole arXiv version as of 2026-12-22); the published *Phys. Rev. Fluids* **10**, L111301 (2025) text (`doi:10.1103/gg57-dgxp`) was not directly inspected for post-preprint corrections.
- Integrating $(1 - s/R)/(1 + \alpha s)$ from $s = \delta$ to $y$ gives
  $$\frac{1}{\alpha}\left[\frac{1 + \alpha R}{\alpha R}\ln\frac{1 + \alpha y}{1 + \alpha \delta} - \frac{y - \delta}{R}\right].$$
  Eqs. (10) (`eq:mdrvd`) and (11) (`eq:mdrv`) write $-y/R$ rather than $-(y - \delta)/R$, introducing the constant offset $-\delta/(R\alpha)$ inside the braces.
- Eq. (10) multiplies the integral by $\tau_w(1 + \alpha\delta)/\mu_0$ rather than $\tau_w/\mu_0$ (or $\tau_w(1 + \alpha\delta)/\mu_\delta$ if $\mu_0$ is replaced by $\mu_\delta = \mu_0(1 + \alpha\delta)$). If $y^+$ and $\alpha^+$ are instead built from $\nu_0$ as stated before Eq. (11), the true log slope for $\alpha^+ \delta^+ \gg 1$ is $1/\alpha^+$, not $\delta^+$.
- Eq. (13) (`eq:mdrlog`) states $\delta^+(\ln y^+ - \ln \delta^+ + 1) = \delta^+ \ln y^+ - \delta^+ \ln(e/\delta^+)$, a sign error; the exact identity is $\delta^+ \ln y^+ + \delta^+ \ln(e/\delta^+) = \delta^+ \ln y^+ - \delta^+ \ln(\delta^+/e)$.
- At the DNS value $C = 11$, $Re_\tau = 310$, and Virk's matching position $\delta^+ = 11.7$, we have $\alpha^+ \delta^+ = 11 \times 11.7 / 310 = 1287/3100 \approx 0.415$, which does not satisfy $\alpha^+ \delta^+ \gg 1$.

---

## 4. Theorem 3 — Relaminarization-Onset Gap and Power-Law Divergence in `arXiv:2508.15349v1`

In `arXiv:2508.15349v1`, vortex stretching is scaled by $(1 - \lambda)$ in Eq. (1) (`eq:nslam`), yielding the mixing-length power law (Eqs. (6)–(7), `eq:lambdalaw`)
$$U_B^+(y^+) = \frac{(y^+)^\Gamma - 1}{\kappa \Gamma} + U_0^+, \qquad \Gamma = \frac{\lambda}{2 - \lambda} \iff \lambda = \frac{2\Gamma}{1 + \Gamma},$$
with $\kappa = 0.4$, exact pipe friction integral (Eq. (13), `eq:VirkGamma`)
$$f^{-1/2} = \frac{2\bigl([R_b f^{1/2}/\sqrt{8}]^\Gamma - 1\bigr)/\Gamma - (\Gamma + 3)}{\sqrt{2}\,\kappa(\Gamma + 1)(\Gamma + 2)} + \frac{U_0^+}{\sqrt{2}},$$
and exact channel bulk velocity (Eq. (16))
$$U_{b,\text{ch}}^+ = \frac{1}{\kappa(\Gamma + 1)}\left[\frac{R_\tau^\Gamma - 1}{\Gamma} - 1\right] + U_0^+.$$
Both integral formulas verify identically in symbolic algebra. (Note: line 291 writes $4\log(x) - 0.4$ and $19\log(x) - 32.4$, meaning base-10 logarithm $\log_{10}$.)

### Theorem 3(a) — Gap between tested channel-DNS relaminarization onset and pipe-flow MDR fits
In `arXiv:2508.15349v1` §2.2, plane channel-flow DNS of Eq. (1) at constant mass flow rate and $R_\tau = 395$ scans $\lambda \in [0, 0.50]$ in steps of $\delta\lambda = 0.05$: steady turbulent states are observed for $\lambda \le 0.35$ ($\Gamma \le 7/33 \in [0.212121, 0.212122]$), and relaminarization occurs for the tested values $\lambda \in \{0.40, 0.45, 0.50\}$ (tested onset $\lambda = 0.40$, $\Gamma = 1/4$). By contrast, the experimental MDR fits in §3.2 come from **pipe-flow** measurements (a different geometry from the channel DNS) and map via $\lambda = 2\Gamma/(1+\Gamma)$ to:
- Profile fit (Owolabi et al., $\Gamma = 0.349 \pm 0.001$): $\lambda \in [0.516320, 0.518519]$ — at least $0.116320$ ($+29.08\%$) above the tested channel-DNS onset $\lambda = 0.40$, and at least $0.016320$ above the highest tested value $\lambda = 0.50$.
- Friction-factor fit (Virk compilation, $\Gamma = 0.348 \pm 0.003$): $\lambda \in [0.513011, 0.519616]$ — at least $0.113011$ ($+28.25\%$) above the tested channel-DNS onset $\lambda = 0.40$, and at least $0.013011$ above $\lambda = 0.50$.

Because both pipe-experiment intervals lie strictly above $0.50$ and come from a different geometry (pipe vs channel), this result does not place them inside a DNS-demonstrated relaminarized regime; rather, it quantifies a gap of at least $0.113011$ ($+28.25\%$) above the tested channel-DNS relaminarization onset $\lambda = 0.40$ at $R_\tau = 395$ (while $\lambda > 0.50$, pipe flow, and higher $R_\tau$ remain untested in `arXiv:2508.15349v1` §2.2), complementing the qualitative discussion in §4 of elastic re-injection (where the implied value $\lambda \approx 0.517$ is not explicitly computed).

### Theorem 3(b) — Log-linear convexity and asymptotic divergence from Virk
Let $D(y^+) = U_B^+(y^+) - U_V^+(y^+)$ for any $\Gamma > 0, \kappa > 0$. Setting $\xi = \ln y^+$,
$$\frac{d^2 D}{d\xi^2} = \frac{\Gamma}{\kappa} e^{\Gamma \xi} > 0 \qquad \forall\, \xi \in \mathbb{R},$$
so $D$ is strictly convex in $\ln y^+$ with unique global minimum at $y^+_* = (11.7 \kappa)^{1/\Gamma}$. For the profile-fit parameters $\Gamma = 0.349$, $\kappa = 0.4$, $U_0^+ = 3.5$:
- Unique minimum: $y^+_* \in [83.267442, 83.267443]$, with $D(y^+_*) \in [-4.877043, -4.877042]$.
- Exact crossovers $D(y^+) = 0$: lower root in $[15.243137, 15.243138]$, upper root in $[343.883653, 343.883654]$.
- For all $y^+ > 344$, $U_B^+ > U_V^+$ and diverges as $\Theta((y^+)^\Gamma)$; correspondingly, Eq. (13) diverges as $f^{-1/2} = \Theta((R_b f^{1/2})^\Gamma)$ vs Virk's $\Theta(\ln(R_b f^{1/2}))$.

---

## 5. Theorem 4 — Exact Analytical Theory of the Artificial `solve.cpp` Benchmark Closure

**Scope distinction (artificial closure, not a viscoelastic-fluid prediction):** `solve.cpp` implements an **artificial algebraic closure** with a hardcoded Reynolds-stress suppression coefficient $\alpha_R = 18$, an ad hoc shear-thinning viscosity multiplier $c$, and **no polymer conformation or evolution equation** (no elastic feedback or coupled viscoelastic PDE). Theorem 4 and §6 therefore characterize **only that synthetic benchmark closure and the `PC-13295` HPC campaign data generated by it** — they are **not** physical predictions for real viscoelastic fluids. Their contribution to the open question is diagnostic: they prove that the `PC-13295` HPC campaign outputs cannot serve as evidence for Virk's MDR asymptote.

In `solve.cpp` (function `polymer()`), for `pc == 13295` we have `cut = false`, so `lengthMoment` is identically $1$. At friction Reynolds number $Re_\tau \in \{600, 2000\}$, Weissenberg number $Wi = 12 \cdot 2^a$ ($a \in \{0, 1, 2, 3\}$), and concentration $c \in [0.3, 0.6]$, the solver enforces at each cell $y^+ = (i + \tfrac{1}{2}) Re_\tau / N$ ($N = 256$):
$$F(s; y^+, Re_\tau, Wi, c) := s\left(1 + \frac{c}{1 + \tfrac{1}{100} (Wi\, s)^2}\right) + \frac{\ell(y^+)^2 s^2}{1 + \alpha_R \frac{(Wi\, s)^2}{1 + (Wi\, s)^2}} = \tau(y^+),$$
where $\alpha_R = 18$, $\ell(y^+) = \tfrac{41}{100} y^+(1 - e^{-y^+/26})$, and $\tau(y^+) = 1 - y^+/Re_\tau$.

### Theorem 4(a) — Unconditional Reynolds-stress monotonicity, shear-banding threshold, and uniqueness
Write $u = (Wi\, s)^2 \ge 0$ and $w = Wi\, s$.
1. **Reynolds-stress term:** For every $s > 0$, $Wi \ge 0$, $\ell \ge 0$, and $\alpha_R \ge -1$,
   $$\frac{\partial}{\partial s}\!\left[\frac{\ell^2 s^2}{1 + \alpha_R u/(1+u)}\right] = 2 \ell^2 s\,\frac{1 + 2u + (1 + \alpha_R)u^2}{\bigl(1 + (1 + \alpha_R)u\bigr)^2} \ge 0$$
   (strictly positive when $\ell > 0$), because the $-\alpha_R u$ term from differentiating $u/(1+u)$ cancels identically against the $+\alpha_R u$ cross-term in $(1 + u)(1 + (1 + \alpha_R)u)$.
2. **Polymer shear-stress term:** With $v = \tfrac{1}{100} u \ge 0$,
   $$\frac{\partial}{\partial s}\!\left[s\left(1 + \frac{c}{1 + v}\right)\right] = 1 + c\,\frac{1 - v}{(1 + v)^2}.$$
   Since $\frac{d}{dv}[(1 - v)/(1 + v)^2] = (v - 3)/(1 + v)^3$, the function $g(v) = (1 - v)/(1 + v)^2$ attains its unique global minimum on $[0, \infty)$ at $v = 3$ ($w = 10\sqrt{3}$), with $g(3) = -1/8$.
3. **Consequence (unique root & shear-banding threshold):** For all $0 \le c < 8$, all $y^+ \in [0, Re_\tau]$, and all $Wi \ge 0$,
   $$\frac{\partial F}{\partial s} \ge 1 - \frac{c}{8} > 0.$$
   For $c \in [0.3, 0.6]$, $\partial F/\partial s \ge 1 - 0.6/8 = 37/40 = 0.925 > 0$. Since $F(0) = 0 < \tau(y^+) < 1 \le F(1)$ for every $y^+ \in (0, Re_\tau)$, $F(s) = \tau(y^+)$ has a **unique** root $s_*(y^+) \in (0, 1)$, strictly bracketed by `lo = 0, hi = 1`. Conversely, for $\ell = 0$ and $Wi > 0$, $F$ loses monotonicity on $s \in (0, \infty)$ (attaining $\partial_s F = 1 - c/8 < 0$ at $s = 10\sqrt{3}/Wi$, which lies inside the solver bracket $(0, 1)$ when $Wi > 10\sqrt{3} \approx 17.32$) iff $c > 8$. (At $Wi = 0$, $v \equiv 0$, so $\partial_s F = 1 + c + 2\ell^2 s \ge 1 + c > 0$ for all $c \ge 0$.)

### Theorem 4(b) — Monotonicity in $(c, Wi, y^+)$, unphysical $c$-sign, and bisection error bound
1. **Strict parameter monotonicity:** For every $y^+ \in (0, Re_\tau)$, $s > 0$, $Wi > 0$, $c > 0$:
   $$\frac{\partial F}{\partial c} = \frac{s}{1 + \tfrac{1}{100}(Wi\,s)^2} > 0, \qquad \frac{\partial F}{\partial Wi} = -\frac{200\, Wi\, c\, s^3}{(Wi^2 s^2 + 100)^2} - \frac{2\, Wi\, \alpha_R \ell^2 s^4}{\bigl(1 + (1 + \alpha_R)Wi^2 s^2\bigr)^2} < 0.$$
   By implicit differentiation ($\partial_s F > 0$), $s_*(y^+)$, $U^+(y^+)$, $U_b^+$, and $DR_\tau = 1 - C_f/C_{f,N}$ are **strictly decreasing** in $c$ and **strictly increasing** in $Wi$ (while $C_f$ is strictly increasing in $c$ and strictly decreasing in $Wi$). Thus adding more polymer **reduces** drag reduction in `solve.cpp` because $c$ multiplies the shear-thinning viscosity while the Reynolds-stress suppression denominator $1 + 18 w^2/(1+w^2)$ is completely independent of $c$. All extrema over $c \in [0.3, 0.6]$ occur at the endpoints $c = 0.3$ (min $C_f$, max $DR_\tau$) and $c = 0.6$ (max $C_f$, min $DR_\tau$).
2. **Strict spatial decrease (basis for continuum bounds):** For all $y^+ > 0$, $\ell'(y^+) = \tfrac{41}{100}(1 + (y^+/26 - 1)e^{-y^+/26}) > 0$ (since $e^z > 1 - z$ for $z > 0$), so $\partial_{y^+} F \ge 0$ and $\tau'(y^+) = -1/Re_\tau < 0$. Hence
   $$\frac{ds_*}{dy^+} = \frac{-1/Re_\tau - \partial_{y^+} F}{\partial_s F} < 0$$
   strictly on $[0, Re_\tau]$. Integration by parts gives $U_b^+ = \int_0^{Re_\tau} (1 - t/Re_\tau) s_*(t)\,dt$, an integral of a strictly decreasing integrand.
3. **Bisection error bound:** With exact arithmetic and unique $s_* \in (0, 1)$, $k = 24$ bisection steps returning `lo` satisfy $0 \le s_* - s_{\text{lo}} \le 2^{-24} = 5.9604644775\ldots \times 10^{-8}$ (a systematic one-sided downward bias in $s$ and hence in $U^+$).

### Theorem 4(c) — Exact asymptotic limits ($Wi \to \infty$ and $Re_\tau \to \infty$)
1. **Limit $Wi \to \infty$ at fixed $Re_\tau$:** The parameter $c$ drops out completely and $F(s; \infty) = s + (\ell^2/19)s^2 = \tau$, giving the exact closed-form solution
   $$s_\infty(y^+) = \frac{2\tau(y^+)}{1 + \sqrt{1 + \tfrac{4}{19}\ell(y^+)^2 \tau(y^+)}}, \qquad s_*(y^+; Wi, c) \le s_\infty(y^+).$$
   Since
   $$F(s; Wi, c) - F(s; \infty) = \frac{c s}{1 + \tfrac{1}{100}Wi^2 s^2} + \frac{18 \ell^2 s^2}{19(1 + 19 Wi^2 s^2)} \le \frac{5c}{Wi} + \frac{18 \ell^2}{361 Wi^2},$$
   (using $\sup_{s \ge 0} s/(1 + a Wi^2 s^2) = 1/(2\sqrt{a} Wi) = 5/Wi$ for $a = 1/100$ and $\sup_{s \ge 0} s^2/(1 + 19 Wi^2 s^2) = 1/(19 Wi^2)$), applying the mean value theorem with $\partial_s F \ge 1 - c/8$ gives the global pointwise bound
   $$0 \le s_\infty(y^+) - s_*(y^+; Wi, c) \le \frac{1}{1 - c/8}\left(\frac{5c}{Wi} + \frac{18 \ell(y^+)^2}{361 Wi^2}\right).$$
   For fixed $y^+ > 0$ and large $Wi$, $s_\infty(y^+) > 0$ so convergence is $O(Wi^{-2})$; the slower $O(Wi^{-1})$ scale appears only where $s_\infty \sim 10/Wi$ (around $y^+ \sim Wi$ in the log layer).
   The limiting overlap log slope is
   $$\kappa_{\text{eff}}^{-1} = \frac{\sqrt{19}}{0.41} \in [10.63146083, 10.63146084],$$
   which is $9.1328\%$ below Virk's $11.7$ (exact gap $\in [1.06853916, 1.06853917]$). Consequently, at $Wi = \infty$ the difference $U_\infty^+ - U_V^+$ diverges logarithmically as $-1.0685\ln y^+$ for large $Re_\tau$ (continuum `virkRMSE` increases from $\approx 2.92$ at $Re_\tau = 600$ to $\approx 4.00$ at $Re_\tau = 2000$ and $\approx 5.61$ at $Re_\tau = 10000$).
2. **Limit $Re_\tau \to \infty$ at fixed $Wi$:** For $1 \ll y^+ \ll Re_\tau$, $s_*(y^+) = O(1/y^+) \to 0$, so $w = Wi\, s_* \to 0$ and $1 + 18 w^2/(1+w^2) \to 1$. Drag reduction collapses in the outer layer and the local slope reverts to the Newtonian value $1/0.41 \in [2.43902439, 2.43902440]$, not Virk's $11.7$.

---

## 6. Forensic Audit of the 380.888 MB HPC Campaign and Continuum Refinement

### 6.1 Raw Shard Provenance and Byte-Exact Reproducibility
All four production shards (`results_0.json`–`results_3.json`, `380,888,361` bytes total, `65,536` records = 8 cases × 8,192 realizations, `0` failed, `0` non-finite, `lengthMoment == [1]` identically) reproduce **100% byte-for-byte SHA-256** from the verbatim `solve.cpp` (SHA-256 `a1df37426c5b1daf8561c9ed97769072e86971a4162ad982e8331b6dfc6e1776`):

| File | Task | Cases | Bytes | Raw SHA-256 |
|---|---:|---|---:|---|
| `results_0.json` | 0 | 0, 1 | 95248935 | `33381402c33926967e02b35e93f1103e32e55e356755c7468d9d849c628adaee` |
| `results_1.json` | 1 | 2, 3 | 95086755 | `6efc16b05ddea2322c4fa07c3507c39de5270116a8689d7ae4c5a5e5e45ca2e3` |
| `results_2.json` | 2 | 4, 5 | 95284603 | `86126d4ac982568a10b03a234c42c87f44ba16532c0a87a12b40e2cb6a6c31c3` |
| `results_3.json` | 3 | 6, 7 | 95268068 | `999ea435c5a63210feaa1acb35d45e92269e7a84adb7feb2bdf832f30f9b2f60` |

Two auxiliary continuation files were also verified: `13295.long.json` (11,696 bytes, SHA-256 `de7d50962516c6ba64acb95e9d50c61fc8c60d81f925666fae217ff0ccdd2d92`, cases 6–7, max replay diff `4.99e-8`) and `13295.smoke2.json` (46,552 bytes, SHA-256 `d68c73e1ca9d2b4a2b80206b28bac5eb01e7a28e12c1661c15d5f3ed6c3e3b30`, cases 0–7, max replay diff `4.99e-8`).

### 6.2 Structural Audit Findings Across All 65,536 Records
1. **Common random numbers (CRN) and 1D collapse:** The PRNG seed `1000003 * 13295 + rep` omits `case`, so all 8 cases share the exact same 8,192 draws of $c \in [0.300001463, 0.599924606]$ (`max_diff = 0.0`, sample mean `0.448934228` vs $E[c] = 0.45$, $-1.11\sigma_{\bar c}$). Because `lengthMoment == [1]` identically, the 380.888 MB dataset collapses onto 8 deterministic 1D curves in $c \in [0.3, 0.6]$.
2. **Replay audit & bisection-quantization artifacts:** Replaying from the 9-sigfig printed $c$ values matches all 65,536 records to max abs diff `5.30e-11` (`Cf`), `1.09e-8` (`savings`), `4.86e-7` (`virkRMSE`), `5.16e-7` (`Uplus`), and `1.89e-5` (`logSlope` — corresponding to a single $2^{-24} y^+$ bisection boundary flip from 9-sigfig rounding of $c$). Replaying directly from `solve.cpp` with exact `double` $c$ yields 100% byte-exact SHA-256 match on all four full shards. Two very close $c$ draws can share a $2^{-24}$ bin (`rep_strict = False`), yet all 8 raw sorted `Cf(c)` series are non-decreasing (`raw_Cf_nondec_exact = True`), with Pearson correlation $r(c, C_f) \in [0.999594, 0.999996]$ and $r(c, \text{savings}) \in [-0.999996, -0.999594]$.
3. **Under-resolved grid defect at $N = 256$ (certified continuum enclosures):** Using Krawczyk-certified holomorphic continuation (`acb.integral` with strict branch-cut guarding for `safe_sqrt` so Bernstein ellipses never cross $(-\infty, 0]$), exact continuum channel integrals $U_b^+ = \int_0^{Re_\tau} (1 - t/Re_\tau) s_*(t)\,dt$ and $C_f = 2/(U_b^+)^2$ are certified below. At $Re_\tau = 2000$, $N = 256$ yields $\Delta y^+ = 7.8125$ with first cell midpoint $y_0^+ = 3.90625$, under-resolving the viscous sublayer and underestimating the Newtonian baseline $C_{f,N}$ by **`1.3233%`** (`0.00463332944` vs `[0.004695466255, 0.004695466256]`), compared to `+0.0087%` at $Re_\tau = 600$ (`0.00647907197` vs `[0.006478508778, 0.006478508779]`). Additionally, `virkRMSE` uses a discrete unweighted sum over cells strictly inside $(40, 0.35 Re_\tau)$ (73 cells at $Re_\tau = 600$, 85 cells at $Re_\tau = 2000$), causing non-monotone cell-entry oscillations as $N$ increases.

Certified continuum enclosures ($c = 0.45$ representative, plus boundary $c = 0.30, 0.60$):

| $Re_\tau$ | $Wi$ | $c$ | $U_b^+$ (continuum) | $C_f$ (continuum) | $DR_\tau$ (fixed $Re_\tau$) |
|---:|---:|---:|---|---|---|
| 600 | 0 | 0.00 | $[17.570231029, 17.570231030]$ | $[0.006478508778, 0.006478508779]$ | $0$ |
| 600 | 12 | 0.30 | $[31.47897494, 31.47897495]$ | $[0.00201831446, 0.00201831447]$ | $[0.68846002, 0.68846003]$ |
| 600 | 12 | 0.45 | $[30.11716743, 30.11716744]$ | $[0.00220496524, 0.00220496525]$ | $[0.65964926, 0.65964927]$ |
| 600 | 12 | 0.60 | $[28.78802120, 28.78802121]$ | $[0.00241327252, 0.00241327253]$ | $[0.62749567, 0.62749568]$ |
| 600 | 24 | 0.45 | $[35.18231183, 35.18231184]$ | $[0.00161577635, 0.00161577636]$ | $[0.75059440, 0.75059441]$ |
| 600 | 48 | 0.45 | $[38.44878896, 38.44878897]$ | $[0.00135289678, 0.00135289679]$ | $[0.79117157, 0.79117158]$ |
| 600 | 96 | 0.45 | $[39.94461250, 39.94461252]$ | $[0.00125346892, 0.00125346893]$ | $[0.80651891, 0.80651892]$ |
| 600 | $\infty$ | — | $[40.73944037, 40.73944038]$ | $[0.00120503560, 0.00120503561]$ | $[0.81399491, 0.81399492]$ |
| 2000 | 0 | 0.00 | $[20.638381491, 20.638381492]$ | $[0.004695466255, 0.004695466256]$ | $0$ |
| 2000 | 12 | 0.30 | $[36.35906568, 36.35906570]$ | $[0.00151288029, 0.00151288030]$ | $[0.67779977, 0.67779978]$ |
| 2000 | 12 | 0.45 | $[34.96015175, 34.96015177]$ | $[0.00163637703, 0.00163637705]$ | $[0.65149849, 0.65149850]$ |
| 2000 | 12 | 0.60 | $[33.59220752, 33.59220754]$ | $[0.00177236394, 0.00177236395]$ | $[0.62253717, 0.62253718]$ |
| 2000 | 24 | 0.45 | $[41.45412752, 41.45412754]$ | $[0.00116384310, 0.00116384311]$ | $[0.75213471, 0.75213472]$ |
| 2000 | 48 | 0.45 | $[46.66904272, 46.66904273]$ | $[0.00091827383, 0.00091827384]$ | $[0.80443393, 0.80443394]$ |
| 2000 | 96 | 0.45 | $[50.21023601, 50.21023602]$ | $[0.00079331464, 0.00079331465]$ | $[0.83104667, 0.83104668]$ |
| 2000 | $\infty$ | — | $[53.48885636, 53.48885637]$ | $[0.00069904216, 0.00069904217]$ | $[0.85112401, 0.85112402]$ |

4. **Fixed-$Re_\tau$ vs fixed-$Re_b$ drag-reduction bias:** `solve.cpp` reports `savings` $= 1 - C_f(Re_\tau, Wi, c)/C_f(Re_\tau, 0, 0)$ at constant $Re_\tau$. At matched bulk Reynolds number $Re_b = 2 Re_\tau U_b^+$ (the standard experimental constant-flow-rate comparison; any constant factor such as $D_h = 4h$ cancels in matching), the Newtonian baseline sits at a strictly higher $Re_{\tau,N} > Re_\tau$, with lower $C_{f,N}(Re_{\tau,N}) < C_{f,N}(Re_\tau)$. Certified continuum comparisons at $c = 0.45$:

| $Re_\tau$ | $Wi$ | Matched $Re_{\tau,N}$ | $DR_\tau$ (fixed $Re_\tau$) | $DR_b$ (fixed $Re_b$) | Overstatement (pp) |
|---:|---:|---|---|---|---:|
| 600 | 12 | $[961.6166, 961.6169]$ | $[0.659649, 0.659650]$ | $[0.610687, 0.610688]$ | $4.896$ |
| 600 | 24 | $[1102.8453, 1102.8456]$ | $[0.750594, 0.750595]$ | $[0.704012, 0.704013]$ | $4.658$ |
| 600 | 48 | $[1192.8350, 1192.8353]$ | $[0.791171, 0.791172]$ | $[0.746987, 0.746988]$ | $4.418$ |
| 600 | 96 | $[1233.7890, 1233.7893]$ | $[0.806518, 0.806519]$ | $[0.763505, 0.763506]$ | $4.301$ |
| 600 | $\infty$ | $[1255.4888, 1255.4891]$ | $[0.813994, 0.813995]$ | $[0.771610, 0.771611]$ | $4.238$ |
| 2000 | 12 | $[3205.8637, 3205.8640]$ | $[0.651498, 0.651499]$ | $[0.610802, 0.610803]$ | $4.070$ |
| 2000 | 24 | $[3736.5215, 3736.5218]$ | $[0.752134, 0.752135]$ | $[0.713499, 0.713500]$ | $3.863$ |
| 2000 | 48 | $[4157.2561, 4157.2564]$ | $[0.804433, 0.804434]$ | $[0.768555, 0.768556]$ | $3.588$ |
| 2000 | 96 | $[4440.5673, 4440.5676]$ | $[0.831046, 0.831047]$ | $[0.797146, 0.797147]$ | $3.390$ |
| 2000 | $\infty$ | $[4701.3098, 4701.3101]$ | $[0.851124, 0.851125]$ | $[0.819023, 0.819024]$ | $3.210$ |

(All table intervals are strictly outward-rounded; every lower endpoint is rounded down and every upper endpoint is rounded up.)

---

## 7. Honest Partial-Result Scope, Contributions to the Open Question, and What Remains Open

This package proves exact obstructions, repairs, asymptotic limits, and quantitative audits across the three primary analytical frameworks cited in `PC-013295` (contextualized against prior work by Leung 2011) and the full 380.888 MB synthetic HPC campaign, clarifying what existing proposals do and do not establish toward the open physics question:
1. **Benzi et al. (`nlin/0505010v1`) & Leung (2011):** Building on Leung (2011)'s prior demonstration of the negative edge derivative $-\Delta^2(\alpha_0)$, constant-$\kappa_c$ overshoot ($\alpha_m \approx 0.08318$ vs $1/12$), cubic $\kappa_c = a^3/(\Delta^3 b)$ restoration, and finite-$y^+/R^+$ / fixed-concentration analyses, Theorem 1 repairs the Appendix A uniqueness step on $[0, 1)$ using $f(0) = 1$, gives sharp regularity and endpoint-dominance hypotheses (with counterexamples) for the edge derivative and interior attainment, computes the explicit factor-of-64 $O(\varepsilon^2)$ coefficient, and provides certified interval enclosures — ruling out a laminarization-edge derivation of Virk's slope on Eqs. (17)–(18).
2. **Serafini et al. (`arXiv:2503.13168v1`):** Theorem 2 shows that the linear effective-viscosity ansatz achieves proximity to Virk at $Re_\tau = 310$ via a finite-$Re_\tau$ crossover coincidence for fixed outer slope $C = \alpha R = 11$ (the upper of two positive roots, unique on $[200, 400]$; the lower lies near $23.72$), while fixed inner slope $1/\alpha^+ = 11.7$ locks the overlap intercept $-11.777$ wall units below Virk; it also audits Eqs. (10)–(13) of the **arXiv v1 preprint**.
3. **Bos et al. (`arXiv:2508.15349v1`):** Theorem 3 verifies Eqs. (13) and (16) and quantifies a gap of at least $0.113011$ ($+28.25\%$) between the pipe-flow MDR fits ($\lambda \in [0.513011, 0.519616]$ and $[0.516320, 0.518519]$, both above the upper scan limit $0.50$ and in a different geometry) and the tested channel-DNS relaminarization onset $\lambda = 0.40$ at $R_\tau = 395$, while proving asymptotic $\Theta((y^+)^\Gamma)$ divergence from Virk. Together, Theorems 1–3 show that none of the three cited reduced theories derives Virk's asymptote uniformly across $Re_\tau$ without empirical fitting or untested extrapolation.
4. **Artificial `solve.cpp` benchmark closure & HPC audit (Theorem 4 and §6):** Distinct from the viscoelastic-fluid theories above, `solve.cpp` is an **artificial algebraic closure** (fixed suppression coefficient $18$, no polymer conformation/evolution equation, no elastic feedback). Its exact analysis (unique root for $c < 8$, monotonicity loss at $\ell = 0, Wi > 0$ iff $c > 8$, unphysical anti-monotonicity in $c$, fixed-$Wi$ Newtonian reversion, $Wi \to \infty$ slope $\sqrt{19}/0.41 \approx 10.6315$) and forensic audit (CRN 1D collapse, $-1.3233\%$ $N = 256$ Newtonian-baseline error at $Re_\tau = 2000$, and $3.210$–$4.896$ pp fixed-$Re_\tau$ vs fixed-$Re_b$ bias) are **not** predictions for viscoelastic fluids; they establish that the `PC-13295` HPC dataset cannot be used as physical evidence for Virk's MDR magnitude.

**What remains open:** As emphasized in `arXiv:1912.11524`, a complete solution to `PC-13295` must simultaneously derive from the coupled viscoelastic Navier–Stokes equations (without empirical plateau fits) MDR's existence (self-sustaining mechanism at high $Re_\tau$), universality (independence of polymer species, concentration, and geometry), and quantitative magnitude (both velocity profile shape and wall friction across arbitrary $Re_\tau$).
