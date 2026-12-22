# PC-13295 (`PC-013295`): Quantitative Magnitude of the Maximum Polymer Drag-Reduction Asymptote

This package provides an honest, publication-grade **partial result** for Physics Commons problem `PC-013295` (*Quantitative magnitude of the maximum polymer drag-reduction asymptote*, `research_frontier`, `fluid_dynamics`). It does **not** claim to derive Virk's universal asymptote from the unclosed viscoelastic Navier–Stokes equations; instead, it proves exact obstructions, repairs, scaling dichotomies, and asymptotic limits across the three primary analytical frameworks cited on the problem card and delivers a complete forensic audit of the `380.888 MB` synthetic HPC campaign.

## Main Results

1. **Theorem 1 (`arXiv:nlin/0505010v1`, building on prior art by Leung 2011):** Chung Yin Leung (2011, CUHK MPhil thesis; `https://zenodo.org/records/32182`, `doi:10.5281/zenodo.32182`, Ch. 3 Eqs. (3.16)–(3.24), pp. 46–50, Figs. 3.1–3.2 and 3.8–3.9) already derives the negative edge derivative $-\Delta^2(\alpha_0)$, reports the constant-$\kappa_c$ overshoot ($\alpha_m \approx 0.08318$ vs $1/12$), restores the cubic factor $\kappa_c = a^3/(\Delta^3 b)$, and analyzes finite $y^+/R^+$ and fixed-concentration constraints. Theorem 1's incremental additions are: (a) the Appendix A domain repair on $[0, 1)$ invoking continuity and $f(0) = 1$ (since $t = \alpha\tilde\delta = 0$ at $\alpha = 0$); (b) sharp regularity and endpoint-dominance statements with explicit counterexamples showing interior derivative convergence (oscillating in $[-12, +4]$) and interior attainment (constant $M = 4$, $y^+ S^+ < 4$ on $(0, 1/2]$) fail under positive continuity alone, while the one-sided left derivative $-4\delta^+ < 0$ holds unconditionally; (c) the explicit factor-of-64 $O(\varepsilon^2)$ curvature softening coefficients; and (d) strictly outward-rounded interval enclosures at $(\delta^+, \kappa_K) = (6, 0.436)$ lifting $\max y^+ S^+$ from $[12.009192, 12.009193]$ to $[12.483407, 12.483408]$ ($+4.028\%$ relative to $2\delta^+ = 12$; $+3.949\%$ relative to the simplified max; interior turbulent $W^+ \in [0.043661, 0.043662]$) and at $(5.85, 0.436)$ from $[11.709431, 11.709432]$ to $[12.192181, 12.192182]$ ($+4.207\%$ relative to $2\delta^+ = 11.70$; $+4.123\%$ relative to the simplified max).
2. **Theorem 2 (`arXiv:2503.13168v1`):** Derives exact channel and pipe bulk velocities, laminar Poiseuille limits, and the exact log-slope maximum $A^+_{\max} = Re_\tau/(\sqrt{1+C}+1)^2 = (1/\alpha^+)(1 - 2/(\sqrt{1+\alpha^+ Re_\tau}+1))$ (expanding as $1/\alpha^+ - 2/(\alpha^+\sqrt{\alpha^+ Re_\tau}) + O((\alpha^+)^{-2} Re_\tau^{-1})$) for linear effective viscosity. Proves a sharp scaling dichotomy: fixed $C = \alpha R = 11$ yields laminar-like $C_f = \Theta(Re_b^{-1})$ crossing Virk's pipe bulk velocity uniquely on $[200, 400]$ at $Re_\tau^* \in [309.339909, 309.339910]$ ($0.213\%$ from the DNS $Re_\tau = 310$; a lower positive root lies in $[23.718575, 23.718576]$ by strict convexity), whereas fixed $1/\alpha^+ = 11.7$ locks the overlap intercept to $[-28.777190, -28.777189]$ ($-11.777$ wall units below Virk). Documents the $-\delta/(R\alpha)$ remainder in Eqs. (10)–(11), the $\mu_0$ vs $\mu_\delta$ notation mismatch, and the sign typo in Eq. (13) — specifically for **arXiv v1 (`arXiv:2503.13168v1`, `mdr.tex`)** (the published *Phys. Rev. Fluids* text was not inspected).
3. **Theorem 3 (`arXiv:2508.15349v1`):** Verifies Eqs. (13) and (16) symbolically. Aligns with the actual channel-flow DNS scan in §2.2 ($R_\tau = 395$, $\lambda \in [0, 0.50]$ in steps of $0.05$, relaminarizing at tested $\lambda \in \{0.40, 0.45, 0.50\}$): the pipe-experiment MDR fits ($\Gamma = 0.349 \pm 0.001$ and $0.348 \pm 0.003$) map to $\lambda \in [0.516320, 0.518519]$ and $[0.513011, 0.519616]$, which lie above $0.50$ and come from a different geometry (pipe vs channel), exceeding the tested channel-DNS onset $\lambda = 0.40$ by at least $0.116320$ ($+29.08\%$) and $0.113011$ ($+28.25\%$) respectively (rather than lying inside a DNS-demonstrated relaminarized regime). Certifies log-linear convexity, minimum deviation at $y^+_* \in [83.267442, 83.267443]$, crossovers, and power-law divergence from Virk.
4. **Theorem 4 (artificial `solve.cpp` benchmark closure — not a viscoelastic-fluid prediction):** Analyzes the synthetic algebraic closure hardcoded in `solve.cpp` (fixed coefficient $18$, no polymer evolution equation or elastic feedback), showing its results diagnose the HPC campaign rather than predict real viscoelastic fluids. Proves unconditional monotonicity of the Reynolds-stress term for all $\alpha_R \ge -1$, unique root for $c < 8$ ($\partial_s F \ge 37/40 = 0.925$ on $c \in [0.3, 0.6]$; monotonicity loss at $\ell = 0$ and $Wi > 0$ iff $c > 8$, while $Wi = 0$ stays strictly monotone for all $c \ge 0$), strict anti-monotonicity of drag reduction in $c$, strict spatial decrease $ds_*/dy^+ < 0$, the one-sided $2^{-24}$ bisection bias, an explicit global $Wi \to \infty$ error bound with limiting slope $\sqrt{19}/0.41 \in [10.63146083, 10.63146084]$ ($-9.1328\%$ vs Virk), and fixed-$Wi$ $Re_\tau \to \infty$ reversion to Newtonian slope $100/41 \in [2.43902439, 2.43902440]$.
5. **Forensic HPC Audit (`380.888 MB` -> `0.984 MB` compressed):** Confirms all 4 shards (`65,536` records, `0` failed, `0` non-finite, `lengthMoment == [1]`) reproduce byte-exact SHA-256 from verbatim `solve.cpp`; identifies shared CRN concentration draws (`max_diff = 0.0`), 1D collapse, bisection-quantization artifacts, a $-1.3233\%$ $N = 256$ Newtonian baseline error at $Re_\tau = 2000$ (certified via Krawczyk + branch-cut-safe `acb.integral`), and a $3.210$–$4.896$ percentage-point overstatement of fixed-$Re_b$ drag reduction by fixed-$Re_\tau$ `savings`.

## Overlap Check (2026-12-21)

- Local `commons_contributions.json` (`354` problems, `4` revisions, `1` review, `14` activity): `0` matches for `PC-13295` / `PC-013295` (`1` false-positive substring match in solution `1971` / `PC-4264` citing `arXiv:2103.13295`).
- Live GitHub `OpenRSI-Foundation/physics-commons` (open + closed, issues + PRs): `0` matches for `PC-13295`, `PC-013295`, `Virk`, and `Virk asymptote` (`1` false-positive substring match `#3734` / `PC-4260` citing `arXiv:2103.13295`). Distinct sibling issues `#3214` (`PC-13290`), `#3223` (`PC-13294`), `#2456` (`PC-4594`), and `#2462` do not overlap.

## Reproduction

```sh
sh verify.sh
```

Requires Python 3 with `sympy`, `python-flint`, `numpy`, and `g++` (with OpenMP). `verify.sh` sets single-threaded BLAS/OpenMP, runs `verify.py` (file hashes, gzip `mtime=0` headers, all `65,536` scalar records, all `32` representative 256-cell profiles, fresh `solve.cpp` compilation and `rep=0` replay, symbolic proofs including both Theorem 1(b) counterexamples, Theorem 2(b) $A^+_{\max}$ expansion and two-root convexity check, Theorem 3(a) gaps vs $0.40$ and $0.50$, and Theorem 4(a) $Wi = 0$ vs $(\ell = 0, Wi > 0)$ monotonicity checks, full outward-rounded `proof.md` table verification including Table 1 `% of 2*delta+`, `13` non-tautological tamper tests, and raw-byte hygiene/dynamic privacy scans including decompressed `.json.gz` payloads), writes `check_output.txt`, and exits `0`.

## File Inventory and Checksums

### Package files

| Path | Bytes | SHA-256 |
|---|---:|---|
| `proof.md` | 44834 | `ae91cc70d213e14b61a948545a079d96e027952f70e3ee73962d0d3d1ca3ed9e` |
| `solve.cpp` | 7125 | `a1df37426c5b1daf8561c9ed97769072e86971a4162ad982e8331b6dfc6e1776` |
| `verify.py` | 59878 | `a2fe4d08ed2da88e7040e5fd343b1d10a25dab9061322e832968bcb8bfeb72ab` |
| `verify.sh` | 194 | `d6a4cd821258cd20269e2c72d3ff10652201c9370f550887c5539a5e09592693` |
| `data/hpc_audit_summary.json.gz` | 4255 (raw 15517) | `c10c163fd44b7a3a90352d6eb634a69341adcbc31a4af9566dfcb910617aca43` |
| `data/hpc_representative_profiles.json.gz` | 82404 (raw 186682) | `09902a7035fb3eac413abe5f231e9e88107d0877dbca296be95f3832996be7ec` |
| `data/hpc_all_65536_scalars.json.gz` | 897786 (raw 2517451) | `af0ca502f3c0415e7a1398f6d087b2cf6c7bd2f350ff11246094db7b4b0118e3` |

`candidate.json`, `log.md`, `README.md`, and generated `check_output.txt` complete the package. Total compressed `data/` size is `984,445` bytes (`< 1 MB`), with deterministic `gzip -9, mtime=0`.

### Original raw HPC outputs (byte-exact reproducible from `solve.cpp`)

| File | Task | Bytes | Raw SHA-256 |
|---|---:|---:|---|
| `results_0.json` | 0 | 95248935 | `33381402c33926967e02b35e93f1103e32e55e356755c7468d9d849c628adaee` |
| `results_1.json` | 1 | 95086755 | `6efc16b05ddea2322c4fa07c3507c39de5270116a8689d7ae4c5a5e5e45ca2e3` |
| `results_2.json` | 2 | 95284603 | `86126d4ac982568a10b03a234c42c87f44ba16532c0a87a12b40e2cb6a6c31c3` |
| `results_3.json` | 3 | 95268068 | `999ea435c5a63210feaa1acb35d45e92269e7a84adb7feb2bdf832f30f9b2f60` |

Total raw output size: `380,888,361` bytes (`65,536` records). Auxiliary continuation files: `13295.long.json` (`11,696` bytes, SHA-256 `de7d50962516c6ba64acb95e9d50c61fc8c60d81f925666fae217ff0ccdd2d92`) and `13295.smoke2.json` (`46,552` bytes, SHA-256 `d68c73e1ca9d2b4a2b80206b28bac5eb01e7a28e12c1661c15d5f3ed6c3e3b30`).

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
