# PC-000544: Predicting Hofmeister Effects in Aqueous Protein Solutions — Forensic Audit, Exact Theorems, and Literature Check (Partial Result)

This repository contains a rigorously audited **partial result** for [PC-000544](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000544). It does **not** solve the full open problem of predicting protein-specific and ion-specific Hofmeister shifts and reversals across arbitrary proteins, pH values, and mixed/multivalent electrolytes from microscopic first principles (`Gregory et al. 2022`; `Zhu et al. 2026`, §4.1).

## Contents

- `proof.md` — complete proofs of **Theorems 1–4**:
  1. **Theorem 1:** Strict convexity of $f''(x)$ on $(0, 1)$, unique critical point $(x_c(c, N), \chi_c(c, N))$ (including exact $(1/3, 9/8)$ at $N = 10, c = 0.8$), absence of triple points, strictly monotone Legendre dual $\mathcal{H}(\sigma)$, concavity and $\frac{9}{128} c$ large-$c$ asymptotics of $\chi_c$, exact binodal monotonicity in $\chi_{\mathrm{eff}}$, and true grand-canonical salt uptake $\Gamma_s = -c\,\partial f/\partial c$ vs. unphysical archived column 4.
  2. **Theorem 2:** Exact $\chi_{\mathrm{eff}}$-crossing concentration $c^* = (-1 + \sqrt{1 - 12\Delta s/\Delta h})/6$ (independent of $N, \chi_0$ — a structural no-go vs. real PC-544), exact necessary-and-sufficient tie-line-width rank-reversal criterion (with 130-dps Arb counterexamples showing $\Delta s\,\Delta h < 0$ is not sufficient and phase separation at $c^*$ is not necessary), exact $\chi_{\mathrm{eff}}$-crossing probability $(6r^2 - 4r + 1)/(12r^2) = 21569/55488$ at $r = 68/25$ contrasted against actual common-$\chi_0$ tie-line-width reversal rates (`~19.4%` extended $W \ge 0$, `~16.0%` joint two-phase), reversal witness explicitly noted at $\chi_0 = 1.5$ (outside sampled $[0.45, 1.10]$), and single-salt convexity/monotonicity topology bounds.
  3. **Theorem 3:** Exact finite-$\phi_C$ Gibbs–Duhem-consistent Clausius–Clapeyron generalization of Duan & Wang (*ACS Central Science* **10**, 460–468, 2024, `PMC10906038`) with **Donnan-potential bulk electroneutrality** ($z_+ c_+ = z_- c_-$ identically), universal $\phi_C \to 0^+$ threshold $\bar{a}_{\mathrm{crit}}(0^+) = l_{B,S}/4 \approx 1.7523\,\text{\AA}$, full verification of all 24 Fig. 5 points (CODATA 2018), Donnan-neutral lysozyme crossings $\phi_C^* = 0.760125, 0.812190, 0.859205, 0.976344$, certified `NO3-` sign flip (`-1.309951` vs. Eq. (10)'s `+0.879040`) at $\chi = 1.5$, and 7 verbatim primary-source equation/prose typos across `PMC10906038` and `PMC13269793`.
  4. **Theorem 4:** Complete 83,968-row forensic audit and portable ISO C++17 repair (`solve_fixed.cpp.gz`) of `archive/solve.cpp` and `archive/results_0..3.json.gz`.
- `solve_fixed.cpp.gz` — portable ISO C++17 solver (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`), zero `<bits/stdc++.h>`, zero LAPACK/OpenMP required.
- `archive/` — verbatim `solve.cpp`, `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json.gz` (original Slurm batch script and empty scheduler logs omitted to avoid publishing cluster account/path metadata; original run used 4 array tasks, 128 OpenMP CPU threads each, `REPS = 512`, `m = 4096`).
- `data/archive_manifest.json` — SHA-256 checksums for archived files and `solve_fixed.cpp.gz`.
- `data/arb_certs.json` — deterministic 130-dps `python-flint` (Arb) interval certificates and SymPy Gibbs–Duhem residuals.
- `data/convergence_summary.json` — grid-refinement sweep across $m \in \{512, 4096, 16384, 32768\}$ over all 83,968 archived state points.
- `data/literature_audit.json` — structured primary-source audit and verbatim typo catalogue.
- `scripts/verify_all.py`, `scripts/certify_arb.py`, `verify.sh` — self-contained end-to-end verification and 17-case adversarial tamper suite.
- `check_output.txt` — canonical output of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `manifest.json`, `log.md`, `trace/events.jsonl`, `LICENSE`.

## Reproduction

Requires `g++` (ISO C++17), `gzip`, and Python 3 with `python-flint` and `sympy`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

## Licensing

Code is licensed under **Apache-2.0**; text, proofs, and derived data are licensed under **CC BY 4.0**. See `LICENSE`.
