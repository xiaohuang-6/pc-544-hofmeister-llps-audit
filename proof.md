# Rigorous Analysis, Exact Theorems, and Literature Audit for PC-000544

**Problem:** [PC-000544 · Predicting Hofmeister effects in aqueous protein solutions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000544)
**Claim scope:** **Partial result.** The archived `PC-544` calculation (`archive/solve.cpp`, `archive/results_0..3.json.gz`) studies a dimensionless, single-component scalar Flory–Huggins lattice free energy with a synthetic saturating linear-plus-quadratic $\chi_{\mathrm{eff}}(c)$ and a local logarithmic salt term, containing no protein sequence, charge, pH, explicit water, or ion-specific hydration parameters. Likewise, Theorem 3 analyzes the homogeneous neutral/high-salt limit of Duan & Wang (2024) rather than constructing a full protein-specific, ion-specific predictive microscopic theory across arbitrary proteins, pH, and multivalent/mixed electrolytes; the full open problem remains unresolved (Gregory et al. 2022; Zhu et al. 2026, §4.1).

---

## Model Definition (Archived `PC-544` Free Energy)

For shard index $\mathrm{sh} \in \{0, 1, 2, 3\}$, set the lattice asymmetry / chain-length parameter
$$
N = 10 + 20\,\mathrm{sh} \in \{10, 30, 50, 70\}.
$$
For protein volume fraction $x \in [0, 1]$ and reduced salt activity $c = 0.02 j$ ($j = 0, 1, \dots, 40$, so $c \in [0, 0.8]$), with sampled replica parameters $\chi_0 \in [0.45, 1.10]$, $s \in [-2, 2]$ (`selectivity`), and $h \in [-2, 2]$ (`interaction_shift`), `archive/solve.cpp` (lines 148–149) defines
$$
f(x; c, N, \chi_0, s, h) = \frac{x \ln x}{N} + (1 - x) \ln(1 - x) + \chi_{\mathrm{eff}}(c)\,x(1 - x) - \frac{c}{4}\ln(1 + 3x),
$$
with the convention $0 \ln 0 = 0$ and the effective interaction parameter
$$
\chi_{\mathrm{eff}}(c) = \chi_0 + \frac{s\,c}{1 + 3c} + h\,c^2.
$$

---

## Theorem 1 — Spinodal Convexity, Single-Gap Uniqueness, Critical Curve $\chi_c(c, N)$, and Binodal Monotonicity

**Statement.** For every $N > 0$, $c \ge 0$, and $\chi_{\mathrm{eff}} \in \mathbb{R}$:

1. **Strict convexity of $f''$ and unique critical point.** On $(0, 1)$,
   $$
   f^{(4)}(x) = \frac{2}{N x^3} + \frac{2}{(1 - x)^3} + \frac{243 c}{2(1 + 3x)^4} > 0.
   $$
   Since $\lim_{x \to 0^+} f''(x) = \lim_{x \to 1^-} f''(x) = +\infty$, the second derivative $f''(x)$ possesses a **unique** global minimum $x_c(c, N) \in (0, 1)$, given by the unique root of
   $$
   f'''(x_c; c, N) = -\frac{1}{N x_c^2} + \frac{1}{(1 - x_c)^2} - \frac{27 c}{2(1 + 3x_c)^3} = 0.
   $$
   The critical effective interaction parameter is
   $$
   \chi_c(c, N) = \frac{1}{2}\left[\frac{1}{N x_c} + \frac{1}{1 - x_c} + \frac{9 c}{4(1 + 3x_c)^2}\right],
   $$
   with closed-form $c = 0$ Flory–Huggins values $x_c(0, N) = (1 + \sqrt{N})^{-1}$ and $\chi_c(0, N) = \frac{1}{2}(1 + N^{-1/2})^2$.

2. **Absence of triple points and exact phase-separation criterion.** Phase separation occurs if and only if $\Delta(c) \equiv \chi_{\mathrm{eff}}(c) - \chi_c(c, N) > 0$. Whenever $\Delta(c) > 0$, there is a **unique** spinodal interval $(x_{s,1}, x_{s,2}) \subset (0, 1)$ containing $x_c$ on which $f'' < 0$, and a **unique** binodal coexistence pair $0 < x_{\mathrm{lo}} < x_{s,1} < x_c < x_{s,2} < x_{\mathrm{hi}} < 1$ satisfying the common-tangent equations
   $$
   f'(x_{\mathrm{lo}}) = f'(x_{\mathrm{hi}}) = \frac{f(x_{\mathrm{hi}}) - f(x_{\mathrm{lo}})}{x_{\mathrm{hi}} - x_{\mathrm{lo}}} \equiv \sigma.
   $$
   No three-phase equilibrium (triple point) can occur in this model for any $(c, N, \chi_{\mathrm{eff}})$.

3. **Strictly monotone dual formulation.** For $\Delta(c) > 0$, let $\sigma_{\mathrm{lo}} = f'(x_{s,2})$ and $\sigma_{\mathrm{hi}} = f'(x_{s,1})$. On $(\sigma_{\mathrm{lo}}, \sigma_{\mathrm{hi}})$, the equations $f'(x_1(\sigma)) = \sigma$ on $(0, x_{s,1})$ and $f'(x_2(\sigma)) = \sigma$ on $(x_{s,2}, 1)$ define unique smooth, strictly increasing functions $x_1(\sigma)$ and $x_2(\sigma)$, and the Legendre-transform difference
   $$
   \mathcal{H}(\sigma) \equiv \bigl[f(x_2(\sigma)) - \sigma x_2(\sigma)\bigr] - \bigl[f(x_1(\sigma)) - \sigma x_1(\sigma)\bigr]
   $$
   satisfies $\mathcal{H}'(\sigma) = -\bigl(x_2(\sigma) - x_1(\sigma)\bigr) < 0$, with $\mathcal{H}(\sigma_{\mathrm{lo}}^+) > 0$ and $\mathcal{H}(\sigma_{\mathrm{hi}}^-) < 0$. Hence $\mathcal{H}(\sigma) = 0$ uniquely identifies the exact binodal.

4. **Critical-curve monotonicity, concavity, and large-$c$ asymptotics.** For all $c \ge 0$ and $N > 0$,
   $$
   \frac{\partial \chi_c}{\partial c} = \frac{9}{8(1 + 3x_c)^2} > 0, \qquad
   \frac{\partial x_c}{\partial c} = \frac{27}{2(1 + 3x_c)^3 f^{(4)}(x_c)} > 0, \qquad
   \frac{\partial^2 \chi_c}{\partial c^2} = -\frac{729}{8(1 + 3x_c)^6 f^{(4)}(x_c)} < 0,
   $$
   and $\partial \chi_c / \partial N = -(2 N^2 x_c)^{-1} < 0$. As $c \to \infty$,
   $$
   1 - x_c(c, N) = \frac{8\sqrt{6}}{9\sqrt{c}} + O(c^{-1}), \qquad
   \chi_c(c, N) = \frac{9}{128} c + \frac{3\sqrt{6}}{16}\sqrt{c} + O(1).
   $$

5. **Exact binodal monotonicity in $\chi_{\mathrm{eff}}$.** For fixed $(c, N)$ and $\chi_{\mathrm{eff}} > \chi_c(c, N)$, the tie-line endpoints and width $W = x_{\mathrm{hi}} - x_{\mathrm{lo}}$ satisfy
   $$
   \frac{\partial x_{\mathrm{lo}}}{\partial \chi_{\mathrm{eff}}} = -\frac{W}{f''(x_{\mathrm{lo}})} < 0, \qquad
   \frac{\partial x_{\mathrm{hi}}}{\partial \chi_{\mathrm{eff}}} = +\frac{W}{f''(x_{\mathrm{hi}})} > 0, \qquad
   \frac{\partial W}{\partial \chi_{\mathrm{eff}}} = W\!\left(\frac{1}{f''(x_{\mathrm{lo}})} + \frac{1}{f''(x_{\mathrm{hi}})}\right) > 0.
   $$

6. **Thermodynamic salt-uptake discrepancy of archived column 4.** Treating $c$ as a reduced salt activity, the conjugate excess salt uptake per lattice site is
   $$
   \Gamma_s(x, c) \equiv -c \frac{\partial f}{\partial c} = \frac{c}{4}\ln(1 + 3x) - c\left[\frac{s}{(1 + 3c)^2} + 2hc\right] x(1 - x).
   $$
   By contrast, column 4 of `archive/results_*.json.gz` outputs $\exp\!\bigl(-s(x_{\mathrm{hi}} - x_{\mathrm{lo}}) - h[x_{\mathrm{hi}}(1 - x_{\mathrm{hi}}) - x_{\mathrm{lo}}(1 - x_{\mathrm{lo}})]\bigr)$, which is the partition-factor ratio from the unrelated `pc != 544` branch (`archive/solve.cpp`, line 150), is independent of $c$, and deviates from $1$ even on unresolved rows (`[0, 1/4096]`).

### Proof

Differentiating $f$ four times with respect to $x$ yields
$$
f'(x) = \frac{\ln x + 1}{N} - \bigl(\ln(1 - x) + 1\bigr) + \chi_{\mathrm{eff}}(1 - 2x) - \frac{3c}{4(1 + 3x)},
$$
$$
f''(x) = \frac{1}{N x} + \frac{1}{1 - x} - 2\chi_{\mathrm{eff}} + \frac{9c}{4(1 + 3x)^2},
$$
$$
f'''(x) = -\frac{1}{N x^2} + \frac{1}{(1 - x)^2} - \frac{27c}{2(1 + 3x)^3}, \qquad
f^{(4)}(x) = \frac{2}{N x^3} + \frac{2}{(1 - x)^3} + \frac{243c}{2(1 + 3x)^4}.
$$
Every term of $f^{(4)}(x)$ is nonnegative and the first two are strictly positive on $(0, 1)$, so $f'''$ is strictly increasing from $-\infty$ (as $x \to 0^+$) to $+\infty$ (as $x \to 1^-$). Thus $f'''(x) = 0$ has a unique solution $x_c(c, N) \in (0, 1)$, which is the unique global minimizer of $f''$. Setting $f''(x_c) = 0$ yields $\chi_c(c, N)$. At $c = 0$, $(1 - x_c)/x_c = \sqrt{N}$ immediately gives $x_c(0, N) = (1 + \sqrt{N})^{-1}$ and $\chi_c(0, N) = \frac{1}{2}(1 + N^{-1/2})^2$.

When $\chi_{\mathrm{eff}} \le \chi_c$, $f''(x) \ge 0$ on $(0, 1)$ with at most an isolated zero at $x_c$, so $f$ is strictly convex on $[0, 1]$ and equals its lower convex envelope (no phase separation). When $\chi_{\mathrm{eff}} > \chi_c$, $f''(x) < 0$ on a single open interval $(x_{s,1}, x_{s,2}) \ni x_c$ and $f''(x) > 0$ on $(0, x_{s,1}) \cup (x_{s,2}, 1)$. Consequently $f'$ strictly increases from $-\infty$ to $\sigma_{\mathrm{hi}} = f'(x_{s,1})$ on $(0, x_{s,1})$, strictly decreases from $\sigma_{\mathrm{hi}}$ to $\sigma_{\mathrm{lo}} = f'(x_{s,2})$ on $(x_{s,1}, x_{s,2})$, and strictly increases from $\sigma_{\mathrm{lo}}$ to $+\infty$ on $(x_{s,2}, 1)$. Any line touching the graph of $f$ at two distinct points $x_1 < x_2$ must lie on the convex branches $x_1 \in (0, x_{s,1})$, $x_2 \in (x_{s,2}, 1)$ with common slope $\sigma \in (\sigma_{\mathrm{lo}}, \sigma_{\mathrm{hi}})$, eliminating triple points and defining unique $x_1(\sigma), x_2(\sigma)$. By the envelope theorem, since $f'(x_i(\sigma)) = \sigma$,
$$
\mathcal{H}'(\sigma) = \bigl[f'(x_2) - \sigma\bigr]x_2'(\sigma) - x_2(\sigma) - \bigl[f'(x_1) - \sigma\bigr]x_1'(\sigma) + x_1(\sigma) = -\bigl(x_2(\sigma) - x_1(\sigma)\bigr) < 0.
$$
Because $\mathcal{H}(\sigma) = \int_{x_1(\sigma)}^{x_2(\sigma)} \bigl(f'(t) - \sigma\bigr)\,dt$, at $\sigma \to \sigma_{\mathrm{lo}}^+$ we have $x_2 \to x_{s,2}$ and $f'(t) > \sigma_{\mathrm{lo}}$ on $(x_1, x_{s,2})$, so $\mathcal{H}(\sigma_{\mathrm{lo}}^+) > 0$; at $\sigma \to \sigma_{\mathrm{hi}}^-$ we have $x_1 \to x_{s,1}$ and $f'(t) < \sigma_{\mathrm{hi}}$ on $(x_{s,1}, x_2)$, so $\mathcal{H}(\sigma_{\mathrm{hi}}^-) < 0$. By IVT and strict monotonicity, $\mathcal{H}(\sigma) = 0$ has a unique solution, which is the unique global common tangent supporting $f$ everywhere (since $f(t) - [f(x_1) + \sigma(t - x_1)]$ has derivative $f'(t) - \sigma$ that changes sign strictly as $-, +, -, +$ on $(0,1)$, hitting global minima $0$ solely at $x_1$ and $x_2$).

For part 4, note $\chi_c(c, N) = \frac{1}{2} g(x_c, c, N)$ where $\partial_x g = f'''(x_c) = 0$, so the envelope theorem gives $\partial_c \chi_c = \frac{1}{2}\partial_c g = \frac{9}{8(1 + 3x_c)^2} > 0$ and $\partial_N \chi_c = -\frac{1}{2 N^2 x_c} < 0$. Implicitly differentiating $f'''(x_c(c,N); c, N) = 0$ with respect to $c$ gives $f^{(4)}(x_c)\,\partial_c x_c = \frac{27}{2(1 + 3x_c)^3} > 0$, whence $\partial_c^2 \chi_c = -\frac{27}{4(1+3x_c)^3}\partial_c x_c = -\frac{729}{8(1+3x_c)^6 f^{(4)}(x_c)} < 0$. As $c \to \infty$, writing $\epsilon = 1 - x_c \to 0^+$, $f'''(x_c) = 0$ balances $\epsilon^{-2} = \frac{27 c}{2 \cdot 64}(1 + O(\epsilon))$, giving $\epsilon = \sqrt{128/(27c)}(1 + O(\epsilon)) = \frac{8\sqrt{6}}{9\sqrt{c}} + O(c^{-1})$. Substituting into $\chi_c$ yields
$$
\chi_c = \frac{1}{2}\left[\frac{1}{\epsilon} + \frac{9c}{64}\left(1 + \frac{3}{2}\epsilon + O(\epsilon^2)\right) + O(1)\right]
= \frac{9}{128}c + \frac{3\sqrt{6}}{16}\sqrt{c} + O(1).
$$

For part 5, differentiate $f'(x_{\mathrm{lo}}) = f'(x_{\mathrm{hi}})$ and $f(x_{\mathrm{hi}}) - f(x_{\mathrm{lo}}) - f'(x_{\mathrm{lo}})(x_{\mathrm{hi}} - x_{\mathrm{lo}}) = 0$ with respect to $\chi_{\mathrm{eff}}$ at fixed $(c, N)$. In the second equation, the $f'(x_{\mathrm{hi}}) - f'(x_{\mathrm{lo}})$ coefficient of $dx_{\mathrm{hi}}$ and the $f'(x_{\mathrm{lo}}) - f'(x_{\mathrm{lo}})$ coefficient of $dx_{\mathrm{lo}}$ both vanish, leaving
$$
\bigl[x_{\mathrm{hi}}(1 - x_{\mathrm{hi}}) - x_{\mathrm{lo}}(1 - x_{\mathrm{lo}}) - W(1 - 2x_{\mathrm{lo}})\bigr]\,d\chi_{\mathrm{eff}} - W f''(x_{\mathrm{lo}})\,dx_{\mathrm{lo}} = 0.
$$
Using the exact algebraic identity $x_{\mathrm{hi}}(1 - x_{\mathrm{hi}}) - x_{\mathrm{lo}}(1 - x_{\mathrm{lo}}) - (x_{\mathrm{hi}} - x_{\mathrm{lo}})(1 - 2x_{\mathrm{lo}}) = -(x_{\mathrm{hi}} - x_{\mathrm{lo}})^2 = -W^2$ yields $f''(x_{\mathrm{lo}})\,\partial_{\chi_{\mathrm{eff}}} x_{\mathrm{lo}} = -W$. Symmetrically (replacing $f'(x_{\mathrm{lo}})$ by $f'(x_{\mathrm{hi}})$) yields $f''(x_{\mathrm{hi}})\,\partial_{\chi_{\mathrm{eff}}} x_{\mathrm{hi}} = +W$. Subtracting gives $\partial_{\chi_{\mathrm{eff}}} W = W(f''(x_{\mathrm{lo}})^{-1} + f''(x_{\mathrm{hi}})^{-1}) > 0$. Part 6 follows by direct differentiation of $f$ with respect to $c$. $\blacksquare$

---

## Theorem 2 — Exact Hofmeister Rank-Reversal Criterion, Protein-Independence No-Go, and Reentrant Topology

**Statement.** Fix $(N, \chi_0)$ and compare any two distinct salts $(s_1, h_1) \ne (s_2, h_2)$ at reduced salt activity $c > 0$. Set $\Delta s = s_1 - s_2$ and $\Delta h = h_1 - h_2$.

1. **Unique reversal concentration (independent of $N$ and $\chi_0$).** Wherever both salts are phase-separated, salt 1 exhibits a strictly wider tie line ($W_1(c) > W_2(c)$) if and only if
   $$
   \frac{\Delta s}{1 + 3c} + \Delta h \cdot c > 0.
   $$
   Consequently, their ranking reverses **at most once** on $c > 0$. A reversal occurs on $(0, \infty)$ if and only if $\Delta s \cdot \Delta h < 0$, at the unique concentration
   $$
   c^* = \frac{-1 + \sqrt{1 - 12\,\Delta s / \Delta h}}{6}.
   $$
   A reversal lies inside the sampled interval $c \in (0, 0.8]$ in the two-phase region if and only if $0 < -\Delta s/\Delta h < 68/25 = 2.72$ and $\chi_{\mathrm{eff},1}(c^*) = \chi_{\mathrm{eff},2}(c^*) > \chi_c(c^*, N)$. Because $c^*$ does **not** depend on $(N, \chi_0)$, the archived toy model cannot reproduce protein-dependent Hofmeister reversal concentrations (a fundamental structural gap relative to PC-000544).

2. **Exact uniform-sampling reversal probability.** For i.i.d. $(s_1, h_1), (s_2, h_2) \sim \mathrm{Unif}([-2, 2]^2)$ and any threshold $r \ge 1$,
   $$
   \mathbb{P}\!\left(\Delta s\,\Delta h < 0 \;\text{ and }\; 0 < -\frac{\Delta s}{\Delta h} < r\right)
   = \frac{1}{2} - \frac{1}{3r} + \frac{1}{12r^2}.
   $$
   At $r = 1$ this equals $1/4$ (by symmetry of $|\Delta s|$ and $|\Delta h|$); at the sampled upper endpoint $r = 68/25 = 2.72$, this evaluates exactly to
   $$
   \frac{1}{2} - \frac{25}{204} + \frac{625}{55488} = \frac{21569}{55488} \approx 0.388714677047289504036908881200.
   $$
   Across the 4 archived shards ($4 \times \binom{512}{2} = 523{,}264$ within-shard pairs), `208,286 / 523,264 = 0.39805` satisfy $0 < -\Delta s/\Delta h < 2.72$, consistent with the exact sampling law. An explicit rational witness $(s_1, h_1) = (1, -1)$ vs. $(s_2, h_2) = (-1, 1)$ reverses at $c^* = (-1 + \sqrt{13})/6 \approx 0.434258545910664882186536877912$, certified in Arb at 130 dps to flip the sign of $W_1 - W_2$ between $c = 0.4$ and $c = 0.5$ identically across all four $N \in \{10, 30, 50, 70\}$.

3. **Single-salt convexity/monotonicity topology bounds.** For a single salt $(s, h)$:
   - If $s \le 0$ and $h \le 0$, then $\Delta'(c) = s/(1+3c)^2 + 2hc - \chi_c'(c, N) < 0$ strictly for all $c \ge 0$, so at most **one** phase boundary occurs (pure salting-in, `1 -> 0`).
   - If $s \le 0$ and $h \ge 0$ (not both zero), then $\Delta''(c) = -6s/(1+3c)^3 + 2h - \chi_c''(c, N) > 0$ strictly for all $c \ge 0$, so $\Delta(c)$ is strictly convex and admits at most **two** roots on $[0, \infty)$ (only `1 -> 0 -> 1` reentrant behavior is possible).
   - As $c \to \infty$, because $\chi_c(c, N) = \frac{9}{128} c + O(\sqrt{c})$ (Theorem 1.4), every salt with $h > 0$ is eventually phase-separated (salting-out), whereas every salt with $h \le 0$ is eventually mixed (salting-in).

### Proof

By Theorem 1.5, at fixed $(c, N, \chi_0)$, $W$ is a strictly increasing function of $\chi_{\mathrm{eff}}(c)$ whenever $\chi_{\mathrm{eff}}(c) > \chi_c(c, N)$, so $\operatorname{sgn}(W_1(c) - W_2(c)) = \operatorname{sgn}(\chi_{\mathrm{eff},1}(c) - \chi_{\mathrm{eff},2}(c)) = \operatorname{sgn}\!\bigl(c[\Delta s/(1+3c) + \Delta h \cdot c]\bigr)$. For $c > 0$, $\Delta s + \Delta h\,c(1 + 3c) = 0$ is a quadratic $3\Delta h\,c^2 + \Delta h\,c + \Delta s = 0$. If $\Delta s\,\Delta h \ge 0$, no positive root exists (with $\Delta s = \Delta h = 0$ excluded). If $\Delta s\,\Delta h < 0$, the product of roots $\Delta s/(3\Delta h) < 0$, so exactly one positive root $c^* = (-1 + \sqrt{1 - 12\Delta s/\Delta h})/6$ exists, strictly increasing in $-\Delta s/\Delta h$; plugging in $c^* = 0.8$ gives $c^*(1 + 3c^*) = 0.8 \times 3.4 = 2.72 = 68/25$. Part 2 follows by setting $U = |\Delta s|/4, V = |\Delta h|/4$, which are i.i.d. on $(0,1)$ with triangular density $p(u) = 2(1 - u)$ (since $\Delta s, \Delta h$ are differences of i.i.d. $\mathrm{Unif}(-2, 2)$ variables) and integrating $\mathbb{P}(\Delta s\,\Delta h < 0)\,\mathbb{P}(U/V < r) = \frac{1}{2}\bigl[1 - \int_0^{1/r} 2(1 - v)(1 - rv)^2\,dv\bigr]$. Part 3 follows immediately from Theorem 1.4 ($\chi_c' > 0$, $\chi_c'' < 0$, and $\chi_c \sim \frac{9}{128} c$). $\blacksquare$

---

## Theorem 3 — Exact Finite-$\phi_C$ Generalization of Duan & Wang (2024) and Primary-Source Equation Audit

**Context.** Duan & Wang (*ACS Central Science* **10**, 460–468, 2024; `PMC10906038`) couple self-consistent field theory with Born ion solvation $u_\pm(\mathbf{r}) = z_\pm^2 e^2 / (8\pi a_\pm \varepsilon(\mathbf{r}))$ and linear dielectric mixing $\varepsilon_r(\phi) = \varepsilon_P \phi + \varepsilon_S (1 - \phi) = \varepsilon_S(1 - \delta\phi)$, where $\delta = (\varepsilon_S - \varepsilon_P)/\varepsilon_S$. In Eqs. (10)–(11) they obtain the high-salt salting-in/salting-out boundary
$$
\Delta\mu_P^{\mathrm{elec}} \approx (z_+ + z_-) N v_0 c_b \left[\frac{\Delta l_B}{\bar{a}} - 1\right] = 0
\iff \Delta l_B = \bar{a},
$$
where $l_{B,S} = e^2/(4\pi\varepsilon_0\varepsilon_S k_B T)$, $\Delta l_B = \frac{l_{B,S}}{2}\delta$, and $(z_+ + z_-)/\bar{a} = z_+^2 z_-/a_+ + z_-^2 z_+/a_-$.

**Statement (Exact finite-$\phi_C$ Clausius–Clapeyron boundary in the screened/neutral limit).** Consider the Gibbs–Duhem-consistent homogeneous grand-potential density (in units of $k_B T / v_0$, setting $v_0$ consistently and denoting bulk ion number densities $c_+^b = z_- c_b$, $c_-^b = z_+ c_b$):
$$
\omega(\phi, c_b) = \frac{\phi}{N}\ln\frac{\phi}{N} + (1 - \phi)\ln(1 - \phi) + \chi\phi(1 - \phi) - v_0\sum_{\pm} c_\pm^b\!\left[\exp\!\left(-\frac{x_\pm \phi}{1 - \delta\phi}\right) - 1\right],
$$
where $x_\pm = u_\pm^S \delta = z_\pm^2 \Delta l_B / a_\pm$. Along any two-phase binodal $(\phi_D, \phi_C)$ satisfying $\omega'(\phi_D) = \omega'(\phi_C)$ and $\omega(\phi_C) - \omega(\phi_D) = \omega'(\phi_D)(\phi_C - \phi_D)$:

1. **Exact solubility slope.**
   $$
   \frac{d\ln \phi_D}{d c_b} = \frac{\partial_{c_b}\omega(\phi_C) - \partial_{c_b}\omega(\phi_D) - (\phi_C - \phi_D)\,\partial_{c_b}\omega'(\phi_D)}{\phi_D(\phi_C - \phi_D)\,\omega''(\phi_D)}.
   $$
2. **Dilute-phase ($\phi_D \to 0$) limit at finite $\phi_C \in (0, 1]$.** Because $\partial_{c_b}\omega(0) = 0$, $\partial_{c_b}\omega'(0) = v_0 \sum_\pm (c_\pm^b/c_b) x_\pm$, and $\phi_D \omega''(\phi_D) \to 1/N$,
   $$
   \frac{d\ln \phi_D}{d c_b} \longrightarrow \frac{N v_0}{\phi_C c_b}\sum_{\pm} c_\pm^b \left[1 - \exp\!\left(-\frac{x_\pm \phi_C}{1 - \delta\phi_C}\right) - x_\pm \phi_C\right].
   $$
3. **Recovery of Duan & Wang Eq. (10)–(11) as $\phi_C \to 1^-$ under complete ion exclusion.** In the limit $\phi_C \to 1^-$ **and** complete dense-phase ion exclusion $c_\pm^C = c_\pm^b \exp(-u_\pm^S(\varepsilon_S/\varepsilon_P - 1)) \to 0$ (valid when $\varepsilon_P \ll \varepsilon_S$, e.g., PNIPAM and ELP, whereas for higher-$\varepsilon_P$ polymers such as PAU with $\varepsilon_P = 56$ the residual exponential is non-negligible even at $\phi_C = 1$), Eq. (2) reduces to $-(z_+ + z_-) N v_0 (\Delta l_B / \bar{a} - 1)$, matching minus Eq. (10) identically.
4. **Universal $\phi_C \to 0^+$ limit.** Expanding in $\phi_C \ll 1$ gives
   $$
   1 - \exp\!\left(-\frac{x_\pm \phi_C}{1 - \delta\phi_C}\right) - x_\pm \phi_C
   = \delta^2 \phi_C^2 u_\pm^S\!\left(1 - \frac{u_\pm^S}{2}\right) + O(\phi_C^3).
   $$
   Thus for any $\varepsilon_P < \varepsilon_S$ ($\delta > 0$), the factor $\delta^2$ cancels and a symmetric monovalent salt reverses from salting-in to salting-out at $a_{\mathrm{crit}}(0^+) = l_{B,S}/4$ (independent of $\varepsilon_P$!), while divalent ions suffer a $z^2 = 4\times$ penalty in $u_\pm^S$. In particular, borderline ions classified as salting-out by Eq. (11) (such as $\mathrm{Cl}^-$ in lysozyme) invert to salting-in at realistic finite condensate densities $\phi_C < \phi_C^*$.

### Proof

Differentiating the equal-grand-potential condition $\omega(\phi_C) - \omega(\phi_D) - \omega'(\phi_D)(\phi_C - \phi_D) = 0$ with respect to $c_b$ and applying $\omega'(\phi_C) = \omega'(\phi_D)$ eliminates both $d\phi_C/dc_b$ and the first-order $d\phi_D/dc_b$ terms:
$$
\partial_{c_b}\omega(\phi_C) - \partial_{c_b}\omega(\phi_D) - (\phi_C - \phi_D)\bigl[\omega''(\phi_D)\frac{d\phi_D}{dc_b} + \partial_{c_b}\omega'(\phi_D)\bigr] = 0.
$$
Dividing by $\phi_D(\phi_C - \phi_D)\omega''(\phi_D)$ yields (1). Taking $\phi_D \to 0$ gives (2); evaluating the limit where dense-phase ions are fully excluded ($\exp(-x_\pm\phi_C/(1-\delta\phi_C)) \to 0$, $\phi_C \to 1$) gives (3); and substituting $y = x_\pm\phi_C/(1 - \delta\phi_C) = u_\pm^S\delta\phi_C(1 + \delta\phi_C + O(\phi_C^2))$ into $1 - e^{-y} - u_\pm^S\delta\phi_C = (y - \frac{1}{2}y^2 + O(y^3)) - u_\pm^S\delta\phi_C = \delta^2\phi_C^2 u_\pm^S(1 - u_\pm^S/2) + O(\phi_C^3)$ gives (4). $\blacksquare$

4. **Exact 130-dps Arb certifications (Theorems 1 & 3).** All 20 critical points across $N \in \{10, 30, 50, 70\}$, $c \in \{0, 0.02, 0.2, 0.4, 0.8\}$ are enclosed with ball radius $\le 2.250 \times 10^{-92}$, including the exact closed-form $c = 0$ limits ($\le 1.732 \times 10^{-92}$) and the exact rational critical point $(x_c(0.8, 10), \chi_c(0.8, 10)) = (1/3, 9/8)$ (since $f'''(1/3) = -9/10 + 9/4 - 27/20 = 0$ and $\chi_c = (3/10 + 3/2 + 9/20)/2 = 9/8$). All 8 certified binodals satisfy common-tangent residuals $\le 3.571 \times 10^{-88}$ and $\partial W/\partial \chi_{\mathrm{eff}} > 0$.

### Exact Duan & Wang (2024) Verification & Sign-Flip Witness

Using CODATA 2018 constants at $T = 298\,\mathrm{K}$, $\varepsilon_S = 80$, we obtain $l_{B,S} = 7.0092679068\,\text{\AA}$ and universal $\phi_C \to 0^+$ monovalent threshold $l_{B,S}/4 = 1.7523169767\,\text{\AA}$. Across all 24 `(protein/polymer, anion)` points of Fig. 5 in `PMC10906038`, $\Delta l_B = \bar{a}$ places lysozyme ($\varepsilon_P = 30$) $\mathrm{SO}_4^{2-}$ and $\mathrm{Cl}^-$ in salting-out and $\mathrm{NO}_3^-, \mathrm{Br}^-, \mathrm{I}^-, \mathrm{ClO}_4^-$ in salting-in; ELP ($\varepsilon_P = 10$) and PNIPAM ($\varepsilon_P = 4.2$) all salting-out; and PAU ($\varepsilon_P = 56$) all salting-in. Retaining exact finite-$\phi_C$ dielectric mixing and dense-phase ions shifts lysozyme's salting-in/salting-out boundary to $\phi_C^* = 0.731245$ ($\mathrm{Cl}^-$), $0.793287$ ($\mathrm{NO}_3^-$), $0.847219$ ($\mathrm{Br}^-$), and $0.974226$ ($\mathrm{I}^-$), while $\mathrm{SO}_4^{2-}$ stays salting-out and $\mathrm{ClO}_4^-$ stays salting-in across $\phi_C \in (0, 1]$. For the full nonlinear homogeneous FH+Born binodal ($N = 50, \varepsilon_P = 30, \varepsilon_S = 80, c_b = 0.05\,v_0^{-1}$), $\mathrm{NO}_3^-$ at $\chi = 1.5$ ($\phi_C = 0.861972 > \phi_C^*$) yields exact slope $d\ln\phi_D/dc_b = -1.730263128628$ (salting-out, matching the dilute-limit formula to 12 digits) — **opposite in sign** to Eq. (10)'s $+0.879040$ (salting-in) — while $\mathrm{ClO}_4^-$ at $\chi = 1.2$ gives $+9.094017$ vs. Eq. (10)'s $+17.492496$ ($1.92\times$ overestimate).

### Verbatim Primary-Source Equation Audit

Seven verified typos/inconsistencies are catalogued in `data/literature_audit.json` directly from PMC JATS XML and equation images:
- **Duan & Wang (2024), `PMC10906038`:** (1) Eq. (7) (`oc3c01372_m011.jpg`) prints $(\phi_p/N)\ln(\phi_p/N - 1)$ instead of $(\phi_p/N)[\ln(\phi_p/N) - 1]$; (2) Eq. (8b) (`m013.jpg`) prints $+\chi N \phi_C^2$ instead of $+\chi \phi_C^2$ (SymPy Gibbs–Duhem residual $2\chi\phi(-N\phi + N + \phi - 1) \ne 0$); (3) Eq. (9b) (`m015.jpg`) prints $+v_0(u_+ c_+ + u_- c_-)(\varepsilon_S - \varepsilon_P)\phi_C/\varepsilon$ instead of minus (breaks Gibbs–Duhem with Eq. 9a, whereas the corrected sign gives exact residual `0`); (4) Eq. (7) omits $1/v_0$ on FH terms while retaining $v_0$ in $(\alpha/v_0)\phi_p\psi$ and Eqs. (9a–b); (5) prose typos `"transnational entropy"` (§4) and `"an assemble"` (Fig. 1 caption).
- **Mondal & Shakhnovich (2026), `PMC13269793`:** (6) Eq. (2) prints dilute-phase solvent entropy prefactor $T(1 - \phi_F^{\mathrm{out}} - \phi_I^{\mathrm{in}})\ln(1 - \phi_F^{\mathrm{out}} - \phi_I^{\mathrm{out}})$ with $\phi_I^{\mathrm{in}}$ instead of $\phi_I^{\mathrm{out}}$; (7) Eq. (3) prints $\tilde{\chi}_{Fi}$ instead of $\tilde{\chi}_{FI}$.

---

## Theorem 4 — Forensic Audit & Repair of `archive/solve.cpp` and `archive/results_0..3.json.gz`

Summary of defects verified against all $4 \times 512 \times 41 = 83{,}968$ archived rows (`scripts/verify_all.py`, `data/archive_manifest.json`, `solve_fixed.cpp.gz`):

1. **Default `setprecision(6)` truncation** in `binodal()` (`archive/solve.cpp`, line 142): unlike `arr()` (which sets `setprecision(10)` on its own local `ostringstream`), `binodal()` omits `setprecision`, truncating `chi0`, `selectivity`, `interaction_shift`, and all `coexistence` entries to 6 significant digits.
2. **Unphysical column 4** (`archive/solve.cpp`, line 156): leftover Boltzmann factor ratio from the `pc != 544` branch (line 150), independent of $c$ and nonzero-deviating from $1$ even on unresolved rows (`b - a == 1`).
3. **Unresolved sentinel `[0, 1/4096]` vs. $O(1/m)$ quantization errors:** `if (hull[t]-hull[t-1] > b-a)` returns `(0, 1)` whenever no hull edge spans $\ge 2$ grid cells (`47,806 / 83,968` archived rows, all with `a = 0`, of which `47,421` still emit unphysical `col4 != 1` up to `9.490e-04`). On the `36,162` phase-separated rows (`missed_true_gaps = 0`, `false_positives = 0` at every $m \in \{512, 4096, 16384, 32768\}$), endpoint rounding acts inward at both binodal branches, so maximum width error strictly exceeds $1/m$: `2.217e-03` ($m=512$), `2.788e-04` ($m=4096$, vs. $1/4096 = 2.441 \times 10^{-4}$), `6.937e-05` ($m=16384$), and `3.382e-05` ($m=32768$). Single-salt phase-topology counts across the `2,048` archived replicas are `{'0': 541, '1': 480, '01': 257, '10': 653, '101': 97, '010': 20}`.
4. **Portability and hygiene:** non-standard `<bits/stdc++.h>`, unused `dsyev_` / LAPACK linkage (`-lsci_gnu`), unguarded `atoi`, and unnecessary OpenMP requirement for a trivially fast scalar loop. `solve_fixed.cpp.gz` compiles cleanly under strict ISO C++17 (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`), implements bit-exact `mt19937_64` archive replay (`83,968 / 83,968` matches), exact Theorem 1 critical-point + Legendre-dual common-tangent solving (`setprecision(17)`, relative-tolerance bracketing fixing tiny-$x_1$ early stopping), and precomputed convergence sweeps across $m \in \{512, 4096, 16384, 32768\}$.

---

## Primary-Source References

- Gregory, K. P. et al. (2022), *Understanding specific ion effects and the Hofmeister series*, Phys. Chem. Chem. Phys. **24**, 12682–12718, `doi:10.1039/D2CP00847E`.
- Duan, C. & Wang, R. (2024), *A Unified Description of Salt Effects on the Liquid–Liquid Phase Separation of Proteins*, ACS Central Science **10**, 460–468, `doi:10.1021/acscentsci.3c01372`, `PMC10906038`.
- Mondal, S. & Shakhnovich, E. (2026), *Origin of the ionic-strength dependent reentrant behavior in the liquid-liquid phase separation of uncharged intrinsically disordered proteins*, Commun. Chem. **9**, 210, `doi:10.1038/s42004-026-02011-9`, `PMC13269793`.
- Zhu, C., Ru, A., Zhao, G., & Wang, K. (2026), *Mechanisms of Hofmeister ion effects on protein properties and their applications in food protein processing: A review*, Food Chemistry: X **40**, 63–83, 104761, `doi:10.1016/j.fochx.2026.104761`, `PMC13782004`.
