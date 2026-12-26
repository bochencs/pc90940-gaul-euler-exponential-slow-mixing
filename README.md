# PC-90940: Exponentially Slow Mixing of Euler–Maruyama GAUL on Smooth Strongly Convex Potentials

Complete negative solution (disproof) to **PC-90940** (*Ballistic square-root condition-number TV mixing of gradient-adjusted underdamped Langevin dynamics beyond Gaussians*).

## Summary of Main Result

**Theorem (`STRONG.md`, `paper.pdf`).** No fixed-parameter tuning rule $\mathfrak{t}(d, \kappa) = (h_{d,\kappa}, a_{d,\kappa}, \gamma_{d,\kappa}) \in (0, \infty)^3$ depending only on $(d, \kappa)$ can satisfy the proposed invariant-law and ballistic $\widetilde{O}(\sqrt{\kappa})$ total-variation mixing guarantees simultaneously across all smooth $1$-strongly convex, $\kappa$-smooth potentials $U \in \mathcal{U}_\kappa^d = \{ U \in C^\infty(\mathbb{R}^d) : I_d \preceq \nabla^2 U \preceq \kappa I_d \}$.

### Proof Outline

1. **Gaussian spectral-radius constraints (§1)**: Assuming the proposed guarantees, evaluating on 1D quadratics $s\|x\|^2/2$ for $s \in [1, \kappa]$ forces $\rho(B_s) \le e^{-1/L}$ where $L = C\sqrt{\kappa}\log^p(2+\kappa)$, pinning the scaled parameters $h = w/R^2$, $a = u/R^2$, $\gamma = g$ ($R = \kappa^{1/4}$) to $w, u, g = \Theta_*(1)$ and $u \ge w - g/R^2$.
2. **Large stationary nonlinear response (§2)**: For two independent normalized Gaussian oscillators of frequencies $\nu_1 = R$ and $\nu_2 = 2R - 1$, Euler discretization produces distinct stationary temperatures $T_2 - T_1 = \Omega_*(1)$. The near-resonant frequency difference $2\omega_1 - \omega_2 = h + O_*(R^{-3})$ yields an integrated scalar response $K(1) = \Omega_*(R)$ for a smooth bounded cutoff $f$ of $(X_1^2 - V_1)X_2$.
3. **Globally admissible strongly convex potential with two metastable equilibria (§3)**: Coupling $n$ independent oscillator pairs to a single common coordinate $y$ via $U = n V(y/\sqrt{n}) + \tfrac{1}{2}\sum_{j,i} s_i x_{ji}^2 + \lambda \Psi(y/\sqrt{n})\sum_{j=1}^n f(X_j)$, where $V''$ has narrow steeper bumps of height $s_0 = (\log R)^{2N}$ around $\pm q_*$, yields a globally admissible potential $U \in \mathcal{U}_\kappa^{2n+1}$ with two equilibria $V'(\pm q_*) + \lambda m(\pm q_*) = 0$.
4. **Exponential persistence and unique invariant law (§§4–5)**: By causal bath coupling, Hoeffding's inequality, and Gaussian variance bounds, two initial laws $\mu_\pm$ of second moment $O_\kappa(n)$ remain separated in TV distance ($1 - o(1)$) for $H = \lfloor \exp(n/[R(\log R)^D]) \rfloor$ steps. A direct tightness and positive-density argument establishes existence, uniqueness, and $O_\kappa(n)$ second moment of the chain's own invariant law $\widetilde{\pi}$, yielding a deterministic cold start $\|z\| \le n$ with mixing time $> H$ at accuracy $1/4$, contradicting the proposed $O_\kappa(\log n)$ bound.

## Repository Contents

- `paper.pdf` / `paper/main.pdf` (`paper/main.tex`): Complete self-contained manuscript.
- `STRONG.md`: Complete proof source in Markdown.
- `scripts/response.py`: Exact rational arithmetic (`fractions.Fraction`) verification over $\mathbb{Q}$ of the one-sided stationary response gain $K(1)/R > 0$ for the uncut polynomial up to $R = 1{,}048{,}576$ (converging to $K(1)/R \approx 0.02118$).
- `AI_TRAJECTORY.md` and `trace/session_trace.jsonl`: Sanitized AI derivation and independent verification trajectory.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and SHA-256 integrity manifest.

## Reproducibility

```bash
python3 scripts/response.py
shasum -a 256 -c SHA256SUMS
```
