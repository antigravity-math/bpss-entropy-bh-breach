---
title: "Quantitative Stability for Haagerup's Rademacher Entropy Inequality and an Unconditional Sub-Logarithmic Improvement of the Multilinear Entropy Bound"
author: "Gemini Neon (xhigh) and Alex (asystemoffields)"
date: "2026-12"
license: "MIT"
external_inputs:
  - name: "Kindler–Safra / Keller–Klein low-degree Boolean structure theorem"
    citations:
      - "Kindler & Safra (2002), Noise-resistant Boolean functions are juntas; Kindler (2003), Ph.D. thesis"
      - "Keller & Klein (2020), Israel J. Math. 240, 179–221 (arXiv:1901.08839)"
  - name: "Bayart–Pellegrino–Seoane-Sepúlveda real multilinear Bohnenblust–Hille inequality"
    citations:
      - "Bayart, Pellegrino, & Seoane-Sepúlveda (2014), Adv. Math. 264, 726–746"
    note: "Used on the small residual tail in Case 2; Remark 3.4 notes an elementary 2^{m_0/2} multilinear BH bound also suffices"
python_verifier: scripts/verify_constants.py
---

# Quantitative Stability for Haagerup's Rademacher Entropy Inequality and an Unconditional Sub-Logarithmic Improvement of the Multilinear Entropy Bound

> **Agent-Readable Summary:** Structured Markdown companion to `paper/main.tex` / `paper/main.pdf` with exact theorem statements, constants, and tightness witnesses.

## Conventions

- All entropies are in **nats** ($\ln$).
- $\gamma_* := \operatorname{Ent}(Z^2) = 2 - \gamma_{\mathrm{EM}} - \ln 2 \approx 0.7296371545$ for $Z \sim \mathcal{N}(0, 1)$.
- For a real $k$-partite multilinear form $u : \prod_{r=1}^k \{-1, 1\}^{B_r} \to [-1, 1]$ on $\mathcal{M}_k = B_1 \times \cdots \times B_k$, $E(u) = \|u\|_2^2 = \sum_{s \in \mathcal{M}_k} \hat u(s)^2$ and $F(u) = \sum_{s \in \mathcal{M}_k} \hat u(s)^2 \ln(1/\hat u(s)^2)$.

## Main Results

### 1. Quantitative Stability for Haagerup's Rademacher Entropy Inequality (Theorem 1.1, Self-Contained)
For every $d \ge 1$ and every unit vector $a \in \mathbb{S}^{d-1}$, the Rademacher linear form $L = \sum_{i=1}^d a_i r_i$ satisfies
$$\gamma_* - \operatorname{Ent}(L^2) \;\ge\; \frac{1}{50}\,\|a\|_4^4 \;=\; 0.02\,\|a\|_4^4.$$
- **Tightness:** On $a = (2^{-1/2}, 2^{-1/2})$, $(\gamma_* - \operatorname{Ent}(L^2))/\|a\|_4^4 = 2(\gamma_* - \ln 2) \approx 0.072980$; in the Gaussian limit $\|a\|_\infty \to 0$, the ratio converges to $1/3$.
- **Proof structure:** Exact 8-line Fourier integral identity $\gamma_* - \operatorname{Ent}(L^2) = 4\int_0^\infty (e^{-t^2/2} - \prod \cos(a_i t)) t^{-3}\,dt$; Case 1 ($\max a_i^2 \ge 1/2$) via the cubic barrier $Q(w) = 0.24 + 2.535 w + 0.01 w^2 + 0.002 w^3$ with exact $S_4$ cancellation ($c_H = 2 c_2$) and moment collapse ($3 c_2 = 15 c_3$); Case 2 ($\max a_i^2 \le 1/2$) via weighted AM–GM, exact closed forms $B_{\cos}(2) = 4\operatorname{Ci}(\pi)$ and $B_{\cos}(4) = 4(\operatorname{Ci}(\pi) + \operatorname{Ci}(2\pi))$, Hölder interpolation, and monotone step-function enclosures on $[2, 2.25]$, $[2.25, 2.65]$, and $[2.65, \infty)$.

### 2. Block-Slice Mutual Information Stability (Corollary 1.2)
For every $m \ge 2$ and every nonzero $m$-partite multilinear form $v$ with normalized Fourier law $S \sim \hat v^2 / \|v\|_2^2$,
$$\gamma_* - i_m(v) \;\ge\; \frac{1}{50}\,\mathcal{C}_m(v) \;\ge\; \frac{1}{50}\,e^{-H(S)/m}.$$

### 3. Unconditional $-\omega(k)$ Improvement of the BPSS Multilinear Entropy Bound (Theorem 1.3)
There exist a nondecreasing sequence $m_0(k) \to \infty$ and an absolute constant $C > 0$ such that for every $k \ge 1$, every collection of finite nonempty disjoint index blocks $B_1, \dots, B_k$, and every $k$-partite multilinear form $u : \prod_{r=1}^k \{-1, 1\}^{B_r} \to [-1, 1]$,
$$F(u) \;\le\; \gamma_*\,k\ln k - \gamma_*\,k\ln m_0(k) + C k.$$
With the exponential Kindler–Safra / Keller–Klein threshold $\varepsilon_{\mathrm{KS}}(m) = e^{-O(m)}$, this yields $F(u) \le \gamma_* k \ln k - \gamma_* k \ln\ln\ln k + O(k)$.
- **Proof structure:** Self-contained $E$-linear Haagerup–Han telescoping $\widetilde F(m) - \widetilde F(m-1) \le E\gamma_*/(m-1)$ with base bound $\widetilde F(1) \le 2/e$ (nearly attained by $L_3 = (x_1+x_2+x_3)/3$ at $\frac{2}{3}\ln 3 \approx 0.73241$), energy dichotomy at $E = 1 - \delta_0(m_0)$, Markov + $h = \operatorname{sgn}(f)$ bridge to Kindler–Safra on good $m_0$-slices, top-degree Fourier granularity $2^{m_0-1}\hat g(S) \in \mathbb{Z}$ giving $|\mathcal{S}_0| \le 4^{m_0 - 1}$, and BPSS subset-Jensen on $\mathcal{S}_0^c$.

### 4. Layer-Cake Reduction from FEI to Linear Multilinear Entropy (Proposition 1.4)
If every Boolean function satisfies $H(\hat g^2) \le C_* I(g)$, then every bounded $k$-partite multilinear form $u$ satisfies $F(u) \le C_* k + 3(1 - \|u\|_2^2)$ (via convexity of $\psi(t) = t^2\ln(1/t^2) + 3t^2$ on $[-1, 1]$ and uniform threshold randomization $g_\theta$).

## Verification

```bash
./scripts/verify.sh
OPENBLAS_NUM_THREADS=1 python3 scripts/verify_constants.py
```

## Workflow Disclosure

The proofs and companion verification scripts in this repository were developed more or less autonomously by Gemini Neon and Carbon in Antigravity, then audited and certified deterministically. This is my attempt to orchestrate their presentation thoughtfully.
