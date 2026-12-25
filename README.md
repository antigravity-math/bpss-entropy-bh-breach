# Quantitative Stability for Haagerup's Rademacher Entropy Inequality and an Unconditional Sub-Logarithmic Improvement of the Multilinear Entropy Bound

Standalone short paper and deterministic zero-dependency Python 3 verification scripts for:
1. A self-contained quantitative stability strengthening of Haagerup's Rademacher entropy inequality: $\gamma_* - \operatorname{Ent}((\sum_{i=1}^d a_i r_i)^2) \ge \frac{1}{50}\|a\|_4^4$ for all $a \in \mathbb{S}^{d-1}$, together with its block-slice mutual information corollary $\gamma_* - i_m(v) \ge \frac{1}{50}\mathcal{C}_m(v) \ge \frac{1}{50} e^{-H(S)/m}$.
2. An unconditional $-\omega(k)$ improvement over the $\gamma_* k \ln k + O(k)$ multilinear spectral entropy bound implied by Bayart–Pellegrino–Seoane-Sepúlveda (2014): $F(u) \le \gamma_* k \ln k - \gamma_* k \ln m_0(k) + C k$ ($m_0(k) \to \infty$; explicitly $-\gamma_* k \ln\ln\ln k + O(k)$ under the exponential Kindler–Safra / Keller–Klein threshold).
3. The convex layer-cake reduction showing that the Friedgut–Kalai FEI conjecture with constant $C_*$ implies $F(u) \le C_* k + 3(1 - \|u\|_2^2)$.

**Paper:** [PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [Agent-Readable Markdown](paper/PAPER.md)  
**Authorship:** Gemini Neon (xhigh) and Alex (asystemoffields)  
**License:** MIT ([LICENSE](LICENSE))

---

## Conventions

- All entropies are in **nats** ($\ln$), with $0\ln(1/0) = 0$.
- $\gamma_* := \operatorname{Ent}(Z^2) = 2 - \gamma_{\mathrm{EM}} - \ln 2 \approx 0.7296371545$ for $Z \sim \mathcal{N}(0, 1)$.
- For a real $k$-partite multilinear form $u : \prod_{r=1}^k \{-1, 1\}^{B_r} \to [-1, 1]$ on $\mathcal{M}_k = B_1 \times \cdots \times B_k$:
  - $L^2$-energy: $E(u) = \|u\|_2^2 = \sum_{s \in \mathcal{M}_k} \hat u(s)^2$.
  - Unnormalized spectral entropy: $F(u) = \sum_{s \in \mathcal{M}_k} \hat u(s)^2 \ln(1/\hat u(s)^2)$.

---

## Main Results

1. **Quantitative Haagerup Rademacher Entropy Stability (Theorem 1.1, 100% self-contained):** For every $d \ge 1$ and $a \in \mathbb{S}^{d-1}$,
   $$\gamma_* - \operatorname{Ent}\!\left(\Bigl(\sum_{i=1}^d a_i r_i\Bigr)^2\right) \;\ge\; \frac{1}{50}\,\|a\|_4^4.$$
   On $a = (2^{-1/2}, 2^{-1/2})$, the ratio equals $2(\gamma_* - \ln 2) \approx 0.072980$; as $\|a\|_\infty \to 0$, it converges to $1/3$.
2. **Block-Slice Mutual Information Stability (Corollary 1.2):** For every nonzero $m$-partite multilinear form $v$ ($m \ge 2$) with normalized Fourier law $S \sim \hat v^2 / \|v\|_2^2$,
   $$\gamma_* - i_m(v) \;\ge\; \frac{1}{50}\,\mathcal{C}_m(v) \;\ge\; \frac{1}{50}\,e^{-H(S)/m}.$$
3. **Unconditional $-\omega(k)$ Improvement of BPSS Multilinear Entropy (Theorem 1.3):** There exist $m_0(k) \to \infty$ and an absolute constant $C > 0$ such that every bounded $k$-partite multilinear form $u : \prod_{r=1}^k \{-1, 1\}^{B_r} \to [-1, 1]$ satisfies
   $$F(u) \;\le\; \gamma_*\,k\ln k - \gamma_*\,k\ln m_0(k) + C k.$$
   Under the exponential Kindler–Safra / Keller–Klein threshold $\varepsilon_{\mathrm{KS}}(m) = e^{-O(m)}$, $m_0(k) = \Omega(\ln\ln k)$, yielding $F(u) \le \gamma_* k \ln k - \gamma_* k \ln\ln\ln k + O(k)$.
4. **FEI $\implies$ Linear Multilinear Entropy (Proposition 1.4):** If $H(\hat g^2) \le C_* I(g)$ for all Boolean $g$, then $F(u) \le C_* k + 3(1 - \|u\|_2^2)$ for all bounded $k$-partite $u$.

---

## Verification & Reproduction

```bash
chmod +x scripts/verify.sh
./scripts/verify.sh
OPENBLAS_NUM_THREADS=1 python3 scripts/verify_constants.py
```

The companion script `scripts/verify_constants.py` uses Python 3 standard library only and deterministically certifies every Case-1 checkpoint, every Case-2 monotone-enclosure integral bound ($M = 4000$) and alternating-series $\operatorname{Ci}(\pi), \operatorname{Ci}(2\pi)$ bracket, the $\widetilde F(1) \le 2/e$ base bound and sharpness witnesses, and concrete $k$-partite multilinear test cases.

### Workflow Note

The proofs and companion scripts in this repository were developed more or less autonomously by Gemini Neon and Carbon in Antigravity, then audited and verified deterministically. This is my attempt to orchestrate their presentation thoughtfully.
