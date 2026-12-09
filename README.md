# Erdős Problem #1120: Sublinear Upper Bound $S(n) \le (1+o(1))\sqrt{n\log n}$

This repository contains a self-contained proof and zero-trust verification script establishing a **sublinear upper bound** for **Erdős Problem #1120** (Hayman 1974, Problem 4.22).

## Problem Statement

Let $f(z) = \prod_{j=1}^{n}(z - a_j)$ be a monic polynomial of degree $n$ with all zeros in the closed unit disk $\overline{\mathbb{D}} = \{z \in \mathbb{C} : |z| \le 1\}$, and define the lemniscate sublevel set
$$E_f = \{z \in \mathbb{C} : |z| \le 1,\; |f(z)| \le 1\}.$$
Let $S(n)$ denote the supremum over all such polynomials $f$ of the infimal Euclidean length of a rectifiable path in $E_f$ connecting $0$ to $\partial\mathbb{D}$.

## Main Result

We prove:
1. **Explicit all-$n$ bound:** For every integer $n \ge 1$,
   $$S(n) \le 24\sqrt{n\log(n+2)}.$$
2. **Sharp asymptotic bound:**
   $$\limsup_{n\to\infty} \frac{S(n)}{\sqrt{n\log n}} \le 1.$$

### Comparison with Previous Best Bound

| Source | Lower Bound | Upper Bound |
|---|---|---|
| Pendyala (June 2026, `arXiv:2606.19178`) | $c\sqrt{\log n}$ | $\pi n$ |
| **This work (December 2026)** | — | **$(1+o(1))\sqrt{n\log n}$** (and $24\sqrt{n\log(n+2)}$ for all $n\ge 1$) |

This improves the previous linear upper bound $\pi n$ by a factor of $\pi\sqrt{n/\log n} \to \infty$.

## Proof Idea

1. **Reciprocal sweeping:** Pass from $f$ to $g(z) = \prod_{j=1}^{n}(1 - \overline{a_j}z)$, which satisfies $|f| \le |g|$ on $\overline{\mathbb{D}}$, $g(0)=1$, and has no zeros in $\mathbb{D}$, so $u(z)=\log|g(z)|$ is harmonic in $\mathbb{D}$ with $A_g = \{|g|\le 1\} \cap \overline{\mathbb{D}} \subset E_f$.
2. **Extremal length & Beurling estimate:** On a simply connected component $U$ of $\{u < 0\}$ with $0 \in \partial U$, any point $z_* \in U_a = \{z \in U : \operatorname{dist}_U(0,z) < a\}$ has harmonic measure $\omega(z_*, \partial U \cap \partial\mathbb{D}; U) \le \frac{8}{\pi}\exp(-\pi (b-a-r)^2 / \operatorname{Area}(U_b))$ for every $b \in (a, L]$.
3. **Möbius-invariant potential bound:** Pulling back by a disk automorphism $\varphi(w) = \frac{w+z_*}{1+\overline{z_*}w}$ eliminates all dependence on $1-|z_*|$ and yields $0 < -u(z) \le 4n M_1 \omega \log(6e/\omega)$ where $M_1 = \max_{|z|\le 1}|g(z)-1|$.
4. **Bernstein–Walsh & tube-area bootstrap:** Applying Poisson gradient bounds on $B(z_*, r/2)$ and Bernstein–Walsh to the degree-$(n-1)$ polynomial $g'(z)$ cancels $M_1$ completely and forces the intrinsic inradius $r(t) = \sup_{z\in U_t}\operatorname{dist}(z,\partial U)$ to satisfy $r(a) \ll n^{-1}$. Combining this with the Crofton tube-area bound $\operatorname{Area}(U_b) \le 16\pi^2(n+1)r(b)$ triggers a super-exponential collapse $r(t_k) \le \exp(-2^k A_0)$ along $t_k = t_0 2^{-k}$, contradicting the local sector lower bound $r(t) \ge t/(2n)$ as $t \to 0^+$.

## Verification

Run the independent numerical verification script for all quantitative inequalities (Möbius pullback identity, bathtub integral bound, Bernstein–Walsh bound, and explicit induction constants):

```bash
python3 verify_1120.py
```

## Files

- `paper/main.tex` / `paper/main.pdf`: Full manuscript.
- `PROOF_1120.md`: Standalone Markdown version of the proof.
- `verify_1120.py`: Independent zero-trust verification script.
