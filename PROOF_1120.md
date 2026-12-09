# Proof of Sublinear Upper Bound for Erdős Problem #1120

## Theorem

Let $f(z) = \prod_{j=1}^{n}(z - a_j)$ be a monic polynomial of degree $n \ge 1$ with all zeros $|a_j| \le 1$, and let
$$E_f = \{z \in \mathbb{C} : |z| \le 1,\; |f(z)| \le 1\}.$$
Let $S(n)$ be the supremum over all such polynomials of the infimal Euclidean length of a rectifiable path in $E_f$ connecting $0$ to $\partial\mathbb{D}$. Then:

1. **Explicit bound for all $n \ge 1$:**
   $$S(n) \le 24\sqrt{n\log(n+2)}.$$
2. **Sharp asymptotic bound:**
   $$\limsup_{n\to\infty}\frac{S(n)}{\sqrt{n\log n}} \le 1.$$

---

## Proof Summary

1. **Reciprocal sweeping:** Set $g(z) = \prod_{j=1}^{n}(1 - \overline{a_j}z)$. On $\overline{\mathbb{D}}$, $|1-\overline{a_j}z|^2 - |z-a_j|^2 = (1-|z|^2)(1-|a_j|^2) \ge 0$, so $A_g = \{|z|\le 1, |g(z)|\le 1\} \subset E_f$. Assume $g \not\equiv 1$, set $M_1 = \max_{|z|\le 1}|g(z)-1| > 0$, and let $L$ be the shortest path length in $A_g$ from $0$ to $\partial\mathbb{D}$.
2. **Simply connected sublevel component:** Since $g$ has no zeros in $\mathbb{D}$ and $g(0)=1$, $u(z)=\log|g(z)|$ is harmonic in $\mathbb{D}$ with $u(0)=0$. Near $0$, $\log g(z) = c z^s + O(|z|^{s+1})$ with $1\le s\le n$ and $c\neq 0$, so $\{u < 0\}$ contains a sector $S_{\rho_0}$ of opening angle $\frac{2\pi}{3s}$ at $0$. Let $U$ be the component of $\{u<0\}$ containing $S_{\rho_0}$; by the maximum principle $U$ is simply connected, and $\overline{U}\subset A_g$.
3. **Intrinsic balls and local sector lower bound:** Define $U_t = \{z\in U : \operatorname{dist}_U(0,z) < t\}$ and $r(t) = \sup_{z\in U_t}\operatorname{dist}(z,\partial U)$. Inside $S_{\rho_0}$, $r(t) \ge \frac{t}{2n}$ for all $t\in(0,\rho_0)$.
4. **Crofton tube-area bound:** Since $U$ is bounded and simply connected, $\partial U \subset \{|g|^2=1\}\cup\partial\mathbb{D}$ is a continuum with $\mathcal{H}^1(\partial U) \le 2\pi(n+1)$ by Crofton's formula. A maximal $\delta$-separated net on $\partial U$ yields $\operatorname{Area}(U_t) \le \min(\pi, 16\pi^2(n+1)r(t))$.
5. **Möbius-invariant potential bound:** For $z\in U$ with $\omega = \omega(z, \partial U\cap\partial\mathbb{D}; U) \le 1/2$, pulling back by $\varphi(w)=\frac{w+z}{1+\overline{z}w}$ removes all dependence on $1-|z|$ and yields $0 < -u(z) \le 4n M_1 \omega\log(6e/\omega)$.
6. **Master inequality:** For $0 < a < b \le L$ with $r(a) < b - a$ and $\Lambda = (b-a-r(a))^2/\operatorname{Area}(U_b)$ satisfying $\pi\Lambda \ge 4$, Beurling's extremal-distance estimate ($\omega_* \le \frac{8}{\pi}e^{-\pi\Lambda}$), Harnack's inequality on $B(z_*, r)$, Poisson's gradient bound on $B(z_*, r/4)$, and the Bernstein–Walsh inequality for $g'(z)$ cancel $M_1$ and give
   $$\pi\Lambda - \log(\pi\Lambda+1) \le n\log\frac{16}{r(a)} + \log\frac{96n}{\pi}, \qquad \frac{\pi\Lambda}{2} \le n\log\frac{16}{r(a)} + \log(40n).$$
7. **Dyadic bootstrap contradiction:** Assuming $L \ge 24\sqrt{n\log(n+2)}$ (or $L \ge (1+\varepsilon)\sqrt{n\log n}$ for large $n$), Step 0 forces $r(a) \ll n^{-1}$, and iterating on $t_k = t_0 2^{-k}$ with $\operatorname{Area}(U_{t_k}) \le 16\pi^2(n+1)r(t_k)$ forces $r(t_k) \le \exp(-2^k A_0)$, contradicting $r(t_k) \ge t_k/(2n)$ as $k\to\infty$.

Full LaTeX proof: [paper/main.tex](paper/main.tex).
Independent verification script: [verify_1120.py](verify_1120.py).
