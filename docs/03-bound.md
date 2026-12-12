# 3. How large can the exceptional set be?

[Article contents](README.md) · Section 3 of 19

Fix a single profile $f\in C^\alpha(\mathbb T^2)$, $1/2<\alpha<1$. Write $S_\lambda=U_\lambda(\mathbb T^2)$ for the phase image of the stable linear response. At irrational slopes this is the orbit closure. The estimates use only exponential stability of $B$. Write $N_r$ for the covering number by radius-$r$ balls.

<a id="thm-direction-bound"></a>

### Theorem 3.1 · Size of the exceptional sets

Let $D=1+1/\alpha$. For $2<b\le D$,

<a id="eq-slope-h"></a>

$$
\dim_{\rm H}\{\lambda:\overline{\dim}_{\rm B}S_\lambda\ge b\}
\le \frac{2}{b-1}-2\alpha,
\tag{3.1}
$$

<a id="eq-slope-p"></a>

$$
\dim_{\rm P}\{\lambda:\underline{\dim}_{\rm B}S_\lambda\ge b\}
\le 1-\frac{\alpha(b-2)}{1-\alpha}.
\tag{3.2}
$$

Only countably many slopes satisfy $\liminf_{r\downarrow0} r^D N_r(S_\lambda)>0$. In particular, $\mathcal H^D(S_\lambda)=0$ outside a countable set.

For $\alpha=2/3$, the set where the upper box dimension exceeds two has Hausdorff dimension at most $2/3$, by a countable union in [(3.1)](03-bound.md#eq-slope-h). Attaining $5/2$ in the upper box sense forces Hausdorff dimension zero for the set of slopes. Attaining it in the lower box sense forces packing dimension zero as well.

**Proof.** Work on a bounded slope interval and use constants uniform there. Torus $L^2$ norms and Fourier coefficients use normalized Haar measure. We first give an energy estimate at a single transverse frequency scale. For dyadic $L\ge1$ set

$$
\mathcal A_L=\{m\in\mathbb Z^2:L/2<|m_2|\le L\},\qquad
A_L(\lambda)=\sum_{m\in \mathcal A_L}|\widehat U_\lambda(m)|^2 .
$$

Parseval applied to the difference of $f$ and its translate by $(0,1/L)$ gives $\sum_{\mathcal A_L}|\widehat f(m)|^2\le C L^{-2\alpha}$. Indeed, $|e^{im_2/L}-1|$ is bounded below on this band. We have

$$
\widehat U_\lambda(m)=v(m_1+\lambda m_2)\widehat f(m),\quad v(\xi)=(i\xi I-B)^{-1}e_3,\quad
|v(\xi)|\le C(1+|\xi|)^{-1}.
$$

For any $1/M$-separated slope set $\Lambda$ with $M\ge L$, the arguments $m_1+\lambda m_2$ for each fixed $m\in \mathcal A_L$ are $L/(2M)$-separated. Summing the squared resolvent bound on the real line and then summing in $m$ gives

<a id="eq-band-cost"></a>

$$
A_L(\lambda)\le C L^{-2\alpha},\qquad
\sum_{\lambda\in\Lambda} A_L(\lambda)
\le C (M/L)L^{-2\alpha}.
\tag{3.3}
$$

### From transverse regularity to covering numbers

Set $Z(t,r)=U_\lambda(t,r+\lambda t)$ on $[0,2\pi]^2$. Its image is $S_\lambda$, and its $t$-derivative is uniformly bounded by the response equation. Suppose that for $1/2<s<1$, $\sum_L L^{2s}A_L(\lambda)<\infty$. Then $E(t)=[Z(t,\cdot)]_{W^{s,2}([0,2\pi])}^2$ is integrable. Indeed, integrating the squared transverse differences with weight $|h|^{-1-2s}$ and applying Parseval bounds $\int E(t)\,dt$ by a constant times this series. The coordinate shear leaves the transverse differences and the area integral unchanged.

The variation embedding of Friz and Victoir [[5, Theorem 2](07-references.md#ref-5)] gives, for any partition $(r_j)$,

$$
\sum_j |Z(t,r_{j+1})-Z(t,r_j)|^{1/s}\le C_s E(t)^{1/(2s)}.
$$

Equivalently, on each interval $I$ the fractional Morrey inequality bounds the increment by $C_s |I|^{s-1/2} [Z(t,\cdot)]_{W^{s,2}(I)}$. Raising to $1/s$ and summing by Hölder gives the displayed bound. Stopping at successive displacements of size $\varepsilon$ covers the slice by at most $1+C_s\varepsilon^{-1/s}E(t)^{1/(2s)}$ balls. Partition the $t$-axis into intervals of comparable length $\varepsilon$, choosing a slice with $E(t)$ at most twice its average on each interval. Enlarging the balls by a fixed factor covers each entire strip. By concavity of $x^{1/(2s)}$ the sum is $O_\lambda(\varepsilon^{-1-1/s})$.

### Hausdorff estimate

Take $1/(b-1)<s<1$. If $\overline{\dim}_{\rm B}S_\lambda\ge b$, the preceding series must diverge. Hence $L^{2s}A_L(\lambda)\ge k^{-2}$ for infinitely many $L=2^k$, $k\ge1$. By [(3.3)](03-bound.md#eq-band-cost) with $M=L$, at level $k$ a maximal $1/L$-separated subset of such slopes has at most $C k^2 L^{2s-2\alpha}$ members. The corresponding $1/L$-balls cover the level set. Their $p$-cost summed over all levels is finite for $p>2s-2\alpha$. Taking the limsup and letting $s$ decrease to $1/(b-1)$ proves [(3.1)](03-bound.md#eq-slope-h).

### Packing and content estimates

For dyadic $M$ put $\varepsilon=M^{-\alpha}$ and convolve $U_\lambda$ in the second coordinate with the normalized Fejér kernel of order $M$. Denote the result by $V_{\lambda,M}$. Exponential stability gives a uniform $C^\alpha$ bound on the response. The kernel is bounded by $C\min(M,1/(Mr^2))$ for $|r|\le\pi$, so its $\alpha$-moment is $O(M^{-\alpha})$. Thus the uniform approximation error is $O(\varepsilon)$, and the derivative in the flow direction remains bounded. Repeating the strip argument with transverse curve length, using Cauchy–Schwarz, gives

$$
N_{C\varepsilon}(S_\lambda)
\le C\varepsilon^{-2}\bigl(1+\|\partial_2 V_{\lambda,M}\|_2\bigr),
\qquad
\|\partial_2 V_{\lambda,M}\|_2^2\le \sum_{L\le M}L^2 A_L(\lambda).
$$

Fix $2<a\le D$ and $c>0$. Consider slopes for which $N_{C\varepsilon}(S_\lambda)\ge c\varepsilon^{-a}$ for all dyadic $M\ge M_0$. Put $q=\alpha(a-2)/(1-\alpha)\in(0,1]$. The sum on the right is at least $c' M^{2q(1-\alpha)}$ for large $M$. By [(3.3)](03-bound.md#eq-band-cost), bands $L\le R=\kappa M^q$ contribute at most $C R^{2-2\alpha}$, less than half this lower bound if $\kappa>0$ is sufficiently small. For a $1/M$-separated subset $\Lambda$ of these slopes, the remaining bands satisfy

$$
|\Lambda|\, (c'/2) M^{2q(1-\alpha)}
\le C M\sum_{R<L\le M} L^{1-2\alpha}
\le C' M R^{1-2\alpha}.
$$

Here $1-2\alpha<0$ and the sum is dyadic. Thus $|\Lambda|\le C'' M^{1-q}$. The slope set for each fixed threshold has upper box dimension at most $1-q$. For $a<b$, a countable union over $M_0$ covers all slopes in [(3.2)](03-bound.md#eq-slope-p). Countable stability of packing dimension and $a\uparrow b$ prove the estimate. For $a=D$, the separated sets have bounded cardinality at every sufficiently fine scale, so each fixed-threshold set is finite. Taking $c=1/j$, $j\ge1$, and a countable union over $M_0$ and bounded slope intervals proves countability. Positive Hausdorff measure implies positive lower covering content by the definition of Hausdorff measure. ∎

---

[← Explicit Cantor set](02-cantor.md) · [Article contents](README.md) · [Prescribed sets →](04-random.md)
