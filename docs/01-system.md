# 1. System and observable

[Article contents](README.md) · Section 1 of 25

Use radians on $\mathbb T=\mathbb R/(2\pi\mathbb Z)$ and write $\omega_\lambda=(1,\lambda)$, $D_\lambda=\omega_\lambda\cdot\nabla$. Fix a real function $f$ on $\mathbb T^2$. Consider the parameters and piecewise linear characteristic of [[1](07-references.md#ref-1)] with input in channel three,

<a id="eq-chua"></a>

$$
\begin{aligned}
\dot\theta&=\omega_\lambda,\qquad
h(x)=x-0.4(|x+1|-|x-1|),\\
\dot x&=1.4(y-x+h(x)),\qquad \dot y=x-y+z,\qquad
\dot z=-2.2y-4.8z+f(\theta).
\end{aligned}
\tag{1.1}
$$

Sections [6](06-audit.md), [20](20-velocity.md) and [23](23-records.md) also use the second input channel. On $|x|<1$ the vector $u=(x,y,z)^{\mathsf T}$ obeys $\dot u=Bu+e_3 f$ where $e_j$ denotes a standard basis vector and

$$
B=\begin{pmatrix}-1.12&1.4&0\\1&-1&1\\0&-2.2&-4.8\end{pmatrix},
\qquad D(s)=\det(sI-B)=s^3+6.92s^2+12.096s+1.12 .
$$

For $P=\left(\begin{smallmatrix}3&0&1\\0&3&0\\1&0&3\end{smallmatrix}\right)$ the leading minors of $-B^{\mathsf T}P-PB-P/20$ are $657/100$, $26869/2000$, $559669/25000$. Thus $u^{\mathsf T}Pu$ decays at rate at least $1/20$ along the homogeneous equation. The extreme eigenvalues of $P$ are $2,4$, so

<a id="eq-decay"></a>

$$
\|e^{Bt}\|_2\le\sqrt2\,e^{-t/40}\qquad(t\ge0).
\tag{1.2}
$$

For continuous $f$ define the steady map and its image by

<a id="eq-response"></a>

$$
U_\lambda(\theta)=\int_0^\infty e^{Bt}e_3
f(\theta-t\omega_\lambda)\,dt,\qquad
S_\lambda=U_\lambda(\mathbb T^2)\subset\mathbb R^3 .
\tag{1.3}
$$

Along each phase line this is the unique bounded entire linear response by variation of constants and [(1.2)](01-system.md#eq-decay). For $\|f\|_\infty<1/(40\sqrt2)$ it lies strictly inside the central region, uniformly in $\lambda$. A sufficiently small perturbation of the state at the same phases stays there by [(1.2)](01-system.md#eq-decay) and converges exponentially. Section [6](06-audit.md) gives the stronger sufficient condition $\|f\|_\infty<0.8$. All constructions permit arbitrary further scaling by a positive factor less than one.

For irrational $\lambda$, every forward phase orbit is dense by irrational rotation, so its steady state trajectory has closure $S_\lambda$. The time distribution equals the image of normalized Haar area by unique ergodicity. At a rational slope a single steady trajectory is periodic and $C^1$, hence has dimension at most one. Its closure can be strictly smaller than $S_\lambda$.

We write $\dim_{\rm H}$ for Hausdorff dimension, $\dim_{\rm P}$ for packing dimension and $\underline{\dim}_{\rm B},\overline{\dim}_{\rm B}$ for the lower and upper limits of $\log N_\varepsilon/\log(1/\varepsilon)$ with Euclidean covering balls. For $f\in C^\alpha=C^{0,\alpha}$, $0<\alpha\le1$, the integral gives a uniform $\alpha$-Hölder bound in the phases. The flow derivative $D_\lambda U_\lambda=BU_\lambda+e_3 f$ is continuous and bounded. In coordinates $(t,r)\mapsto(t,r+\lambda t)$ a square of side $2\pi$ covers the torus. Rectangles of sides $\varepsilon$ and $\varepsilon^{1/\alpha}$ have images of diameter $O(\varepsilon)$, so $\overline{\dim}_{\rm B} S_\lambda\le 1+1/\alpha$. In particular a finite Fourier series always gives dimension at most two.

---

[Article contents](README.md) · [Explicit Cantor set →](02-cantor.md)
