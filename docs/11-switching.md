# 11. The Cantor law survives switching in Chua's circuit

[Article contents](README.md) · Section 11 of 25

Can the response visit all three linear regions of the circuit and still have dimension $5/2$ precisely on the Cantor set? The construction below makes four transverse crossings per turn of the first clock. They occur far from the phase chart that supplies the fractal lower bound. The response retains a memory of the crossings, so we estimate its effect on pairs of points in that chart.

<a id="thm-switching"></a>

### Theorem 11.1 · A locally attracting response that crosses both breakpoints

Use the full system [(1.1)](01-system.md#eq-chua) with input only in the third channel. Let $C$ be the Cantor set of [Theorem 2.1](02-cantor.md#thm-explicit). For every $0<\delta\le10^{-180}$ the single scalar profile $f_\delta\in C^{0,2/3}(\mathbb T^2)$ in [(11.1)](11-switching.md#eq-switching-drive) has the following properties simultaneously for every $\lambda\in\mathbb R$.

- There is a continuous stationary map $U_\lambda$ giving solutions $U_\lambda(\theta+t\omega_\lambda)$ that attract nearby states with the same phases exponentially.
- During each passage of the first phase from $0$ to $2\pi$, every such stationary trajectory crosses $x=1$ twice and $x=-1$ twice. All four crossings are transverse.
- The phase image $S_\lambda=U_\lambda(\mathbb T^2)$ satisfies

$$
\dim_{\rm H}S_\lambda
=\underline{\dim}_{\rm B}S_\lambda
=\overline{\dim}_{\rm B}S_\lambda
=\begin{cases}
5/2,&\lambda\in C,\\
2,&\lambda\notin C.
\end{cases}
$$

For irrational slopes this is the dimension of every stationary trajectory closure. For rational slopes each stationary trajectory is periodic and has dimension one.

## 11.1 · A reference solution and the actual input

Write $\theta=(a,b)$, $\omega_\lambda=(1,\lambda)$, $\kappa=1.12$ and $N(x)=(x-1)_+-(-1-x)_+$ with $r_+=\max(r,0)$. The exact vector field is

$$
\dot u=Bu+\kappa e_1 N(x)+e_3 f_\delta(a,b).
$$

Here $B$ and $D(s)=\det(sI-B)$ are as in [Section 1](01-system.md). The function $N$ is 1-Lipschitz. Define

$$
\rho(s)=
\begin{cases}\exp(1-1/(1-s^2)),& |s|<1,\\0,& |s|\ge1,\end{cases}
\qquad
X_\delta(a)=(1+\delta)
\big[\rho(2(a-\pi/2))-\rho(2(a-3\pi/2))\big]
$$

on $0\le a\le2\pi$ and extend $X_\delta$ periodically. Denote the fixed input [(2.3)](02-cantor.md#eq-drive) by $g$ here, including its smooth background. Set $\epsilon=\delta^{5/4}$ and take

<a id="eq-switching-drive"></a>

$$
F_\delta(a)=\frac{D(\partial_a)X_\delta(a)}{1.4},
\qquad f_\delta(a,b)=F_\delta(a)+\epsilon g(a,b).
\tag{11.1}
$$

The reference vector $A_\delta=(X_\delta,Y_\delta,Z_\delta)$ with
$Y_\delta=(X_\delta'+\kappa X_\delta)/1.4$ and $Z_\delta=Y_\delta'-X_\delta+Y_\delta$ satisfies $A_\delta'=BA_\delta+e_3 F_\delta$. This identity only describes the linear reference. In the actual circuit the overshoots past $\pm1$ generate a correction in the first equation.

Let $V_\lambda$ denote the linear convolution [(1.3)](01-system.md#eq-response) with input $g$. Its supremum, its $2/3$-Hölder seminorm and its derivative along the flow are bounded uniformly in $\lambda$ by [(1.2)](01-system.md#eq-decay) and the response equation. We seek

$$
U_\lambda=A_\delta+\epsilon V_\lambda+W_\lambda,\qquad
W_\lambda(\theta)=\kappa\int_0^\infty e^{Bt}e_1
N\big((U_\lambda)_1(\theta-t\omega_\lambda)\big)\,dt .
$$

## 11.2 · Short visits give contraction and stability

Put $I_\delta=\{a:|X_\delta(a)|\ge1-\delta\}$. Its length is $O(\sqrt\delta)$ by $\rho(2s)=1-4s^2+O(s^4)$ near zero and strict decrease away from the peak on either side. Since $a$ advances at speed one, define

$$
L_\delta=\frac{\kappa\sqrt2\, |I_\delta|}{1-e^{-2\pi/40}}.
$$

This bounds $\kappa\sqrt2\int_0^\infty e^{-t/40}\mathbf 1_{I_\delta}(a-t)\,dt$ by splitting time into intervals of length $2\pi$.

Choose $\delta$ small enough that $\epsilon\|V_\lambda\|_\infty\le\delta/4$ and $L_\delta<1/8$. On the closed ball $\|W\|_\infty\le\delta/4$ of continuous vector functions, the integrand's scalar factor $N$ vanishes outside $I_\delta$ in the first phase and has magnitude at most $3\delta/2$. Consequently the integral operator takes the ball into itself and has contraction constant at most $L_\delta$. Its fixed point satisfies

$$
\|W_\lambda\|_\infty\le(3\delta/2)L_\delta=O(\delta^{3/2}),
\qquad
D_\lambda W_\lambda=BW_\lambda+\kappa e_1N((U_\lambda)_1).
$$

The derivative is along the phase flow and follows from variation of constants. Hence $U_\lambda$ solves the full system.

For a perturbation $w(t)$ of the state at the same phases, while $\|w(t)\|\le\delta/4$ both nonlinear terms vanish outside $I_\delta$. Variation of constants, [(1.2)](01-system.md#eq-decay) and Gronwall's inequality give

$$
\|w(t)\|\le \sqrt2\|w(0)\|
\exp\left(-t/40+\kappa\sqrt2\int_0^t
\mathbf 1_{I_\delta}(a+s)\,ds\right).
$$

The integral is at most $(1+t/(2\pi))|I_\delta|$. For small enough $\delta$ the bound becomes $C_0 e^{-t/80}\|w(0)\|$. Taking $\|w(0)\|<\delta/(4C_0)$ rules out a first exit and proves local exponential attraction.

For the actual first coordinate $x$ we have

$$
x-X_\delta=O(\delta^{5/4}),\qquad
D_\lambda x-X_\delta'=O(\delta)
$$

uniformly over phases and slopes. Near each peak let $s$ be signed displacement in $a$ from its center and multiply $x$ by that peak's sign. This signed coordinate is above one for $|s|\le\sqrt\delta/4$ and below one for $|s|\ge\sqrt\delta$ within the bump. Outside both bumps $|x|<1$. In each intervening band $\sqrt\delta/4\le |s|\le\sqrt\delta$, the signed flow derivative is $-8(1+\delta)s+O(s^3)+O(\delta)$, of constant sign and magnitude at least $c\sqrt\delta$. This proves the claimed crossings.

## 11.3 · Preserve the fractal patch

Translation by $h$ in the second phase leaves $A_\delta$ and $I_\delta$ unchanged. Writing $\Delta_h$ for the corresponding finite difference and subtracting the two fixed point equations gives

<a id="eq-switching-difference"></a>

$$
\|\Delta_h W_\lambda\|_\infty
\le \frac{L_\delta}{1-L_\delta}\,
\epsilon\|\Delta_h V_\lambda\|_\infty.
\tag{11.2}
$$

In particular $U_\lambda$ is $2/3$-Hölder in $b$ with bounded derivative along the flow. The rectangles of [Section 1](01-system.md) give upper box dimension at most $5/2$.

Now fix $\lambda\in C$ and take $P(s,r)$ on $[0,1]\times E_\lambda$ from [Section 2](02-cantor.md). For $d=|s-s'|+|r-r'|^{2/3}$, Section 2.4 gives
$\|\Delta(V_\lambda\circ P)\|\ge c_* d$ with $c_*>0$ independent of $\lambda$. Throughout this chart $A_\delta=0$ and $N(x)=0$. At fixed $s$, an increment of $r$ changes only the second phase by $\sigma\Delta r$. At fixed $r$ the $s$ direction is exactly $\sigma\omega_\lambda$. Therefore [(11.2)](11-switching.md#eq-switching-difference) and $D_\lambda W_\lambda=BW_\lambda$ there give

$$
\|\Delta(W_\lambda\circ P)\|
\le C_1\big(\epsilon\sqrt\delta\,\sigma^{2/3}|\Delta r|^{2/3}
+\delta^{3/2}\sigma|\Delta s|\big)=o(\epsilon)d .
$$

Indeed $\delta^{3/2}/\epsilon=\delta^{1/4}\to0$. For sufficiently small $\delta$ the separation of $U_\lambda\circ P$ is at least $\epsilon c_*d/2$. The upper Lipschitz bound in $d$ follows from the same estimates. The product measure argument of Section 2.4 gives Hausdorff dimension at least $5/2$. The smallness threshold here depends on the fixed constants of that construction.

## 11.4 · Regularity away from the Cantor set

For $\lambda\notin C$, Section 2.5 gives $V_\lambda\in C^1$. By [(11.2)](11-switching.md#eq-switching-difference) the stationary map is Lipschitz in $b$ and thus has image of upper box dimension at most two, using the bounded flow derivative.

In fact $U_\lambda$ is $C^1$ even across the switches. To see this, fix such a slope, write $x=(U_\lambda)_1$ and define a linear operator on continuous vector fields by

$$
(KH)(\theta)=\kappa\int_0^\infty e^{Bt}e_1
\big(\mathbf 1_{\{|x|>1\}} H_1\big)(\theta-t\omega_\lambda)\,dt .
$$

It takes values in continuous fields by dominated convergence, since each phase line meets the switching surfaces at only countably many times. Its norm is at most $L_\delta$. The error in linearizing $N(x+\Delta_h x)-N(x)$ by $\mathbf 1_{\{|x|>1\}}\Delta_h x$ is $O_\lambda(|h|)$ and is supported where $\big||x|-1\big|\le C_\lambda|h|$. For fixed $\delta$ and sufficiently small $h$ this set lies in the four crossing bands above. Along any phase line its time per turn is $O_{\lambda,\delta}(|h|)$ by the uniform speed lower bound in those bands. Exponential summation therefore yields

$$
(I-K)\Delta_h W_\lambda=\epsilon K\Delta_h V_\lambda+O_{\lambda,\delta}(h^2)
$$

in supremum norm. The inverse of $I-K$ is bounded, so the difference quotients in $b$ converge uniformly to a continuous field. Together with the continuous flow derivative this proves the assertion.

## 11.5 · A two-dimensional patch

It remains to show that dimension two is attained for every $\lambda\notin C$. We give a local argument because the switches change the Fourier coefficients of the output.

Take $a_*=\pi/2-1/4$ on the rising flank of the positive bump. Direct differentiation gives

$$
\big(X_0,X_0',F_0''\big)(a_*)
=e^{-1/3}\left(1,\frac{32}{9},-\frac{5456440832}{413343}\right).
$$

All three reference quantities are multiplied by $1+\delta$ at parameter $\delta$. Hence on a neighborhood of $a_*$, the actual response is central and $D_\lambda x>0$ for small $\delta$. Since the six rough charts lie outside this neighborhood in the first phase, the input there has the form

$$
f_\delta=A(a)+q\cos b,\qquad
q=\epsilon\eta\sigma^5>0,\qquad A=F_\delta+q\cos a,
$$

where $\eta,\sigma$ are from Section 2. In particular $A''(a_*)\ne0$. The Jacobian determinant of $(f_\delta,D_\lambda f_\delta)$ with respect to $(a,b)$ is

$$
q\big(A''(a)\sin b-\lambda A'(a)\cos b\big).
$$

At $(a_*,\pi/2)$ it is nonzero for every slope.

If $U_\lambda$ had rank at most one throughout a neighborhood of this point, use $(x,b-\lambda a)$ as local $C^1$ coordinates since $D_\lambda x>0$. Rank at most one forces $y,z$ to depend only on $x$ locally. These functions of $x$ are smooth by restriction to one flow line, where the forcing is smooth and $x$ has nonzero derivative. By the first and third equations,

$$
D_\lambda x=1.4y(x)-\kappa x,\qquad
f_\delta=z'(x)D_\lambda x+2.2y(x)+4.8z(x).
$$

Thus both $f_\delta$ and $D_\lambda f_\delta$ would be smooth functions of $x$ alone, contradicting the nonzero determinant. A rank-two point gives the required lower bound by a coordinate projection.

Finally, irrational phase lines are dense. Rational phase lines close and the crossings make the corresponding periodic solutions nonconstant, with dimension one. The argument so far applies for all sufficiently small $\delta$.

## 11.6 · An explicit sufficient range

Here are margins for $0<\delta\le10^{-180}$. The conservative scale comes from the separation constant of the explicit chart. It is not a proposed numerical resolution.

By Section 2.3 and [(1.2)](01-system.md#eq-decay), $\|V_\lambda\|_\infty<10^{-3}$ and its transverse $2/3$-Hölder seminorm is below $10^8$. On $I_\delta$,

$$
4s^2\le\log\frac{1+\delta}{1-\delta}\le3\delta,
\qquad |I_\delta|\le4\sqrt\delta,\qquad L_\delta\le50\sqrt\delta.
$$

These bounds suffice for contraction and the exponent $-1/80$ in the stability estimate. They give $\|W_\lambda\|_\infty\le75\delta^{3/2}$, so $\|U_\lambda-A_\delta\|_\infty\le\delta/8$. The first equation then gives $|D_\lambda x-X_\delta'|\le3\delta$. This also verifies the central patch and positive speed used in Section 11.5.

For $|s|\le\sqrt\delta/4$ the bump $\rho(2s)$ is at least $1-\delta/3$ since $4s^2/(1-4s^2)\le\delta/3$. For $|s|\ge\sqrt\delta$ it is at most $1/(1+4\delta)$. Multiplication by $1+\delta$ and the state error $\delta/8$ leave the signed coordinate strictly above and below one, respectively. In the crossing bands,

$$
|X_\delta'|=(1+\delta)\frac{8|s|\rho(2s)}{(1-4s^2)^2}
\ge 2\sqrt\delta\,(1-5\delta),
$$

which dominates the velocity error.

Finally, Section 2.4 permits $c_* = 10^{-6}\eta\sigma^3/2 = 5\cdot10^{-43}$. Using [(11.2)](11-switching.md#eq-switching-difference), $\|B\|_2<6$ and $\sigma=10^{-6}$, the error on each fiber satisfies

$$
\frac{\|\Delta(W_\lambda\circ P)\|}{\epsilon}
\le 6\cdot10^5\sqrt\delta\,|\Delta r|^{2/3}
+ 450\sigma\delta^{1/4}|\Delta s|
\le (c_*/2)d.
$$

This verifies the remaining smallness condition. ∎

The result concerns this locally attracting branch of stationary responses. It uses short but genuine excursions into both outer regions. It makes no claim of chaos or global attraction.

---

[← Explicit construction](10-explicit.md) · [Article contents](README.md) · [Observation scales →](12-observation.md)
