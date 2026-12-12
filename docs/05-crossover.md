# 5. A single exceptional slope and its resolution scale

[Article contents](README.md) · Section 5 of 25

This construction uses one fixed scalar profile and one distinguished direction. It also gives a two-parameter estimate for the number of balls needed at a finite resolution. Write $N_\varepsilon(S)$ for the least number of Euclidean balls of radius $\varepsilon$ covering $S$, and set $\omega_\lambda=(1,\lambda)$, $D_\lambda=\omega_\lambda\cdot\nabla$. Let $\lambda_0=(1+\sqrt{5})/2$. We work with the phase image $S_\lambda=U_\lambda(\mathbb T^2)$, where

$$
U_\lambda(\theta)=\int_0^\infty e^{Bt}e_3
f(\theta-t\omega_\lambda)\,dt .
$$

For irrational $\lambda$, this is the closure of any stationary response trajectory by density of the phases. At a rational slope, the phase image need not be the closure of a single trajectory.

<a id="thm-crossover"></a>

### Theorem 5.1 · The crossover scale

There is an arbitrarily small scalar $C^{0,2/3}$ profile $f$ for which $S_{\lambda_0}$ has Hausdorff and box dimensions $5/2$. For every $\lambda\ne\lambda_0$, the map $U_\lambda$ is $C^1$ and both dimensions of $S_\lambda$ are exactly $2$. Write $\delta=\lambda-\lambda_0$. Uniformly for $0<|\delta|<\delta_*$ and $0<\varepsilon<\varepsilon_*$,

<a id="eq-crossover"></a>

$$
N_\varepsilon(S_\lambda)\asymp
\min\bigl\{\varepsilon^{-5/2},\
|\delta|^{-1/3}\varepsilon^{-2}\bigr\}.
\tag{5.1}
$$

The constants may depend on the fixed profile, including its amplitude.

## 5.1 · The planar curve

Identify the plane with $\mathbb C$. Let $p_0,\ldots,p_8$ be the following points in order, and define the contracting similarities $L_j$ by

$$
(p_0,\ldots,p_8)=\tfrac14(0,1,1+i,2+i,2,2-i,3-i,3,4),
\qquad L_j(z)=p_j+(p_{j+1}-p_j)z\quad (0\le j<8).
$$

The quadratic Koch curve $K=(K_1,K_2)$, also called the Minkowski sausage, is parametrized on $[0,1]$ by

$$
K\bigl((j+v)/8\bigr)=L_j(K(v)),\qquad 0\le v\le1.
$$

These equations define a contraction in the uniform norm on continuous paths from $0$ to $1$, so the parametrization exists and is unique. Extend it by constants beyond the two endpoints.

The closed diamond $Q=\{(x,y): |x-1/2|+|y|\le1/2\}$ contains all eight $L_j(Q)$, which have pairwise disjoint interiors. Indeed, after rescaling by four, the centers are the midpoints of the eight distinct unit grid edges above. Their mutual $\ell^1$ distances are at least one, and their $\ell^1$ distances from $(2,0)$ are at most $3/2$. Each rescaled diamond has $\ell^1$ radius $1/2$. Induction now gives $8^k$ level-$k$ diamonds of diameter $h=4^{-k}$ with disjoint interiors. Each contains the image of its parameter interval of length $8^{-k}$, with endpoints at distance $h$. An interval of length at most $8^{-k}$ is covered by at most two consecutive level-$k$ intervals inside $[0,1]$. This proves the $2/3$-Hölder estimate for $K$. Area comparison shows that a ball of radius $h$ meets only a bounded number of level-$k$ diamonds. The pushforward of Lebesgue measure therefore assigns every ball of radius $r\le1$ mass at most $C r^{3/2}$ by comparison with the nearest larger level. This argument uses no separation of adjacent endpoints.

## 5.2 · Realizing the curve through one input

Use the chart $(s,r)\mapsto(s,r+\lambda_0s)\pmod{2\pi}$ on $(-1/4,5/4)^2$. It is injective since its first coordinate distinguishes all $s$ and then its second distinguishes all $r$. In this chart $D_{\lambda_0}=\partial_s$. Choose a smooth compactly supported cutoff $\chi$ equal to one on a neighborhood of $[0,1]^2$. For instance, take $\chi(s,r)=b(s)b(r)$, where

$$
p(t)=\begin{cases} e^{-1/t},&t>0,\\0,&t\le0,\end{cases}
\qquad q(t)=\frac{p(t)}{p(t)+p(1-t)},\qquad
b(t)=q(16t+2)q(18-16t).
$$

For a fixed small $\eta>0$ define

$$
\begin{aligned}
X&=\eta\chi(s,r)\bigl(s^3+sK_1(r)+K_2(r)\bigr),\\
Y&=(\partial_s X+1.12X)/1.4,\qquad
Z=\partial_s Y-X+Y,\\
f&=\partial_s Z+2.2Y+4.8Z .
\end{aligned}
$$

Extend all four functions by zero off the chart. Both $f$ and $D_{\lambda_0} f$ are $2/3$-Hölder on the torus. All $s$ derivatives used here leave $K$ untouched. The profile is fixed as $\lambda$ varies. Taking $\eta$ sufficiently small makes $\|f\|_\infty\int_0^\infty\|e^{Bt}e_3\|\,dt<1/2$, so every stationary response stays strictly in the central linear branch. At $\lambda_0$, direct substitution and uniqueness of the bounded entire solution give $U_{\lambda_0}=(X,Y,Z)$.

For $u=(x,y,z)$ define

$$
d_1=1.4y-1.12x,\qquad d_2=1.4(x-y+z)-1.12d_1,\qquad
a=\frac{d_2}{6\eta},\qquad b_*=\frac{d_1}{\eta}-3a^2 ,
$$

$$
G(u)=\bigl(a,b_*,x/\eta-a^3-a b_*\bigr).
$$

The polynomial $G$ is Lipschitz with a common constant $L\ge1$ on a closed ball containing all $S_\lambda$. Throughout the core $[0,1]^2$ we have

<a id="eq-crossover-core"></a>

$$
G\bigl(U_{\lambda_0}(s,r+\lambda_0s)\bigr)=(s,K(r)).
\tag{5.2}
$$

The product of Lebesgue measure in $s$ and the measure on $K$ above gives mass at most $C r^{5/2}$ to balls of radius $r$. The mass distribution principle and Lipschitz monotonicity of Hausdorff dimension give $\dim_{\rm H} S_{\lambda_0}\ge5/2$.

## 5.3 · Uniform bounds and sharpness

**Proof of Theorem [5.1](05-crossover.md#thm-crossover).** The integral for $U_\lambda$ gives a uniform $2/3$-Hölder bound in the phases. Variation of constants along the flow gives the continuous directional derivative $D_\lambda U_\lambda=BU_\lambda+e_3 f$, uniformly bounded. For $\lambda$ near $\lambda_0$ a bounded phase fundamental domain can be covered in coordinates along $\omega_\lambda$ and $(0,1)$ by $O(\varepsilon^{-5/2})$ rectangles of side lengths $\varepsilon$ and $\varepsilon^{3/2}$. Their images have diameter $O(\varepsilon)$. This proves the first upper bound, including the matching dimension bound at $\delta=0$.

Differentiation under the integral in direction $\omega_{\lambda_0}$ is valid because $D_{\lambda_0}f$ is continuous and the kernel decays exponentially. For $\delta\ne0$, continuous derivatives along the two independent directions imply $U_\lambda\in C^1$. For $V=U_\lambda-U_{\lambda_0}$, the Hölder estimates for $f$ and $D_{\lambda_0}f$ and the finite $2/3$ moment of the kernel imply

$$
\|V\|_\infty+\|D_{\lambda_0}V\|_\infty\le C|\delta|^{2/3}.
$$

Subtracting the response equations yields $\delta\partial_2 U_\lambda=BV-D_{\lambda_0}V$. Thus $\|\partial_2 U_\lambda\|_\infty\le C|\delta|^{-1/3}$. Taking rectangle sides $\varepsilon$ and $\varepsilon|\delta|^{1/3}$ in the same directions gives the other upper bound.

### Rank at every other slope

On the open core, elimination of $Y,Z$ gives

$$
(1.4/\eta)f=P(s)+(12.096+1.12s)K_1(r)+1.12K_2(r),
\qquad P(s)=6+41.52s+36.288s^2+1.12s^3 .
$$

Here $f$ is evaluated in the chart. This function is nowhere locally $C^1$ on the core. Otherwise two distinct nearby $s$ values would recover both components of $K$ as $C^1$ functions on an open $r$ interval. Such an interval contains a whole level interval, whose image is a similar copy of the dimension-$3/2$ curve.

Fix any $\lambda\ne\lambda_0$ and denote the response in this chart by $(x,y,z)$. Suppose its rank never exceeds one. If $\partial_s x$ is nonzero somewhere in the open core, then $(x,r)$ are $C^1$ local coordinates there. The rank assumption forces $y,z$ to depend only on $x$ locally, so the response has the form $V_*(x)$ with $V_*$ of class $C^1$. Its first and third equations then give

$$
f=V_{*,3}'(x)(B V_*(x))_1-(B V_*(x))_3 .
$$

Thus $f$ depends only on $x$ locally. This dependence is $C^1$ by fixing $r$ and using the $C^1$ inverse from $x$ to $s$, since $f$ is smooth in $s$. This contradicts lack of local $C^1$ regularity. Therefore $x$ is independent of $s$ throughout the open core. Since $D_\lambda=\partial_s+\delta\partial_r$ there, the first, second and third equations successively imply the same for $y,z,f$, contradicting the displayed cubic term. A rank-two point supplies the Hausdorff lower bound two by coordinate projection.

### The uniform covering lower bound

For the lower bound write $W_\delta(s,r)=G(U_\lambda(s,r+\lambda_0s))$ on the core. By [(5.2)](05-crossover.md#eq-crossover-core), $\|W_\delta-(s,K(r))\|_\infty\le E=C_0|\delta|^{2/3}$. Take the smallest power $h=4^{-k}$ satisfying $h\ge16\max(E,L\varepsilon)$, with the thresholds chosen so $h\le1$. Partition the $s$ interval into intervals $I$ of length $h$ and the $r$ interval into level-$k$ intervals $J$. The $h^{-5/2}$ product blocks $I\times Q_J$, where $Q_J$ is the corresponding diamond, have disjoint interiors, volume $h^3/2$ and diameter at most $\sqrt{2}h$. Each has only $O(1)$ neighbors within distance $2h$ by volume comparison. Greedy selection retains at least $c h^{-5/2}$ blocks with pairwise distance at least $2h$. The corresponding $W_\delta(I\times J)$ are separated by at least $2h-2E$.

On each selected rectangle project $W_\delta$ onto its first coordinate and the oriented chord of $K(J)$, translating the two starting coordinates to zero. Before perturbation, the first coordinate equals $0,h$ on the respective $s$ faces and the second equals $0,h$ on the respective $r$ faces. After perturbation the face values err by at most $E$. The Poincaré–Miranda theorem applied after subtracting any target point in $[h/4,3h/4]^2$ shows that the projected image covers this square. Monotonicity along the chord is unnecessary.

An $\varepsilon$-ball in response space has intersection with $S_\lambda$ whose $G$ image has diameter at most $2L\varepsilon$. It can meet only one selected image, and its projection has area at most $C(L\varepsilon)^2$. Hence

$$
N_\varepsilon(S_\lambda)\ge
c h^{-5/2}\bigl(h/(L\varepsilon)\bigr)^2
\ge c'\varepsilon^{-2}
\max(\varepsilon,|\delta|^{2/3})^{-1/2}.
$$

This proves [(5.1)](05-crossover.md#eq-crossover). ∎

## 5.4 · How long must one observe the response?

For an initial phase $\theta$ define the stationary trajectory segment and its filling time in the three state coordinates by

$$
A_{\lambda,\theta}(T)=
\{U_\lambda(\theta+t\omega_\lambda):0\le t\le T\},\qquad
T_{\lambda,\theta}(\varepsilon)=
\inf\{T\ge0:d_{\rm H}(A_{\lambda,\theta}(T),S_\lambda)
\le\varepsilon\},
$$

where $d_{\rm H}$ denotes Hausdorff distance. Put

$$
M(\varepsilon,\delta)=
\begin{cases}
\varepsilon^{-3/2},&\delta=0,\\
\min\{\varepsilon^{-3/2},|\delta|^{-1/3}\varepsilon^{-1}\},
&\delta\ne0 .
\end{cases}
$$

<a id="cor-crossover-time"></a>

### Corollary 5.2 · Observation time

For irrational $\lambda$ with $|\lambda-\lambda_0|<\delta_*$ and sufficiently small $\varepsilon>0$, there are constants $c,C>0$ independent of $\theta,\lambda,\varepsilon$ such that

$$
c M(\varepsilon,\delta)\le T_{\lambda,\theta}(\varepsilon)
\le 2\pi q
$$

whenever $q$ is a continued-fraction convergent denominator of $\lambda$ with $q\ge C M(\varepsilon,\delta)$. If the partial quotients are bounded by $A$, then $T_{\lambda,\theta}(\varepsilon)\asymp M(\varepsilon,\delta)$ with comparison constants allowed to depend on $A$. In particular the golden-ratio response has filling time of order $\varepsilon^{-3/2}$.

**Proof.** The trajectory speed is bounded by a fixed $V_0\ge1$ by the response equation. If the segment is $\varepsilon$-dense in $S_\lambda$, then sampling it at intervals of length $\varepsilon/V_0$ gives

$$
N_{2\varepsilon}(S_\lambda)\le 1+V_0T/\varepsilon .
$$

The covering estimates just proved, including the same lower bound with $E=0$ at $\delta=0$, give $N_{2\varepsilon}(S_\lambda)\ge c_1 M(\varepsilon,\delta)/\varepsilon$. This proves the lower bound.

Conversely, fix a target phase $(a,b)$. Choose $t_0\in[0,2\pi)$ so that the first angle at time $t_0$ equals $a$. At the $q$ times $t_0+2\pi j$, $0\le j<q$, the second angles form a translate of $2\pi j\lambda$ modulo $2\pi$. For a convergent $p/q$, the bound $|\lambda-p/q|<1/q^2$ places each within $2\pi/q$ of the corresponding point of a translated uniform $q$-grid, since $p,q$ are coprime. One of these second angles is within $3\pi/q$ of $b$. The phase Hölder bound and, for $\delta\ne0$, the transverse derivative estimate bound the state error by

$$
C_1\min\{q^{-2/3},|\delta|^{-1/3}q^{-1}\},
$$

using only the first term at $\delta=0$. This is at most $\varepsilon$ when $q\ge C M(\varepsilon,\delta)$ for sufficiently large fixed $C$. All the times are below $2\pi q$. Finally, consecutive convergent denominators satisfy $q_{k+1}\le(A+1)q_k$ when the partial quotients are bounded by $A$, so the first denominator reaching the required threshold overshoots it by at most this factor. ∎

For such bounded partial quotients, one may target $\varepsilon/2$ in the continuous observation and sample at intervals of at most $\varepsilon/(2V_0)$. A uniform mesh of this step size needs $O_A(M(\varepsilon,\delta)/\varepsilon)$ points, which is optimal up to constants by the covering lower bound. This statement concerns samples of the stationary response and makes no error estimate for a numerical time integrator.

---

[← Prescribed sets](04-random.md) · [Article contents](README.md) · [Published examples →](06-audit.md)
