# 18. How often can a response collapse to a curve?

[Article contents](README.md) · Section 18 of 25

One scalar drive can make the closure of a quasiperiodic trajectory a Hawaiian earring, infinitely many shrinking loops joined at one point. It can do so at just **one** irrational ratio if the drive genuinely uses both clocks. At every other irrational ratio with a continuous stationary response, the first two state coordinates jointly cover a rectangle. A Menger sponge is impossible at *any* ratio.

These conclusions use the physical state $(x,y,z)$ and the placement of the forcing in the third equation. They also apply when the solution visits both outer regions of the circuit.

## 18.1 · A dichotomy in the three physical coordinates

Fix a continuous $f$ on $\mathbb T^2$. For the chosen $\lambda$ assume only that $U=U_\lambda$ is continuous and $U(\theta+t\omega_\lambda)$ solves [(1.1)](01-system.md#eq-chua) on every phase line. Write $S=U(\mathbb T^2)$ and $V=D_\lambda U$. The equation gives continuity of $V$. Put $c(x)=\max(-1,\min(1,x))$. Then

$$
V_x=1.4y-1.12c(x),\qquad V_y=x-y+z,\qquad
V_z=-2.2y-4.8z+f .
$$

For the unrestricted linear equation use $c(x)=x$ throughout. A **moving phase** has $V\ne0$. At every other phase,

<a id="eq-rest"></a>

$$
U=(x,0.8c(x),0.8c(x)-x),\qquad f=5.6c(x)-4.8x.
\tag{18.1}
$$

The term **one angle** means $f(a,b)=F(ka+lb)$ for a continuous $2\pi$-periodic $F$ and integers $(k,l)\ne(0,0)$. This includes the constants. The following statements concern the full phase image. For irrational ratios this is the closure of every stationary trajectory. At rational ratios a single orbit can have a smaller closure.

<a id="thm-curve"></a>

### Theorem 18.1 · Finite sweep or a stable planar projection

Exactly one of the following holds.

1. $S$ is a point or a rectifiable curve of finite length. If there is a moving phase, there is $T_*<\infty$ such that **every** stationary trajectory visits **every** point of $S$ during every time interval of length $T_*$.
2. The projection $\pi:(x,y,z)\mapsto(x,y)$ on $S$ covers a closed rectangle of positive area. The same rectangle is covered by every continuous map sufficiently close to $\pi$ in the uniform norm. In particular the topological dimension of $S$ is at least two.

In case 1 the nonconstant images have Hausdorff and both box dimensions one. In case 2 all three dimensions are at least two. For a fixed drive using more than one angle, **at most one real slope** can admit a stationary map in case 1. This bound is attained by a smooth drive.

We first prove the geometric dichotomy. The bound on the number of slopes is proved in Section 18.4.

### Moving phases supply local clocks

First suppose $V_x$ or $V_y$ is nonzero. Take affine coordinates $(t,r)$ along $\omega_\lambda$ and any independent vector. For $j=x$ or $y$ with $V_j$ of fixed strict sign, strict monotonicity gives continuous local coordinates $(s,r)=(U_j,r)$ by inversion on short intervals. Restrict to a rectangle in these coordinates.

If the other planar coordinate $U_i$ varies with $r$ at fixed $s_0$, take two transverse endpoints with different values. On a smaller interval around $s_0$ these values stay on opposite sides of a fixed nondegenerate interval. The projection $(U_j,U_i)$ then covers a rectangle with strict margins on the four sides of the parameter box. This persists for small continuous perturbations. Indeed, subtract any target in the rectangle, orient the signs from negative to positive and apply the two-dimensional intermediate value theorem. Equivalently, subtract this difference map from the identity and clamp to the box. Brouwer's fixed point theorem gives a fixed point, which the strict signs force into the interior.

This stability implies the asserted bound on covering dimension. If $\dim_{\rm top} S\le1$, any finite open cover has an open refinement of multiplicity at most two, taken finite by compactness. Starting with small oscillation of $\pi$ on the cover, use a subordinate partition of unity to interpolate one projected value per member of the refinement. The result is uniformly close to $\pi$ and lies in finitely many line segments, a contradiction.

Hence, unless case 2 holds, $x,y$ depend only on $s$. They are $C^1$ in $s$ by restriction to one flow line. The first equation makes $V_x$ a function of $s$ as well. If $s=x$, we recover $V_y=y'(s)V_x$. If $s=y$, use

$$
x'(s)V_y=1.4s-1.12c(x(s)).
$$

The derivative $x'(s)$ cannot vanish throughout an interval, since then the right side would vary and the left side would be zero. Thus $V_y$ depends only on $s$ on a dense set of slices and hence on the entire box. Now $z=V_y-x+y$ depends only on $s$. Restriction to one flow line gives $z\in C^1$ as a function of $s$, so $V_z=z'(s)D_\lambda s$ and then $f$ depend only on $s$ as well.

At a moving phase with $V_x=V_y=0$, take $s=V_y=x-y+z$. Its flow derivative $V_x-V_y+V_z$ is nonzero nearby. Use a rectangle in $(s,r)$ as before. On each slice $s\ne0$, the preceding argument shows that $U,V,f$ locally depend only on $y$. One can locally replace $y$ by $s$ since both have nonzero time derivative. Thus on each such connected slice $U,V,f$ are constant. Continuity extends the assertion to $s=0$, and $D_\lambda s$ again depends only on $s$.

In all cases replace $s$ by a primitive of $1/(D_\lambda s)$, whose time derivative is one. On smaller boxes we obtain

<a id="eq-local-clock"></a>

$$
U(t,r)=P(t+\phi(r)),\qquad V(t,r)=P'(t+\phi(r)),\qquad
f(t,r)=F(t+\phi(r)).
\tag{18.2}
$$

Here $\phi,F$ are continuous and $P$ is a regular $C^1$ arc with one strictly monotone coordinate. In particular nearby trajectories in this box differ only by a time shift. No differentiability in $r$ was used.

### A whole curve in a bounded time

On the universal cover write $(t,r)=(a,b-\lambda a)$, with lattice

$$
\mathcal L=\{2\pi(m,n-\lambda m):m,n\in\mathbb Z\}.
$$

Every moving point belongs to a unique graph $t=g(r)$, $r\in\mathbb R$, along which $(U,V)$ equals its value there. Locally this follows from (18.2), which also fixes $f$ on the graph. For continuation, the phases with this same pair of values form a compact subset of the moving set. Finitely many smaller boxes inside clock boxes cover that subset. In each, a level through any point of the smaller box continues in both transverse directions by a fixed positive distance in the larger box. Taking the smallest such distance proves global continuation. Two such graphs are identical or disjoint.

Choose one graph $g$. It has a nonzero lattice period in the sense

$$
g(r+\ell_r)=g(r)+\ell_t,\qquad \ell\in\mathcal L,\quad \ell_r>0.
$$

Indeed two of the points $(g(n),n)$ at distinct integer $n$ reduce to the same clock box of transverse width less than $1/2$, using the finite cover. Their translated graphs agree in that box by local uniqueness of the level, hence agree everywhere. The difference of the translating lattice vectors has nonzero transverse component.

Write $g(r)=\kappa r+h(r)$, where $\kappa=\ell_t/\ell_r$ and $h$ is continuous periodic. Choose $d\in\mathcal L$ with $\Delta=d_t-\kappa d_r>0$. The translates

$$
g_n(r)=g(r-nd_r)+nd_t=\kappa r+n\Delta+h(r-nd_r)
$$

are strictly ordered in $n$. Consecutive differences have average $\Delta$ over a period, and the graphs cannot intersect without coinciding. At each fixed $r$ these values go to both infinities, with successive gaps bounded by $M=\Delta+\max h-\min h$.

Any other moving graph either equals a boundary graph or lies entirely in one of the strips between consecutive graphs, by connectedness. Translation by a multiple of $d$ puts a representative in *any* chosen closed strip. Each segment of a line $r=\mathrm{const}$ between successive boundaries therefore visits every moving state. Every rest state is a limit of moving states. Indeed, follow its phase line until the first approach to motion, which occurs in finite time because the line meets a boundary graph. The state stays constant up to that approach. The image of the closed segment is compact, so it contains these limits too. Every time interval of length $3M$ contains such a segment.

The segment has a $C^1$ image of finite length. If there is no moving phase, (18.1) puts the connected image on a piecewise linear arc. A nonconstant connected image projects onto a nondegenerate interval in some coordinate, and a finite length parametrization gives the matching upper bound on the dimensions. This proves the dichotomy. ∎

## 18.2 · What a finite sweep excludes

**A hole visible in the first two coordinates.** In case 1 with some motion, $S$ cannot even be contractible. A segment between consecutive boundary graphs is a closed path in state space covering $S$. Along it $x$ is nonconstant, since constant $x$ would force constant $y$ and then constant $z$. Take a short increasing piece of $x$. Its planar image is a graph strictly above the nullcline $y=0.8c(x)$. Between this graph and the nullcline choose a point $p$ outside $\pi(S)$, possible because the whole projected path has finite length.

Every crossing of the upward vertical ray from $p$ is rightward by the first equation, and there is at least one. All crossings are transverse and finite in number by compactness, counting a common endpoint only once. The projected closed path has strictly negative winding number about $p$. This puts $p$ in a bounded complementary component, and the map $u\mapsto(\pi(u)-p)/|\pi(u)-p|$ from $S$ to the circle has nonzero degree on this loop. In particular a tree is impossible.

**A space branching everywhere.** A Menger sponge, including any homeomorphic copy, has topological dimension one and no nonempty relatively open planar subset. See [Anderson's characterization](https://www.jstor.org/stable/1970007) as stated in [Hart and Kunen, Theorem 2.1](https://arxiv.org/abs/0710.1085).

Case 2 excludes this dimension. In case 1 the moving boxes give countably many compact regular arcs covering all moving states, by taking a countable subcover and exhausting each clock interval by compact subintervals. The rest states form a compact subset of (18.1). Baire's theorem gives a nonempty relatively open part of $S$ in one of these planar or arc-like pieces. This excludes the Menger sponge. A rational single stationary orbit is periodic. Its moving times give countably many compact regular arcs by time subdivision and exhaustion, and the same argument applies. The conclusion concerns the entire closure. A larger closure can of course contain a sponge as a subset.

There is also a gap in observation time. For irrational ratios the [time to become $\varepsilon$-dense](12-observation.md#thm-cantor-time) is either bounded uniformly down to $\varepsilon=0$, or at least $c/\varepsilon$ for small $\varepsilon$. In the second case the projected trajectory of length at most $\|V\|_\infty T$ has an $\varepsilon$-neighborhood of area at most $C(\varepsilon^2+\varepsilon\|V\|_\infty T)$ by subdivision into pieces of length at most $\varepsilon$. It must cover the rectangle.

## 18.3 · A genuine two-clock collapse requires rest

<a id="prop-rest"></a>

### Proposition 18.2 · Positive area of zero velocity

At irrational $\lambda$, if $f$ uses more than one angle and case 1 holds, the set $\{V=0\}$ has positive Haar area.

**Proof.** Suppose the rest set is null. For two disjoint moving graphs $g<k$, the elapsed time spent moving between them is independent of $r$. To verify this, take the moving times in $(g(r_0),k(r_0))$ at one transversal $r_0$. Continue each along its graph to $r$. This gives an order-preserving bijection onto the moving times at $r$, with inverse given by continuation back. Locally on these open sets of times the bijection is a translation. Indeed, a compact piece of the graph from $r_0$ to $r$ is covered by finitely many clock boxes, and a sufficiently small time displacement propagates through them unchanged by (18.2). Thus the correspondence preserves length, by summing over the interval components.

For almost every $r$ the moving time equals $k(r)-g(r)$ by Fubini, so this gap is constant everywhere by continuity. In particular every lattice translate of $g$ differs by a constant from $g$. For $g(r)=\kappa r+h(r)$ as above this says $h(r-z_r)-h(r)$ is constant for every $z\in\mathcal L$. Boundedness forces the constant to vanish. The transverse lattice components are dense for irrational $\lambda$, so $h$ is constant. All moving graphs are parallel straight lines. They have a lattice period, and $f$ is constant on each of them. The moving phases are dense, so $f$ is invariant under the whole line direction. It factors through the primitive integer angle perpendicular to that direction in $(a,b)$ coordinates, a contradiction. ∎

In particular an input analytic along each flow line and using more than one angle must give case 2 at every irrational ratio where a continuous stationary map exists. On each line the analytic signal is nonconstant by density. Its derivative vanishes at every accumulation point of rest times, by (18.1), the Lipschitz dependence there on $x$ and $\dot x=0$. Such zeros are isolated, and isolated rest times themselves form a countable set. Fubini gives zero rest area. This applies to $A\sin a+B\sin b$ with $AB\ne0$, even across switches.

## 18.4 · Why two collapsed slopes force one angle

We finish Theorem 18.1. Suppose $\lambda\ne\mu$ both admit stationary maps in case 1 for the same nonconstant $f$. Use coordinates $(a,b)=t\omega_\lambda+r\omega_\mu$ on the universal cover. We denote the two velocities by $V^\lambda,V^\mu$.

**Choosing levels.** Discard the countably many values of $f$ whose level sets contain open sets. Also discard all values at $\lambda$-rest points on the lines $r\in\mathbb Q$ and at $\mu$-rest points on the lines $t\in\mathbb Q$. These additional values form a null set. On each such line the corresponding $x$ is $C^1$ in time and the rest values of $x$ are critical values. On compact intervals the critical values have length zero, as one sees by subdividing into intervals where the derivative oscillates by at most $\epsilon$ and summing the image lengths of those meeting the critical set. Use (18.1) and a countable exhaustion. Call the remaining real values good.

**Straight lines at good levels.** Consider any good level point with $V^\lambda\ne0$. Its local $\lambda$-graph $t=s_0-\phi(r)$ carries a fixed state, velocity and input by (18.2). Wherever $V^\mu\ne0$ on this graph, a second representation gives

$$
F(t+\phi(r))=f(t,r)=G(r+\psi(t)).
$$

On a small connected piece of the graph, $r+\psi(t)$ must be constant. Otherwise $G$ is constant at this good value on a nondegenerate interval, yielding an open level set. In particular $V^\mu$ is locally constant where nonzero along the graph. By continuity on a connected arc it is either identically zero or everywhere a fixed nonzero vector. In the zero case $t$ on the graph avoids every rational number by the choice of level, hence is constant.

In the nonzero case the graph is also straight. Choose $s_n\to s_0$, $s_n\ne s_0$, with $F(s_n)$ good. These exist since $F$ varies in every neighborhood of $s_0$ and the discarded set is null. Shrink the $r$-interval once so that for $s=s_0,s_n$ the two representations apply and

$$
r+\psi(s-\phi(r))=C_s
$$

on this interval. In particular $\phi$ is injective there. On the nondegenerate interval $J$ of values $u=s_0-\phi(r)$ we have

$$
\psi(u+s_n-s_0)-\psi(u)=C_{s_n}-C_{s_0}.
$$

This forces $\psi$ to be affine on $J$. Indeed, for any two interior endpoints take as many steps of size $s_n-s_0$ as fit between them, starting at the appropriate end. By continuity the quotients $(C_{s_n}-C_{s_0})/(s_n-s_0)$ converge to the secant slope between those endpoints. All secant slopes thus agree. The equation for $s_0$ now gives an affine $\phi$.

We have obtained a straight segment with both velocities and $f$ constant. It extends to the entire line. At a putative finite endpoint the same good value and nonzero $V^\lambda$ persist, and local uniqueness of the $\lambda$-graph continues the segment with the same direction. The argument with $\lambda,\mu$ exchanged covers points with only $V^\mu\ne0$ as well.

**One common direction.** In any open box where $f$ varies, it varies on some segment of one of the two coordinate families, and by continuity on such a segment with rational fixed coordinate. There it assumes distinct good values, each at a moving phase for the corresponding slope. The complete lines just constructed must have rational direction in $(a,b)$, since an irrational line would be dense on the torus. Two lines with distinct values must be parallel, since nonparallel lines intersect in the plane. Comparing with two distinct values fixes the same direction for all constructed lines.

Every point where $f$ is not locally constant is a limit of points on these lines. Continuity gives constancy on the parallel line through each such point. A line missing all these points also has constant $f$ by connectedness. Thus $f$ factors through one integer angle, as asserted. ∎

For the central linear response the converse holds at *every* slope. A one-angle input gives a one-angle response by [(1.3)](01-system.md#eq-response). If the angle advances, the whole image is a periodic $C^1$ curve or a point. If it is frozen the image lies on a line by (18.1).

## 18.5 · Sharpness, with infinitely many loops

Fix any target slope $\lambda_0$. Take $a\in(-\pi,\pi)$, $r=b-\lambda_0 a$, $s=a+\tfrac14\sin r$ and a real smooth nonzero $H$ supported in $[-1,1]$. Define the single drive, with $D$ from [Section 1](01-system.md), by

$$
f(a,b)=\frac{\eta}{1.4}D(\partial_s)H(s).
$$

It vanishes near the seam in $a$. Choose $\eta>0$ small enough to stay central at all slopes. At $\lambda_0$ we have $D_{\lambda_0}s=1$ in this chart, so the state is an invertible linear transform of $\eta(H,H',H'')(s)$. Explicitly $x=\eta H$, $y=(\dot x+1.12x)/1.4$, $z=\dot y-x+y$. All formulas glue at zero. This drive uses both angles. The nonconstant scalar signal $D(\partial_s)H$ has nonzero derivative on some interval. A constant direction $(p,q)$ preserving the signal would satisfy

$$
p+\tfrac14(q-\lambda_0p)\cos r=0
$$

for every $r$ by fixing $s$ in that interval, forcing $p=q=0$. At every other slope the smooth response therefore has a planar rectangle in projection and dimension exactly two.

For a single circle take $H=\rho$ with $\rho(u)=\exp(1-1/(1-u^2))$ for $|u|<1$ and zero otherwise. For a **Hawaiian earring** take

$$
H(s)=\sum_{n\ge1}e^{-1/w_n}\rho((s-2^{-n})/w_n),\qquad
w_n=2^{-n-3}.
$$

The supports are disjoint and every derivative series converges uniformly. Each bump gives a simple loop in jet space. Its interior parameter is recovered from the bump height and the sign of its derivative, and both endpoints map to zero. Distinct loops intersect only at zero. To see this, on a positive bump put $L=H'/H$, $K=H''/H-L^2$ and $u=(s-2^{-n})/w_n$. For $u\ne0$,

$$
L=\frac{-2u}{w_n(1-u^2)^2},\qquad
\frac K{L^2}=-\frac{(1+3u^2)(1-u^2)}{2u^2}.
$$

The second expression increases strictly with $|u|$. Together the two values determine $u$ and $w_n$. At $L=0$ the value $K=-2/w_n^2$ distinguishes the peaks. The loops shrink to the origin in all three coordinates. Matching them one by one to the circles of a planar Hawaiian earring gives a homeomorphism by continuity at the common point and compactness.

Thus even a smooth drive can switch between infinitely many joined loops at one irrational ratio and a two-dimensional image at every other irrational ratio. The infinitely many loops here accumulate at a single point. The Menger obstruction explains why branching cannot instead occur in every relatively open part of a one-dimensional image.

---

[← Knotted tori](17-knots.md) · [Article contents](README.md) · [Critical Cantor set →](19-critical.md)
