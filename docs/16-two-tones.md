# 16. What two sinusoids can do after switching

[Article contents](README.md) · Section 16 of 19

Take the full switching circuit [(1.1)](01-system.md#eq-chua) with arbitrary nonzero real amplitudes and irrational frequency ratio,

$$
f(a,b)=A\sin a+C\sin b,\qquad AC\ne0,\qquad \lambda\notin\mathbb Q.
$$

There is no smallness assumption. The dimension claims concern bounded trajectories. The circuit also admits escape to infinity, as the unstable component calculation in Section 16.7 shows.

<a id="thm-two-tones"></a>

### Theorem 16.1 · A restriction on the time spent in the central region

Every continuous stationary response has zero three-dimensional volume. Its Hausdorff, packing and both box dimensions are at least two. They are **all exactly two** unless its scalar exponent $\chi$ defined below vanishes. For $\chi=0$ the fraction $m$ of time in $|x|<1$ must satisfy

$$
\frac67<m<\frac{r_0}{r_0-r_1}=0.87309673\ldots ,
\tag{16.1}
$$

where $r_0,r_1$ are the largest real eigenvalues of the outer and central linear parts. In particular a jump above dimension two on a continuous branch requires the circuit to spend between about $12.69\%$ and $14.29\%$ of its time outside the central region. A locally uniformly exponentially attracting continuous branch always has dimension two. Here uniform exponential attraction means a same-phase state error bounded by $C_0e^{-ct}$ times its initial norm on a fixed neighborhood.

There are restrictions beyond continuous responses.

- Every compact minimal invariant set of the joint phase and state flow has a physical projection with empty interior.
- Every compactly supported ergodic invariant probability has a singular distribution in the three physical coordinates. For $\chi\ne0$ this distribution is two-rectifiable, even if its supporting graph is only measurable. Its closed support can have larger dimension than the measure.
- The time-one map on any compact invariant set has zero topological entropy.

Here a minimal set is a nonempty compact invariant set without a proper nonempty compact invariant subset. Two-rectifiability means absolute continuity with respect to two-dimensional Hausdorff measure on a countable union of Lipschitz images of subsets of the plane.

[Theorem 16.4](16-two-tones.md#thm-tone-regimes) also classifies every bounded forward orbit’s limit set in two explicit amplitude ranges, including all sufficiently large first-tone amplitudes. The argument reduces the problem to one scalar variable over the two clocks. A second step is essential for the observable of this article. We show that **dropping both clocks preserves the dimensions of every compact invariant set** in the reduced coordinates.

## 16.1 · An explicit squeezing inequality

Write $s(x)=\max(-1,\min(x,1))$, $\kappa=1.12$. The first equation is $\dot x=1.4y-\kappa s(x)$. For the difference $v=(X,Y,Z)$ of two solutions at the same slope, with input difference $g$, we have

$$
\dot v=M_jv+e_3g,\qquad
M_j=\begin{pmatrix}
-\kappa j&1.4&0\\1&-1&1\\0&-2.2&-4.8
\end{pmatrix},
\qquad 0\le j\le1,
$$

using a secant slope of $s$. Put $\nu=1.3$ and

$$
Q(v)=-X^2+1.4Y^2+0.8YZ+0.3Z^2.
$$

The block in $(Y,Z)$ is positive definite. Direct differentiation gives

$$
\dot Q+2\nu Q
\le -v^{\mathsf T}
\begin{pmatrix}
0.36&0&-0.4\\0&0.92&0.54\\-0.4&0.54&1.3
\end{pmatrix}v+(0.8Y+0.6Z)g
\le -0.05|v|^2+5g^2 .
\tag{16.2}
$$

Indeed $j=1$ maximizes the left side for fixed $v,g$. Subtracting $0.1I$ from the displayed matrix gives leading minors $0.26,0.2132,0.048824$.

Call a solution admissible if $\int_{-\infty}^0e^{2\nu t}|u(t)|^2\,dt<\infty$. This property is preserved by every finite shift of time. All bounded complete solutions are admissible.

**Claim.** For every choice of $(a,b,x)$ at time zero there is exactly one admissible solution. Its state $H(a,b,x)=(x,Y_*(a,b,x),Z_*(a,b,x))$ depends globally Lipschitz continuously on these three coordinates.

For existence, start at $-T$ with state $(\xi,0,0)$. For two starts at the same phases, integrating (16.2) with weight $e^{2\nu t}$ shows that the terminal first-coordinate difference has absolute value at least $e^{-\nu T}|\Delta\xi|$ and keeps its sign. Thus the continuous shooting map is increasing and onto. Choose $\xi$ to give the prescribed terminal $x$. Compare this solution with the unforced zero solution in (16.2). The weighted integral of the state squared and the terminal $Y,Z$ block of $Q$ are bounded independently of $T$, since the initial contribution is nonpositive. Take a convergent subsequence of terminal states as $T\to\infty$. Continuous dependence on finite time intervals and the integral bound give admissibility of the limit.

For any two admissible solutions the initial term $e^{-2\nu T}Q(v(-T))$ tends to zero along a sequence $T\to\infty$ by integrability. With $d$ the distance between their initial phases, $|g(t)|\le (|A|+|C|)d$. It follows that

$$
1.4Y(0)^2+0.8Y(0)Z(0)+0.3Z(0)^2
+0.05\int_{-\infty}^0e^{2\nu t}|v(t)|^2\,dt
\le X(0)^2+\frac{5(|A|+|C|)^2}{2\nu}d^2 .
\tag{16.3}
$$

This proves uniqueness and the Lipschitz bound. The reduced flow $\Psi_t$ therefore has equations

$$
\dot a=1,\qquad \dot b=\lambda,\qquad
\dot x=1.4Y_*(a,b,x)-\kappa s(x).
\tag{16.4}
$$

In each fiber over a phase it preserves strict order in $x$.

## 16.2 · Smooth dependence despite grazing

Each encounter with $x=\sigma$, $\sigma=\pm1$, is isolated in time. Continue the state at an encounter using the **central** linear equation in both time directions. The continuation is analytic. It cannot have $x\equiv\sigma$ on an interval, since that would force $y=0.8\sigma$, $z=-0.2\sigma$ and $f=0.8\sigma$ there. Thus the first-coordinate difference from $\sigma$ has a first nonzero Taylor term of order $k\ge1$. On the continued solution the error in the actual differential equation is $O(|t-t_0|^k)$. The Lipschitz bound and Gronwall's inequality give a state error $O(|t-t_0|^{k+1})$ in both time directions. The leading term survives. Closedness of the contact set now gives only finitely many contacts on any bounded time interval.

In fact $H$ and each finite-time map $\Psi_t$ are $C^1$. Here is the argument since classical smooth dependence does not directly apply at the two planes. Take difference quotients of admissible solutions, dividing by the size of the increment in $(a,b,x)$, along a sequence of directions converging to $(h_a,h_b,h_x)$. Inequality (16.3) bounds the terminal values and weighted integrals. On every bounded time interval the differential equation then bounds the quotients and their Lipschitz constants. Any locally uniform subsequential limit $V$ is admissible and satisfies

$$
\dot V=M_{j(t)}V+
e_3\big[A h_a\cos(a+t)+C h_b\cos(b+\lambda t)\big],
\quad V_1(0)=h_x,\quad j(t)=\mathbf 1_{\{|x(t)|<1\}}.
\tag{16.5}
$$

To pass to the integral equation use bounded convergence away from the finite set of contacts. The linear problem has at most one admissible solution by (16.2) with $g=0$. Hence the limit exists, is linear in the direction and gives the derivative. The same compactness and uniqueness proof for (16.5) as the base point varies gives continuity of that derivative. In particular the finite-time reduced maps have $C^1$ inverses by time reversal. Their fiber derivatives are strictly positive.

## 16.3 · Recovering dimension after projection

<a id="thm-two-projection"></a>

### Theorem 16.2 · Dimension in a two-dimensional return section

Let $K$ be a nonempty compact invariant set of the reduced flow in (16.4), and $L=\{(b,x):(0,b,x)\in K\}$. In the physical coordinates, for Hausdorff, packing, lower box and upper box dimensions separately,

$$
\dim H(K)=\dim K=1+\dim L.
\tag{16.6}
$$

Moreover $H(K)$ has positive three-dimensional volume exactly when $K$ does, and it has nonempty interior exactly when $K$ does.

**Proof.** Follow any reduced trajectory. The three columns of the derivative of $H\circ\Psi_t$ at its starting point solve (16.5) for the three coordinate directions. Between contacts their first coordinates $X_x,X_a,X_b$ are analytic. Applying the scalar differential operator

$$
D_j(\partial_t)=(\partial_t+\kappa j)(\partial_t^2+5.8\partial_t+7)
-1.4(\partial_t+4.8)
$$

gives respectively $0$, $1.4A\cos(a+t)$ and $1.4C\cos(b+\lambda t)$. These last two functions are linearly independent since $|\lambda|\ne1$, and $X_x>0$ by the fiber derivative property. Thus the three analytic functions are linearly independent. Their Wronskian is not identically zero. For instance, eliminate Taylor coefficients at an interior point to get three distinct leading orders, which give a nonzero Vandermonde factor in the leading term of the Wronskian. The other coordinates of each column are $Y=(X'+\kappa j X)/1.4$ and $Z=Y'-X+Y$. Consequently the determinant of the three columns is the Wronskian divided by $1.4^2$, up to column order.

Along every trajectory $DH$ is therefore invertible at almost every time. Around any point of $K$ some fixed time shift followed by $H$ is bi-Lipschitz on a neighborhood. Finitely many such neighborhoods cover $K$ and their shifted images lie in $H(K)$. Each piece at scale $\varepsilon$ can be covered using at most $N_{c\varepsilon}(H(K))$ balls up to a common constant, for some $c>0$. This simultaneous bound handles lower box dimension as well. The reverse bound follows from the Lipschitz property of $H$. The same charts prove the volume assertion.

For the section formula, flowing $L$ through $[0,2\pi]$ covers $K$ by a Lipschitz map, bi-Lipschitz on $L$ times any sufficiently short closed interval. Taking a product with an interval adds one to the four dimensions. For box dimensions use separated time slices and the product cover. For Hausdorff dimension use slicing and a cover of each product cylinder by balls of its base diameter. The packing formula follows from the countable upper box cover characterization. For the lower bound in that characterization, take the closures of the covering pieces. Over each base point one of them contains a vertical interval by Baire's theorem. Sorting by rational subintervals gives a countable cover of the base by sets whose products with those subintervals lie in a single closed piece.

If $K$ contains an open set, a regular shifted chart gives interior in $H(K)$. Conversely the critical image of $K$ is compact and null by the equal-dimensional area formula. The regular part is a countable union of compact pieces on which $H$ is a local diffeomorphism in a surrounding chart. If $K$ has empty interior these pieces have nowhere dense images. Baire's theorem finishes the proof. ∎

A continuous stationary map has $K$ the graph of its first coordinate over $\mathbb T^2$, of zero volume by Fubini, and dimension at least two by projection to the phases. Its physical image is the closure of each of its trajectories. More generally a compact minimal $K$ has empty interior, since its boundary is nonempty, closed and invariant under the ambient homeomorphisms $\Psi_t$. Every compact invariant set of the original flow is represented this way by its coordinates $(a,b,x)$, by (16.3).

For entropy, fix a spatial tolerance $\varepsilon>0$. At one phase, an $n$-step separated list ordered by $x$ has at most $1+n\,\operatorname{diam}_x(K)/\varepsilon$ points. Each adjacent pair must separate at one of the $n$ observations and at each observation the sum of adjacent gaps is bounded. Cover that fiber with open orbit balls at twice the tolerance using a maximal separated list. By compactness the same cover works over a neighborhood of the phase. For fixed $n$, partition the phase torus into finitely many small cells so that each cell and each of its translates lies in some such neighborhood, using a Lebesgue number and the isometry of the base. For $k$ blocks the number of orbit sets of diameter at most $4\varepsilon$ needed is at most the initial cell count times $(1+n\,\operatorname{diam}_x(K)/\varepsilon)^k$. Let $k\to\infty$ and then $n\to\infty$. This proves zero entropy.

## 16.4 · The exponent and the narrow time window

For an ergodic invariant probability $\mu$ of compact support on the reduced flow write

$$
m=\int \mathbf 1_{\{|x|<1\}}\,d\mu,\qquad
\chi=\int \big(1.4\,\partial_x Y_*-\kappa \mathbf 1_{\{|x|<1\}}\big)\,d\mu .
$$

Equation (16.5) gives the integrand of $\chi$ as the time derivative of the logarithm of the positive fiber derivative of $\Psi_t$ at almost every time. Thus $\chi$ is the scalar Lyapunov exponent. Switch planes have measure zero by invariance, Fubini and isolated contacts. On a continuous stationary graph there is a unique probability over the irrational rotation, induced by Haar area. In that case $m$ gives the time fraction along **every** orbit, since the discontinuity set of the indicator is Haar null.

The characteristic polynomial of $M_j$ is $D_j$ from Section 16.3. Its largest real root $r_j$ is the simple dominant eigenvalue. Indeed in coordinates $(X,Y,W)=(X,Y,Y+Z)$ the variational matrix is

$$
R_j=\begin{pmatrix}
-\kappa j&1.4&0\\1&-2&1\\1&0.6&-3.8
\end{pmatrix}.
$$

It has nonnegative off-diagonal entries and is irreducible. Apply Perron–Frobenius after adding a sufficiently large scalar multiple of the identity. Substitution in $D_j$ gives

$$
0.6743123<r_0<0.6743124,\qquad
-0.0980103<r_1<-0.0980102.
$$

The eigenvectors in the transformed coordinates at the roots in these intervals are positive, identifying the dominant roots.

**Lower bound.** The tangent in the $x$ direction in these transformed coordinates, normalized to first entry one, is $v=(1,\partial_xY_*,\partial_x(Y_*+Z_*))$. It is strictly positive. To see this, solve the homogeneous variational equation along the chosen trajectory from time $-T$ with initial vector $e_1$ and normalize at time zero to first coordinate one. These vectors remain nonnegative by the off-diagonal signs. Applying (16.2) with the nonpositive starting quadratic form gives compactness and weighted integrability in the limit exactly as in Section 16.2. Uniqueness identifies the limit with the tangent. Propagation over one further unit of time from the past gives strict positivity, since the propagator dominates $e^{R_1}$ entrywise.

The components of $v$ are bounded above and bounded away from zero on the compact support. Along the flow the unnormalized tangent is a positive scalar multiple of $v$. Taking logarithmic derivatives of its three coordinates and averaging, each average is $\chi$ since the $\log v_i$ contributions telescope. Put $w_i=\exp\int\log v_i\,d\mu$. Jensen's inequality for each off-diagonal ratio $v_k/v_i$ gives

$$
\chi w\ \ge\ R_m w
$$

componentwise. If $\chi=0$, multiplication by the positive left Perron vector implies the dominant eigenvalue of $R_m$ is nonpositive. This eigenvalue decreases strictly with $m$ by irreducibility and vanishes at $m=6/7$ by $D_m(0)=0$. Equality at that endpoint would force equality for every off-diagonal Jensen estimate. Then $v$ is constant almost everywhere by irreducibility and $v_1=1$. Along typical trajectories it is constant at all times by continuity. Since both types of intervals occur, this would give a common positive eigenvector of $R_0,R_1$, impossible by subtraction.

**Upper bound.** A single quadratic norm gives the exact maximal growth rate for each of the two frozen linear parts. In the original coordinates put

$$
p_j=\frac{r_j+\kappa j}{1.4},\qquad
z_j=-\frac{2.2p_j}{r_j+4.8},\qquad
u_j=(1,p_j,z_j)^{\mathsf T},\qquad
d=\frac{u_0\times u_1}{p_1-p_0}.
$$

Define

$$
P_*=\operatorname{diag}(1,1.4,-1.4/2.2)+dd^{\mathsf T},
\qquad
B_j=2r_jP_*-M_j^{\mathsf T}P_*-P_*M_j .
$$

For $j=0,1$ we have $P_*>0$ and $B_j\ge0$ with kernel exactly the line spanned by $u_j$. Here are details for checking signs with rational bounds. The diagonal part of $P_*$ symmetrizes $M_j$ and $d$ is orthogonal to both $u_j$, so $B_ju_j=0$. The root intervals above give $-0.0935<d_1<-0.0934$, $0.5958<d_2<0.5961$, $d_3=1$. Substitution gives $\det P_*>0.27$ and its first two leading minors are positive by construction. The lower right two-by-two blocks of $B_0$ and $B_1$ have first diagonal entries greater than $8.6$ and $5.9$ and determinants greater than $12$ and $6.8$, respectively. Positivity on that plane and the kernel vector with first coordinate one suffice.

The logarithmic growth of the $P_*$ norm is therefore at most $r_{j(t)}$. Averaging on the fiber tangent yields

$$
\chi\le (1-m)r_0+mr_1.
$$

For $0<m<1$ equality is impossible. The nonnegative defect would vanish almost everywhere and continuity on each open branch interval would force the tangent to lie on that branch's eigenline. Typical trajectories encounter both types of interval, and at a change of branch the two distinct lines cannot share the same nonzero tangent. This proves (16.1).

**Continuous graphs.** Choose a time step $\tau>0$ for which translation by $\tau\omega_\lambda$ on the torus is uniquely ergodic, avoiding countably many values. The logarithm of the step's fiber derivative is continuous on a continuous stationary graph and has mean $\tau\chi$. For $\chi<0$ a sufficiently long iterate contracts the fiber uniformly on a small tube around the graph, by uniform convergence of the ergodic averages. For $\chi>0$ use the inverse step. The graph is Lipschitz in either case. Indeed for nearby phases their fiber gap after that iterate is at most $q<1$ times the previous gap plus a constant times the phase distance, by the $C^1$ bound in the tube. Iterate from the remote past in the chosen direction, using the isometry of the base and uniform continuity of the graph. Equation (16.6) now gives dimension two. Uniform local exponential attraction in the original state variables implies $\chi<0$ by differentiating the exponential estimate along the fiber tangent.

## 16.5 · A singular law even when the graph is discontinuous

Transport an ergodic probability to the reduced flow. Its base projection is Haar area by unique ergodicity. Disintegrate over the phases into scalar conditional probabilities $\nu_\theta$. For each fixed time the increasing fiber map carries almost every conditional probability to the conditional probability at the translated phase. Hence the conditional rank $\nu_\theta((-\infty,x])$ is invariant modulo null sets under the flow. It is constant almost everywhere by ergodicity. A real probability distribution whose cumulative distribution function is constant almost surely at its own samples is a point mass. Indeed if a cut has mass strictly between zero and one to its left including the cut, the cumulative rank on the right is almost surely strictly larger. Thus the measure lies on a measurable graph $x=h(\theta)$. Its three-dimensional volume in the reduced space is zero by Fubini, and $H$ is Lipschitz. This proves singularity in physical space.

For $\chi\ne0$, we give the regularity argument because measurability alone says little about the graph's dimension. Pick a signed step $\tau$ with uniquely ergodic base translation $T$ and $\tau\chi<0$. Write the reduced time map as $(T\theta,F_\theta(x))$ and let $\ell(\theta)=\log\partial_x F_\theta(h(\theta))$, of mean $-4c=\tau\chi<0$. Work on a full-measure set where the graph relation holds at all integer iterates. There is a compact interval containing the graph values there. On the product of the torus and this interval let $M\ge1$ bound $|\log\partial_x F_\theta|$ and let $L$ bound the phase derivative of $F$.

Choose a compact Lusin set $E$ on which $h$ is continuous, with complement of Haar area less than $\delta$, where $8M\delta<c$. For two phases closer than a fixed small radius and both in $E$, the logarithm of the fiber derivative at the first phase anywhere between the two graph values is at most $\ell$ at the first phase plus $c$, by uniform continuity. Without membership in $E$ the error is at most $2M$.

By the ergodic theorem for $T^{-1}$, almost all phases belong to the union over integers $N$ of sets on which for every $n\ge N$

$$
\sum_{k=1}^n\ell(T^{-k}\theta)\le-3cn,\qquad
\#\{1\le k\le n:T^{-k}\theta\notin E\}\le 2\delta n.
$$

For two close phases in the same such set, their separation in the base stays constant. At most $4\delta n$ of these steps fail the joint membership test. The product of the corresponding fiber derivative suprema on the intervening segments is at most $\exp((-3c+c+8M\delta)n)\le e^{-cn}$ for $n\ge N$. For shorter products enlarge the prefactor to a constant depending on $N$. The mean value inequality for each step bounds the new gap by this step's fiber supremum times the old gap plus $L$ times the phase distance. Iterating from $-n$, letting $n\to\infty$ and summing the geometric series proves that $h$ is Lipschitz on each of the stated sets. For pairs beyond the chosen radius use boundedness.

Finally $DH$ is invertible almost everywhere for the invariant probability by the orbit argument of Section 16.3 and Fubini. Cover the regular set by countably many bi-Lipschitz neighborhoods. On each one the physical image of each Lipschitz graph piece is a Lipschitz surface piece with a Lipschitz inverse to the phases. A subset of zero two-dimensional Hausdorff measure thus has zero phase area there. This is the asserted rectifiability and completes Theorem 16.1. ∎

## 16.6 · A switching example at fixed amplitudes

<a id="prop-switch-two"></a>

### Proposition 16.3 · Four crossings per turn for every irrational ratio

For $0<\delta\le10^{-4}$ set

$$
A=\frac{(1+\delta)|D_1(i)|}{1.4},\qquad C=\delta/10.
$$

There is a locally exponentially attracting continuous stationary response of dimension two. Every turn measured from one zero of the first tone's linear $x$ response to the corresponding zero one period later has four transverse crossings, two on each switching plane.

**Proof.** Write $X(a)=(1+\delta)\sin(a+\varphi)$ for that first linear response, using the transfer function in [Section 6](06-audit.md). The second tone adds at most $\delta/8$ to the first coordinate and $\delta/10$ to the second. Indeed $e^{R_1t}$ is nonnegative, the third-channel input remains $e_3$ in the transformed coordinates, and the zero-frequency gains are $1.25$ and $1$. Denote the full linear response by $V$.

Let $I=\{a:|X(a)|\ge1-\delta/2\}$. In any interval of length $\pi$ its length is

$$
2\arccos\frac{1-\delta/2}{1+\delta}<0.035 .
$$

Write $N(x)=x-s(x)$. Seek a scalar correction $w$ to $V_1$ by the fixed point equation

$$
w(\theta)=\kappa\int_0^\infty(e^{M_1t})_{11}
N\big((V_1+w)(\theta-t\omega_\lambda)\big)\,dt .
$$

For $\|w\|_\infty\le\delta/4$ the nonlinear factor vanishes outside $I$ and is bounded by $11\delta/8$. The transformed positive eigenvector $(1,p_1,p_1+z_1)$ dominates $e_1$. Thus $0\le(e^{M_1t})_{11}\le e^{r_1t}$ and the second entry of that column is between zero and $p_1 e^{r_1t}$. The contraction factor on the ball of continuous corrections is bounded by

$$
L=\frac{1.12\cdot0.035}{1-e^{-0.098\pi}}<0.15 .
$$

Since $11L/8<1/4$, the ball maps into itself. The vector correction from the same integral with the full first column gives the desired solution. Its second entry has modulus below $p_1\delta/4$. Consequently $|x-X|\le3\delta/8$, the second coordinate differs from the first tone's linear one by less than $0.3\delta$, and $|\dot x-X'|<3\delta$ by the first equation. At either peak the trajectory passes beyond the corresponding plane. Throughout each possible crossing band $\big||X|-1\big|\le3\delta/8$ we have

$$
|X'|\ge \sqrt{(1+\delta)^2-(1+3\delta/8)^2}>\sqrt\delta.
$$

The velocity keeps its sign in each band, giving exactly the four claimed crossings.

For state perturbations of Euclidean norm less than $\delta/8$ at the same phases, the secant coefficient equals one outside $I$. Inside $I$ it lies in $[0,1]$. The common norm from Section 16.4 bounds logarithmic growth by $r_1$ outside $I$ and by $r_0$ inside, by linear interpolation of the matrix inequalities. The cumulative exponent is at most

$$
r_1 t+(r_0-r_1)0.035(1+t/\pi),
$$

with negative linear coefficient. Norm equivalence and a first-exit argument give local exponential attraction. Theorem 16.1 applies. ∎

## 16.7 · Two amplitude regimes with a complete list of minimal sets

<a id="thm-tone-regimes"></a>

### Theorem 16.4 · Three graphs or one

Use the effective amplitudes obtained by freezing the central or outer linear part,

$$
a_j=\frac{1.4|A|}{|D_j(i)|},\qquad
b_j=\frac{1.4|C|}{|D_j(i\lambda)|},\qquad j=0,1.
$$

- If $a_1+b_1\le 1$, there are exactly three compact minimal invariant sets. Each is a continuous stationary graph. The middle one attracts locally and the two others expand in the scalar fiber.
- If $\max(a_0,b_0)\ge 2.6$, there is exactly one bounded complete solution per phase, on a continuous stationary graph expanding in the scalar fiber.

In both regimes every bounded **forward** trajectory has a physical omega-limit set of dimension two in all four senses of Theorem 16.2. These are sufficient tests. They leave an intermediate range.

**The set of all bounded complete solutions.** In coordinates $(x,y,y+z)$ the circuit is the constant hyperbolic linear system with matrix $R_0$ plus the bounded term $g=(-\kappa s(x),0,f)$. Its eigenvalues are $r_0$ and two negative numbers in $(-2.521,-2.520)$ and $(-3.954,-3.953)$, by substitution in $D_0$. Every admissible trajectory is bounded in the past. Indeed its stable components are the integrals of the corresponding forcing from $-\infty$ since the homogeneous growth backward would violate weighted integrability. Its unstable component is bounded backward by the terminal value and the bound on $g$.

Let $\ell$ be a positive left eigenvector for $r_0$ and write $u^\sharp=(x,y,y+z)$. A reduced initial point belongs to the set $K$ of bounded complete trajectories precisely when

$$
\ell^{\mathsf T}u^\sharp(0)+
\int_0^\infty e^{-r_0t}\ell^{\mathsf T}g(t)\,dt=0.
$$

This expression is continuous by the uniform tail bound. Its first term increases in $x$ with derivative at least $\ell_1>0$ by Section 16.4. The integral is uniformly bounded. Each phase therefore has a nonempty compact fiber, bounded uniformly over all phases. Each fiber is an interval by scalar order and the Lipschitz bound for $H$. Thus $K$ is compact and invariant.

**The regime with a central solution.** If $a_1+b_1\le1$, the linear central response $u_c$ is an exact solution, possibly touching the switch planes. It attracts locally uniformly and exponentially. Indeed the derivative of any fixed time map with respect to the initial state there is $e^{M_1t}$ since the contact times have zero length. The finite-time flow is $C^1$ by the same finite-interval difference quotient argument as in Section 16.2. For sufficiently large fixed $t$ the derivative norm is less than $1/2$ on the graph, hence less than one on a uniform tube. In particular every interval fiber of $K$ contains a uniform neighborhood of $x_c$.

Consider the upper endpoint of each fiber. The endpoints are carried to endpoints by order and invariance. The closure $K^+$ of their union stays uniformly above $x_c$. Every trajectory in $K^+$ reaches $x>1$ in forward time. Otherwise the trajectory stays central, as $x>x_c\ge -1$, and converges to $u_c$. Compactness and continuity give a common time $T>0$ within which each such trajectory has an open interval in $x>1$ with $x_c<1$, using isolated contacts of the central solution.

All state comparisons in the next paragraph use the transformed coordinates $u^\sharp$. The map $x\mapsto H^\sharp(\theta,x)$ is strictly increasing in all three components by Section 16.4. Denote two solutions in $K$ at the same phases above the central one by $u<v$, with $v$ in $K^+$, and put

$$
\rho(t)=\max_i\frac{u_i(t)-(u_c)_i(t)}{v_i(t)-(u_c)_i(t)}\in(0,1).
$$

For $\rho=\rho(0)$ the curve $(1-\rho)u_c+\rho v$ is a supersolution by convexity of $-s(x)$ on $[-1,\infty)$. Its differential inequality is strict in the first component when $x_c<1<x_v$. Subtracting $u$, the difference solves a cooperative secant equation with nonnegative source. Its propagator dominates $e^{R_1t}$ over each positive time span $t$. Thus $\rho(t)$ is nonincreasing by restarting at any time and $\rho(T)<\rho(0)$. If $u$ also belongs to $K^+$ this is impossible in the long run. The ratios are bounded away from zero by compactness, and for initial ratios in a compact subinterval of $(0,1)$ the strict decrease over $T$ has a uniform positive lower bound by continuity on the compact set of such pairs. Hence $K^+$ is single-valued and therefore continuous over the torus. The same decrease proves convergence to the central branch for every trajectory of $K$ strictly between them. The lower endpoint follows by the symmetry $(\theta,u)\mapsto(\theta+(\pi,\pi),-u)$.

For the upper graph put $d=v-u_c$ in transformed coordinates. It is uniformly positive. Its equation along the upper solution is

$$
d'=R_{j(t)}d-\kappa\mathbf 1_{\{x_v>1\}}(1-x_c)e_1 .
$$

Consequently the homogeneous variational propagator over $T$ sends $d(0)$ to a vector strictly greater than $d(T)$ in every entry. The improvement is a uniform factor $1+\eta>1$ by compactness and continuity of the derivative. The positive fiber tangent dominates a fixed positive multiple of $d$ initially. Iteration proves $\chi>0$ there, and symmetry gives the other outer graph. The three compact graphs are minimal by irrationality. The convergence just proved precludes any further minimal sets.

**The large amplitude regime.** For a bounded complete solution the first coordinate equals the two-tone response obtained by freezing $M_0$, plus the response to $-\kappa s(x)$ in channel one. The transfer function for the correction is

$$
\frac{s^2+5.8s+7}{D_0(s)}.
$$

Here $s$ in the fraction is a complex frequency. For each simple root $r$ its residue is $c_r=(r^2+5.8r+7)/D_0'(r)$. The preceding root intervals give $|c_r|<0.77,0.28,0.05$ in order of decreasing root. The stable modes integrate from the past and the unstable one from the future. The correction is therefore bounded by

$$
\kappa\sum_r\frac{|c_r|}{|r|}
<1.12\left(\frac{0.77}{0.674}+\frac{0.28}{2.52}+\frac{0.05}{3.953}\right)<1.42 .
$$

When $|x|<1$ the two-tone linear response must thus lie in $[-2.42,2.42]$. For any invariant probability the base is Haar. Condition on the phase of the smaller linear tone. If the larger amplitude is $B\ge2.6$, the other phase must give a sine value in an interval of length $4.84/B$. The arcsine density is even and increases with distance from zero, so a fixed-length interval has maximum mass at an endpoint of $[-1,1]$. Thus

$$
m\le \frac{\arccos(1-4.84/B)}{\pi}<\frac67 .
$$

Section 16.4 shows that the exponent is uniformly positive for every ergodic probability, bounded below by the dominant eigenvalue of $R_{\arccos(1-4.84/B)/\pi}$. It follows that some fixed positive time expands the scalar fiber uniformly on $K$. Indeed, if arbitrarily long times had average logarithmic derivative below half this lower bound, a weak limit of the corresponding continuous-time empirical probabilities would be flow invariant. The integrand for $\chi$ is bounded with discontinuities only at the two planes, null for the limit. Its averages would contradict the lower bound by ergodic decomposition. An interval of positive length in one fiber of $K$ would therefore grow without bound under iteration, which is impossible. The single-valued compact graph is continuous.

Finally the joint omega-limit set of any bounded forward trajectory lies in $K$. In the three-graph case, if it meets the central basin the trajectory converges to the central graph by openness and local attraction. Otherwise the omega-limit set is confined to the two disjoint outer graphs, and connectedness forces it into one of them. In either regime minimality of the resulting graph and Theorem 16.1 prove the assertion about the physical omega-limit set. ∎

## 16.8 · Scope and precedents

The reduction follows the Smith squeezing method. [Anikushin (2019), Section 3.2](https://doi.org/10.20537/nd190110) already treats an almost periodically driven Chua oscillator with a two-dimensional reduction at different parameters. The cone here has just one negative direction. For related rectifiability results over irrational rotations see [Fuhrmann and Wang (2017)](https://doi.org/10.3934/dcds.2017249). [Fuhrmann's continuous-time examples](https://arxiv.org/abs/1512.08763) explain why a measurable graph and its closure require separate arguments.

The remaining existence question is precise. Can fixed $A,C$ give a Cantor set of irrational slopes carrying a neutral continuous invariant graph whose section $L$ has Hausdorff dimension above one? Equation (16.6) would then give the jump in the physical state. A discontinuous graph with a multivalued closure is another possible mechanism and the bound (16.1) need not apply to that closure. The proofs here rule out the jump under uniform exponential attraction, and rule out interior on every compact minimal set. They do not decide existence in those remaining regimes.

---

[← Equal spectra](15-twins.md) · [Article contents](README.md) · [Knotted tori →](17-knots.md)
