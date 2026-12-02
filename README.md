# Fejes Tóth's sausage conjecture in dimension 34 and higher

Let $C$ be a nonempty finite subset of $\mathbb{R}^d$ with pairwise distances at least $2$. Let $B^d$ be the unit ball and $\kappa_d$ its volume. For every $d \ge 34$,

$$\operatorname{vol}_d(\operatorname{conv} C + B^d) \ge 2(|C| - 1)\kappa_{d-1} + \kappa_d.$$

Equally spaced collinear centers attain equality. László Fejes Tóth conjectured in 1975 that this inequality holds for every dimension $d \ge 5$. Betke and Henk proved the conjecture for all $d \ge 42$ in 1998, building on the Voronoi-cell framework of Betke, Henk, and Wills (1994). Ji Hoon Chun announced a joint proof with Martin Henk for $d \ge 36$ at the 2022 Szeged Workshop, and Chun's 2026 dissertation proves $d \ge 40$ in Chapter 18 while stating $d \ge 36$ as Conjecture 19.1.

This repository proves the conjecture for every $d \ge 34$. It certifies dimensions $34$ through $41$ directly and combines them with the theorem of Betke and Henk for $d \ge 42$. Dimensions $5 \le d \le 33$ remain open.

We start from the geometric reductions of Betke and Henk, [*Finite Packings of Spheres*](https://doi.org/10.1007/PL00009341) (§§2 to 5). Four improvements lower the threshold to $34$:

1. Integrate the Rogers-simplex angular bound over the full transverse unit ball rather than evaluating it only on the unit sphere.
2. Include the origin normal sector of the three-ray Voronoi cell.
3. Group the transverse profile and radial cutoff on shared angle intervals.
4. In dimension $34$, apply the transverse edge profile to all three incident edges and split the three-ray interior bound by the sign of the third ray's projection onto the base angle bisector.

## Verification scope and trust base

This repository provides a **computer-verified interval-arithmetic proof**. It is **not** formalized in Lean or another proof assistant.

The computational proof rests on two audited Python modules and a pinned checksum:

1. **Primary verifier (`verify.py`, `SHA256SUMS`).** Using only the Python 3 standard library and [python-flint 0.9.0](https://pypi.org/project/python-flint/0.9.0/) (Arb midpoint-radius ball arithmetic at 320-bit working precision, single-threaded), `verify.py` certifies every analytic and geometric inequality for dimensions $34$ through $41$ and reproduces the Betke and Henk unit-sphere baseline in dimension $42$. Every inequality uses Arb enclosures and raises `ArithmeticError` if it fails or is undecided. The SHA-256 digest of `verify.py` (`c5c2ddc7178848f4f4397c738351ebc2e9a46072a62a8a0653421a6ae43781a8`) is pinned in `SHA256SUMS`.
2. **Independent `mpmath.iv` replay and tamper-resistance suite (`test_verify.py`).** Using [mpmath 1.3.0](https://pypi.org/project/mpmath/1.3.0/) interval arithmetic independently of `python-flint`, `test_verify.py` verifies `SHA256SUMS`, checks `kappa` against exact volume recurrences, checks `primitive` against an independent closed-form antiderivative, and checks `retained` against direct monotone-envelope Riemann quadrature of equation (1) with no moment recurrences. It also replays all `check_g` and near-line inequalities in `mpmath.iv` across dimensions $34$ through $42$, replays full certifications of the Betke and Henk dimension $42$ baseline and the new dimension $36$ theorem in `mpmath.iv`, cross-checks dimension $34$ azimuth and radial quantities in `mpmath.iv`, and tests rejection of undecided Arb balls, dimension $33$, baseline dimension $41$, coarse radial grids, invalid angle limits, and nonpositive angular coefficients.

## Voronoi reduction

Partition the parallel body into its intersections with the Voronoi cells of $C$. Translate the current center to $0$ and denote its Voronoi cell by $H$ and its part of the parallel body by $D$. Then $B^d \subset H$ and $B^d \subset D$. The collinear case follows from the length of the segment between the extremes. Assume from now on that $C$ is noncollinear.

Write the other centers as positive multiples of unit vectors $y_i$. Let $\phi = \max_{i,j} \arccos|\langle y_i, y_j \rangle|$. If $\phi \ge \pi/3$ or all the inner products are nonnegative, choose $y_1, y_2$ at which this maximum is achieved. Otherwise choose an obtuse pair of maximum projective angle $\delta$ among obtuse pairs. Then $\phi/2 \le \delta \le \phi$. Indeed, flip each ray as needed to make an acute angle with a fixed ray. Each pair of flipped rays makes an angle at most $2\phi < 2\pi/3$, and its angle is either at most $\phi$ or at least $\pi - \phi > 2\pi/3$. Thus the original obtuse pairs are exactly the pairs with opposite flip status. If a maximizing pair has the same status, pass through a ray of the other class, reverse that ray, and apply the angular triangle inequality.

Write $L = \operatorname{span}(y_1, y_2)$ and let $\alpha$ be the maximum angle of a ray to $L$. When $\alpha > 0$, choose $y_3$ attaining it. Since $|\langle y_i, y_1 \rangle| \ge \cos\phi$, we have $\alpha \le \phi$. The two-ray and three-ray polytopes are $T_l = \operatorname{conv}(0, 2y_1, \ldots, 2y_l)$ for $l = 2, 3$, as applicable. They lie in $\operatorname{conv} C$. For each face $F$ of $T_l$ containing $0$, integrate transverse volumes at points $w$ of $F \cap B^d$ in the normal cone $N(T_l, F)$. Each integral gives volume in $D$. The nearest-point map to $T_l$ puts the interiors of these pieces in disjoint sets. Betke and Henk use $P_l = T_l \cap H$; when $|w| < 1$, clipping by $H$ has no effect on the face or its normal cone near $w$.

Call a center an endpoint if $\phi < \pi/3$ and all the inner products there are nonnegative. There are at most two endpoints by the angle sum in a triangle. It suffices to prove $\operatorname{vol}_d(D) \ge 2\kappa_{d-1}$ at every other center and $\operatorname{vol}_d(D) \ge \kappa_{d-1} + \kappa_d/2$ at endpoints. The endpoint threshold is at most $2\kappa_{d-1}$ because the unit $d$-ball fits in a cylinder of length $2$ and cross-section a unit $(d-1)$-ball.

## Transverse volume

Let $\dim F = l - m$, $D' = d - l + m$, $r = |w| < 1$, and $a^2 = 1 - r^2$. For an integer $k$ with $m \le k \le D' - 2$, put

$$b^2 = \frac{k + 1 - m}{k + 3 - m}, \qquad W(t) = t^{D' - k - 2}(1 - t)^k, \qquad Z(t) = (a^2 + b^2 t^2)^{D'/2}.$$

A lower bound on the volume fraction of the transverse unit ball retained in $H$, relative to its intersection with the normal cone, is

$$R_k(r) = \frac{\int_0^1 W(t)\min(1, Z(t)) / Z(t)\,dt}{\int_0^1 W(t) / Z(t)\,dt}. \tag{1}$$

Use the Rogers dissection of the transverse section inside the ambient $d$-dimensional cube of side $2\sqrt{2}$ centered at $0$. The cube contains each transverse sphere about $w$ of radius $s \le 1$, since every point on that sphere has squared norm $|w|^2 + s^2 \le 2$. The dissection cones from $w$ over facets that omit $w$, then recursively from the nearest point to $w$ in each facet over its subfaces. Thus each maximal simplex has vertices $w, c_1, \ldots, c_{D'}$, where $c_i$ is the closest point to $w$ in a codimension-$i$ face $G_i$ and the $G_i$ are nested. Degenerate simplices have zero volume.

In the opposite facet, take the two faces with vertices $c_1, \ldots, c_{k+1}$ and $c_{k+2}, \ldots, c_{D'}$. Interpolating between a point $x$ in the first and $y$ in the second has density proportional to $W(t)$ by the simplex integration formula. Radial projection contributes the inverse $D'$-th power of the distance to $w$. The line has distance at least $a$ from $w$ since it lies in the supporting hyperplane of a facet of $H$ or of the cube. In either case its points have norm at least $1$. Distances are nondecreasing along the segment. Indeed, in coordinates relative to $w$ the nearest point property gives $\langle c_i, y \rangle \ge |c_i|^2$ for $i \le k + 1$. Taking the convex combination for $x$ gives $\langle x, y \rangle \ge |x|^2$.

The far endpoint $y$ lies in $G_{k+2}$. If it is on the cube boundary then $|y|^2 \ge 2$. Otherwise the normal cone contributes at most $m$ independent equations to this face, leaving at least $q = k + 2 - m$ independent Voronoi equations. Their corresponding centers and $0$ are all at distance $|y|$ from $y$. For $q + 1$ points with mutual distances at least $2$, the sum of squared distances to their mean is at least $2q$, by the pairwise distance identity. The mean minimizes that sum over all choices of reference point, so $|y|^2 \ge 2q / (q + 1)$. Orthogonality then gives squared distance from $w$ at least

$$\frac{2(k + 2 - m)}{k + 3 - m} - r^2 = a^2 + b^2$$

as in (3.4) of Betke and Henk.

For $a < s < \min(1, \sqrt{a^2 + b^2})$, call a direction retained if it reaches distance $s$ in the section. If the near endpoint is already at distance at least $s$, the whole interpolating segment gives retained directions. Otherwise write the distance on the segment as $\sqrt{h^2 + (u + (v - u)t)^2}$ with $h \ge a$ and $0 \le u < v$. The following comparison is Lemma 3.2 of Betke and Henk at degree parameter $D' - 1$. First change variables to $z = u + (v - u)t$. The density is proportional to $(z - u)^{D' - k - 2}(v - z)^k(h^2 + z^2)^{-D'/2}$ on $[u, v]$. Decreasing either endpoint while holding the other fixed increases the mass fraction below any fixed threshold. On the common support the old density divided by the new one is increasing, and any extra support of the old density is on the right. We may therefore replace $u$ by $0$ and then $v$ by $\sqrt{a^2 + b^2 - h^2}$. Now decrease $h$ to $a$, keeping the far squared distance $a^2 + b^2$ fixed. The ratio of the old squared distance to the new one decreases with $t$, so the ratio of the old density to the new one increases. The cutoff for retained directions also increases. This proves that the retained angular fraction is at least

$$\frac{\int_{\sqrt{s^2 - a^2}/b}^1 W(t) / Z(t)\,dt}{\int_0^1 W(t) / Z(t)\,dt}.$$

The bound holds over all simplices because the same fraction applies to every interpolating segment. All directions survive at $s \le a$ by $B^d \subset H$. Above $\sqrt{a^2 + b^2}$ use $0$. Integrate these fractions against $D' s^{D' - 1}\,ds$ on $[0, 1]$ and exchange the integrals. Each $t$ contributes the factor $\min(1, Z(t))$. This proves (1) even when $\sqrt{a^2 + b^2} \le 1$. The original unit-sphere comparison used $s = 1$ and gave no bound from this $k$ when $\sqrt{a^2 + b^2} \le 1$. See [Betke and Henk, Lemmas 3.1 to 3.3](https://doi.org/10.1007/PL00009341).

For fixed $k$, (1) decreases with $r$. For $r_2 > r_1$ the ratio of the unnormalized densities $W / Z$ decreases in $t$. After normalization this decreases the mean of every increasing function. Indeed, the covariance of the decreasing density ratio and the increasing test function is nonpositive, by writing it as half the expectation of the product of their differences on two independent points. The increasing test function $\min(1, Z(t))$ itself decreases pointwise as $r$ increases. The same argument applies to the unit-sphere bound with the test function $1_{t \ge r/b}$.

Write $\Omega_{lm}(c)$ for a lower bound on the integral of the maximum of (1) over $r \in [0, c]$ with radial weight $r^{l - m - 1}$. We use $k \in \{m + 1, \ldots, m + 4\}$ and lower sums. Each interval contributes its exact radial weight times the best of the four right endpoint bounds. The certificate only needs cutoffs $c < 1$.

## Near-collinear and two-ray configurations

We use the geometric profiles in §5 of Betke and Henk. Write $N = d - j - 1$, where $j = 0$ is the edge profile and $j = 1$ is the plane profile. Define $p_j(\theta)$ as the integral of $r^j h^N$ for $r \in [0, (1 - \sin\theta)/\cos\theta]$, with $h = (1 - r\cos\theta)/\sin\theta$. This integral decreases in $\theta$ because the endpoint and the height on the common interval both decrease, with $h \ge 1$.

The other profile $g_j(\theta, \zeta)$ uses $0 \le \zeta \le \min(2\sin\theta, 2\cos\theta)$. Write $R = \sqrt{(2 - \zeta)/(2 + \zeta)}$. Take the integral of $r^j h^N$ on $[0, R]$, where

$$h = \min\left(\frac{2 + \zeta r}{\sqrt{4 - \zeta^2}}, \frac{1 + (\sin\theta - 1)r / R}{\sin\theta}\right).$$

The first height is smaller until their intersection $\mu$, and the second after $\mu$. The inequalities on $\zeta$ ensure that the first height starts no higher than the second, while the second ends at $1$.

### Why these profiles apply

It suffices to use the smaller Voronoi region $H_s = \{q : \langle q, y_i \rangle \le 1 \text{ for all } i\}$. Let $w \in T_2 \cap B^d$ be a radial endpoint of the section under consideration, let $v = w / |w|$, and let $z$ be a unit transverse direction. The edge case uses $w = y_i$ and a direction perpendicular to the edge. In the plane case $z \in L^\perp$. In these cases $\langle z, y_i \rangle \le \sin\theta$ for every ray, using respectively $\theta = \phi$ or $\theta = \alpha$. When $\theta = 0$, the whole height-one strip above $[0, w]$ lies in the smaller region. Otherwise put $s = \sin\theta$.

Starting at $z$ and moving along $z + rw$ with $0 \le r \le 1$, either the whole segment lies in $H_s$, giving the height-one strip, or a first limiting plane $\langle q, u \rangle = 2$ is reached, where $u = 2y_i$. Write $\tau = \langle u, v \rangle$ and $\zeta = \langle u, z \rangle$. We have $\tau > 0$, $0 < \zeta \le 2s$, $\tau^2 + \zeta^2 \le 4$, and the cutoff in distance along $v$ is $x_s = (2 - \zeta) / \tau < |w|$.

If $2 / \sqrt{4 - \zeta^2} \ge 1 / s$, the point $z / s$ is in $[0, u] + B^d$. Its orthogonal projection along $u$ lies within the segment, since its projected length is $\zeta / (2s) \le 1$. Its distance to the line is at most $1$ by the case inequality. Also $z / s \in H_s$. Put $b_p = (1 - s) / \cos\theta$. The points $\pm b_p v + z$ lie in the convex hull of $z / s$ and $B^d$, on the segments from $z / s$ to $\pm \cos\theta\,v + s z$. They also lie in $H_s$, since for any ray with $t = \langle z, y_i \rangle \le s$,

$$\langle \pm b_p v + z, y_i \rangle \le b_p\sqrt{1 - t^2} + t \le b_p\cos\theta + s = 1.$$

The middle expression is increasing up to $s$, using $b_p \le \cot\theta$. Convexity now gives the height in $p_j$ on both sides. This case implies $s \ge 1/\sqrt{2}$. In the radial parameter $r = x / |w|$, we can integrate over $0 \le r \le b_p \le 1$ with height at least $h(r|w|) \ge h(r)$, since $h$ decreases.

In the other case $\zeta \le 2\cos\theta$, so $\zeta \le \sqrt{2}$. The point $(0, 2/\sqrt{4 - \zeta^2})$ in coordinates $(v, z)$ lies in $[0, u] + B^d$. Along the limiting line $\tau x + \zeta h = 2$, the squared norm starts at $4 / \zeta^2 \ge 2$ and at $(x_s, 1)$ is less than $2$. Hence there is a point $(x, h)$ on this line with $0 \le x < x_s$, $h > 1$, and $x^2 + h^2 = 2$. It is in $u / 2 + B^d$. Define $\tau' = x + h$ and $\zeta' = h - x$. They obey the same limiting line at $(x, h)$, with $\tau'^2 + \zeta'^2 = 4$. The maximum first coordinate of a vector in the disk of radius $2$ subject to $\tau x + \zeta h = 2$ is $\tau'$, so $\tau' \ge \tau$ and $\zeta' \le \zeta$. In particular $0 < \zeta' \le \min(2s, 2\cos\theta)$.

Set $R' = (2 - \zeta') / \tau'$. The expression for the cutoff with $\zeta' = (2 - \tau' x) / h$ shows $R' = x / h + 2(1 - 1/h) / \tau' \le x_s$. The parallel body contains the strip below the roof joining $(0, 2/\tau')$, $(x, h)$, and $(R', 1)$, since $2/\tau' \le 2/\sqrt{4 - \zeta^2}$ and $R' v \in [0, w]$. The region $H_s$ contains the strip below the affine roof joining $(0, 1/s)$ and $(R', 1)$. This second roof is at most $h$ at $x$, because its first height $1/s$ is at most $2/\zeta'$, the intercept of the line through $(x, h)$ and $(R', 1)$. At distance $X$ along $v$, the first segment of the parallel-body roof has height $(2 + \zeta' X) / \tau'$. Taking the lower roof gives the profile in $g_j$ with $\zeta'$ in place of $\zeta$, since $R' = \sqrt{(2 - \zeta') / (2 + \zeta')}$. Rescaling to $r = X / |w|$ multiplies the integral by $|w|^{-(j+1)} \ge 1$, and the rescaled cutoff lies within $[0, 1]$ because $R' \le x_s < |w|$.

Thus a single slice is bounded below by the minimum of $g_j$ over feasible $\zeta$ and $p_j$ for $\theta \ge \pi/4$. Below $\pi/4$ only $g_j$ is needed. In the two-ray case the paired sectors use opposite $w$ of unit length, one in the triangle and one projecting to the origin. In the $p_j$ case the strip on the other side adds the same bound, giving $2p_1$ in place of $p_1$. This derives the geometric part of the profile estimates from Proposition 5.1 and Lemmas 2.4 and 2.6 of [Betke and Henk (§5)](https://doi.org/10.1007/PL00009341).

### Bounds for the profiles

The verifier proves $g_j(\theta, \zeta) \ge 1 / (j + 1)$ for every feasible $\zeta$, up to angle $1.24$ for $j = 0$ and angle $A$ for $j = 1$. We use $A = 1.077$ in dimensions $35$ through $41$ and $A = 1.0722$ in dimension $34$. It suffices for each $\zeta$ to check the smaller of the chosen angle limit and $\arccos(\zeta / 2)$, since increasing $\theta$ decreases the second height. The first segment vanishes when $\theta = \arccos(\zeta / 2)$. Away from $\zeta = 0$ we enclose the integral using affine heights. For $0 \le \zeta \le 1/64$, the first height is at least $1 + \zeta r / 2$ for $0 \le r \le \mu$, and the second is at least $1$. Bernoulli's inequality gives

$$(j + 1)g_j \ge R^{j+1} + \frac{N(j + 1)\zeta}{2(j + 2)}\mu^{j+2} \ge 1 + \frac{(j + 1)\zeta}{2}\left(\frac{N\mu^{j+2}}{j + 2} - 1\right).$$

The second inequality uses $R \ge 1 - \zeta / 2$ and Bernoulli's inequality again. The verifier checks $N\mu^{j+2} > j + 2$ on the entire small interval, with $\mu = (\sqrt{4 - \zeta^2} - 2\sin\theta) / (2 + \zeta - 2\sin\theta)$.

Put $B_i = \kappa_{d - i} / \kappa_{d - 1}$. Define $E(\phi) = \min(1, p_0(\phi))$ and $P(\theta) = \min(1/2, p_1(\theta))$ on the angles where the profiles apply. For $\phi \le \pi/3$ the edge contribution divided by $\kappa_{d - 1}$ is at least $1$, since $p_0(\pi/3) > 1$. At endpoints the vertex contributes at least $(1 - \phi/\pi)B_0/2$ and the plane contributes at least $\phi P(\pi/3)B_2$ by Lemmas 2.1 and 2.2 and the plane profile. The excess over the required sum has nonnegative coefficient of $\phi$, checked by the verifier.

For $\phi < \pi/3$ at a nonendpoint, the chosen obtuse rays have projective angle $\delta \in [\phi/2, \phi]$. Let $v(\delta)$ be the area of $T_2 \cap B^d$ within $L$. This is

$$v(\delta) = \frac{\pi - \delta}{2} - \arccos b_0 + b_0\sqrt{1 - b_0^2}, \qquad b_0 = 2\sin(\delta / 2).$$

Its derivative is $-1/2 + 2\cos(\delta/2)\sqrt{1 - b_0^2}$, so it is concave on $[0, \pi/3]$, increases on $[0, \pi/4]$, and has $v(0) = 0$ and $v(\pi/3) = \pi/3$. The verifier checks $v(\pi/6) < v(\pi/3)$, so $v(\delta) \ge v(\phi / 2)$.

For $0 < \phi \le \pi/4$, the opposite edge supplies at least $\cos\phi - \sin\phi$ in normalized volume. To see this, put $u_0 = (y_1 - y_2) / |y_1 - y_2|$. Each ray has opposite dot product signs with $y_1$ and $y_2$ by the flip argument above, and $|\langle y_i, u_0 \rangle| \ge \cos\phi$. Therefore $|\langle y_i, v' \rangle| \le \sin\phi$ for every $v' \in B^d$ perpendicular to $u_0$. Define $c_e = (1 + \sin\phi) / (2 + 2\cos\phi) \le 1/2$. For $c_e \le t \le 1 - c_e$, every point $2t y_1 + 2(1 - t)y_2 + v'$ lies in $H_s$. For a ray making an acute angle with $y_1$, its dot product is at most $2t - 2(1 - t)\cos\phi + \sin\phi \le 1$. For the other rays interchange $t$ and $1 - t$. Keep the outward half of the transverse ball. This cylinder projects to the opposite edge of $T_2$, so it contributes a disjoint normalized volume of $2\cos(\delta/2)(1 - 2c_e) \ge \cos\phi - \sin\phi$. See [Betke, Henk, and Wills, Lemma 4.6](https://doi.org/10.1515/crll.1994.453.165).

The opposite-edge contribution is at least $1 - \phi - \phi^2/2$. We have $P(\pi/4) = 1/2$ and concavity gives $v(\phi/2) \ge (\phi / (\pi/4)) v(\pi/8)$. The verifier checks $B_2 v(\pi/8) / (\pi/4) > 1 + \pi/8$. Adding the edge and plane volumes gives the required $2$. For $\pi/4 \le \phi < \pi/3$, use only the edges at the origin and the plane. We check $2 P(\phi) v(\phi/2) B_2 > 1$ with a grid, using the right endpoint for the first factor and the left endpoint for the second. See [Betke and Henk, Lemmas 2.1 to 2.3](https://doi.org/10.1007/PL00009341).

Suppose $\phi \ge \pi/3$ and $\alpha \le A$. The two opposite sectors of Lemma 2.6 each have angle $\phi$. The sum of their contributions is at least $\phi \min(1/2, 2p_1(A)) B_2$. The ray angle $\gamma$ is either $\phi$ or $\pi - \phi$. The triangle sector has angle $\gamma$ and the origin normal sector has angle $\pi - \gamma$. In the unit disk of $L$, each sector projects to its designated face. For the triangle this holds because its far edge is at distance $2\cos(\gamma/2) \ge 1$. Whichever sector is larger has unused angle $\pi - 2\phi$. The part of $B^d$ over that sector contributes $(\pi - 2\phi) B_0 / (2\pi)$ by rotational symmetry in $L$. The two incident edges contribute at least the larger of $\Omega_{21}(31/32)$ and $E(\phi)$ when $\phi \le 1.24$. Above $1.24$ use only the former. The verifier bounds the sum strictly above $2$. On each grid interval it uses the right endpoint for the profile and extra sector and the left endpoint for the paired sector. Above $1.24$ the bound is affine and both endpoints suffice.

## Three-ray configurations

Suppose $\alpha \ge A$, so that $\phi \ge \pi/3$. Take the origin, the incident edges, the incident faces, and the interior of $T_3$. Use the coordinates of Betke and Henk §4 with base angle $\gamma$ between $y_1$ and $y_2$ and azimuth $\beta$ for $y_3$. Set

$$Y(\alpha) = \arccos\left(\frac{\cos^2\alpha}{4} + \cos\alpha\sqrt{\frac{\cos^2\alpha}{16} + \frac{1}{2}}\right).$$

Then $Y(A) \le \gamma \le \pi - Y(A)$. To see this, orient $y_1$ and $y_2$ to make their angle $\phi$. At least one of the two absolute dot products with a unit vector of the plane is at most $\cos(\phi/2)$. Therefore $\cos\alpha\cos(\phi/2) \ge \cos\phi$, and solving the quadratic for $\cos\phi$ gives the stated interval. All three ordinary pair angles lie in $[\pi/3, 2\pi/3]$, since $\alpha \ge A$ forces $|\langle y_3, y_i \rangle| \le \cos A < 1/2$ for $i = 1, 2$.

Let $S$ be the perimeter and $U$ the area of the spherical triangle of the three rays on the unit sphere of their span. The origin normal cone is its polar, of area $2\pi - S$, and the sum of the external edge angles is $1 - U / (2\pi)$. Each incident two-face has external angle $1/2$ and contains its unit sector. These identities follow from spherical polarity and spherical excess, as in §4 of Betke and Henk. The vertex contributes the indicated fraction of the full ball, which lies inside $H$. The edges and faces use (1). The interior uses (1) up to $\min(1, h(\alpha, \gamma))$, where

$$h(\alpha, \gamma) = \frac{2}{\sqrt{1 / \cos^2(\gamma/2) + ((1 + \cos\alpha / \cos(\gamma/2)) / \sin\alpha)^2}}.$$

In coordinates with $y_1 = (1, 0, 0)$ and $y_2 = (\cos\gamma, \sin\gamma, 0)$, write the far-face plane as $\langle n, q \rangle = 2$. The three equations $\langle n, y_i \rangle = 1$ give $n_1 = 1$, $n_2 = \tan(\gamma/2)$, and $n_3 = (1 - \cos\alpha\cos(\beta - \gamma/2) / \cos(\gamma/2)) / \sin\alpha$. Thus $|n|$ is largest at $\beta = \pi + \gamma/2$, and $h$ bounds the distance $2 / |n|$ from below as in (4.3). It increases in $\alpha$ and decreases in $\gamma$.

For $\gamma \in [\gamma_-, \gamma_+]$, let $c$ be a rational cutoff below $h(A, \gamma_+)$ and at most $31/32$. Write $R_1 = \Omega_{32}(31/32)$, $R_2 = \Omega_{31}(31/32)$, and $R_3 = \Omega_{30}(c)$. Summing the contributions gives the normalized bound

$$\frac{B_0}{2} + R_1 + S\left(\frac{R_2 B_2}{2} - \frac{B_0}{4\pi}\right) + U\left(R_3 B_3 - \frac{R_1}{2\pi}\right). \tag{2}$$

Both angular coefficients are positive in the certificate. Put $c_0 = \cos\alpha$. In the perimeter formula

$$S = \gamma + \arccos(c_0\cos\beta) + \arccos(c_0\cos(\gamma - \beta)),$$

the sign of the azimuth derivative, for $0 < c_0 < 1$, is the sign of $\sin\beta - \sin(\gamma - \beta)$. This follows because $s \mapsto c_0 s / \sqrt{1 - c_0^2 + c_0^2 s^2}$ is increasing. Hence $\beta = \gamma/2$ gives the minimum, also when $c_0 = 0$ and the azimuth is immaterial. The solid angle is twice the two-argument arctangent with numerator $\sin\alpha\sin\gamma$ and denominator $1 + \cos\gamma + 2c_0\cos(\gamma/2)\cos(\beta - \gamma/2)$. Its numerator is positive and its denominator is maximal at the same azimuth. At that azimuth the perimeter is $\gamma + 2\arccos(c_0\cos(\gamma/2))$ and the solid angle is

$$2\arctan\left(\frac{\sin\alpha\sin(\gamma/2)}{\cos(\gamma/2) + \cos\alpha}\right).$$

Both expressions increase in $\alpha$ and $\gamma$ in our ranges. In dimensions $35$ through $41$ we use their values at $(A, \gamma_- / 2, \gamma_-)$ and check (2) on both intervals split at $\gamma = 1.22$. See [Betke and Henk, §4](https://doi.org/10.1007/PL00009341).

### Dimension 34

For each interval $[\gamma_-, \gamma_+]$ the projective angle $\phi = \min(\gamma, \pi - \gamma)$ is at most $\phi_+ = \min(\gamma_+, \pi - \gamma_-, \pi/2)$. If $\phi_+ \le 1.24$, we can use $\max(R_1, E(\phi_+))$ in place of $R_1$ in (2). The edge profile bound applies to each of the three incident edges in its own normal cone, because every ray has projective angle at most $\phi$ to that edge. The external edge angles still sum to $1 - U / (2\pi)$.

Write $\rho = \cos(\beta - \gamma/2)$. Use two azimuth ranges for each of $2048$ equal intervals in $\gamma$:

- If $\rho \ge 0$, the lower bounds on $S$ and $U$ above still apply. The far-face formula has $|1 - \rho\cos\alpha / \cos(\gamma/2)| \le 1$, because the verifier checks $\cos A \le 2\cos((\pi - Y(A)) / 2)$. We may therefore use

  $$\frac{2}{\sqrt{1 / \cos^2(\gamma_+/2) + 1 / \sin^2 A}}$$

  as the lower bound on the far-face distance.
- If $\rho \le 0$, the original bound $h(A, \gamma_+)$ still applies. The perimeter and solid angle decrease with $\rho$, by the derivative and denominator arguments above. At $\rho = 0$ the two arccosines in the perimeter sum to $\pi$, and the solid angle is $2\arctan(\sin\alpha\tan(\gamma/2))$. Use the values at $\alpha = A$ and $\gamma = \gamma_-$.

In each range round the far-face distance down to the radial grid of step $1/8192$, truncating at $31/32$, then use the cumulative lower sum at that cutoff in (2). The verifier checks the signs of both angular coefficients and the bound on every interval in both ranges.

## Moment and profile recurrences

The numerator in (1) splits at $\min(1, r / b)$. Below this point the integrand is $W$, a polynomial. Above it the integrand is $W / Z$. Expand $(1 - t)^k$ and substitute $u = bt / a$. For $I_n(D, u) = \int_0^u t^n(1 + t^2)^{-D/2}\,dt$, integrate the derivative of $t^{n - 1}(1 + t^2)^{1 - D/2}$ to get the recurrence for $n \ge 2$. The bases $I_0(1, u)$ and $I_0(2, u)$ are $\operatorname{arsinh} u$ and $\arctan u$. Differentiating $t(1 + t^2)^{1 - D/2}$ gives the recurrence reducing $I_0(D, u)$ to $I_0(D - 2, u)$, and $I_1(D, u)$ follows by substituting $1 + t^2$. The affine profiles are integrated as polynomials in the two endpoint heights using the beta integrals of their binomial expansions.

## Reproduction

Install the pinned Python dependencies (`python-flint==0.9.0` and `mpmath==1.3.0`), check the verifier digest, certify both the baseline and dimensions $34$ through $41$, and run the independent `mpmath.iv` replay and tamper-resistance test suite:

```sh
python3 -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python3 -I verify.py --baseline
python3 -I verify.py
python3 -B -m unittest -v test_verify.py
```

The first verification command checks the original Betke and Henk unit-sphere argument in dimension $42$, using lower sums and their angle cutoffs. The second checks every dimension from $34$ through $41$. The theorem of Betke and Henk supplies all higher dimensions $d \ge 42$. Each check uses Arb enclosures at 320-bit working precision and terminates with `ArithmeticError` if any inequality fails or is undecided.

In dimension $34$, the certified excess over $2\kappa_{33}$, divided by $\kappa_{33}$ and rounded down to six decimal places, is:

- Obtuse near-line ($\pi/4 \le \phi < \pi/3$): `0.131542`
- Two rays: `0.006211`
- Three rays, forward azimuth ($\rho \ge 0$): `0.000726`
- Three rays, backward azimuth ($\rho \le 0$): `0.356132`

The table below gives the same normalized excesses rounded down in dimensions $35$ through $41$ and for the Betke and Henk baseline in dimension $42$. For dimensions $35$ through $41$, the three-ray columns use $\gamma \le 1.22$ and $\gamma \ge 1.22$, respectively.

| Dimension | Obtuse, $\pi/4 \le \phi < \pi/3$ | Two rays | Three rays, first interval | Three rays, second interval |
| ---: | ---: | ---: | ---: | ---: |
| 35 | 0.257127 | 0.036600 | 0.007618 | 0.011573 |
| 36 | 0.340043 | 0.162750 | 0.043404 | 0.047183 |
| 37 | 0.358782 | 0.188291 | 0.079193 | 0.082683 |
| 38 | 0.377266 | 0.213315 | 0.114970 | 0.118069 |
| 39 | 0.395506 | 0.237917 | 0.150733 | 0.153341 |
| 40 | 0.413510 | 0.262345 | 0.186483 | 0.188500 |
| 41 | 0.431288 | 0.286606 | 0.222223 | 0.223548 |
| 42 (baseline) | 0.448848 | 0.002002 | 0.018433 | (single interval) |

## Repository layout

- `verify.py`: standalone Arb ball-arithmetic verifier for dimensions $34$ through $41$ and the Betke and Henk dimension $42$ baseline.
- `test_verify.py`: unit, independent `mpmath.iv` interval-arithmetic replay, CLI, and tamper-resistance test suite.
- `SHA256SUMS`: SHA-256 digest for `verify.py`.
- `requirements.txt`: pinned Python dependencies (`python-flint==0.9.0` and `mpmath==1.3.0`).
- `.github/workflows/verify.yml`: continuous integration workflow installing pinned dependencies and running all checksum, certification, and test commands.
- `.zenodo.json`, `CITATION.cff`, `LICENSE`: archival and citation metadata under the MIT License.

## Prior work and references

- László Fejes Tóth, Research Problem 13, in A. Hajnal and L. Fejes Tóth, *Research problems*, Periodica Mathematica Hungarica 6(2) (1975), 197 to 199. [DOI: 10.1007/BF02018822](https://doi.org/10.1007/BF02018822).
- Ulrich Betke, Martin Henk, and Jörg M. Wills, *Finite and infinite packings*, Journal für die reine und angewandte Mathematik 453 (1994), 165 to 192. [DOI: 10.1515/crll.1994.453.165](https://doi.org/10.1515/crll.1994.453.165).
- Ulrich Betke and Martin Henk, *Finite packings of spheres*, Discrete & Computational Geometry 19(2) (1998), 197 to 227. [DOI: 10.1007/PL00009341](https://doi.org/10.1007/PL00009341).
- Ji Hoon Chun, *Sausage Conjecture*, abstract for the Workshop on Convexity and Discrete Geometry (Szeged, 2022), announcing a joint proof with Martin Henk for $d \ge 36$. [Szeged abstract PDF](https://www.math.u-szeged.hu/convexity2022/abstracts/Chun_convexity22_abstract.pdf).
- Ji Hoon Chun, *On finite sphere packings and coverings*, Dissertation, Technische Universität Berlin (2026), proving $d \ge 40$ in Chapter 18, stating $d \ge 36$ as Conjecture 19.1, and discussing a four-ray approach. [DOI: 10.14279/depositonce-25312](https://doi.org/10.14279/depositonce-25312).
- Ji Hoon Chun, companion code computing Voronoi-cell piece estimates at revision `5842e59a1e8fa8937e80a38f42985dadbef7a6fb`. [GitHub repository](https://github.com/jihoonchun/Sausage-Conjecture/tree/5842e59a1e8fa8937e80a38f42985dadbef7a6fb).
- Fredrik Johansson, *Arb: Efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Transactions on Computers 66(8) (2017), 1281 to 1292. [DOI: 10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633).

## License

MIT License. See [LICENSE](LICENSE).
