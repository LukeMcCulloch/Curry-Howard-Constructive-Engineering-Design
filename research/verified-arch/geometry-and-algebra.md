# Can a nearby map eliminate sixteen subdivisions?

[Arch and checker](README.md) · [Geometry code](geometry.py) · [Symbolic code](reflection.py)

## A controlled geometry experiment

Parameterize a straight reference bar by $X(v)=A+(B-A)g(v)$ on $[0,1]$. Outside $[31/64,32/64]$ use the identity. On that short span use the affine rescaling of a cubic $G$ mapping the unit interval to itself. With local coordinate $t$ define

$$
G'(t)=\frac{(t-1/3)^2+\delta}{1/9+\delta},\quad
G(0)=0,\qquad \delta=2^{-34}.
$$

The denominator normalizes the integral to one. The pieces meet continuously and can be represented as a cubic B-spline with triple internal knots. One-sided derivatives need not match at the two joins. This deliberately ill-conditioned example was chosen to exercise deep subdivision. It is not a typical mesh statistic.

The derivative has Bernstein coefficients

$$
\frac{(1/9+\delta,\,-2/9+\delta,\,4/9+\delta)}{1/9+\delta}.
$$

A checker requiring all coefficients positive splits at the midpoint by de Casteljau whenever that test is inconclusive. Only the descendant containing $1/3$ keeps failing. The original takes 16 binary splits, or 17 terminal pieces within the central span. They are not 16 levels of uniform refinement.

Search in order over $G_r=(1-r)G+rt$, with $r=k/1024$. The first zero-split result is $683/1024$. Its minimum derivative coefficient exceeds 0.00097656. The largest difference between corresponding normalized bar control positions is below 0.010422. The convex hull property bounds the displacement of every parameter sample by that amount times the bar length. Both parameterizations trace exactly the same physical segment.

**Control experiment.** For quadratic Bernstein coefficients $(b_0,b_1,b_2)$ the derivative equals the quadratic form in $(1-t,t)$ with symmetric matrix entries $b_0,b_1,b_2$. The original satisfies $b_0>0$ and $b_0b_2-b_1^2>0$. This stronger checker needs no splits on either map. The design result depends on the chosen proof procedure.

## How the lemmas compose

1. **Map lemma.** Positive derivative on each piece and matching endpoints imply that each material point is covered exactly once.
2. **Mechanics lemma.** Use the same parameterization on the reference and current straight segment. Their material line elements are $\ell_0 g'(v)dv$ and $\ell g'(v)dv$. The stretch is $\ell/\ell_0$ on each piece. Integrating the Hookean energy yields $EA(\ell-\ell_0)^2/(2\ell_0)$ per bar since $\int g'=1$. Both maps therefore induce the same scalar equilibrium equation.
3. **Branch lemma.** The saved spline and interval Newton checks give continuous coverage of the equilibria.
4. **Performance lemma.** Monotonicity between the two isolated folds and the endpoint values bound the peak absolute load by $73/200$.

The scripts check the numerical premises with exact fractions. The mechanics derivation and the logical composition are mathematical arguments in this note. No proof assistant checks them. The endpoint and derivative argument is one-dimensional. A surface needs additional global injectivity conditions. A discretized IGA field with a restricted basis may depend on parameterization even when the physical surface stays fixed.

## A small Gröbner calculation for the reflected truss

For the reflected critical pair from the [large-truss study](../large-truss/README.md), rotate coordinates within their span so their energy-scaled corrections are $(a,b)$ and $(a,-b)$. Take $a\ge b>0$ by choosing the acute representative. Projecting a candidate line into the pair's span and renormalizing cannot increase either residual. Other loads must still be checked separately.

Represent a line at angle $\theta$ by $x=\cos(2\theta)$ and $y=\sin(2\theta)$. This removes the sign ambiguity. The two squared perpendicular errors are

$$
p\pm aby,\qquad p=\frac{a^2+b^2+(b^2-a^2)x}{2}.
$$

If both are active at a common error $t$, eliminate $x,y$ from $x^2+y^2=1$ and $t-p\pm aby=0$. Lexicographic elimination over $\mathbb Q(a,b)$ returns

$$
(t-a^2)(t-b^2)=0.
$$

The generic calculation assumes symbolic parameters. The real inequality argument establishes optimality, including the equal-norm-axis case. The larger error is at least their average $p\ge b^2$. The horizontal line attains $b^2$. Equivalently the minimax penalty for equal-length columns $u,v$ is $(u^Tu-|u^Tv|)/2$. A degree-two calculation replaces an angle search.

**Exact example.** Take $a=3,b=1$. Give the two critical loads slack 2 and ten copies of $(0,2)$ slack 5. The horizontal direction meets every inequality with errors 1 and 4. The unweighted second-moment matrix is diagonal with entries 18 and 42. Its leading direction is vertical and incurs critical error 9. This is a symbolic toy illustrating the mechanism. The 406-member experiment used relative weighting and floating-point data. A verified enclosure of its Gram entries remains open.

## What changes for nonlinear models?

A witness for a fixed inequality can be arbitrarily far from a reference if the checker establishes the inequality directly. A truncated perturbation expansion has a different obligation. It needs a controlled remainder in the regime where it is used. In the arch, the predictor may come from any method, but this particular Newton test requires the residual to be small relative to the transverse derivative and tube radius.

The next useful extension is a two-degree-of-freedom crown with lateral motion. Propagate interval constraints on squared lengths before forming the tangent, classify symmetry branches, then check a transverse augmented system on each regular arc. When the full derivative loses rank, isolate that event separately. A proof of branch coverage should record overlaps, possible missing branches and stability as distinct obligations.

