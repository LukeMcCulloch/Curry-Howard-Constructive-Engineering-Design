# A free crown and two pitchforks

[Checker](lateral.py) · [Exact output](results.txt) · [Figures](figures.py) · [Earlier fold experiment](../verified-arch/README.md)

Freeing the crown of the original shallow arch does **not** produce a lateral pitchfork. Swapping the rise and half-span gives two. We can prove when the mirrored equilibria exist and compute the local degree even at the singular loads.

![Local equilibria near the two pitchforks](forks.png)

The horizontal line is the centered solution. The two teal curves are distinct equilibria at the same load. Counts are local to each search box. Neither panel is a prediction of a dynamic snap or a stability diagram.

## Replay

From this directory run `python -B lateral.py` with Python 3.10 or newer. The checker imports Domains, enclose and require from [the previous arch checker](../verified-arch/arch.py). It needs no external packages. It prints rational brackets and decimal summaries, checks the index balance and rejects two deliberately undersized boxes. Regenerate all three pictures with `python -B figures.py` using NumPy, Matplotlib, SciPy and the sibling [truss script](../large-truss/large_truss.py). The truss picture is used in the repository overview.

## 1. Choose coordinates that expose the symmetry

Put the pins at $(\pm1,0)$ in half-span units. The upper crown is $(X,Y)$ with $Y>0$. Let $r$ be the common rest length in those units, $R=r^2=1+(\mathrm{rise}/\mathrm{halfspan})^2$ and $p=Pr/(2EA)>0$ for a downward force $P$. This load scale differs from the earlier arch note. Assume ideal axial Hookean bars with identical rigidity and no contact.

Write the left and right lengths as $m+d$ and $m-d$. Then

$$
X=md,\qquad Y=\sqrt{(m^2-1)(1-d^2)},\qquad m>1,\quad |d|<1.
$$

Reflection sends $d$ to $-d$. Up to a positive factor the potential and its two derivatives are

$$
V=\tfrac12[(m-r)^2+d^2]+pY,\qquad
V_m=m(1+pt)-r,\quad V_d=d(1-p/t),
\qquad t=\sqrt{\frac{1-d^2}{m^2-1}}.
$$

This gives an exact disjunction. Either $d=0$ or $t=p$. On the latter branch put $q=p^2$. Then

$$
m=\frac r{1+q},\qquad
d^2=1+q-\frac{Rq}{(1+q)^2}=\frac{H(q)}{(1+q)^2},
\qquad H(q)=(1+q)^3-Rq.
$$

The two signs of $d$ recover both branches explicitly, with $Y=p(m^2-1)$. Require $0<q<r-1$ so that $m>1$ and $d^2<1$. In this domain positive $H$ gives the pair, negative $H$ excludes it, and $H=0$ is the meeting point. A simple root produces square-root splitting. The centered branch persists locally by the monotonicity check below.

## 2. The geometry decides whether branches meet

For $q>0$ the minimum of $(1+q)^3/q$ is $27/4$ at $q=1/2$. Thus the threshold rise divided by half-span is $\sqrt{23}/2$. The original ratio $1/3$ gives $R=10/9$, far below the threshold. This excludes a meeting with the centered branch. It does not exclude remote asymmetric equilibria. The comparison ratio 3 gives $R=10$.

| Critical normalized load | Rational band in squared load | Local count as load increases |
|---:|---|---|
| 0.391749033369… | [0.153, 0.154] | 3 → 1 |
| 1.193156377006… | [1.423, 1.424] | 1 → 3 |

The derivative $3(1+q)^2-R$ changes sign once on the positive axis. Opposite signs of $H$ at the ends of each band and monotonicity isolate the two positive roots. The code bisects 72 times using fractions. The threshold case with a double root is outside this classification.

The relational store aliases the two names for $d^2$. It contracts the relations $u=1+q$, $v=Rq/u^2$, $w=u-v$ and $w=|d|^2$ in both directions. At each band endpoint it either reports a positive interval for the magnitude or finds an empty intersection. The sign split is explicit. The formula for $H$ supplies the argument over the whole continuum. The contractor tests alone would not establish that coverage.

## 3. Compute an index without inverting a singular Jacobian

Set $z=t/p$. Eliminate $m$ by $m^2=1+(1-d^2)/(qz^2)$. The two residuals become

$$
F(z,d)=\left(C(z,q)-d^2,\ d(z-1)\right),
\qquad C=1+qz^2-\frac{Rqz^2}{(1+qz)^2}.
$$

The first component equals $V_m$ times $qz^2[m(1+qz)+r]/(1+qz)^2$, the second equals $zV_d$. Both multipliers are positive. The domain change from $(m,d)$ to $(z,d)$ reverses orientation. Hence the degree computed for $F$ has the opposite sign from the degree of the physical potential gradient. Passing between physical coordinates and $(m,d)$ preserves the gradient index since the coordinate and covector orientation factors cancel.

![Oriented search boundary and image in the residual plane](degree.png)

The picture shows the first singular load. The computation uses inequalities on entire edges, independent of the drawing. Traverse $[0.98,1.02]\times[-0.1,0.1]$ counterclockwise and count signed crossings of the positive horizontal ray in the residual plane.

- On the horizontal edges the second residual vanishes only at $z=1$. The first is strictly negative there.
- On the vertical edges it vanishes only at $d=0$. Exactly one of the two first components is positive. On either edge the crossing would be upward in counterclockwise traversal.
- These strict statements are verified with rational endpoint bounds for every squared load in each band. There is no boundary zero. The winding is **+1** and the physical degree is **−1**, including at each singular load.

To count roots, observe that $C_z=2qz[1-R/(1+qz)^3]$ has a fixed nonzero sign in each box. There is one centered root. For $z=1$ there are two additional roots precisely when $C(1,q)>0$. At either additional root the transformed determinant is $2d^2>0$. The physical index of each is −1. The centered physical index is +1 on the three-root side and −1 on the one-root side. The balance is

$$
(+1)+(-1)+(-1)=-1.
$$

At the critical parameter the isolated singular zero itself has physical index −1. **Degree proves existence.** The factorization, simple crossing of $H$, and monotonicity establish the pitchfork and local count. An index of +1 for a regular physical equilibrium need not imply stability.

## 4. Scope and checks

This is a problem-specific application of the nonzero-degree principle discussed in [R. Baker Kearfott, Existence Verification for Singular Zeros of Real Nonlinear Systems](https://interval.louisiana.edu/preprints/degree_real.pdf). The explicit boundary algebra replaces a general-purpose degree algorithm. The checks use rational arithmetic for the stated inequalities. The derivations here supply the mathematical reductions. They have not been formalized in a proof assistant.

As a separate numerical test the plotting script substitutes both asymmetric branches into the original Cartesian force equations. The largest component residual was about $1.33\,10^{-15}$ in the recorded run. The equality of degree and signed count also caught a sign mistake in the initial implementation.

For a follow-up, introduce a small lateral force. The reflection factorization will break. A boundary-degree test can still guarantee a root if the perturbation stays below a verified boundary clearance. Isolating all roots would then require subdivision or a different elimination argument.

