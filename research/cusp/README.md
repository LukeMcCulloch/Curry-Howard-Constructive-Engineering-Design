# Two forces, one equilibrium surface and two cusps

## What an engineer can read from the map

Push down on the crown of a steep two-bar arch. Now vary a second force slowly from leftward to rightward. For some combinations of those forces **three different positions of the joint balance exactly the same loads**. For others there is just one in the neighborhood we studied.

![Two load maps with one and three equilibrium regions](load-map.png)

Pick a downward load along the bottom and move vertically to vary the sideways force. The centerline means no sideways force. The green region contains three positions and the pale region contains one. On a green boundary two positions have merged, leaving two distinct positions. At the red tip all three coincide locally. That tip is a **cusp**. The black squares mark the turns at the two extremes of the sideways force range.

The regions open in opposite directions. Increasing the downward load closes the three-position region near the first cusp and opens it near the second. A single solver run can find one position without revealing the others.

**Sensitivity to misalignment.** Near either tip, halving a sideways force leaves about 63% of the shift in turning load. Reducing that shift by a factor of ten takes roughly a 32-fold reduction in force in this ideal model. This is a local scaling result for a prescribed side force. An eccentric load or a crooked member would require its own model.

### What the surface adds

![Equilibrium surface and three fixed-load sections near the first cusp](surface.png)

On the left, the two horizontal coordinates locate a downward load and an arch configuration. Height gives the sideways force required to hold that configuration. Orange traces mark the turning points. Project them onto the two force axes and the pointed boundary in the first map appears.

On the right, take the dashed horizontal line as a specified sideways force. It cuts the teal curve three times and each of the other curves once. The orange section goes through the cusp at zero side force. Its nearly flat middle explains why small load changes can move the equilibrium a long way.

This is a static calculation. It does not establish which positions are stable, where a moving structure lands, or how much load a real arch can safely carry. The two load windows are separate. No claim is made about all configurations between or outside them.

## Certified range and replay

The arch has rise three times its half-span, identical pin-connected Hookean bars and an upper crown free to move in the plane. The applied forces are fixed in direction. With axial rigidity $EA$, let $p=\sqrt{10}P/(2EA)$ for downward force $P$ and $e=H/(2EA)$ for signed horizontal force $H$. Both patches cover **every** $e$ from $-10^{-5}$ through zero to $10^{-5}$.

| Patch | Squared vertical load $q=p^2$ | Mean length ratio $w$ | Certified cusp interval in $p$ |
|---|---|---|---|
| First | [0.1519, 0.154] | [0.86, 0.875] | [0.3917490333692, 0.3917490333693] |
| Second | [1.423, 1.427] | [0.400, 0.425] | [1.1931563770062, 1.1931563770063] |

The configuration coordinate $d$, half the signed difference of the bar lengths in half-span units, ranges from −0.1 to 0.1 in both patches. The counts refer to these boxes. The upper and lower boundaries in the map are the same physical problem reflected left to right.

Run from this directory with Python 3.10 or newer.

```powershell
python -B cusp.py
python -B surface.py
```

- [cusp.py](cusp.py) requires SymPy. It derives rational derivatives, checks exact Bernstein signs, brackets the two tips and runs two sign rejection tests. [Checker output](certificate.txt)
- [surface.py](surface.py) additionally uses NumPy, SciPy and Matplotlib. It regenerates the plots, compares turning loads with the earlier fixed-force enclosures, and checks Cartesian force balance numerically. [Numerical output](diagnostics.txt)

The exact checks are independent of the mesh used for drawing. The argument below explains why those checks imply the counts. It is a mathematical derivation with executable arithmetic checks, not a proof-assistant formalization.

## 1. Continue the surface through zero force

Let $m+d$ and $m-d$ be the left and right bar lengths. Set $r=\sqrt{10}$, $w=m/r$, $u=d^2$ and

$$
D=10w^2-1,\quad T=10w^2-u,\quad G=10w(1-w)+u.
$$

The crown position is $(md,\sqrt{D(1-u)})$. Write $t=\sqrt{(1-u)/D}$. The two derivatives of the dimensionless potential vanish when

$$
m(1+pt)-r-r e d=0,\qquad d(1-p/t)-r e m=0.
$$

Treat the loads as unknowns for a moment. This linear system has determinant $-rT/\sqrt{D(1-u)}$ when its columns are ordered as $(p,e)$. Solving gives

$$
p=\sqrt{(1-u)D}\,G/T,\qquad e=dK(w,u),\qquad K=w-D/T .
$$

All factors in the expression for $p$ are positive on the chosen boxes. The formulas work even at $d=e=0$. The earlier fixed-force method divided by $d$ and had to exclude a central strip. Here we retain the strip and the singular load it contains.

Define $Q=p^2=(1-u)DG^2/T^2$. The checker proves that $Q_w$ has strict sign and the two $w$ faces bracket the entire chosen $q$ range for every $u\in[0,0.01]$. Each $(q,u)$ has exactly one smooth solution $w=W(q,u)$. This is a two-parameter chart of the equilibrium surface. In these coordinates the load projection is

$$
(q,d)\longmapsto(q,F(q,d)),\qquad F=d\,k(q,d^2),\quad k=K(W(q,u),u).
$$

The surface is smooth where the projection folds. This is why we can continue through the singular load without stitching together independently converged solution curves.

## 2. Verify a cusp, then rule out extra folds

Derivatives at fixed $q$ must include the change in $w$. The checker uses

$$
\partial_u|_q=\partial_u-\frac{Q_u}{Q_w}\partial_w,\qquad
k_q=K_w/Q_w,\qquad J=F_d=k+2u k_u.
$$

| Patch | $Q_w$ | $k_q$ | $k_u$ | $J_u$ |
|---|---:|---:|---:|---:|
| First | − | − | − | − |
| Second | + | − | + | + |

For each rational expression, numerator and denominator are separately converted to tensor Bernstein form over the entire $(w,u)$ rectangle. On the unit square the coefficient of index $(i,j)$ receives from each power term $a_{ab}$ the contribution

$$
a_{ab}\frac{\binom{i}{a}\binom{j}{b}}{\binom{m}{a}\binom{n}{b}},
\qquad a\le i,\ b\le j .
$$

Here $m,n$ are polynomial degrees and $a_{ab}$ includes the affine change of variables. Strict agreement of coefficient signs certifies a sign over the rectangle by the convex hull property. The checker examines 506 coefficients per patch including the face tests. All divisions in the rational derivative construction have nonzero denominators by the domain bounds and the $Q_w$ test.

At $d=0$, $J=k(q,0)$. Its unique zero satisfies $w=1/(1+q)$ and $(1+q)^3=10q$. Substitution recovers $Q=q$ and $K=0$. Bisection with rational endpoints isolates the root in each band. At that point,

$$
F_d=F_{dd}=0,\qquad F_{ddd}=6k_u\ne0,\qquad F_{dq}=k_q\ne0.
$$

These are the ordinary cusp conditions. Away from zero, $F_{dd}=2dJ_u$ never vanishes. Thus every other critical point is a regular fold. The band edges at $d=\pm0.1$ extend beyond the allowed lateral loads. The checker bounds them at the extreme $q$ values and uses $k_q<0$ to cover all intermediate loads.

For fixed $q$, $J$ is strictly monotone in $u$. When its center sign opposes the outer sign there is exactly one positive turning coordinate and its negative mirror. Otherwise there is no off-center turn. The outer sign follows from $J=k+2u k_u$ and the verified boundary sign of $k$. Each monotone segment can contribute at most one solution. The endpoint inequalities then give the counts in the map, including the double root on a fold and the single triple root at a cusp.

Along a positive turning coordinate $d_f$, the derivative of the turning force with respect to $q$ is $d_f k_q<0$. The turning force therefore cannot double back on that half of the diagram. One explicit interior test at the wide end of each wedge exceeds the requested force magnitude. Every nonzero force in the stated range encounters one turn in each window.

## 3. Why the exponent is two thirds

Let $a=k_q(q_c,0)$ and $b=k_u(q_c,0)$. Near the cusp the leading terms are

$$
e=a(q-q_c)d+bd^3+\cdots .
$$

The fold condition gives $q-q_c=-3bd^2/a+O(d^4)$ and substitution gives $e=-2bd^3+O(d^5)$. Consequently

$$
|p-p_c|\sim \frac{3|b|}{2p_c|a|}\left(\frac{|e|}{2|b|}\right)^{2/3}.
$$

For a numerical check the plotting script halves the force three times. The measured exponents approach $2/3$ from about 0.6661 to 0.6665. At $e=10^{-5}$ the two numerical turns, 0.390264366061 and 1.193808305844, fall within the earlier fixed-force enclosures. These are cross-checks. The cusp classification uses the sign certificates above.

## 4. What happened to the degree?

The degree is unchanged as force crosses zero. The face tests exclude roots on the boundary for the full load rectangle. The degree of the physical gradient can therefore be continued from any regular one-root slice. In $(w,d)$ coordinates the map to $(q,e)$ has determinant $Q_w J$, positive on either one-root slice. The load coefficient determinant in the equilibrium equations is negative and the change from $p$ to $q$ preserves orientation. Thus the physical degree is −1. In the three-root region a pair of opposite signs cancels. The count requires the derivative information that the degree discards.

