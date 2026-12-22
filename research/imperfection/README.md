# When a small sideways force breaks symmetry

Imagine two straight bars pinned together at the top. Push down on that joint and let it move sideways. **How many positions can balance the same applied forces?** A solver started from one guess may find only one, even when three are possible.

For the steep arch below, a small rightward force separates curves that met in the perfectly symmetric model. One possible position remains throughout each load range. Two others merge and disappear in the first range, then a pair appears in the second. We checked the whole of each stated range, including the turning points.

![A steep two-bar arch under a vertical load and under a combined vertical and lateral load](loads.png)

![Two load ranges before and after adding the same small sideways force](branches.png)

Read each panel by picking a load on the horizontal axis and tracing a vertical line. Each crossing is a possible sideways position of the top joint. In the lower panels, the teal curve continues through the range. The orange curve doubles back at the black dot. At that exact load there are two distinct positions in the local search region.

**Why this matters.** The perfect model suggests that three responses meet at one point. The sideways force changes which responses connect. Finding one balanced position does not tell you whether others exist, whether they are stable, or where the structure will jump.

## What we checked

Both bars have the same axial rigidity $EA$. The rise is three times the half-span. The rightward force is fixed at $H=0.00002\,EA$. This is about 0.0081% of the downward force near the first turn and 0.0026% near the second. It is a dead load, with fixed direction and magnitude. We chose this example to resolve the two turns in the earlier steep arch.

| Load range | Perfect meeting point | With sideways force, enclosed turning load | Distinct local positions as load increases |
|---|---:|---:|---|
| First | 0.391749033369… | [0.39026436606, 0.39026436607] | 3 → 2 → 1 |
| Second | 1.193156377006… | [1.19380830584, 1.19380830585] | 1 → 2 → 3 |

Loads are dimensionless. The first turn moves down by about 0.38%, the second up by about 0.055%. The first pair meets to the right of the centerline. The second meets to the left. All counts refer to the two boxes specified below. Other equilibria may exist outside them.

The result concerns static equilibrium in an ideal axial-bar model with pins. It gives no stability, buckling, contact, dynamic or safety guarantee. In particular, the drawings do not prescribe a loading path.

## Replay

Run `python -B imperfection.py` in this directory with Python 3.10 or newer. The [checker](imperfection.py) uses only the standard library. [Saved results](results.txt) include the exact rational brackets. Run `python -B compare.py` with NumPy and Matplotlib to regenerate both pictures. [The plotting code](compare.py) independently evaluates Cartesian force balance on the plotted asymmetric solutions. The largest numerical residual in the recorded run was about 1.8 × 10⁻¹⁵. The proof uses no sampled plot values.

## Why the usual count misses a pair

Think of each isolated regular solution as carrying a sign. A boundary calculation measures the sum of signs inside. Two solutions with opposite signs cancel. In both experiments one branch contributes −1 throughout. The other two contribute zero together. Their merger also has local degree zero.

So the boundary calculation guarantees that **at least one solution survives**. To learn exactly how many, we trace the load as a function of an internal coordinate. Interval methods prove which portions rise, which fall, and where the slope vanishes. The two arguments answer different questions.

## Derivation

Use the half-span as the length unit. Put the pins at $(\pm1,0)$ and write the left and right lengths as $m+d$ and $m-d$. The upper crown has coordinates

$$
X=md,\qquad Y=\sqrt{(m^2-1)(1-d^2)},\quad m>1,\quad |d|<1.
$$

Let $r=\sqrt{10}$, $p=Pr/(2EA)$ for downward load $P$, $e=H/(2EA)=10^{-5}$, $h=re$, $t=\sqrt{(1-d^2)/(m^2-1)}$. The dimensionless potential and its first derivatives are

$$
V=\tfrac12[(m-r)^2+d^2]+pY-hmd,
$$

$$
V_m=m(1+pt)-r-hd,\qquad V_d=d(1-p/t)-hm.
$$

At $d=0$, $V_d=-hm$ cannot vanish. The symmetric solution has gone. Put $w=m/r$ and $q=p^2$. For $d\ne 0$ solve $V_d=0$ for $p$ and substitute in $V_m$. The exact system becomes

$$
A(w,d)=(10w^2-d^2)(w-e/d)-10w^2+1=0,
$$

$$
q=Q(w,d)=\frac{1-d^2}{10w^2-1}\left(1-\frac{10ew}{d}\right)^2.
$$

The factor in parentheses must be positive to recover the original positive-load equation. The checker verifies this before using the squared formulation. No small-force series approximation is needed.

### Certified domain

| Box | Mean length ratio $w$ | Signed half-difference $d$ | Squared load $q$ |
|---|---|---|---|
| First | [0.84, 0.89] | [−0.1, 0.1] | [0.1519, 0.154] |
| Second | [0.39, 0.44] | [−0.1, 0.1] | [1.423, 1.427] |

**1. Exclude the central strip without dividing by a small number.** For $|d|\le 0.002$ put $T=10w^2-d^2$ and $D=10w^2-1$. At a root we must have both

$$
d(Tw-D)-eT=0,\qquad
q=(1-d^2)D(10w-10w^2+d^2)^2/T^2.
$$

The second relation follows by substituting $e/d=w-D/T$ away from zero. Zero itself fails the first relation. The checker splits only the $w$ interval, retaining all $d$ in the strip. It discards a box if either relation is impossible. Exhausting 19 and 50 leaves respectively excludes the whole central strip. This is the relational part of the calculation. A tighter algebraic grouping of the first relation avoids unnecessary subdivision.

**2. Certify a chart for each side.** On each remaining rectangle, $A_w$ has a fixed nonzero sign and $A$ has opposite signs on the two $w$ faces. Each $d$ therefore has exactly one $w(d)$. Five outward-rounded interval Newton contractions tighten the enclosure. The initial face and monotonicity tests already establish existence and uniqueness.

**3. Find every turn.** Implicit differentiation gives

$$
w'=-A_d/A_w,\quad
w''=-(A_{dd}+2A_{wd}w'+A_{ww}(w')^2)/A_w.
$$

The checker encloses $g=(\log Q)'$ and $g'$ along the chart. Strict sign of $g$ settles a segment. Strict sign of $g'$ together with the endpoint signs of $g$ either excludes a zero or proves a unique simple one. Otherwise split and repeat. At a zero, $Q''=Qg'\ne0$, proving a simple fold. Rational bisection and integer square-root bounds produce the reported load intervals. The proof that exactly two roots merge uses this curvature check and the endpoint ranges.

**4. Compute the degree by boundary reduction.** Work on each side separately with the residual $(A,q-Q)$. On the $w$ faces the first component never vanishes. On the $d$ faces a zero of the first component can occur only at $w(d)$, where the second has strict sign for the entire load band. Therefore the second component can be continuously replaced by $q-Q(w(d),d)$ without introducing a boundary zero. The first component can then be straightened to $\operatorname{sign}(A_w)(w-w(d))$ by the same argument. The degree is

$$
\deg_{\rm chart}=\operatorname{sign}(A_w)
\frac{\operatorname{sign}(Q_{\rm left}-q)-\operatorname{sign}(Q_{\rm right}-q)}{2}.
$$

Here left and right refer to the ordered endpoints in $d$. To recover the physical gradient index multiply by $-\operatorname{sign}(d)$. Indeed $A=(m^2-1)(V_m+mt^2 V_d/d)/r$ and $q-Q=-(t/d)[p+t(1-hm/d)]V_d$. The coordinate $w=m/r$ preserves orientation. These factors have constant determinant sign on each side. The central strip is empty, so the two degrees add.

| Box | Negative side | Positive side | Physical total |
|---|---:|---:|---:|
| First | −1 | 0 | −1 |
| Second | 0 | −1 | −1 |

This is a problem-specific use of topological degree with interval bounds. The mathematical reduction is supplied here and the code checks its inequalities using fractions. It is not a machine-formalized proof or a general numerical continuation package.

## A next experiment

Treat $e$ as an interval parameter and enclose the fold locus in $(p,e)$. The current proof is for one fixed nonzero force. The central exclusion loses its margin as $e$ tends to zero, so a continuation back to exact symmetry will need a chart that retains the undivided equations.

