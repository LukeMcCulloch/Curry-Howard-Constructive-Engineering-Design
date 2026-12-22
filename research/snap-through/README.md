# Which balance survives a nudge? Where does the arch go?

Two straight elastic bars meet at a pin. Support their other ends, put a mass at the joint, and push down. The same forces can balance the joint in three different positions. Does that give us three resting places?

**No.** In one of our three-position regions only the middle position attracts nearby damped motion. In the other, all three positions are unstable. A solver that finds a balanced position can be perfectly accurate and still give a poor prediction of where the joint will end up.

![Classification in two fixed-load slices](stability.png)

The dashed line represents zero lateral force. Each crossing balances the same forces. A saddle can look stable if you only try moving in one direction. The maximum in the right panel is unstable in both directions. The plotted curve is a force relation, not the energy itself.

## Loading the arch from rest

The pins are at (−1, 0) and (1, 0). The joint starts at (0, 3). Both bars start unstretched. Each run starts from rest. Raise the downward load linearly for 20 time units, then hold it constant. In the two colored runs a small rightward force acts from the start. Define the snap event for this experiment as the **first downward crossing of the line through the pins**, Y = 0. This definition gives us a repeatable measurement. It is later than the onset of instability.

![Two computed paths and height histories](paths.png)

| Final downward load | Side force | Crossing time | Sideways position at crossing | Long-time result |
|---|---|---|---|---|
| 1.0 | Zero | Never | — | Above Y = 1 after the ramp |
| 1.0 | Rightward | [114.5, 114.5625] | [2.877, 2.900] | Within 0.0005 of (0, −4.070984) |
| 1.3 | Rightward | [42.375, 42.4375] | [0.000972, 0.001035] | Within 0.0005 of (0, −4.383054) |

These are dimensionless bounds. The crossing time, side and route depend on initial conditions, mass, damping and load history. In particular, the centered control remains on a symmetry line even when nearby off-axis motions can depart. That prediction requires perfect symmetry.

The lower biased load sends the crown **outside the right support**. The bars then overlap momentarily in this ideal model. A real assembly could collide, buckle or yield before reaching the predicted crossing. There is no contact model, bar inertia, material failure or clearance check. The two trajectories are specific examples, not a map of all dynamic outcomes under arbitrary loading.

## Reproduce the checks

Run from this directory with Python 3.10 or newer. Keep the sibling cusp folder alongside it.

```powershell
python -B stability.py
python -B dynamics.py
python -B plot_motion.py
```

- [Stability checker](stability.py) imports [the surface certificate](../cusp/cusp.py) and uses SymPy. [Static results](stability.txt)
- [Motion checker](dynamics.py) uses only standard-library integer arithmetic for proof decisions. It writes rounded trace centers for [load 1.0](trace10.csv) and [load 1.3](trace13.csv). [Dynamic results](dynamics.txt)
- [Figure code](plot_motion.py) uses NumPy, Matplotlib and SciPy. It plots the rounded traces and numerical equilibrium slices. The images and CSV files are not inputs to the proof.

The checks below supply the arithmetic premises of the argument. The mathematical derivation has not been machine formalized.

## 1. From a stationary point to stability

Use the notation of the [two cusp patches](../cusp/README.md). Write $r=\sqrt{10}$, $m=rw$, $u=d^2$, $D=10w^2-1$, $T=10w^2-u$ and $G=10w(1-w)+u$. At fixed loads the dimensionless potential in crown coordinates $a=(X,Y)$ is, up to a constant,

$$
V(a)=\tfrac12\|a\|^2-\tfrac r2(\ell_L+\ell_R)+pY-reX.
$$

Lengths are distances to the pins. With mass one and damping two, $\ddot a+2\dot a=-\nabla V$. Here $p=Pr/(2EA)$ and $e=H/(2EA)$ for downward and rightward forces. In the two biased runs $e=10^{-5}$. These are modeling choices. If physical half-span is $b$, crown mass $M$ and axial rigidity $EA$, the time unit is $\sqrt{Mbr/(2EA)}$. Damping two refers to the scaled equation.

At a regular equilibrium the Hessian determinant has sign $-\operatorname{sign}(Q_w J)$ by the load-map orientation calculation in the cusp study. Here $Q=p^2$ and $J$ is the derivative of required side force with respect to $d$ at fixed $p$. At a stationary point an invertible coordinate change preserves the number of positive and negative directions. A second exact Bernstein test gives

$$
V_{mm}=1-\frac{(1-u)G}{TD}.
$$

It is positive on patch one and negative on patch two. The determinant is negative on the outer branches and positive on the middle one. Thus the outer equilibria are saddles. The middle one is a strict minimum on patch one and a strict maximum on patch two. The lone regular equilibrium in each one-position region is a saddle. These statements refer to local patches. Other equilibria exist elsewhere. Positive damping gives local asymptotic stability at the minimum. Any negative stiffness eigenvalue gives a growing linear mode.

**At the folds and cusps** a zero eigenvalue precludes that simple test. Follow the fixed-$p$ curve of equilibria for varying required side force $F(d)$. At actual side force $e$, the derivative of the potential along this curve is $r(F(d)-e)X'(d)$. The code checks $X'/r=w-2uQ_u/Q_w>0$. A regular fold therefore gives a cubic energy variation, with lower energy arbitrarily close. At the first cusp $F(d)-e$ has negative cubic leading coefficient and energy falls quartically. At the second cusp $V_{mm}<0$. None is a local minimum. For isolated equilibria here this implies instability under positive damping. A lower-energy trajectory trapped forever in a small compact neighborhood would have to converge to the only equilibrium there by energy dissipation, which its energy forbids.

## 2. Validating motion without trusting the trajectory generator

Introduce $z=a+\dot a$ and $B(a)=\tfrac r2\sum_i (a-b_i)/\ell_i$, where $b_i$ are the fixed pins. The equations become

$$
\dot a=z-a,\qquad \dot z=-z+B(a)+(re,-p(t)).
$$

The proposer constructs degree-22 polynomials in local time on steps of width $1/16$. The load kink at time 20 coincides with a step boundary. Coefficients are integers divided by $10^{60}$. The verifier checks exact endpoint continuity and plugs the polynomials back into the equations. Changing a proposed reciprocal length deliberately causes a rejection.

For each bar a positive polynomial $b$ approximates reciprocal length. The verifier bounds its direction error via

$$
\left\|b(a-b_i)-\frac{a-b_i}{\ell_i}\right\|=|b\ell_i-1|
\le |b^2\ell_i^2-1|.
$$

The right side is bounded by the sum of absolute polynomial coefficients on the unit time span. The same coefficient bound handles the other residuals, including time differentiation. Integer square-root bracketing accounts for the irrational force coefficient and side load. The sum $R$ bounds the Euclidean norm of the full first-order defect throughout the step.

### Why the tube remains valid

Assume temporarily that the exact state lies within $10^{-6}$ of the proposed state in the joint $(a,z)$ norm. For each bar the code lower-bounds the distance to its pin using the proposed starting position, coefficient bounds on motion and this tube radius. A nonpositive result rejects the step. Along the segment between proposed and true positions,

$$
\|DB\|\le L=\tfrac r2\sum_i 1/\ell_{i,\min}.
$$

The derivative of a unit direction is an orthogonal projection divided by length. For state error $(\alpha,\zeta)$ the two cross terms in the derivative of half its squared norm are bounded by $(1+L)\|\alpha\|\|\zeta\|$. Thus for the error norm $E$,

$$
D^+ E\le g E+R,\qquad g=\max(0,(L-1)/2).
$$

Integrating and bounding by the step supremum gives $\sup E\le(E_0+\Delta t R)/(1-\Delta t g)$. The code requires positive denominator and a result strictly below the assumed tube radius, rounding the bound upward. A first exit would contradict this strict inequality. The resulting bound is carried forward. This checks every time in each slab, including between output points.

Where the height interval could include zero, the velocity interval must be strictly downward. Certified endpoint signs then isolate one crossing. The program checks the stated time and horizontal intervals directly with integer inequalities. Reported floating-point errors are display values only.

## 3. Why the mass stays on the far side

After the ramp, total energy $V+\|\dot a\|^2/2$ decreases at rate $-2\|\dot a\|^2$. At time 155 for load 1.0 and time 60 for load 1.3, use a ball of radius $b_0=1/4$ around the corresponding tabulated center $c$. Throughout it,

$$
\mu I\preceq \nabla^2 V\preceq I,\qquad
\mu=1-\frac{r}{\sqrt{1+c_y^2}-b_0}>0 .
$$

Let $g_0$ bound $\|\nabla V(c)\|$, $\delta$ bound distance to the center and $v_0$ bound speed. The program proves

$$
g_0\delta+\tfrac12(\delta^2+v_0^2)
<\tfrac12\mu b_0^2-g_0b_0.
$$

The left side bounds the final energy relative to $V(c)$ and the right side is a lower bound on every boundary potential. The mass cannot escape. Strict convexity gives a unique interior equilibrium at distance at most $g_0/\mu$ from the center. Dissipation forces convergence, since the only invariant motion with zero energy loss is rest at that equilibrium. This extends a finite-time enclosure to an infinite-time conclusion.

For the zero-force control, symmetry leaves $X=0$ invariant. At time 20 the verified energy on that line is below the potential at $Y=1$ by more than 0.10. The trajectory cannot cross that barrier. This argument cannot be transferred to a slightly biased force because the invariant line is lost.

