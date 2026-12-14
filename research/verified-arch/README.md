# A spline through two folds

Can a finite collection of rational spline controls witness an entire nonlinear equilibrium branch? For a symmetric two-bar arch, yes. The main result here is a continuous family of interval Newton inclusions with a check that the resulting pieces join and cover the requested branch.

![Equilibrium predictor, transverse sections and certified radii](atlas.png)

The orange points mark limit loads. The gray marks illustrate normal directions at a greatly enlarged scale. The lower panel bounds the scalar correction along the unnormalized normal. It does not plot sampled errors.

## Replay the experiments

Run from this directory with Python 3.10 or newer. The first two scripts use the standard library. The symbolic experiment uses SymPy (tested with 1.14). The optional plot uses NumPy and Matplotlib.

```powershell
python arch.py
python geometry.py
python reflection.py
python plot.py
```

- [arch.py](arch.py) checks the saved [branch.json](branch.json), compares resolutions, contracts the fold equations and runs three rejection tests. `python arch.py --propose` prints a fresh witness without replacing the saved one.
- [geometry.py](geometry.py) searches a family of bar parameterizations and composes the geometry, branch and peak checks.
- [reflection.py](reflection.py) eliminates a direction from the symmetric two-load truss problem.
- [plot.py](plot.py) regenerates the figure. [Recorded console results](results.txt) are included.

## 1. The model and the claim

Fix pins at $(-3,0)$ and $(3,0)$, with the undeformed crown at $(0,1)$. Constrain the crown to vertical motion. Write $x$ for signed current crown height, $P$ for downward force, and $EA$ for axial rigidity. Two identical Hookean bars have length $\ell=\sqrt{9+x^2}$, rest length $\ell_0=\sqrt{10}$ and axial force $EA(\ell/\ell_0-1)$. Resolving vertical forces gives

$$
\lambda=\frac{9\sqrt{10}}{EA}P=f(x)
=18x\left(\sqrt{\frac{10}{9+x^2}}-1\right).
$$

The reference configuration starts at the right of the plot. Follow it left through the flattened state to the inverted arch. We certify the equilibrium graph on $[-1,1]$, including both limit points, and the upper bound $\max|\lambda|<0.365$. This is a load envelope for the specified model. It says nothing about a real arch's safe working load. The middle branch has negative incremental stiffness with respect to downward displacement. A load-controlled experiment need not follow it. Lateral modes, contact, material failure and the transient jump are outside the model.

The graph is known analytically. That makes it a useful control for testing a certificate that would be harder to debug on a full nonlinear finite element problem.

## 2. What the spline actually represents

Set $t(s)=\sqrt{10/(9+s^2)}$. At equally spaced rational knots, the proposer rounds the ratio and estimates its slope by $-st/(9+s^2)$. On a span of width $h$ it uses cubic Bézier controls

$$
(t_i,\ t_i+ht'_i/3,\ t_{i+1}-ht'_{i+1}/3,\ t_{i+1}).
$$

The resulting $C^1$ piecewise cubic $T$ is a B-spline in extracted Bernstein form, with double interior knots in the cubic basis. The predictor $(s,S(s))$, with $S=18s(T-1)$, is a piecewise quartic B-spline with triple interior knots. No knot fitting library is required. The file stores local cubic controls as rational strings. The checker verifies positivity, end values, shared controls and derivative continuity. It never needs to trust how the controls were generated.

### Normal sections and interval Newton

Write $c=S'(s)$ and intersect the equilibrium curve with the line

$$
(x,\lambda)=(s,S(s))+e(-c,1).
$$

This is a moving tangent-orthogonality condition of the kind used in pseudo-arclength continuation. The parameter $s$ is the predictor abscissa, not exact arclength. Eliminating the linear section equation leaves one scalar zero problem per section,

$$
G_s(e)=S(s)+e-f(s-ce),\qquad
G'_s(e)=1+c f'(s-ce).
$$

At a physical fold $f'(x)=0$, the transverse derivative is exactly one. A local change of chart suffices here. There is no cutting and gluing that changes the topology of the manifold.

For every span and every $s$ in it, the checker encloses $G_s(0)$ without subtracting separate interval evaluations of two nearly equal functions. Form the exact Bernstein polynomial

$$
D=(9+s^2)T^2-10,\qquad
G_s(0)=\frac{18sD}{(9+s^2)(T+t)}.
$$

The largest absolute Bernstein coefficient bounds $|D|$. Positivity bounds the denominator away from zero. The checker computes a residual bound $R$ and encloses the derivative throughout $|e|\le\rho=10^{-4}$ using

$$
f'(x)=18\left(\sqrt{810/(9+x^2)^3}-1\right).
$$

If the derivative lower bound $m$ is positive and $R/m<\rho$, the interval Newton image from zero lies strictly inside the tube. Equivalently, the two ends have opposite signs and the section function is strictly increasing. This proves existence and uniqueness **for every section in the span**, even between the plotted points. The bound applies to $e$; the horizontal error is at most $|c|R/m$.

### Why this covers a connected branch

Neighboring spans have the same predictor value and tangent at the seam. Section uniqueness identifies their common root. Implicit differentiation on span interiors gives

$$
\frac{dx}{ds}=\frac{1+c^2-e S''}{1+c f'(x)}.
$$

The checker requires $\rho\max|S''|<1$. Thus the numerator stays positive. At both endpoints the exact correction is zero. Continuity and increasing $x$ prove one-to-one coverage from $-1$ to $1$. With a constant direction coefficient $c=1/8$ the numerator becomes $1+cS'$ and is checked separately.

| Spans | Result at the same tube radius | Largest certified bound on scalar correction |
|---:|---|---:|
| 4 | Inconclusive on first span | — |
| 8 | Accepted | $1.469\,10^{-5}$ |
| 16 | Accepted | $7.6953\,10^{-7}$ |
| 32 | Accepted | $4.368\,10^{-8}$ |

On the saved 16-span witness the derivative lower bound exceeds 0.9585. A changed control, a broken seam and a much tighter requested tube are all rejected. Failure to certify a tube is not a proof that the true curve leaves it.

## 3. Start with relations while the bounds are wide

The minimal domain store borrows the alias and interval-intersection idea from my (Luke McCulloch's) [sqKanren.py](https://github.com/LukeMcCulloch/feasible-form-parameter-design/blob/master/relational_lsplines/sqKanren.py), especially State.unify. Two names can denote one mutable interval. Narrowing either updates both. This is a small deterministic contractor network with an explicit sweep schedule. It does not import the PhD code or implement general miniKanren search.

On the positive half branch, start with $x\in[0,1]$ and $z\in[0,100]$. Unify the length-squared variable with the argument in the stiffness relation. Contract forward and backward through

$$
z=9+x^2,\qquad z^3=810.
$$

The sign split is essential when inverting the square. Reflection supplies the negative branch. Integer square roots and bisection of integer cubes enclose radicals with rational endpoints. A final sign bracket and strict monotonicity establish the unique positive fold. There $t=z/9$, hence $\lambda=2x^3$.

$$
(x,\lambda)\approx\pm(0.56718384837861,\ 0.36492327238914).
$$

The two signs are paired. The endpoints have zero load. These are the only stationary points and both are simple extrema. This proves the peak bound independently of sampling the spline.

### What happens to a singular zero?

At a fixed limit load the residual has a double zero. Its one-dimensional local degree is zero because the residual has the same sign on both sides. A nonzero-degree existence test alone cannot settle this example. The augmented fold system $(f(x)-\lambda,f'(x))=0$ has determinant $f''(x)$, nonzero at these folds. The code uses the even simpler elimination above.

Kearfott explicitly discussed quadratic models and topological degree for singular zeros in [Existence and Uniqueness Verification of Singular Zeros of Nonlinear Systems](https://interval.louisiana.edu/courses/591/kearfottabstract.html). A natural next test is a genuine branch point where the full equilibrium derivative loses rank. That requires more than changing the load coordinate.

[Continue to geometry, composition and symbolic elimination](geometry-and-algebra.md)

