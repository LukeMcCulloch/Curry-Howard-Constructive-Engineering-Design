# Can an adjoint help certify a design?

[Back to the research program](README.md)

An optimizer asks which change to the geometry would reduce resistance. A checker asks whether the resistance is already below the limit, given the error in the flow solution. Can one adjoint solve help answer both questions?

## Fix the geometry first

Let $R(u,a)=0$ be a finite-dimensional real residual, with design $a$, state $u$ and scalar output $J(u,a)$. Hold $a$ fixed and suppress it below. Let $v$ be a computed state and $u_*$ a true root in a certified convex enclosure $U$ containing $v$.

Choose any fixed vector $\lambda$ and define

$$
L(u)=J(u)+\lambda^T R(u), \qquad
g=\nabla J(v)+R_u(v)^T\lambda.
$$

An adjoint solver tries to make $g$ small. The checker can measure what it actually achieved. Since $R(u_*)=0$, the exact output is $L(u_*)$. Taylor expansion about $v$ with $e=u_*-v$ gives

$$
J(u_*)=J(v)+\lambda^T R(v)+g^T e+
\frac{1}{2}e^T \nabla^2 L(v+\theta e)e
$$

for some $0<\theta<1$, assuming twice continuous differentiability on a neighborhood of $U$.

Given verified bounds $\|e\|_2\leq\rho$, $\|g\|_2\leq\eta$ and $\sup_{w\in U}\|\nabla^2 L(w)\|_2\leq M$, we obtain

$$
\boxed{\left|J(u_*)-\left[J(v)+\lambda^TR(v)\right]\right|
\leq \eta\rho+\tfrac12 M\rho^2.}
$$

There is no requirement that the adjoint solver converge. A poor adjoint can leave a uselessly wide interval. An exact adjoint cancels the linear term, and an approximate one retains quadratic scaling if $\eta=O(\rho)$ and $M$ stays bounded.

## A certificate in four numbers

Take $R(u)=\operatorname{diag}(2,1)u-(2,1)^T$ and $J(u)=u^Tu$. Use $v=(1,0.9)^T$ and $\lambda=(-1,-1.8)^T$. All decimals here denote exact rationals.

| Quantity | Value | Why |
|---|---:|---|
| Computed output | 1.81 | $1+0.9^2$ |
| Adjoint correction | 0.18 | Residual $(0,-0.1)^T$ dotted with $\lambda$ |
| Linear error bound | 0 | $g=0$ |
| Quadratic error bound | 0.01 | Inverse matrix norm 1 gives $\rho=0.1$ and the Hessian is $2I$ |

The certified interval is **[1.98, 2.00]**. The exact root $(1,1)^T$ gives 2. A naive test of the computed output would accept a limit of 1.95. The certificate rules it out. For a limit of 1.99 the interval alone is inconclusive.

The Hessian is positive definite here. Retaining its sign tightens the lower endpoint to 1.99. Which other properties of a physical operator are worth preserving through code generation?

## What a checker still has to do

1. Establish existence of a root in the enclosure. For a nonlinear system, try an interval Newton or Krawczyk inclusion test. Establish uniqueness or identify the intended branch where the claim requires it.
2. Enclose the corrected center as well as the error terms. Floating-point implementations need sound rounding throughout, including matrix assembly.
3. Compare the upper endpoint against the specified limit. Report an unresolved claim when the interval straddles the threshold.
4. Label the scope. This bounds algebraic error for a fixed discrete model. A continuum claim needs discretization and geometry error bounds. A claim about hardware also needs defensible assumptions about model discrepancy and operating conditions.

For complex radiation and diffraction systems, a first reference implementation can split real and imaginary components and apply the real derivation directly. Compare a native complex implementation against that reference using the real inner product $\operatorname{Re}(x^H y)$. This makes conjugation and factor-of-two errors visible.

[Next experiment](experiments.md)
