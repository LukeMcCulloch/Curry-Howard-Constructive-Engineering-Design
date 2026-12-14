# Experiments in constructive engineering design

[Overview](README.md) · [Adjoint bound](adjoint-certificates.md)

## 1. Can two independent programs agree on what was proved?

Start with a two-bar axial structure. Fix one end, apply a unit tensile force at the other, and give each bar unit length and unit Young's modulus in nondimensional units. Choose cross-sectional areas from [1, 4]. Require total volume at most 5 and tip displacement at most 0.85.

For areas $a,b$, the displacement is $1/a+1/b$. The pair (2, 3) works. A cap of 0.79 is impossible because

$$
(1/a+1/b)(a+b) \geq 4.
$$

This gives a known feasible case and a known infeasible case before writing any search code.

**First milestone.** Write a proposer that emits rational areas and a separate checker that reads the original requirements independently. Have the checker recompute volume and displacement using exact fractions. Change (2, 3) to (1, 4) without updating the evidence. Volume is unchanged. The checker must reject the displacement claim.

**Second milestone.** Hide the closed form from the proposer. Assemble the two free degrees of freedom with stiffness matrix

$$
K=\begin{pmatrix}a+b&-b\\-b&b\end{pmatrix},
\qquad f=(0,1)^T.
$$

Use the tip displacement as the output. At fixed areas both residual and output are affine in the state. The [adjoint correction](adjoint-certificates.md) should recover the exact output from *any* trial state with an exact adjoint. Test that identity with deliberately terrible trial states. Then perturb the adjoint and measure the width needed to retain the true answer.

**Third milestone.** Formalize the rational checker in Lean. Prove that acceptance implies the stated inequalities. Separately prove the lower bound for all positive real areas under the volume cap. This distinction keeps a finite search over fractions from silently becoming a claim about all real designs.

## 2. When should search change topology?

Give a cantilever a load patch, a support patch, a material budget and a compliance limit. Compare spline boundary motion at fixed connectivity with a density method that can introduce holes. Use the same elastic model and load convention for both.

Record compliance for the relaxed density field, the extracted solid and the remeshed final part. Recheck material volume, minimum feature size and support connectivity after extraction. Count designs that passed in the relaxed model and failed after reconstruction. Report mesh convergence separately from certified bounds.

The interesting outcome is the cost per accepted final design. Include reconstruction, rejected candidates and checking time in that cost.

## 3. What can discrete differential geometry guarantee cheaply?

On an oriented mesh, construct integer coboundary operators and check $d_1d_0=0$ exactly. Move vertices without changing connectivity. Then cut a hole and rebuild the complex. Both meshes should satisfy the identity. Compare Betti numbers to see what the identity misses.

Keep incidence data separate from metric-dependent Hodge stars. Cache incidence checks during shape updates, recheck element orientation after motion and rebuild incidence after topology changes. Test whether the design language can track those dependencies automatically.

## 4. Can a hull carry its own resistance evidence?

Return to a spline hull and a linear wave-resistance boundary element model. Contract principal dimensions against displacement constraints. Differentiate the assembled residual with reverse-mode AD and solve a discrete adjoint for the state dependence.

Compare direct interval evaluation with the corrected enclosure on the same state boxes. Record width, evaluation time and decisions at a fixed resistance threshold. Start with a small dense system where verified linear algebra is practical. Increase panel count until the enclosure or the cost becomes prohibitive. Identify which term fails first.

For the GPU experiment, batch candidate geometries and keep assembly, primal solve, adjoint solve and design updates on device. Replay selected candidates on an independent checker. Measure end-to-end time including transfers and verification. A fast search remains useful even if the first reliable checker runs on a CPU.

## 5. Can a path be part of the design?

Start with polygonal parts and a piecewise linear translation through a fixed opening. Check the swept region of each convex piece over each segment. Construct a regression case where both endpoints clear the obstacle and the intervening motion collides.

Then allow rotation. Endpoint convex hulls can miss a rotating corner's arc. Compare conservative swept bounds with adaptive subdivision. Ask the search program for a path with enough clearance to make the proof inexpensive.

## A question across all five experiments

Can the optimizer learn to propose designs that are easier to certify? Compare a conventional objective with one penalizing estimated enclosure width. Hold the acceptance test fixed. Measure how many feasible designs each method certifies within the same time budget, and how much physical performance is exchanged for that gain.
