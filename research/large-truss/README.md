# What does a truss need to remember?

[Design for certification](../design-for-certification.md) · [Source](large_truss.py) · [Measured results](large_truss.csv)

**One direction sufficed for the compliance limit despite a rank-48 correction matrix.** A separate greedy construction used two directions. On the grid's physical winner, the greedy witness reproduced the maximum compliance to roundoff even though it overestimated one individual compliance by 21.19%. A different checker obtained a maximum relative gap of 0.228% using 768 bytes and two projected steps. Which result matters depends on the proposition.

## Geometry of the evidence

Write $B$ for compatibility, $W=\operatorname{diag}(\ell_i/A_i)$ for member flexibility at unit Young's modulus, and $F$ for the load matrix. With $B$ of full column rank, the minimum Euclidean norm equilibrium solution is $Q_0=B(B^TB)^{-1}F$. Each load has an affine space of admissible forces parallel to $S=\ker B^T$. With $N$ an orthonormal frame of $S$, minimize complementary energy in each fiber.

$$
Q_* = Q_0 - N (N^T W N)^{-1} N^T W Q_0,\qquad
U_j(q)-J_j=\|W^{1/2}(q-q_{*j})\|^2,\quad B^Tq=f_j .
$$

Two structures live here. Connectivity and embedding determine the equilibrium spaces. Areas can change the metric without moving those spaces at all. Over a constant-rank family of embeddings, the self-stress spaces vary as a vector bundle. A change of frame $N\mapsto NO$ for orthogonal $O$ preserves the spectrum of $H=N^TWN$. At a rank change one must revisit stability and the fiber dimension.

For the geometric question set $Y=W^{1/2}(Q_*-Q_0)$ and let $P$ project onto an $r$-plane in $W^{1/2}S$. For a common cap $b$ the test is

$$
\|(I-P)Y_j\|^2 \le b-J_j \quad \text{for every } j.
$$

Thus a point of a Grassmannian must satisfy 48 inequalities. The equations $P^T=P$, $P^2=P$, $\operatorname{tr}P=r$ give a polynomial representation at fixed model data, with the image constrained to the transformed self-stress space. For each load the allowed radius is different. A plane can miss a large part of the cloud and still meet every requirement.

**Possible interval experiment.** To exclude rank one, take pairs of nonzero columns and bound the projective angles between their lines. Each admissible line must lie within $\arcsin(\min(1,\sqrt{b-J_j}/\|Y_j\|))$ of column $j$ for nonnegative slack. If a pair's angle exceeds the sum of its radii, rank one is impossible. Use verified enclosures of the elastic solve and angle comparisons. Near singularity, split parameter boxes and keep unresolved branches explicit. This would complement a constructive rank-two witness with a lower bound.

### The reflection experiment

[Run the separate symmetry test](symmetry.py) after the main experiment. This is a post hoc construction suggested by the angle test. The cap remains unchanged.

Reflect the unwarped truss across its horizontal midline. The two vertical loads at the free end (zero-based columns 45 and 47) interchange up to sign. The loads both point upward, so the reflection of one is the negative of the other. The associated energy-scaled corrections $u,v$ have equal norms. Their sum spans a line preserved by reflection, belonging to the odd representation of the two-element group. Form

$
h=(u+v)/\|u+v\|,\qquad Q=Q_0+W^{-1/2}h(h^TY).
$

The two lines are 32.0612° apart. Each allows 16.5297° deviation at the chosen cap. Their angular overlap is 0.9981°. The bisector shares the error equally. We still have to check the other 46 columns. All pass.

| Diagonal multiplier | Upper maximum | Worst relative gap | Bytes | Cached ms | Setup included ms |
|---|---:|---:|---:|---:|---:|
| 0.4 | 8680.532 | 21.200% | 3632 | 0.489 | 3.246 |
| 0.5 | 8684.949 | 13.724% | 3632 | 0.492 | 3.245 |

The uncorrected baseline fails on both, so the minimum correction rank is numerically one for this baseline and cap. The leading singular direction fails at rank one. A line chosen for the proposition performs better here than the best line for mean relative error. The separate timing run used the same replay function, two warmups and 30 cached or 10 setup-inclusive samples per design.

### A sharper conjecture to test

For the two equal-norm columns alone, every line must miss at least one by at least half the projective angle $\theta$. This gives a lower bound $J_{45}+\|u\|^2\sin^2(\theta/2)$ on the best worst upper bound. The bisector attains that value for the pair. On the frozen design the largest of all 48 reconstructed bounds is the pair's value. Thus the pair supplies a matching lower bound for the rank-one minimax problem, subject to verifying the symmetry, ordering and numerical enclosures.

For a verified version use the equivalent correction penalty $(u^Tu-|u^Tv|)/2$ for the symmetric pair. This avoids inverse trigonometric functions. Enclose the Gram entries, verify the sign, and compare the other 46 upper bounds to the pair. With rational node coordinates one can also use force densities to remove direction normalization from equilibrium. A verified linear solve and an interval enclosure of lengths and areas would still be needed.

## Experimental design

A 15 by 8 rectangular lattice has both diagonals in each cell, crossing without a joint. Clamp the eight left nodes translationally and omit bars between them. There are 406 axial bars, 224 free translations and 182 independent self-stresses. Apply independent unit x and y loads at each top and bottom node in columns 3 through 14, counting from zero. The outer boundary stays fixed.

For every integer lattice point $(i,j)$ add $a\sin(\pi i/14)\sin(\pi j/7)$ to its height. Areas scale as $\exp(t(1-2x_{\rm mid}/14))$ with diagonal multiplier $d$, normalized to unit volume. Grid values are

- $a$ in {−0.8, −0.4, 0, 0.4, 0.8}
- $t$ in {0, 0.3, 0.6, 0.9, 1.2}
- $d$ in {0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1, 1.25, 1.5}

Select the minimum worst compliance among 225 designs. Then search all designs within 1% and 5% of that optimum for the smallest worst relative gap at rank eight or four iterations. Both searches select the same designs. CSV case names pod1 and pod5 denote budget winners. These are discrete optima for the implemented algorithms, without a continuous optimality claim.

| Budget | Eligible | (a,t,d) | Worst compliance | Rank 8 gap | Four steps gap | Condition of H | Relative tail after 8 |
|---|---:|---|---:|---:|---:|---:|---:|
| Frozen | 1 | (0,.3,.4) | 8599.52 | 5.181% | 0.013897% | 4.95 | 18.18% |
| 1% | 10 | (0,.3,.5) | 8632.82 | 3.549% | 0.003377% | 4.04 | 18.47% |
| 5% | 40 | (0,.3,.6) | 8771.05 | 2.426% | 0.000835% | 3.42 | 18.67% |

The relative tail is the fraction of squared singular values beyond eight for $Y\operatorname{diag}(J_j^{-1/2})$. All three matrices have numerical rank 48. Better absolute approximation coincided with a slightly worse tail fraction. The change was entirely in sizing. The experiment found no advantage from moving interior nodes in this family.

## Replay, storage and quality

The fixed cap is 8685.51187, 1% above the physical optimum. The 5% winner fails even with exact elastic forces. Frozen-design medians below cover all 48 loads together.

| Method | Payload bytes | Cached ms | Setup included ms | Max relative gap | Cap |
|---|---:|---:|---:|---:|---|
| Full forces | 155904 | 0.462 | 0.479 | ≈0 | pass |
| Direct elastic solve | 0 | 3.993 | 3.996 | ≈0 | pass |
| Relative POD rank 8 | 29056 | 0.507 | 3.397 | 5.181% | fail |
| Relative POD rank 32 | 116224 | 0.528 | 3.526 | 1.230% | pass |
| Greedy rank 2 | 7264 | 0.478 | 3.538 | 21.191% | pass |
| One stored step | 384 | 1.111 | 11.410 | 1.524% | pass |
| Two stored steps | 768 | 1.812 | 11.970 | 0.228% | pass |
| Four stored steps | 1536 | 3.119 | 13.404 | 0.013897% | pass |
| Four recomputed steps | 0 | 3.472 | 13.588 | 0.013897% | pass |

Relative POD uses a truncated SVD minimizing summed relative gaps. Greedy adds the normalized residual of the currently largest upper bound until the cap passes. Neither minimizes rank for the cap. Both store physical directions and load coefficients. Projected descent uses $g=NN^TWq$ and $q\leftarrow q-g(g^Tg)/(g^TWg)$ per load. The checker can reconstruct each direction and either read or compute its step length.

At a separate 1% **per-load relative accuracy** target, the physical winner needs two tested steps. The 1% budget design needs one, with 0.752% gap. This costs 0.387% more worst compliance, halves the transmitted step data and reduces warm replay from 1.81 to 1.10 ms. Both pass the common cap in just one step if relative accuracy is irrelevant.

### Measurement boundaries

Run `python large_truss.py new_results.csv` with NumPy and SciPy. The output path must be new. The script requests one BLAS thread. Each replay reads little-endian float64 bytes in memory, constructs forces, tests equilibrium and evaluates all energies against the cap. Model assembly, search, transmission, file I/O and reference scoring are excluded. Two warmups precede 30 cached and 10 setup-inclusive samples shuffled within each group. The CSV includes 90th percentiles. Small timing differences can be noise.

Payload counts exclude method identifiers and common input data. Warm low-rank replay needs a 155,904-byte baseline. Warm iteration also needs a 591,136-byte null basis (747,040 bytes total). Cold low-rank replay uses normal equations for the baseline. Iteration constructs a complete QR. This measures the chosen dense implementations. A cached projected operator or sparse factorization could change the ranking. Sending full forces is particularly competitive for a single review.

These are floating-point checks. The checker rejects equilibrium residuals at or above $10^{-9}$ and nonfinite energies. It rejects deliberately zeroed forces and checks warm and cold agreement. Nonzero residuals invalidate a literal exact upper-bound claim without an error allowance. A rigorous follow-up could enclose an equilibrium repair and bound its energy before accepting. No claim is made about buckling, nonlinear response or physical safety.

