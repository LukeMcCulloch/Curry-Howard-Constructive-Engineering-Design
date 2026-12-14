# Multi-load truss experiment

[Research question](design-for-certification.md) · [NumPy experiment](multi_load_truss.py)

Run `python multi_load_truss.py` with NumPy. The script prints the grid optima and writes no files.

**Decision for this truss:** keep the physically optimal design. Changing the correction rule gives a tighter bound there than spending up to 5% of physical performance on a shared rank-one correction. This conclusion concerns bound quality. Replay time and encoded bytes remain unmeasured.

## Reproducible setup

Two free joints $(1,h),(3,k)$ connect to fixed pins. The left connects to $(0,0),(2,0),(0,3)$, the right to $(2,0),(4,0)$, and one tie joins the free joints. Ideal linear axial bars, unit modulus and unit total material volume. All areas are proportional to one except the tie and the bar to the upper pin, with multipliers $r$ and $1/r$ respectively.

Both heights range from 0.60 through 2.00 in steps of 0.05. Six ratios {0.5, 0.75, 1, 1.25, 1.5, 2} give 5,046 candidates. The load vectors in left then right Cartesian order are the rows of

$$
F^T=\begin{bmatrix}
0&-1&0&-1\\0&-1&0&0\\0&0&0&-1\\
0.6&-1&0.6&-1\\-0.6&-1&-0.6&-1\\1&0&-1&0
\end{bmatrix}.
$$

The physical objective is the largest of six compliances. The unique grid winner has $(h,k,r)=(0.8,0.9,1)$ and worst compliance 34.58333671. Freeze it for the evidence-only test. For joint optimization solve the inner certificate problem at every design and minimize over eligible designs. This nested enumeration avoids attributing differences in local optimizer convergence to geometry.

## How the certificate search works

Let $W$ be diagonal with entries length over area. Use the same minimum Euclidean norm equilibrated forces $Q_0$ at each geometry for both methods, recomputed from $B^TQ_0=F$. For exact elastic forces $Q_*$ and any equilibrated column $q_j$,

$$
U_j=q_j^TWq_j=J_j+\|q_j-q_{*j}\|_W^2.
$$

The two-dimensional null space of $B^T$ makes exhaustive directional search possible. Choose a basis $Z$ orthonormal in the energy metric and write $Q_*-Q_0=ZX$. A rank-one correction uses a single line in these coordinates. For unit normal $n$, the best coefficients project each column onto that line. The remaining energy gap is $(n^TX_j)^2$.

Minimize either $\max_j U_j$ or $\max_j(U_j/J_j-1)$ independently. Each load gives a sinusoid in twice the angle of $n$. The upper envelope reaches a minimum at a stationary point or a crossing, including a constant branch handled by endpoints or an arbitrary angle. The script enumerates these candidates. The full solution guides the search and provides a reference for scoring. Relative tightness itself is a diagnostic requiring that reference.

## Results

For a common absolute limit the original design's worst bound falls from 35.22309432 to 34.58333671 with one shared direction. No redesign can beat the physical lower bound on this grid. This does not imply exact forces for every load.

For the second test, entries below are maximum relative overestimates across loads, expressed as percentages. Each method selects its own best eligible design.

| Allowed increase in worst compliance | Eligible | Rank-one winner (h,k,r) | Rank-one gap | Per-load step gap |
|---|---:|---|---:|---:|
| 0% | 1 | (0.80,0.90,1) | 2.800429% | 0.000727% |
| 0.1% | 3 | (0.80,0.90,1) | 2.800429% | 0.000682% |
| 1% | 19 | (0.90,0.90,1) | 2.245527% | 0.000588% |
| 5% | 215 | (0.85,0.90,1.5) | 0.002380% | 0.000341% |

The last rank-one winner spends about 4.69% more compliance. Its uncorrected relative gap actually rises from 9.22% to 23.42%. The redesign makes a *shared direction* remarkably effective even though the starting forces become worse.

### A different witness on the frozen design

Let $N$ be a Euclidean orthonormal null basis, $H=N^TWN$ and $g=N^TWq_0$. For each load take one exact line search in self-stress coordinates,

$$
q=q_0-\alpha Ng,\qquad \alpha=\frac{g^Tg}{g^THg}.
$$

Skip the update for zero gradient. This preserves equilibrium and allows different directions for different loads. It can use rank two. A checker can reconstruct six directions and read six step lengths, or recompute the lengths. A straightforward rank-one representation uses two shared coordinates and six coefficients. Both require a baseline and a basis convention. The step rule incurs extra arithmetic. The experiment does not establish equal verification costs.

Joint design still halves the step method's already small gap at the 5% budget. For example, a 0.0005% tightness target would distinguish these two results. Such a target needs an engineering justification.

## Limits and next test

The uniform-area reference printed last solves the physical problem at the winner and is a sanity check only. The code checks equilibrium, volume, the energy identity and displacement-based compliance in floating point. These are numerical experiments without outward rounding or a formal guarantee. The grid excludes other topologies and continuous intermediate optima. There are no buckling or stress constraints.

Next, increase the self-stress dimension and measure serialized evidence and independent replay under identical budgets. Compare shared directions with several projected steps. Record the spectrum of $N^TWN$ alongside the singular values of the energy-scaled correction. The former helps explain step convergence, the latter how well corrections share a subspace. The two design objectives can favor different structures.

