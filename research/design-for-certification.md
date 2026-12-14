# Designing for certification

*When should the cost of proving a property influence the shape of an object?*

[Research program](README.md) · [Adjoint certificates](adjoint-certificates.md) · [Experiments](experiments.md)

Suppose two structures have the same mass, the same compliance under the specified load and the same margin to the permitted limit. One passes a cheap equilibrium check. For the other, the checker needs a more accurate stress field. Should we change the structure, or give the checker a better witness?

This is the central experiment. **Give the proof procedure a chance to improve before spending physical performance on its behalf.**

The phrase *optimizing for provability* covers three distinct activities.

1. Move the design farther inside the feasible set. A larger margin can tolerate a looser bound.
2. Find a sharper or cheaper certificate for the same design. An adjoint, an equilibrated force field or a better subdivision can do this.
3. Change the design so that a cheap family of certificates can establish a property that was already true, while holding physical performance and margin fixed.

The third claim is the interesting one. The examples below show how it can arise and how easily it can disappear.

## 1. Give proof cost a precise meaning

Let $x$ describe the realized object, $S$ the fixed specification and $P_S(x)$ the proposition to establish. A checker $V$ consumes the specification, object and evidence $w$. Its soundness obligation is

$$
V(S,x,w)=\mathrm{accept}\quad\Longrightarrow\quad P_S(x).
$$

A timeout leaves the proposition unresolved. If a density optimizer produces a smoothed solid, $x$ denotes that solid. Evidence about the density field alone cannot discharge a claim about the solid.

For a fixed evidence language $\mathcal W$ and cost measure $c$, define

$$
C_V(x)=\inf_{w\in\mathcal W}
\{c(V,S,x,w):V(S,x,w)=\mathrm{accept}\}.
$$

Use $+\infty$ for an empty set. A physically feasible object can have infinite cost under a restricted proof system. A successful run provides an **upper bound** on $C_V$. A slow run gives very little information about the cheapest possible proof.

Choose the units of cost to fit the deployment. A small trusted kernel might count exact arithmetic operations and operand bits. A geometry service might count subdivision leaves. In a real workflow, record witness construction time, serialized bytes and independent replay time separately. For $N$ replays, a useful accounting model is

$$
T_N=T_{\rm search}+T_{\rm evidence}+N T_{\rm replay}.
$$

A costly witness can pay for itself when many parties replay it. For a single design review, the same trade may be poor.

### Price the engineering sacrifice explicitly

Let $F$ be a physical objective to minimize, such as mass. Define

$$
F_B=\inf_{x,w}\{F(x):V(S,x,w)=\mathrm{accept},\ c(V,S,x,w)\le B\},
\qquad
F_*=\inf_{x:P_S(x)}F(x).
$$

Soundness implies $F_B\ge F_*$, and expanding the budget cannot increase $F_B$. Where both are finite, $F_B-F_*$ measures the price of the certificate budget. In experiments, report the best observed designs separately from proved optima.

For a first study, reverse the question. Set an admissible mass penalty, fix the required margin and minimize replay cost. A Pareto curve makes it possible to see whether a small geometric concession eliminates an expensive verification step.

## 2. An exact mechanical example with no change in safety margin

Two axial members in parallel connect rigid plates. Take unit length, unit Young's modulus and a unit total force. Give the members areas $x$ and $1-x$, where $0<x<1$. Assume only axial extension and a common plate displacement.

Total volume and stiffness are both one. Exact compliance is $J=1$ for every split. Require $J\le 1.01$. The margin is always $0.01$.

A candidate internal force split $(p,1-p)$ automatically satisfies equilibrium. Twice its complementary energy is

$$
U(x,p)=\frac{p^2}{x}+\frac{(1-p)^2}{1-x}
      =1+\frac{(p-x)^2}{x(1-x)}.
$$

The identity proves $J\le U$ directly. A checker that only knows how to test the equal split $p=1/2$ can certify precisely those designs satisfying

$$
\left|x-\tfrac12\right|\le \frac{1}{2\sqrt{101}}.
$$

| Area split $x$ | Exact compliance | Bound with $p=1/2$ | Bound with $p=x$ |
|---|---:|---:|---:|
| 0.50 | 1 | 1 | 1 |
| 0.55 | 1 | $100/99$ | 1 |
| 0.80 | 1 | $25/16$ | 1 |

A design optimizer minimizing the equal-split bound will drive the system toward symmetry. It has improved neither mass nor compliance. Let the proposer transmit one scalar $p=x$ and the entire advantage disappears.

**This is a negative control.** A method that reports a fundamental advantage for symmetric structures here has mistaken a limitation of its evidence language for a law of mechanics. Additional requirements such as member buckling would change the experiment and must be modeled separately.

### Where the same mechanism could become useful

For a supported, linearly elastic truss let $B$ map free displacements to member extensions, $D(x)$ be positive diagonal member stiffnesses and $K=B^T D B$ be positive definite. With $Ku=f$, set $q_*=DBu$. For any equilibrated member forces $B^Tq=f$,

$$
q^TD^{-1}q-f^Tu=(q-q_*)^TD^{-1}(q-q_*).
$$

Expand the square. The cross term vanishes because $(q-q_*)^TBu=0$. The checker needs equilibrium and an energy bound. It need never solve for $u$.

Now consider many load cases collected as columns of $F_L$. Supply a particular equilibrium matrix $Q_0$ with $B^TQ_0=F_L$ and a basis $Z$ for self-stress with $B^TZ=0$. Search for a correction

$$
Q=Q_0+ZLR^T,\qquad L\in\mathbb R^{s\times r},\quad
R\in\mathbb R^{m\times r},
$$

where $s$ is the dimension of self-stress and $m$ the number of load cases. Can a modest change in areas make a low-rank correction sufficient for all the compliance limits?

Fix the construction of $Q_0$ and $Z$ in advance or charge for their full representation. Otherwise the proposer can hide the entire solution in $Q_0$. Low rank may save transmission while increasing replay time. Measure both. For topology changes, remove deleted members, reconstruct equilibrium and check stability again. A mechanism can satisfy equilibrium for a particular load.

This proposal concerns a finite truss model. A continuum claim needs a corresponding admissible stress construction and a justification of the continuum assumptions.

## 3. A case where we can prove the minimum rank

Build two independent copies of the parallel pair. Apply two unit loads, one to each copy in turn. Write $x_i$ for the first area in pair $i$. Every design has volume two and stiffness matrix $I$. In fact the entire displacement response to every load is identical.

Fix the equal-split baseline. In load case $j$, the two forces in pair $i$ are

$$
q_{ij}^{\pm}=\tfrac12\delta_{ij}\pm H_{ij}.
$$

Here $\delta_{ij}$ is the Kronecker delta. Summing the two forces verifies equilibrium. The energy bound for column $j$ becomes

$$
U_j=1+\sum_i\frac{(H_{ij}-D_{ij}^*)^2}{x_i(1-x_i)},
\qquad D^*=\operatorname{diag}(x_1-1/2,x_2-1/2).
$$

Use the same 1.01 limit for both columns. Each entry of an accepted correction is within $0.05$ of its target because $x_i(1-x_i)\le 1/4$.

| Area fractions | Minimum correction rank | Reason |
|---|---:|---|
| $(0.5,0.5)$ | 0 | The baseline works. |
| $(0.8,0.5)$ | 1 | Zero fails and the exact diagonal correction has rank one. |
| $(0.8,0.8)$ | 2 | Each diagonal entry is at least 0.25, while off-diagonal magnitudes are at most 0.05. |

In the last row, $\det H\ge 0.25^2-0.05^2=0.06>0$. This excludes **every** rank-one proposal, including those a numerical optimizer might miss. All three designs have identical margin. The change in minimum rank is real for this certificate family.

There is a catch. A diagonal matrix is easy to encode even when it has full rank. For these examples a rule saying “split in proportion to area” works for any number of copies. Rank alone would be a terrible proxy for bytes here. This is why the larger experiment needs a sparse baseline and a procedural witness as competitors.

### An exact trade between geometry and evidence

Suppose existing tooling prefers $(0.8,0.8)$ and the redesign objective is $F=\max_i|x_i-0.8|$. Under a rank-zero budget the best value is $0.3-1/(2\sqrt{101})$, about 0.25025. Rank two costs zero redesign.

What about rank one? On the symmetric line $x_1=x_2=x$, write $d=x-1/2$. Any rank-one matrix has a unit null vector $v$. Hence $\|(H-dI)v\|_2=|d|$, so the sum of squared column errors is at least $d^2$. The larger squared column error is at least $d^2/2$. The matrix with all four entries $d/2$ attains that bound. Thus rank one suffices exactly when

$$
\frac{d^2}{2x(1-x)}\le 0.01
\quad\Longleftrightarrow\quad
|d|\le\frac{1}{2\sqrt{51}}.
$$

This also gives the global optimum for this redesign objective. Any strictly better design would have both $x_i$ above $1/2+1/(2\sqrt{51})$. For a unit null vector, $\|D^*v\|_2^2$ would then exceed $1/204$, while the two column budgets together allow total squared error strictly below $2(0.01)(1/4-1/204)=1/204$. Contradiction.

The three optimal redesign costs are therefore approximately **0.25025, 0.22999 and 0**. These are costs in area fraction under a deliberately restricted evidence model. The rational example below brackets the two nonzero thresholds without approximating square roots in the checker.

Run [certificate_cost.py](certificate_cost.py) with `python certificate_cost.py` from this directory. It reconstructs the member forces and tests their energy directly. The analytic lower bounds above do the work of excluding all cheaper witnesses.

## 4. A differentiable search objective

For fixed geometry and loads, write $U_j=q_j^TD^{-1}q_j$ and let $b_j>0$ be the compliance limits. For each rank budget, try

$$
\min_{x,L,R}\ F(x)
\quad\text{subject to}\quad
U_j(x,L,R)\le b_j\quad\forall j,
\qquad x\in X.
$$

For axial bars of length $\ell_i$, modulus $E_i$ and area $a_i$, the fixed-force derivative is

$$
\frac{\partial U_j}{\partial a_i}
=-\frac{\ell_i q_{ij}^2}{E_i a_i^2}.
$$

For pure sizing with fixed nodes, equilibrium does not depend on areas. One can differentiate this bound directly. For shape optimization, moving nodes changes $B$, the load representation and possibly the admissible force basis. Either differentiate those dependencies or impose equilibrium explicitly with multipliers. A topology change can alter the dimension of self-stress, so rebuild the evidence after each discrete change.

For a general nonlinear PDE, the [adjoint enclosure](adjoint-certificates.md) suggests a related search surrogate. Write $m=b-\widehat J$ for the margin to the corrected center. If a state enclosure at refinement level $k$ has radius $\rho_k\approx\rho_0 2^{-pk}$ with $p>0$, predict the first level satisfying

$$
\eta\rho_k+\tfrac12 M\rho_k^2\le m.
$$

For $m>0$ and $M>0$ the largest allowable radius is

$$
\rho_{\max}=\frac{2m}{\eta+\sqrt{\eta^2+2Mm}}.
$$

A continuous proxy for levels is $\max(0,\log_2(\rho_0/\rho_{\max})/p)$. Hold the margin fixed and the remaining levers are state enclosure quality, adjoint defect and curvature. Estimate them cheaply during search. Replay with rigorous bounds before accepting. A nonpositive margin requires a different center or design before this proxy is useful.

This model assumes stable refinement behavior and fixed bounds across levels. Check those assumptions against observed levels, particularly near singular configurations. Refining the PDE mesh changes the discrete proposition unless the certificate also controls discretization error.

## 5. An experiment that could end the project early

Use a small supported ground structure with several independent loads. Freeze supports, materials, load cases, tolerances and the checker. Compare four runs with equal total compute budgets.

| Run | Design variables | Evidence strategy |
|---|---|---|
| Physical baseline | Optimize mass | Full force fields |
| Margin control | Optimize mass with tighter compliance limits | Full force fields |
| Evidence only | Freeze each baseline design | Try sparse, procedural and low-rank witnesses |
| Joint search | Optimize areas and evidence together | Same witness menu as evidence only |

Compare paired designs at matched mass and worst-case compliance margin. Log accepted cases, unresolved cases, bytes, generation time and independent replay time. Include failures in total cost. Recheck the best designs with a second checker that allows a different force representation.

**Stop or redirect** if adapting the witness alone removes the advantage, if the effect vanishes when margins are matched, or if fewer arithmetic operations produce larger exact operands and slower replay. In those cases the useful research product may be a better certificate generator.

**Continue** if a reproducible advantage remains after those controls. Then ask whether the geometry supports a reusable decomposition across load cases, manufacturing perturbations or related designs. That would give an engineer a concrete reason to prefer one otherwise equivalent object.
