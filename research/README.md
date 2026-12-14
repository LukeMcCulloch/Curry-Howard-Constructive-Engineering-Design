# The constructive proof is a boat

*A constructive, differentiable, geometrically informed language for the synthesis and verification of physical objects.*

Suppose we ask a theorem prover for a ship.

```lean
theorem vessel_exists :
    ∃ hull : HullGeometry,
        Displacement hull = 12000 ∧
        Resistance hull ≤ 450 ∧
        Stability hull ≥ requiredStability ∧
        Manufacturable hull
```

And the constructive proof **is a boat.**

Or, to be precise, the part of the proof we want to take to the shipyard is a geometric witness. The rest tells us why that particular geometry meets the specification.

This is Lean-style shorthand. Before attempting a proof we owe the reader units, a loading condition, a speed, a stability criterion and a manufacturing process. Even the equals sign deserves scrutiny. Is 12,000 tonnes an exact constraint in an idealized model, or a target with a tolerance?

## The Curry–Howard correspondence, extended as a design analogy

| Logic | Computation | Engineering design |
|---|---|---|
| Proposition | Type | Design specification |
| Proof | Term inhabiting a type | Feasible geometry with supporting evidence |
| Constructive existence proof | Dependent pair | A design and evidence specific to that design |
| Proof construction | Program synthesis | Inverse design |
| Contradiction | Inhabitant of the empty type under the assumptions | Demonstration that the requirements are incompatible |
| Proof verification | Type checking | Checking a design certificate |
| Lemma | Reusable function | Certified component with explicit interface assumptions |
| Universal statement | Dependent function | A design rule that works for every admissible input |

The third column is a proposal. Its value depends on whether we can make the connections precise enough to implement.

For example, Lean's existential proposition lives in `Prop`. Proving it alone does not give a program an extractable hull. If we intend to export the geometry, we can put the design in a data-bearing type from the outset.

```lean
structure CertifiedDesign (Geometry : Type) (meets : Geometry → Prop) where
  geometry : Geometry
  evidence : meets geometry
```

Change the geometry and the evidence now has a different obligation to meet. That is a useful property for a CAD system. Consider what happens to a resistance certificate when someone smooths the bow after optimization.

## How big is the witness?

The motivating question grew out of doctoral work on [relational constraints, interval arithmetic and variational hull design](https://github.com/LukeMcCulloch/feasible-form-parameter-design) and roughly thirteen years of professional computational engineering. Two problems from that experience suggest very different answers.

In offshore analysis with MOSES, the response of a floating system depends on how it is loaded, constrained and excited. A claim about motion needs a sea state and an observable. Change the environment and the same geometry can give a different answer.

In GPU-based dental geometry work, a fitted object can occupy its final position perfectly and still be impossible to insert. A constructive solution can include a **path**. A checker must account for what happens between sampled poses.

That second example suggests a question worth asking of every design brief. What other object, besides the shape, would make the claim easier to check? A trajectory, a displacement field, an interval enclosure, a fabrication sequence, perhaps even an adjoint.

## Optimization as proof search

A search program can be an extraordinarily sophisticated, untrusted generator of candidate witnesses. It can use mixed precision, learned proposals, an approximate solver or a human sketch. The checker needs a sound reason to accept the final claim, independent of how persuasive the search history looks.

| When the design needs… | Try… | What must survive the handoff? |
|---|---|---|
| Compatible principal dimensions | Relational interval contraction and branching | Bounds and the constraints used to discard regions |
| A fairer bow at fixed connectivity | Adjoint shape optimization of spline control points | The final surface, parameterization and operating point |
| A different load path or a new opening | Topology optimization by densities or level sets | The realized solid after thresholding, smoothing and remeshing |
| A feasible assembly motion | Joint path and shape optimization | The geometry and a continuous motion with clearance evidence |

A failed search leaves the question open. A checked witness establishes feasibility. Proving optimality also requires ruling out better alternatives over the declared domain.

## Two ways into the research

- [Can an adjoint help certify a design?](adjoint-certificates.md) derives a bound and gives an exact example small enough to check by hand.
- [Research experiments](experiments.md) proposes a first implementation, then tests how far it generalizes across geometry, topology and physics.
