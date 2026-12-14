# Curry–Howard and Constructive Engineering Design

**A constructive, differentiable, geometrically informed language for the synthesis and verification of physical engineering designs.**

Loosely speaking, I thought of my PhD as a theorem prover or perhaps a typed system for ship hull shape. I am into inverse design, adjoint methods, and reversible computation.  Oh, and let's not forget B-splines and how their polynomial representation ties into deep roots in computational algebraic geometry and simple symbolic methods.  Let's explore it all.

[The constructive proof is a boat](research/README.md) · [Adjoint certificates](research/adjoint-certificates.md) · [Research experiments](research/experiments.md)

## A visual tour

### How much of a solution does a proof need?

![Signed internal force redistribution across the 406-bar truss](research/lateral-arch/truss.png)

The two marked loads on the right are related by reflection. Their shared force redistribution pattern, scaled separately for each of 48 loads, suffices for the specified compliance cap. The numerical witness takes 3,632 bytes, compared with 155,904 bytes for full forces. [Explore the truss and replay costs](research/large-truss/README.md).

### How do we follow equilibrium through a fold?

![An equilibrium spline and certified correction bounds for each span](research/verified-arch/atlas.png)

A spline predicts the branch. An interval checker intersects it with transverse sections and bounds the correction between knots. The two folds are regular points of the curve even where load ceases to be a good coordinate. [Read the branch certificate](research/verified-arch/README.md).

### When does a centered solution split?

![The two local symmetry-breaking bifurcations in the steep arch](research/lateral-arch/forks.png)

Freeing the shallow arch's crown leaves its centered branch free of lateral pitchforks. Changing the rise-to-half-span ratio from 1/3 to 3 produces two. Reflection gives the paired branches, and a winding count verifies existence through each singular load. [See the index calculation and runnable checker](research/lateral-arch/README.md).

