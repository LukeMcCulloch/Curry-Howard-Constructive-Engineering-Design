# Curry–Howard and Constructive Engineering Design

**A constructive, differentiable, geometrically informed language for the synthesis and verification of physical engineering designs.**

**Start here** — [From Stationary Points to Inverse Design (PDF)](research/guide/inverse-design.pdf) · [Editable Word copy](research/guide/inverse-design.docx)

## How do you know a design will work?

Suppose you need a hull that carries a specified load, fits a berth and stays below a resistance limit at cruising speed. You can draw a hull, simulate it and adjust the lines. Or you can start with the requirements and ask the computer two questions.

1. **Which shapes can we rule out before paying for a flow simulation?**
2. **When we find a promising shape, what evidence would let another engineer check that it works?**

The first question comes from [my doctoral work on hull design](https://github.com/LukeMcCulloch/feasible-form-parameter-design). The second is the research question behind this repository. The goal is to return a design together with a checkable argument for specific claims about it. Here, a *certificate* is the evidence you give the checker. It might be a set of bounds, a force distribution or a short description of an entire motion.

### From hull constraints to a moving structure

**Start with a box of possible boats.** Give length, beam, draft and fullness ranges instead of single values. Even the fullest hull allowed by those ranges might displace too little water. One calculation then eliminates every boat in that box. If some could work, run the same relation backward. The payload may imply a minimum beam that rules out another part of the box. Passing narrower ranges from one rule to the next is constraint propagation.

**A surviving box is still a question.** Several rules can each look possible without any one hull satisfying them all. Subdivide where necessary. When the ranges are tight enough, interval Newton can sometimes prove that a system of equations has a solution inside a box, even a unique one. Apply that to the equations for a stationary design and you may prove a stationary point exists. You still need to check feasibility and whether it is a minimum, a maximum or a saddle. That distinction is where the earlier work leads into the new experiments.

**Ask the solver for evidence tailored to the claim.** Suppose the requirement is simply that a structure deflects little enough under each of 48 load cases. For a linear truss, a force distribution that balances the loads can place an upper bound on compliance, a measure of flexibility. A tight enough upper bound settles the question. We tried sharing one correction pattern across all the loads and measured how much work it took to check. We also tried changing a design slightly to make it easier to check. Sometimes improving the checker alone saved more work.

**Check what happens between calculations.** A simulation at ten loads can miss a turn between them. We used a smooth curve, much like one used to draw a hull, to describe a sequence of balanced positions. We bounded its error over every piece. Then we let the joint move sideways and discovered that the same loads could balance it in three different positions.

**Now give the joint mass and let go.** Which position could it return to after a nudge? When would it cross the line between the supports? Where would it settle? Those are three different claims, each requiring different evidence.

### A small example you can see

Two bars meet at a pin above two supports. Push down while applying a tiny steady force to the right. In both runs below the load stops increasing at time 20. The heavier load sends the joint almost straight down. With the lighter load the joint lingers, swings past the right support, then falls. With the lighter load and *perfectly* centered forcing, the ideal model stays above the supports indefinitely.

![Crown paths and height histories for two ramped loads](research/snap-through/paths.png)

The lighter-load crossing occurs between times 114.5 and 114.5625. The heavier-load crossing occurs between 42.375 and 42.4375. Time is in model units. The bars are ideal line elements that can overlap. Real hardware could hit a support or another member along the side route. The value of the example is how precisely it spells out what depends on the model, the loading history and the starting position.

[Read the stability and motion checks](research/snap-through/README.md) · [Start with the design and proof analogy](research/README.md)

## What changes when the sideways force reverses?

The top joint of a two-bar arch can balance the same two forces in **one or three positions**. Pick a downward load along the bottom of either map. Move vertically to change the sideways force from leftward to rightward. Each green region contains three possible positions. Each pale region contains one.

![Number of local equilibrium positions for two ranges of downward load and a varying sideways force](research/cusp/load-map.png)

At the red tip, three positions coincide. Nearby, halving the sideways force leaves about 63% of the shift in turning load. The counts cover two specific neighborhoods of the steep arch and say nothing about which positions are stable.

[See the equilibrium surface, exact checks and code](research/cusp/README.md)

## What a small sideways force changes

Imagine two straight bars pinned together at the top. Push down on that joint and let it move sideways. **How many positions can balance the same applied forces?** A solver started from one guess may find only one, even when three are possible.

For the steep arch below, a small rightward force separates curves that met in the perfectly symmetric model. One possible position remains throughout each load range. Two others merge and disappear in the first range, then a pair appears in the second. We checked the whole of each stated range, including the turning points.

![A steep two-bar arch under a vertical load and under a combined vertical and lateral load](research/imperfection/loads.png)

![Two load ranges before and after adding the same small sideways force](research/imperfection/branches.png)

Read each panel by picking a load on the horizontal axis and tracing a vertical line. Each crossing is a possible sideways position of the top joint. In the lower panels, the teal curve continues through the range. The orange curve doubles back at the black dot. At that exact load there are two distinct positions in the local search region.

**Why this matters.** The perfect model suggests that three responses meet at one point. The sideways force changes which responses connect. Finding one balanced position does not tell you whether others exist, whether they are stable, or where the structure will jump.

[See the calculated shifts, proof and code](research/imperfection/README.md) · [Compare the perfectly symmetric arch](research/lateral-arch/README.md)

## About the research

Loosely speaking, I thought of my PhD as a theorem prover or perhaps a typed system for ship hull shape. I am into inverse design, adjoint methods, and reversible computation. Let's explore.  Oh, and let's not forget B-splines and how their polynomial representation ties into deep roots in computational algebraic geometry and simple symbolic methods.  Let's explore it all.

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

