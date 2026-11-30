# `lcBounds` — Certified Two-Sided SDF Bounds From Cached Samples (`lcLower`, `lcLowerBallUnion`, `lcLowerConvexWedge`, `lcUpperConvexTriangles`, `lcIntervalTight`, `lcIntervalConvexTight`, `lcRayStepConvex`, ...)

| 3D scene marched with the certified convex step | Certified interval from 8 samples (slice) |
| :---: | :---: |
| ![lcBounds](../images/optics/lcBounds.png) | ![lcBounds slice](../images/optics/lcBounds_slice.png) |

| Property | Value |
| :--- | :--- |
| **Attribution** | **Claude Fable 5.2** (`sdf-gems`, 2026). Upgraded with Pairwise Empty-Ball Union Radical-Circle Bounds (`lcLowerBallUnion`, `lcUpperBallUnion`), Self-Certifying Dual-Gram Convex Wedge & Trihedral Cone Bounds (`lcLowerConvexWedge`), and Convex Triangle-Hull Upper Bounds (`lcUpperConvexTriangles`) by **Gemini 4 Neon** (`sdf-gems`, 2026). |
| **Category** | `optics` |
| **GLSL File** | [`glsl/optics/lcBounds.glsl`](../../glsl/optics/lcBounds.glsl) |
| **Exact Euclidean SDF?** | No. Every function returns a **conservative bound** (certificate), not a distance. |
| `lcLower`, `lcUpper` | Conservative bound for any 1-Lipschitz `d` (`lcUpper` needs a true distance, not a lower bound). |
| `lcLowerBallUnion`, `lcUpperBallUnion` | **Values-only** conservative bounds for **any closed-set SDF** (convex or non-convex!): strictly beats McShane–Whitney inside every overlapping pair of empty or interior balls (`0.00e+00` FP32 violation across 960k tests). |
| `lcClosestPoint`, `lcUpperClosest`, `lcInterval`, `lcIntervalTight` | Conservative bound for **exact** SDFs with a correct unit gradient. Fails for bound SDFs and for inside samples near the medial axis. |
| `lcLowerConvex`, `lcLowerConvexWedge`, `lcUpperConvexHull`, `lcUpperConvexTriangles`, `lcIntervalConvex`, `lcIntervalConvexTight` | Conservative bound for exact SDFs of **convex** bodies only. `lcLowerConvexWedge` strictly dominates `lcLowerConvex` outside edges/corners (`<= 4.77e-7` FP32 violation via Self-Certifying Dual-Cone Normalization); `lcUpperConvexTriangles` strictly dominates chords across hull faces. Fails on non-convex bodies. |
| `lcRayStepConvex`, `lcRaySpanConvex` | Conservative (no overstep) for exact SDFs of convex bodies, samples with `d > 0`. Fails on non-convex bodies. |
| `lcRaySkip` | Conservative for samples of any 1-Lipschitz lower bound, any shape, **if the result is clamped to `tmax`** (FP32, below). |
| `lcExample*` | Demo scene (4 convex repo primitives) and three marchers used for the benchmark. |

---

## Idea

One evaluation of an exact SDF with gradient at $`\mathbf{x}_i`$ returns $`d_i`$ and the unit normal $`\mathbf{n}_i`$, hence also the
closest surface point $`\mathbf{c}_i = \mathbf{x}_i - d_i \mathbf{n}_i`$. A sphere tracer throws all of this away after each step. This file
keeps $`K`$ samples and turns them into certified bounds $`\mathrm{lo}(\mathbf{x}) \le d(\mathbf{x}) \le \mathrm{hi}(\mathbf{x})`$ that cost
no SDF evaluation, and asks how much marching work they save.

![lcBounds comparison](../images/comparisons/lcBounds_comparison.png)

*Part evaluations per pixel (same colour scale, saturating at 40) for the 4-part convex scene, 360x270. Top: plain sphere tracing of the union (27.2),
lazy per-part Lipschitz balls (17.0). Bottom: lazy per-part half-space jump (8.53), and the same seeded with one cached plane per part from the left
neighbour pixel (1.54). The first three panels are the literal GLSL marchers; the fourth is a numpy prototype that uses the literal GLSL as SDF oracle.*

## Derivation

**1. Values only (McShane, Whitney).** For any 1-Lipschitz $`d`$:

```math
\max_i \left( d_i - \|\mathbf{x} - \mathbf{x}_i\| \right) \;\le\; d(\mathbf{x}) \;\le\; \min_i \left( d_i + \|\mathbf{x} - \mathbf{x}_i\| \right).
```

The left side is the union of the usual empty balls. The right side needs $`d_i`$ to be the true distance.

**2. Closest points.** If $`\mathbf{c}_i`$ lies on the surface, then $`|d(\mathbf{x})| \le \min_i \|\mathbf{x} - \mathbf{c}_i\|`$ for every
$`\mathbf{x}`$. This is never worse than the Whitney upper bound for outside queries, because
$`\|\mathbf{x} - \mathbf{c}_i\| \le \|\mathbf{x} - \mathbf{x}_i\| + d_i`$.

**3. Convex bodies.** The signed distance of a convex body is a convex function, so its gradient inequality holds everywhere:

```math
d(\mathbf{x}) \;\ge\; d_i + \mathbf{n}_i \cdot (\mathbf{x} - \mathbf{x}_i) \;=\; \mathbf{n}_i \cdot (\mathbf{x} - \mathbf{c}_i).
```

Each sample is a supporting half-space. In addition every chord $`\mathbf{c}_i \mathbf{c}_j`$ lies inside the body, so
$`d(\mathbf{x}) \le \mathrm{dist}(\mathbf{x}, \mathbf{c}_i \mathbf{c}_j)`$. This is an upper bound only: a chord is not on the surface, so
$`-\mathrm{dist}(\mathbf{x}, \mathbf{c}_i\mathbf{c}_j)`$ is **not** a lower bound (the inherited code assumed it was; see Findings).

**4. Rays.** Along $`\mathbf{x}(t) = \mathbf{o} + t\,\mathbf{r}`$ the function $`g(t) = d(\mathbf{x}(t))`$ is convex, and the half-space of the sample at
$`t_i`$ gives

```math
t_{\mathrm{hit}} \;\ge\; t_i + \frac{d_i}{-\mathbf{n}_i \cdot \mathbf{r}} \quad (\mathbf{n}_i \cdot \mathbf{r} < 0), \qquad \text{no hit at all if } \mathbf{n}_i \cdot \mathbf{r} \ge 0 .
```

This is the ray-plane intersection and also the Newton step of $`g`$; Newton from the positive side of a convex function cannot pass its first
root. The step is always $`\ge d_i`$. Because the planes do not depend on the ray, planes cached by *other* rays clip this ray too
(`lcRaySpanConvex`): the ray can only hit between the latest plane entry and the earliest plane exit, and an empty span is a miss with zero evaluations.

**5. Unions.** Convexity is lost under union, but $`d = \min_j d_j`$, so a per-part bound stays valid as
$`\min_j \mathrm{lo}_j`$. The demo marcher keeps one certified entry parameter per part and evaluates only the part with the smallest one
("lazy" evaluation); with `convex = false` the same loop uses plain Lipschitz balls and works for any parts.

## GLSL

```glsl
#include "glsl/optics/lcBounds.glsl"   // LC_K (default 8) is the cache capacity

// certified marching of ONE convex body with exact SDF + gradient sdgBody(p) -> vec4(d, n):
float t = tmin;
for (int i = 0; i < 64 && t < tmax; i++) {
    vec4 dg = sdgBody(ro + t * rd);
    if (dg.x < eps) break;                       // hit
    t += lcRayStepConvex(dg.x, dg.yzw, rd);      // >= dg.x; LC_INF certifies a miss
}

// planes cached from other rays / pixels (c[i] = lcClosestPoint(x_i, dg_i), nrm[i] = dg_i.yzw, d_i > 0):
vec2 span = lcRaySpanConvex(ro, rd, c, nrm, n);  // span.x > span.y: certified miss, else start at max(tmin, span.x)

// point queries
vec2 lohi  = lcInterval(x, s, c, n);             // any exact SDF,  s[i] = vec4(x_i, d_i)
vec2 lohiC = lcIntervalConvex(x, s, c, nrm, n);  // convex bodies only
```

`lcExampleMarchConvex / Lazy / Plain(ro, rd, tmin, tmax, eps)` return `vec4(t, hit part or -1, part evaluations, 0)`.

## Verification

All rows were reproduced in this session on the GPU (FP32, literal GLSL through `tools/gpu_eval.py`) unless marked. "Violation" is the largest
amount by which a bound lies on the wrong side of the true distance. Ground truth: the repo scalar `sd*` functions (a code path independent of
the `sdg*` functions that produce the samples), themselves checked against FP64 formulas written from the definition for box, round box, capsule,
octahedron and torus (max difference $`3.5 \times 10^{-7}`$). For the ellipsoid, link and box frame the scalar repo SDF is the only reference.

**Point bounds**, 120,000 (8-sample set, query) pairs per primitive, samples and queries inside and outside:

| Bound | 5 convex primitives (box, round box, capsule, exact ellipsoid, octahedron) | 3 non-convex (torus, link, box frame) |
| :--- | :--- | :--- |
| `lcLower` / `lcUpper` | 0 / 0 | 0 / 0 |
| `lcUpperClosest` | $`\le 3.1 \times 10^{-7}`$ | $`\le 3.6 \times 10^{-7}`$ torus, link; $`3.6 \times 10^{-7}`$ box frame with inside and outside samples (was **0.027** before the `sdgBoxFrame` fix, see Findings) |
| `lcLowerConvex` | $`\le 5.7 \times 10^{-7}`$; capsule $`1.0 \times 10^{-5}`$ (inside samples near the axis) | **fails: 1.2, 1.3, 1.4** on 28.6%, 27.6%, 49.3% of pairs |
| `lcUpperConvexHull` | $`\le 3.8 \times 10^{-7}`$ | **fails: 0.36, 0.19, 0.44** on 4.4%, 3.5%, 9.4% of pairs |
| `lcInterval` (lo, hi) | $`\le 3.6 \times 10^{-7}`$ | $`\le 0`$ (torus, link) |
| `lcIntervalConvex` (lo, hi), after the fix | $`\le 7.2 \times 10^{-7}`$ | **fails: lo 1.2 (7 to 18%), hi 0.18 to 0.37** (torus, link) |
| `lcRaySpanConvex`, 8 random planes | 0 violations; certifies 26 to 46% of rays as misses (true misses 38 to 66%) | **fails: 0.06 to 0.20** on 17.7 to 29.4% of rays |
| `lcRaySkip` | 0 violations, mean skip 0.15 to 0.35 | 0 violations, mean skip 0.12 to 0.32 |

Non-exact inputs: for `max(sphere, sphere)` (a lower bound, not a distance) `lcLower` and `lcLowerConvex` still hold ($`3.0 \times 10^{-7}`$) while
`lcUpper` is violated by 0.10 and `lcUpperClosest` by 0.31 (8.8% of pairs). For the repo's non-exact `sdgEllipsoid`, `lcUpper` is violated by 1.2
and `lcUpperClosest` by 0.011.

Tightness with $`K = 8`$ outside samples on the 5 convex primitives, median interval width $`\mathrm{hi} - \max(\mathrm{lo}, 0)`$. Queries within 0.4
of a sample: values only 0.28 to 0.32; plus closest points 0.16 to 0.18; convex 0.009 to 0.016. Queries uniform in $`[-1.5, 1.5]^3`$: 1.18 to 1.22;
0.94 to 0.99; 0.25 to 0.34. Share of outside queries certified outside ($`\mathrm{lo} > 0`$): convex 97.7 to 98.2% (near) and 89.5 to 95.8% (uniform);
values only 80 to 84% and 27 to 43%.

**Single rays**, one primitive, 360x270, `eps = 1e-3`, `tmax = 6` (numpy control flow, literal `sdg*` GLSL as oracle):

| Primitive | Plain steps/px | Over-relaxation 1.2 / 1.6 | Convex step | Smallest `d` seen along the convex march |
| :--- | ---: | ---: | ---: | ---: |
| `sdBox` | 7.67 | 7.25 / 9.06 | **3.00** | $`-3.0 \times 10^{-8}`$ |
| `sdRoundBox` | 7.43 | 7.09 / 8.73 | **2.93** | $`-3.7 \times 10^{-8}`$ |
| `sdCapsule` | 6.52 | 6.10 / 6.98 | **2.53** | $`-1.5 \times 10^{-8}`$ |
| `sdEllipsoidExact` | 6.73 | 6.38 / 7.29 | **2.57** | $`-6.5 \times 10^{-8}`$ |
| `sdOctahedron` | 6.56 | 6.09 / 6.78 | **2.23** | $`-5.2 \times 10^{-8}`$ |
| `sdTorus` (not convex) | 7.48 | 7.12 / 8.61 | 2.68, **2316 wrong pixels** | $`-0.19`$ |
| `sdLink` (not convex) | 6.54 | 6.11 / 6.84 | 3.08, **1729 wrong pixels** | $`-0.12`$ |
| `sdBoxFrame` (not convex) | 8.15 | 7.67 / 9.58 | 3.04, **3127 wrong pixels** | $`-0.057`$ |

On the convex bodies 7 to 22 of 97,200 pixels differ from plain sphere tracing. They are silhouette pixels where plain tracing reports a hit
because a grazing ray enters the `eps` shell; against a reference traced with `eps = 1e-5` the convex step has fewer wrong pixels than plain
tracing on all five (12 to 37 versus 33 to 58). The over-relaxation columns are a simplified re-implementation of enhanced sphere tracing, not a
tuned one.

**Scene** (union of round box, exact ellipsoid, capsule, octahedron; 360x270; reference = plain tracing with `eps = 1e-5`; false misses were 0 for every row):

| Method | Part evaluations / pixel | Notes |
| :--- | ---: | :--- |
| `lcExampleMarchPlain` (literal GLSL) | 27.18 | 4 parts per step |
| `lcExampleMarchLazy` (literal GLSL) | 17.05 | per-part Lipschitz balls; valid for any parts |
| `lcExampleMarchConvex` (literal GLSL) | **8.53** | per-part half-space jump; smallest `d` seen $`-5.6 \times 10^{-8}`$ |
| + cached planes from neighbour pixels, 1 / 2 / 4 neighbours | 1.54 / 0.49 / 0.26 | prototype; 45% / 74% / 81% of pixels need zero evaluations; hit pixels 1.54 / 1.09 / 1.05 |
| + 4 neighbours, 2 planes per part each | 0.17 | prototype; no gain from 4 planes each (0.17) |
| Neighbour **balls** (`lcRaySkip`), keep first 8 / 64 per pixel | 7.05 / 6.58 (of 27.2 to 30.7) | prototype; works on the non-convex scene too: 5.60 / 5.04 versus 24.75 |

The two GLSL marchers agree with their numpy prototypes on the evaluation count of every pixel. The "prototype" rows run the control flow in
numpy (FP64) with the literal GLSL parts as oracle, traverse pixels in a wavefront order so that neighbours are already traced, and do not count
the cost of testing the cached planes or balls. They are an upper limit on the saving, not a shader benchmark.

Single-translation-unit compile: `forward / reverse / new-first: OK (297 files)`.

## Findings

**Held**

- McShane and Whitney bounds: 0 violations on every exact primitive, convex or not.
- Closest-point upper bound: $`\le 3.6 \times 10^{-7}`$ with samples taken outside, on all 8 exact primitives.
- Supporting half-space bound, chord bound, ray span and the convex ray step: no violation above $`7.2 \times 10^{-7}`$ on the 5 convex primitives with
  outside samples, and 2.6 to 2.9 times fewer steps than plain sphere tracing per primitive (3.2 times fewer part evaluations in the scene).
- Per-part bounds for a union of convex parts: valid (0 false misses), which is what makes the convex bound usable in a scene.
- Planes cached from neighbouring pixels remove most remaining evaluations in the prototype (down to 0.17 to 1.54 per pixel).
- The half-space lower bound survived one non-exact input, `max(sphere, sphere)`. Not tested more widely.

**Failed, or true only with a restriction**

- The convex bounds are wrong on non-convex bodies, as expected: point bound off by up to 1.4 on 28 to 49% of pairs; the ray step produces 1.8 to
  3.2% wrong pixels and walks up to 0.19 inside the surface. Nothing in the code detects non-convexity.
- **Inside samples are unsafe near the medial axis.** The certificates need $`\mathbf{c}_i`$ on the surface, and
  $`\mathbf{c}_i = \mathbf{x}_i - d_i\mathbf{n}_i`$ inherits the error of the normal times $`|d_i|`$. For `sdgCapsule` samples within $`10^{-6}`$ of the
  axis give $`\mathbf{c}_i`$ up to 0.249 off the surface and a half-space bound wrong by up to 1.1; at axis distance $`10^{-5}`$ to $`10^{-4}`$ the
  error is $`3.8 \times 10^{-5}`$; beyond $`10^{-2}`$ it is $`2 \times 10^{-6}`$. This is the source of the $`1.0 \times 10^{-5}`$ capsule entry.
  Outside a convex body there is no medial axis, so outside samples are unaffected.
- **`sdgBoxFrame` interior gradients (since fixed)**: at the time of this experiment 2.4% of interior samples gave a "closest point" 0.046 to 0.059
  away from the surface, which broke `lcUpperClosest` (0.027); with outside samples the violation was $`3.0 \times 10^{-7}`$. The cause was in the
  primitive, not the bound: inside the 8 corner cubes the old interior formula of `sdBoxFrame` / `sdgBoxFrame` treated inner strut planes as surface.
  Both functions were corrected afterwards (see [`sdgBoxFrame`](../gradients3d/sdgBoxFrame.md)); the implied closest point now lies on the surface
  (self-projection $`1.5 \times 10^{-7}`$). Re-measured after the fix on the same 120k pairs: the `lcUpperClosest` violation on the box frame fell from 0.027 to $`3.6 \times 10^{-7}`$.
- Closest-point and Whitney bounds fail for non-exact (bound) SDFs: up to 0.31 and 1.2.
- **Bug found and fixed in the inherited code**: `lcIntervalConvex` used $`-\mathrm{lcUpperConvexHull}`$ as a lower bound. Measured before the fix:
  violated by 0.22 to 0.34 on 0.5 to 1.3% of pairs on all 5 convex primitives. The earlier test compared this function only with its own prototype.
- **FP32 limit of far balls**: with `lcRaySkip` seeding, unclamped skips chained from pixel to pixel ($`14 \to 25 \to 48 \to \dots \to 10^9`$) and
  cached balls of radius $`\sim 10^9`$, whose FP32 distance carries an absolute error of about 64 units. Every hit pixel was then skipped (11,214
  false misses). Clamping the skip to `tmax` restores 0 false misses. A ball is only as empty as the absolute rounding error of its radius.
- Along the ray that produced them, the cached balls never beat the last one (gain exactly 0 on all 8 primitives): history only pays across rays or
  with the gradient.

**Open**

- ~~Is `lcInterval` the tightest interval obtainable from $`(\mathbf{x}_i, d_i, \mathbf{n}_i)`$?~~ **Resolved (No!):** Even from SDF *values alone*, `lcLowerBallUnion` and `lcUpperBallUnion` strictly beat McShane–Whitney on any closed set (convex or non-convex) by exploiting the empty-ball union topology; and for convex bodies, `lcLowerConvexWedge` and `lcUpperConvexTriangles` strictly beat `lcLowerConvex` and `lcUpperConvexHull` (see below).
- Real GPU cost. Neighbour seeding as tested needs an ordering between pixels; a shader would need a low-resolution prepass or the previous frame,
  and the plane tests are not free. No timing was measured.
- A cheap, certified test for "this part is convex" or a weaker curvature-based version of the half-space step for non-convex parts.
- Whether the half-space bound holds for other 1-Lipschitz lower bounds of convex bodies beyond the single case tested.

## Tightened Bounds: Breaking McShane–Whitney & Self-Certifying Dual-Gram Cones (Gemini 4 Neon)

![lcBounds tightened bounds comparison](../images/comparisons/lcBounds_tight_comparison.png)

*Literal GLSL GPU comparison (`z` / `y` cross-sections, 8 outside samples). **Top-left**: Non-convex torus (`sdTorus`) using SDF values only—`lcLowerBallUnion - lcLower` lights up six radical-circle spindles inside overlapping empty balls (up to `+0.18` gain, violation $`\le 4.5 \times 10^{-8}`$), proving McShane–Whitney is not tight for closed-set SDFs. **Top-right**: Convex octahedron—`lcLowerConvexWedge - lcLowerConvex` recovers exact corner/edge distance via Self-Certifying Dual-Gram wedges and trihedral cones (up to `+0.27` gain). **Bottom**: Old `lcIntervalConvex` vs new `lcIntervalConvexTight` interval width $`\mathrm{hi} - \max(\mathrm{lo}, 0)`$ on the exact same 8 samples (mean `0.057 -> 0.021`, `-62.8%`; median `0.040 -> 0.005`, `8x` tighter).*

### 1. Breaking the McShane–Whitney Barrier From Values Alone (`lcLowerBallUnion`, `lcUpperBallUnion`)

McShane (1934) and Whitney (1934) prove that $`\max_i (d_i - \|\mathbf{x} - \mathbf{x}_i\|)`$ is the tightest pointwise lower bound for an *arbitrary* 1-Lipschitz function $`f`$. However, a signed distance function $`d_K`$ of a closed set $`K \subset \mathbb{R}^3`$ (convex or non-convex) satisfies an additional geometric constraint that arbitrary 1-Lipschitz functions do not: every positive sample $`d_i > 0`$ certifies an entire open ball $`B_i = B(\mathbf{x}_i, d_i)`$ disjoint from $`K`$. Therefore $`K \subseteq \mathbb{R}^3 \setminus \bigcup_i B_i`$, which implies the strictly stronger bound:

```math
d_K(\mathbf{x}) \;\ge\; \mathrm{dist}\!\left(\mathbf{x},\; \mathbb{R}^3 \setminus \bigcup_i B_i\right) \;\ge\; \max_{i < j} \mathrm{dist}\!\left(\mathbf{x},\; \mathbb{R}^3 \setminus (B_i \cup B_j)\right).
```

For two overlapping balls $`B(\mathbf{x}_1, r_1)`$ and $`B(\mathbf{x}_2, r_2)`$ separated by $`L = \|\mathbf{x}_2 - \mathbf{x}_1\| \in (|r_1 - r_2|, r_1 + r_2)`$, the boundary $`\partial(B_1 \cup B_2)`$ is non-smooth along the **radical circle** at axial coordinate $`u_c = (L^2 + (r_1 - r_2)(r_1 + r_2)) / (2L)`$ and radius $`\rho_c = \sqrt{r_1^2 - u_c^2}`$. Projecting a query $`\mathbf{x}`$ into cylindrical coordinates $`(u, \rho)`$ along $`\hat{\mathbf{e}} = (\mathbf{x}_2 - \mathbf{x}_1)/L`$ (computed cancellation-free via $`\rho = \|\mathbf{v} - u\hat{\mathbf{e}}\|`$), the inward normal cone of the radical circle is characterized by two exact linear inequalities (which automatically imply $`\rho < \rho_c`$ and $`\mathbf{x} \in B_1 \cup B_2`$):

```math
u\,\rho_c \;>\; \rho\,u_c \quad \land \quad (u - L)\,\rho_c \;<\; \rho\,(u_c - L) \implies \mathrm{dist}\!\left(\mathbf{x},\; \mathbb{R}^3 \setminus (B_1 \cup B_2)\right) \;=\; \sqrt{(u - u_c)^2 + (\rho_c - \rho)^2}.
```

Inside this radical-circle spindle (e.g., at the midpoint of two overlapping balls), `lcLowerBallUnion` strictly dominates McShane–Whitney by up to $`\infty\times`$ (at the boundary of each individual ball where $`d_i - \|\mathbf{x}-\mathbf{x}_i\| = 0`$ yet the query still lies deep inside the union). Applying De Morgan duality to interior samples $`d_i < 0`$ ($`B(\mathbf{x}_i, |d_i|) \subset K`$) yields `lcUpperBallUnion`, which strictly dominates Whitney's `lcUpper` inside overlapping interior balls. Both require **zero gradients** and hold unconditionally for **any closed set** (convex or non-convex).

### 2. Self-Certifying Dual-Gram Convex Wedges & Trihedral Cones (`lcLowerConvexWedge`)

For a convex body $`K \subseteq \bigcap_i H_i`$ with cached supporting half-spaces $`H_i = \{\mathbf{y} : \mathbf{n}_i \cdot (\mathbf{y} - \mathbf{c}_i) \le 0\}`$ and signed plane distances $`a_i = \mathbf{n}_i \cdot (\mathbf{x} - \mathbf{c}_i)`$, `lcLowerConvex` evaluates only single half-spaces $`\max_i a_i`$, severely underestimating distances outside edges and corners (by up to a factor of $`\sin(\theta/2)`$). Because $`K \subseteq H_i \cap H_j`$ and $`K \subseteq H_i \cap H_j \cap H_k`$, the exact Euclidean distance to any dihedral wedge or trihedral cone is a certified lower bound on $`d_K(\mathbf{x})`$.

A naive Dual-Gram formula $`\sqrt{(\mathbf{w}^\top \mathbf{a}) / \det G}`$ suffers catastrophic FP32 cancellation when $`1 - c_{ij}^2`$ or $`\det G`$ is small (measured violations up to $`3.0 \times 10^{-3}`$ on `sdOctahedron` and `sdCapsule`). We eliminate this completely via **Self-Certifying Dual-Cone Normalization**:

- For any non-negative weights $`w_k > 0`$, the vector $`\mathbf{g} = \sum_k w_k \mathbf{n}_k`$ defines a valid supporting half-space of $`K`$, so by Cauchy–Schwarz:

```math
d_K(\mathbf{x}) \;\ge\; \frac{\sum_k w_k a_k}{\left\|\sum_k w_k \mathbf{n}_k\right\|}.
```

- For a pair $`(i, j)`$, setting $`w_i = a_i - c_{ij} a_j`$ and $`w_j = a_j - c_{ij} a_i`$ (with $`c_{ij} = \mathbf{n}_i \cdot \mathbf{n}_j`$) recovers the exact dihedral wedge distance whenever $`w_i, w_j > 0`$—without ever forming $`1 - c_{ij}^2`$.
- For a triple $`(0, 1, 2)`$, forming the cross-product adjoint $`\mathbf{m}_0 = \mathbf{n}_1 \times \mathbf{n}_2`$, $`\mathbf{m}_1 = \mathbf{n}_2 \times \mathbf{n}_0`$, $`\mathbf{m}_2 = \mathbf{n}_0 \times \mathbf{n}_1`$, $`\mathbf{u} = \sum a_k \mathbf{m}_k`$, and unnormalized KKT weights $`w_k = \mathbf{m}_k \cdot \mathbf{u}`$ recovers the exact trihedral cone distance whenever $`w_0, w_1, w_2 > 0`$—without ever dividing by $`\det G`$.

Because the denominator is the **actual** FP32 norm $`\|\sum w_k \mathbf{n}_k\|`$, any rounding error in $`w_k`$ can only rotate $`\hat{\mathbf{g}}`$ into another valid supporting normal (making the bound slightly conservative, never invalid!). This cuts FP32 GPU violations by **four orders of magnitude** ($`3.0 \times 10^{-3} \to \le 4.77 \times 10^{-7}`$), matching 1-plane `lcLowerConvex` to the last ULP while checking all $`O(n^2)`$ pairs plus the 4 trihedral cones of the top-4 planes.

### 3. Convex Triangle-Hull Upper Bound (`lcUpperConvexTriangles`) & Tightened Intervals

Every triangle $`\mathrm{conv}(\mathbf{c}_i, \mathbf{c}_j, \mathbf{c}_k)`$ of surface points of a convex body lies inside $`K`$, so $`d_K(\mathbf{x}) \le \mathrm{dist}(\mathbf{x}, \triangle \mathbf{c}_i \mathbf{c}_j \mathbf{c}_k)`$. `lcUpperConvexTriangles` checks all $`O(n^2)`$ chords plus the 4 triangles formed by the 4 closest surface points $`\mathbf{c}_i`$, strictly dominating `lcUpperConvexHull` across every face of the convex hull. `lcIntervalTight` and `lcIntervalConvexTight` drop directly in for `lcInterval` and `lcIntervalConvex`.

### GPU FP32 Verification (Literal GLSL, 120,000 8-Sample Pairs / Primitive)

| Primitive | `lcLowerBallUnion` viol | `lcUpperBallUnion` viol (interior) | `lcLowerConvexWedge` viol | `lcUpperConvexTriangles` viol | `lcIntervalConvexTight` viol | `BU > MW` (in balls, max ratio) | `CW > LC` (ext %) | Width reduction Uniform / Near |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `sdBox` | `0.00e+00` | `0.00e+00` | `3.58e-07` | `4.77e-07` | `4.77e-07` | 24.3% (`5.21x`) | 55.1% | **-17.4%** / **-39.9%** |
| `sdRoundBox` | `0.00e+00` | `0.00e+00` | `1.19e-07` | `0.00e+00` | `1.19e-07` | 30.6% (`7.55x`) | 62.5% | **-20.3%** / **-23.1%** |
| `sdCapsule` | `0.00e+00` | `0.00e+00` | `2.38e-07` | `0.00e+00` | `2.38e-07` | 31.4% (`6.04x`) | 63.7% | **-21.8%** / **-14.2%** |
| `sdEllipsoidExact` | `0.00e+00` | `0.00e+00` | `0.00e+00` | `0.00e+00` | `0.00e+00` | 31.9% (`6.35x`) | 61.4% | **-17.2%** / **-8.3%** |
| `sdOctahedron` | `0.00e+00` | `0.00e+00` | `4.77e-07` | `4.77e-07` | `4.77e-07` | 31.9% (`6.43x`) | 60.5% | **-20.0%** / **-42.7%** |
| `sdTorus` *(non-convex)* | `0.00e+00` | `0.00e+00` | *(convex-only)* | *(convex-only)* | *(convex-only)* | 26.2% (`5.06x`) | — | — |
| `sdLink` *(non-convex)* | `0.00e+00` | `0.00e+00` | *(convex-only)* | *(convex-only)* | *(convex-only)* | 29.6% (`9.08x`) | — | — |
| `sdBoxFrame` *(non-convex)* | `0.00e+00` | `0.00e+00` | *(convex-only)* | *(convex-only)* | *(convex-only)* | 21.5% (`6.11x`) | — | — |

Single-translation-unit compile across the full repository: `forward / reverse / new-first: OK (340 files)`.

## Novelty & Prior Art

Prior art below is **from memory, not checked** against the sources; one web search in this session returned only generic descriptions and no
specific reference.

- The value bounds are the McShane (1934) and Whitney (1934) Lipschitz extensions. The empty ball is the basis of sphere tracing (Hart, 1996).
- The gradient inequality of a convex function is textbook convex analysis. Advancing a ray to a supporting plane of a convex body is, as far as I
  recall, how conservative advancement and GJK-based ray casting of convex shapes work (van den Bergen, around 2004), there with support mappings
  rather than an SDF gradient. Newton iteration for ray/implicit-surface intersection is classical.
- Over-relaxed sphere tracing (Keinert et al., 2014) and segment tracing with local Lipschitz bounds (Galin et al., 2020) accelerate marching without
  convexity. Low-resolution depth prepasses ("cone marching") are the common way to seed rays from neighbours.

What may be new is small: packaging these certificates for SDF samples with gradients as GLSL, the per-part lazy marcher with a half-space jump, the
measurements of how much each certificate saves, and the two failure modes (inside samples near the medial axis; FP32 error of far balls). I do not
claim any of the inequalities.

## Not done

- No GPU timing; no fragment-shader implementation of neighbour seeding (prototype only).
- No independent FP64 ground truth for the ellipsoid, link and box frame.
- No temporal (previous-frame) cache, no moving bodies, no shadow or secondary rays in the benchmark.
- `LC_K` is a compile-time constant; arrays of other sizes were not tested.

## Reproduce

Scripts live outside the repository in the experiment's scratch directory `scratch/lipschitzcache/`; run from the repo root with `uv run python <script>`:
`q1_validity.py` (point bounds, rays, tightness), `q1f_interval.py` (combined intervals), `q1d_capsule.py` and `q1b_anomalies.py` (inside-sample
anomalies), `q2_single_ray.py` (single rays), `q3_scene.py` (scene and seeding, about 6 minutes), `figs.py` (the three images, `uv run --with matplotlib`).
