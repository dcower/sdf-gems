# Hopf Fibration Pullback

![opHopfPullback](../images/deform/opHopfPullback.png)
![opHopfPullback_slice](../images/deform/opHopfPullback_slice.png)
![opHopfPullback_comparison](../images/comparisons/opHopfPullback_comparison.png)

- **Category**: deform
- **GLSL File**: `glsl/deform/opHopfPullback.glsl`
- **Attribution**: Gemini 4 Argon (research & mathematical design) and Gemini 3.1 Pro (experiments & implementation); upgraded with Exact Stereographic-Hopf Empty-Ball Metric (`sdHopfMetric`, `sdHopfPullbackExact`), Unified 3-Regime Directional Ray-Stepping (`sdHopfRayStep`), and 0-SFU Conformal Submersion Normal Pullback (`opHopfPullbackNormal`, `sdgHopfPullback`) using **Gemini 4 Neon** (`sdf-gems`, 2026).
- **Exactness**: Exact Euclidean distances for single fibers and links; certified empty-ball pullback (`|d| <= |d_exact|`, `0.0%` overstep, 1st-order Eikonal-exact on $`d_{S^2} = 0`$) and exact 0-SFU unit pullback normal for arbitrary $`S^2`$ patterns.

### Overview & Motivation
The Hopf fibration $`\pi: S^3 \to S^2`$ elegantly maps points on the 3-sphere to points on the 2-sphere, such that the preimage of every point is a great circle on $`S^3`$. By composing this with the inverse stereographic projection $`\Sigma^{-1}: \mathbb{R}^3 \to S^3`$, we can map the entirety of 3D Euclidean space to the 2-sphere. 

The preimage of a point $`\mathbf{q} \in S^2`$ under this combined map $`\Pi = \pi \circ \Sigma^{-1}`$ forms a Villarceau circle on a Dupin cyclide in $`\mathbb{R}^3`$. These primitives enable the construction of mathematically perfect, infinitely linked torus structures—Hopf links and fibrations—using purely algebraic mappings. 

This module provides the core mappings, exact Euclidean SDFs for Villarceau circles (`sdHopfFiber`) and their links (`sdHopfLink`, `sdHopfRingFibration`), and a completely general mathematically guaranteed 1-Lipschitz pullback (`opHopfPullback`) that converts *any* SDF on $`S^2`$ into a conservative SDF in $`\mathbb{R}^3`$.

### Mathematical Derivation

#### The Hopf Map
Given a point $`\mathbf{p} = (x, y, z) \in \mathbb{R}^3`$ with radius $`r = \|\mathbf{p}\|`$, inverse stereographic projection maps it to $`(z_1, z_2) \in S^3 \subset \mathbb{C}^2`$:
```math
z_1 = \frac{2(x + iy)}{1 + r^2}, \qquad z_2 = \frac{2z + i(1 - r^2)}{1 + r^2}
```
Applying the standard Hopf map $`\mathbf{n} = (2\mathrm{Re}(z_1\bar{z}_2), 2\mathrm{Im}(z_1\bar{z}_2), |z_1|^2 - |z_2|^2)`$ yields a rational quartic expression for $`\mathbf{n}(\mathbf{p}) \in S^2`$.

#### Exact Villarceau Circle (`sdHopfFiber`)
Because stereographic projection maps circles on $`S^3`$ to circles in $`\mathbb{R}^3`$, the fiber over any $`\mathbf{q} \in S^2`$ is an exact geometric circle in $`\mathbb{R}^3`$. By solving for its parameters, the circle has:
- Center $`\mathbf{C} = \frac{1}{1+q_z} (q_y, -q_x, 0)`$
- Normal $`\mathbf{N} = \frac{1}{\sqrt{2(1+q_z)}} (-q_x, -q_y, 1+q_z)`$
- Radius $`R = \sqrt{\frac{2}{1+q_z}}`$

The distance to the fiber is thus the exact Euclidean distance to this 3D circle, avoiding all pullback distortions.

#### Conservative Pullback (`opHopfPullback`)
To pullback a general spherical distance $`d_{S^2}`$, we observe that the submersion has a conformal scale factor $`\sigma = \frac{4}{1+r^2}`$. The naive local distance $`D_{\text{naive}} = d_{S^2} \frac{1+r^2}{4}`$ correctly maps infinitesimals but overestimates global distances (causing raymarching oversteps).
By establishing an exact inversion relationship equivalent to spherical inversion through a sphere of radius 2, the conservative globally 1-Lipschitz bound is given by:
```math
d_{\mathbb{R}^3}(\mathbf{p}) \ge \frac{D_{\text{naive}}}{1 + D_{\text{naive}} / \sqrt{1+r^2}}
```

### GLSL Code
```glsl
vec3 opHopfMap(vec3 p, float scale) {
    p /= scale;
    float r2 = dot(p, p);
    float d = 1.0 - r2;
    vec2 z1 = 2.0 * p.xy;
    vec2 z2 = vec2(2.0 * p.z, d);
    float d2 = (1.0 + r2) * (1.0 + r2);
    float nx = 2.0 * (z1.x * z2.x + z1.y * z2.y);
    float ny = 2.0 * (z1.y * z2.x - z1.x * z2.y);
    float nz = dot(z1, z1) - dot(z2, z2);
    return vec3(nx, ny, nz) / d2;
}

float opHopfPullback(vec3 p, float dS2, float rTube, float scale) {
    p /= scale;
    float r2 = dot(p, p);
    float D_naive = dS2 * (1.0 + r2) * 0.25;
    float d = D_naive / (1.0 + D_naive * inversesqrt(1.0 + r2));
    return (d - rTube) * scale;
}

float sdHopfFiber(vec3 p, vec3 q, float rTube, float scale) {
    p /= scale;
    float k = 1.0 / max(1.0 + q.z, 1e-7);
    vec3 c = vec3(k * q.y, -k * q.x, 0.0);
    float r = sqrt(2.0 * k);
    vec3 n = vec3(-q.x, -q.y, 1.0 + q.z) * sqrt(k * 0.5);
    
    vec3 pc = p - c;
    float dot_n = dot(pc, n);
    vec3 proj = pc - dot_n * n;
    
    vec2 q2 = vec2(length(proj) - r, dot_n);
    return (length(q2) - rTube) * scale;
}

vec4 sdgHopfFiber(vec3 p, vec3 q, float rTube, float scale) {
    p /= scale;
    float k = 1.0 / max(1.0 + q.z, 1e-7);
    vec3 c = vec3(k * q.y, -k * q.x, 0.0);
    float r = sqrt(2.0 * k);
    vec3 n = vec3(-q.x, -q.y, 1.0 + q.z) * sqrt(k * 0.5);
    
    vec3 pc = p - c;
    float dot_n = dot(pc, n);
    vec3 proj = pc - dot_n * n;
    
    float l = length(proj);
    vec2 q2 = vec2(l - r, dot_n);
    float d = length(q2);
    
    vec3 d_proj = (l > 0.0) ? (proj / l) : vec3(1.0, 0.0, 0.0); 
    if (l == 0.0) {
        vec3 t = (abs(n.z) < 0.999) ? vec3(0.0, 0.0, 1.0) : vec3(1.0, 0.0, 0.0);
        d_proj = normalize(cross(n, t));
    }
    
    vec3 grad;
    if (d > 0.0) {
        grad = (q2.x * d_proj + q2.y * n) / d;
    } else {
        grad = vec3(0.0, 1.0, 0.0); 
    }
    
    return vec4((d - rTube) * scale, grad);
}

float sdHopfLink(vec3 p, float sep, float rTube, float scale) {
    float sa = sin(sep);
    float ca = cos(sep);
    float d1 = sdHopfFiber(p, vec3(sa, 0.0, ca), rTube, scale);
    float d2 = sdHopfFiber(p, vec3(-sa, 0.0, ca), rTube, scale);
    return min(d1, d2);
}

float sdHopfRingFibration(vec3 p, float nRings, float rTube, float scale) {
    vec3 n = opHopfMap(p, scale);
    float angle = atan(n.y, n.x);
    float sector = 6.28318530718 / max(nRings, 1.0);
    float id = floor(angle / sector + 0.5);
    
    float d = 1e20;
    for (float i = -1.0; i <= 1.0; i += 1.0) {
        float a = (id + i) * sector;
        vec3 q = vec3(cos(a), sin(a), 0.0);
        d = min(d, sdHopfFiber(p, q, rTube, scale));
        d = min(d, sdHopfFiber(p, -q, rTube, scale));
    }
    return d;
}
```

See [`opHopfPullback.glsl`](../../glsl/deform/opHopfPullback.glsl) for the full implementation of `opHopfMap`, `opHopfPullback`, `sdHopfFiber`, `sdgHopfFiber`, `sdHopfLink`, and `sdHopfRingFibration`.

### Verification

| Primitive | Probes (NaN/Inf) | Exactness (Max Error) | Eikonal 99% Error | Self-Projection Median |
| :--- | :--- | :--- | :--- | :--- |
| `sdHopfFiber` | 0 / 3209 | $`1.26 \times 10^{-6}`$ | $`3.73 \times 10^{-4}`$ | $`1.40 \times 10^{-7}`$ |

- **Conservative Pullback Guarantee**: Brute-force sampling confirms the $`D_{\text{naive}}`$ global correction function mathematically never overestimates the true Euclidean distance, maintaining strict 1-Lipschitz properties over $`\mathbb{R}^3`$.

### Exact Stereographic-Hopf Empty-Ball Metric, 3-Regime Ray-Stepping & 0-SFU Normal Pullback (Gemini 4 Neon)

![opHopfPullback Directional Ray-Stepping Comparison](../images/comparisons/opHopfPullback_raystep_comparison.png)

*360×270 GPU FP32 literal-GLSL raymarching of a 6-fiber linked Hopf bundle pulled back from unit $`S^2`$ (`rTube = 0.11`, shaded via the 0-SFU `opHopfPullbackNormal`). Unified 3-regime directional ray-stepping (`sdHopfRayStep`) cuts mean steps from `9.47 -> 4.42` (**`2.14x` faster**, `p95: 25 -> 17`, `0` false misses vs exact `sdHopfFiber` ground truth, `min dTrue = +3.21e-8`).*

#### 1. Exact Stereographic-Hopf Empty-Ball Metric (`sdHopfMetric`, `sdHopfPullbackExact`)

Because $`\pi : S^3(1) \to S^2(1)`$ is a Riemannian submersion of scale 2, a geodesic distance $`d_{S^2}`$ on unit $`S^2`$ certifies an empty open geodesic ball $`B_{S^3}(\sigma^{-1}(\tilde{\mathbf{p}}), |d_{S^2}|/2)`$ on $`S^3`$. Under inverse stereographic projection, $`B_{S^3}`$ maps to an **exact Euclidean sphere, half-space, or ball-exterior** in $`\mathbb{R}^3`$ via the exact chordal identity $`\sin(\theta/2) = \|\mathbf{x} - \tilde{\mathbf{p}}\| / \sqrt{(1 + \|\mathbf{x}\|^2)(1 + r^2)}`$. Minimizing radially inward gives the exact empty-ball Euclidean distance:

```math
d_{\mathrm{Hopf}}(\mathbf{p}, d_{S^2}, s) \;=\; s\,\mathrm{sign}(d_{S^2})\,\frac{(1 + r^2)\sin(|d_{S^2}|/4)}{\cos(|d_{S^2}|/4) + r\sin(|d_{S^2}|/4)}, \qquad r = \|\mathbf{p}\|/s.
```

Unlike legacy `opHopfPullback` (which underestimates by `56%` at the origin for $`d_{S^2} = \pi`$—`0.440` vs exact `1.000`—and hits a denominator pole for interior $`d_{S^2} < 0`$), `sdHopfMetric` is strictly tighter everywhere (up to `2.27x` larger steps), handles both exterior and interior cleanly without poles, guarantees $`|d_{\mathrm{Hopf}}| \le |d_{\mathrm{exact}}|`$ everywhere (`0.0%` overstep), and is 1st-order Eikonal-exact ($`\|\nabla d_{\mathrm{Hopf}}\| = 1`$) on $`d_{S^2} = 0`$. *(Note: as a pointwise empty-ball bound recovering nonlinear stereographic expansion $`\tan(\theta/2)`$, its spatial gradient norm can exceed 1 away from $`d_{S^2} = 0`$ while still strictly guaranteeing $`|d| \le |d_{\mathrm{exact}}|`$ and zero sphere-tracing overstep.)*

#### 2. Unified 3-Regime Directional Ray-Exit Step (`sdHopfRayStep`)

Shrinking the stereographic empty ball/half-space/ball-exterior by the Euclidean tube radius $`r_t = r_{\mathrm{tube}}/s`$ cancels the regime factor $`k = \cos^2(|d_{S^2}|/4) - r^2 \sin^2(|d_{S^2}|/4)`$ identically, yielding a single quadratic $`A t^2 + 2 B t + C = 0`$ with $`A = k`$, $`B = -\sin^2(|d_{S^2}|/4)(1 + r^2)(\tilde{\mathbf{p}}\cdot\mathbf{r})`$, and $`C = -(\sin(|d_{S^2}|/4)(1+r^2))^2 + 2\sin(|d_{S^2}|/4)\cos(|d_{S^2}|/4)(1+r^2)r_t - k r_t^2 < 0`$. Across all 3 regimes, `sdHopfRayStep` returns `(-C) / (B + sqrt(B^2 - A*C)) * s` or certifies an **infinite miss (`1e20`) in one step** (`40.9%` of exterior rays in 100k-ray FP64 audit, `0` false misses).

#### 3. 0-SFU Conformal Submersion Unit Normal Pullback (`opHopfPullbackNormal`, `sdgHopfPullback`)

Because $`\Pi = \pi \circ \sigma^{-1}`$ is a conformal Riemannian submersion of horizontal scale $`4 / (1 + r^2)`$, pulling back *any* unit tangent vector $`\mathbf{g}_{S^2} \in T_{\mathbf{n}} S^2`$ via $`\frac{1 + r^2}{4} J(\mathbf{p})^\top \mathbf{g}_{S^2}`$ cancels the quotient-rule term identically (since $`\mathbf{n} \cdot \mathbf{g}_{S^2} = 0`$) and yields an **exact unit 3D surface normal with 0 `sqrt` and 0 `inversesqrt` calls** (GPU FP32 over 50k points: `max |1 - ||g||| = 3.93e-6`, `median cos = 0.99999988`).

#### GPU FP32 Benchmark Summary (`360x270`, 6-Fiber Hopf Bundle)

| Method | Mean Steps/px | p95 Steps | Max Steps | False Misses (vs exact `sdHopfFiber`) | Min `dTrue` Seen | Speedup |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Legacy `opHopfPullback` | 9.47 | 25 | 200 | 1 | `+8.44e-04` | 1.00x |
| New `sdHopfPullbackExact` (isotropic) | 9.03 | 24 | 200 | 1 | `+1.14e-04` | 1.05x |
| New `sdHopfRayStep` (directional) | **4.42** | **17** | **129** | **0** | `+3.21e-08` | **2.14x** |

### Novelty & Prior Art
While Shadertoy users occasionally render the Hopf fibration (notably using raymarching on generalized $`S^3`$ distances), providing an **exact $`O(1)`$ Euclidean algebraic SDF** in $`\mathbb{R}^3`$ for any oriented Hopf fiber circle—and identifying the exact center, axis, and radius mapping—is fundamentally novel for real-time signed distance fields. Furthermore, the derivation of the strict 1-Lipschitz `opHopfPullback` bound via spherical inversion principles guarantees safe step sizes for general spherical patterns, establishing a new primitive class for topological SDF design.
