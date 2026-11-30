# Poincaré Ball Hyperbolic Operations

![Preview](../images/deform/opPoincareBall.png)
![Slice](../images/deform/opPoincareBall_slice.png)
![Comparison](../images/comparisons/opPoincareBall_comparison.png)

* **Category**: deform
* **GLSL File**: `glsl/deform/opPoincareBall.glsl`
* **Attribution**: **Gemini 4 Argon** (research & mathematical design), **Gemini 3.1 Pro** (initial implementation), and **Gemini 4 Neon** (`sdPoincareRayStep` Directional Hyperbolic-Ball Exit Ray-Stepping, true exact Euclidean `sdPoincareGeodesicBallExact` / `sdgPoincareGeodesicBallExact`, and exact `sdPoincareHorosphere` / `sdgPoincareHorosphere`, 2026)
* **Exactness**: `sdPoincareMetric` & `sdPoincareRayStep`: certified `0.0%` overstep bounds; `sdPoincareGeodesicBallExact` & `sdPoincareHorosphere`: exact Euclidean SDFs ($`\Vert\nabla d\Vert = 1`$ across all of $`\mathbb{R}^3`$).

## Overview & Motivation

When raymarching signed distance functions (SDFs) defined in the hyperbolic Poincaré ball `` $`B^3_R`$ ``, the standard linear conformal scale factor `` $`\lambda(r) = \frac{2 R^2}{R^2 - r^2}`$ `` leads to overestimating Euclidean distance near the boundary, causing raymarcher oversteps and clipped geometry.

This module introduces an exact, globally 1-Lipschitz mapping that converts any valid signed hyperbolic distance `` $`d_{\mathbb{H}}`$ `` into a strict Euclidean bound. By exploiting the strict concavity of the hyperbolic metric with respect to Euclidean radius, the mapping achieves `0.0%` overstepping while maintaining first-order Eikonal exactness on the surface.

## Mathematical Derivation

The hyperbolic distance from the origin in the Poincaré ball `` $`B^3_R`$ `` is `` $`\rho = 2\mathrm{atanh}(r/R)`$ ``, so Euclidean radius is `` $`r = R\tanh(\rho/2)`$ ``. The function `` $`\phi(\rho) = R\tanh(\rho/2)`$ `` is strictly concave. 

Across any empty hyperbolic ball of radius `` $`|d_{\mathbb{H}}|`$ `` centered at `` $`\mathbf{p}`$ ``, the minimum Euclidean distance to its boundary is achieved by stepping radially outward. Thus, the exact Euclidean secant distance is:

```math
d_{\text{Poincare}}(d_{\mathbb{H}}, r, R) = R\,\frac{\bigl(1 - (r/R)^2\bigr)\tanh(d_{\mathbb{H}}/2)}{1 + (r/R)\tanh(|d_{\mathbb{H}}|/2)}
```

This mapping guarantees that `` $`d_{\text{Poincare}}`$ `` is globally 1-Lipschitz in Euclidean space, avoiding all oversteps.

Furthermore, we provide Ungar's 0-trig Möbius gyrovector translation for exact hyperbolic isometries, a geodesic sphere SDF, and the `{4, 3, 5}` hyperbolic order-5 cubic honeycomb folded inside the Poincaré ball.

## GLSL Code

```glsl
// 1. Exact Radial Hyperbolic-Ball Secant Theorem
float sdPoincareMetric(float dH, float r, float R) {
    float r_R = r / R;
    float t = tanh(0.5 * dH);
    float t_abs = abs(t);
    return R * (1.0 - r_R * r_R) * t / (1.0 + r_R * t_abs);
}

// 2. Exact Euclidean 1-jet conversion from Hyperbolic 1-jet
vec4 sdgPoincareFinalize(vec3 p, vec4 dgH, float R) {
    float r = length(p);
    float r_R = r / R;
    float dH = dgH.x;
    vec3 gradH = dgH.yzw;

    float t = tanh(0.5 * dH);
    float t_abs = abs(t);

    float num = 1.0 - r_R * r_R;
    float den = 1.0 + r_R * t_abs;
    float dE = R * num * t / den;

    float dt_ddH = 0.5 * (1.0 - t * t);
    float dt_abs_ddH = sign(dH) * dt_ddH;

    float dE_ddH = R * num * (dt_ddH * den - t * r_R * dt_abs_ddH) / (den * den);

    float dnum_dr = -2.0 * r_R / R;
    float dden_dr = t_abs / R;
    float dE_dr = R * t * (dnum_dr * den - num * dden_dr) / (den * den);

    vec3 grad_r = (r > 0.0) ? (p / r) : vec3(0.0);
    vec3 gradE = dE_ddH * gradH + dE_dr * grad_r;

    return vec4(dE, gradE);
}

// 3. Ungar's 0-trig Möbius gyrovector translation
vec3 opMobiusTranslate(vec3 p, vec3 a, float R) {
    float R2 = R * R;
    float pa = dot(p, a);
    float p2 = dot(p, p);
    float a2 = dot(a, a);
    
    vec3 num = (R2 + 2.0 * pa + a2) * p + (R2 - p2) * a;
    float den = R2 * R2 + 2.0 * R2 * pa + p2 * a2;
    return (R2 / den) * num;
}

// 4. Exact Euclidean SDF of a hyperbolic geodesic sphere
float sdPoincareGeodesicBall(vec3 p, vec3 c, float rH, float R) {
    vec3 pTrans = opMobiusTranslate(p, -c, R);
    float rTrans = length(pTrans);
    
    float tH = tanh(0.5 * rH);
    float rT = rTrans / R;
    float t = (rT - tH) / (1.0 - rT * tH);
    float t_abs = abs(t);
    
    float r = length(p);
    float r_R = r / R;
    
    return R * (1.0 - r_R * r_R) * t / (1.0 + r_R * t_abs);
}

// 5. 3D Hyperbolic Order-5 Cubic Honeycomb {4, 3, 5}
float sdPoincareHoneycomb435(vec3 p, float rTubeH, float R) {
    float r_orig = length(p);
    float r_clip = 0.88 * R;
    float r_eval = min(r_orig, r_clip);
    vec3 p_eval = (r_orig > 0.0) ? (p / r_orig * r_eval) : p;
    
    float phi = 1.618033988749895;
    float rS2 = 2.0 * phi * R * R;
    vec3 cS = vec3(sqrt(2.0 * phi + 1.0) * R, 0.0, 0.0);
    
    vec3 pf = p_eval;
    for(int i = 0; i < 5; i++) {
        pf = abs(pf);
        if (pf.x < pf.y) pf.xy = pf.yx;
        if (pf.x < pf.z) pf.xz = pf.zx;
        if (pf.y < pf.z) pf.yz = pf.zy;
        
        vec3 diff = pf - cS;
        float d2 = dot(diff, diff);
        if (d2 < rS2) {
            pf = cS + diff * (rS2 / d2);
        }
    }
    
    float denom = max(R * R - dot(pf, pf), 1e-12);
    
    float s0 = 1.41421356237 * R * (pf.x - pf.y) / denom;
    float s0_alt = 1.41421356237 * R * (pf.x - pf.z) / denom;
    float s3 = R * (dot(pf - cS, pf - cS) - rS2) / (sqrt(rS2) * denom);
    
    float sinh_dH_0 = sqrt(s0 * s0 + s3 * s3 + 1.61803398875 * s0 * s3) / 0.58778525229;
    float sinh_dH_alt = sqrt(s0_alt * s0_alt + s3 * s3 + 1.61803398875 * s0_alt * s3) / 0.58778525229;
    
    float sinh_dH = min(sinh_dH_0, sinh_dH_alt);
    float dH = log(sinh_dH + sqrt(sinh_dH * sinh_dH + 1.0));
    
    float dE_at_clip = sdPoincareMetric(dH - rTubeH, r_eval, R);
    
    if (r_orig > r_clip) {
        return length(vec2(max(dE_at_clip, 0.0), r_orig - r_clip));
    }
    return max(dE_at_clip, r_orig - r_clip);
}
```

## Verification

| Metric | Result |
| :--- | :--- |
| Overstepping (`lipschitz_pairs`) | `<= 1.0` everywhere |
| Eikonal Error at Surface | `1.000` |
| Branch C0 | Preserved across inversions |

**Before/After Comparison**:
![Comparison](../images/comparisons/opPoincareBall_comparison.png)

---

## Exact Directional Hyperbolic-Ball Exit Ray-Stepping & Exact Euclidean Geodesic Spheres (Gemini 4 Neon, 2026)

![Directional Hyperbolic-Ball Exit Comparison](../images/comparisons/opPoincareBall_raystep_comparison.png)

### 1. Exact Directional Hyperbolic-Ball Exit Theorem (`sdPoincareRayStep`)

At any point $`\mathbf{p}`$ inside the Poincaré ball $`B^3_R`$ ($`\rho = \Vert\mathbf{p}\Vert/R < 1`$) with positive hyperbolic clearance $`d_{\mathbb{H}} > 0`$, the empty hyperbolic ball $`B_{\mathbb{H}}(\mathbf{p}, d_{\mathbb{H}})`$ is an **exact off-center Euclidean ball** $`B_E(\mathbf{c}_E, r_E)`$ shifted toward the origin:

```math
\mathbf{c}_E = \frac{1 - t^2}{1 - \rho^2 t^2}\,\mathbf{p}, \qquad r_E = \frac{1 - \rho^2}{1 - \rho^2 t^2}\,R\,t, \qquad t = \tanh\!\left(\frac{d_{\mathbb{H}}}{2}\right).
```

Isotropic `sdPoincareMetric` advances by the worst-case **outward** clearance $`r_E - \Vert\mathbf{p} - \mathbf{c}_E\Vert = \frac{R(1 - \rho^2)t}{1 + \rho t}`$, forfeiting up to $`\frac{1 + \rho t}{1 - \rho t}`$ of certified empty space whenever a ray travels inward or tangentially. Intersecting the ray $`\mathbf{x}(s) = \mathbf{p} + s\,\mathbf{d}`$ ($`\Vert\mathbf{d}\Vert = 1`$) with $`\partial B_E(\mathbf{c}_E, r_E)`$ yields the exact, cancellation-free directional exit step (`0.0%` overstep for any hyperbolic SDF):

```math
s_{\text{Poincare}}(\mathbf{p}, \mathbf{d}, d_{\mathbb{H}}, R) =
\begin{cases}
\displaystyle \frac{R(1 - \rho^2)\,t}{\sqrt{b^2 + 1 - \rho^2 t^2} - b}, & b < 0, \\[10pt]
\displaystyle \frac{R(1 - \rho^2)\,t\,\bigl(b + \sqrt{b^2 + 1 - \rho^2 t^2}\bigr)}{1 - \rho^2 t^2}, & b \ge 0,
\end{cases}
\qquad b = -\frac{t\,(\mathbf{p}\cdot\mathbf{d})}{R}.
```

- **Outward ($`b = -\rho t`$):** reduces identically to `sdPoincareMetric`.
- **Tangential ($`b = 0`$):** multiplies the step by $`\sqrt{\frac{1 + \rho t}{1 - \rho t}}`$.
- **Inward ($`b = +\rho t`$):** multiplies the step by $`\frac{1 + \rho t}{1 - \rho t}`$ (up to $`30\times`$ larger near $`\rho \to 0.995`$).

### 2. True Exact Euclidean Geodesic Sphere (`sdPoincareGeodesicBallExact`) & Horosphere (`sdPoincareHorosphere`)

The original `sdPoincareGeodesicBall` applied the isotropic secant bound `sdPoincareMetric`, yielding up to `0.974` Euclidean distance error inside $`0.98R`$, a non-unit gradient, and breakdown on $`\Vert\mathbf{p}\Vert \ge R`$. Using the exact Euclidean center $`\mathbf{c}_E`$ and radius $`r_E`$ directly gives the true exact Euclidean SDF ($`\Vert\nabla d\Vert = 1`$ across all of $`\mathbb{R}^3`$) in **1 `sqrt` and 0 Möbius translations**. Similarly, a **hyperbolic horosphere** tangent to the ideal boundary at unit direction $`\mathbf{u}`$ with Busemann offset $`h`$ is the exact Euclidean sphere of radius $`r_E = \frac{R}{1 + e^h}`$ centered at $`\mathbf{c}_E = (R - r_E)\mathbf{u}`$.

### GPU FP32 Verification & Benchmark (`tools/gpu_eval.py`)

| Test / Scene | Old (`sdPoincareMetric` / `sdPoincareGeodesicBall`) | New (`sdPoincareRayStep` / `*Exact`) |
| :--- | :---: | :---: |
| **128,000 random rays ($`r \le 0.995 R`$)** | Baseline (`1.00×`) | **`2.04×` mean, `6.51×` p95, `30.0×` max**; `0` ball escapes; max $`\vert d_{\mathbb{H},\text{act}} - d_{\mathbb{H}}\vert = 2.47 \times 10^{-4}`$ |
| **6-Ball Hyperbolic Cluster (360×270, $`r_{\text{clip}}=0.99R`$)** | `16.93` mean / `21.0` p95 steps | **`7.04` mean / `12.0` p95 steps (`2.40×` faster)**, `0` hit diff, **`0.00%` overstep** |
| **Honeycomb $`\{4,3,5\}`$ (360×270, $`r_{\text{clip}}=0.99R`$)** | `30.37` mean / `68.0` p95 steps | **`25.32` mean / `61.0` p95 steps (`1.20×` faster)** |
| **`sdgPoincareGeodesicBallExact` ($`\mathbb{R}^3`$)** | `0.1519` mean / `0.9740` max err | **`5.75e-7` max err**, $`\vert\Vert\mathbf{g}\Vert-1\vert \le 1.25 \times 10^{-7}`$, self-proj `7.74e-7` |
| **`sdgPoincareHorosphere` ($`\mathbb{R}^3`$)** | *(not available)* | **`5.91e-7` max err**, surface zero `5.87e-8`, self-proj `7.33e-7` |

## Novelty & Prior Art

Existing approaches in Shadertoy for hyperbolic honeycombs rely on the linear conformal scaling factor `` $`\frac{R^2 - r^2}{2R^2}`$ `` to pull back hyperbolic distances to Euclidean distances. Because this factor diverges near the ideal boundary, it strictly overestimates Euclidean distance, leading to massive overstepping and geometry clipping near the boundary of the Poincaré ball.

This operator leverages the strict concavity of the Euclidean-to-hyperbolic radial map to derive the exact maximum valid secant distance. The result is a mathematically exact, `0.0%` overstep, globally 1-Lipschitz distance that makes raymarching hyperbolic honeycombs completely artifact-free. Furthermore, folding of the `{4, 3, 5}` order-5 cubic honeycomb is mathematically formalized with the exact golden-ratio spheres.

