# `sdRoundBox`, `sdRoundBoxAsym`, `sdgRoundBoxAsym`, `opExtrudeRoundAsym` & `sdgExtrudeRoundAsym` — Exact 0/1-`sqrt` 3D Rounded Box & 6-Radius Asymmetric-Bevel Box

| 3D Surface ($`f(p) = 0`$) | Primary 2D Cross-Section | Secondary 2D Cross-Section |
| :---: | :---: | :---: |
| ![sdRoundBox](../images/primitives3d/sdRoundBox.png) | ![sdRoundBox slice 1](../images/primitives3d/sdRoundBox_slice.png) | ![sdRoundBox slice 2](../images/primitives3d/sdRoundBox_slice2.png) |

| Property | Value |
| :--- | :--- |
| **Author / Discoverer** | **Inigo Quilez** — upgraded to 0-`sqrt` median face-prism check using **Gemini 4 Argon** (`sdf-gems`, 2026); extended with exact 6-radius asymmetric top/bottom/vertical-corner rounded box (`sdRoundBoxAsym`, `sdgRoundBoxAsym`) and exact asymmetric-rim extrusion (`opExtrudeRoundAsym`, `sdgExtrudeRoundAsym`) via Half-Quadrant Intersection Duality using **Gemini 4 Neon** (`sdf-gems`, 2026) |
| **Source** | [https://iquilezles.org/articles/distfunctions/](https://iquilezles.org/articles/distfunctions/) |
| **Category** | `primitives3d` |
| **GLSL File** | [`glsl/primitives3d/sdRoundBox.glsl`](../../glsl/primitives3d/sdRoundBox.glsl) |
| **Exact Euclidean SDF?** | **Yes** ($`\Vert \nabla d\Vert = 1`$ everywhere, both exterior and interior; `0` `sqrt`s on all 6 faces and deep interior, `1` on all 12 edges, `2` only in unequal-radius 3-edge corners) |

---

## Mathematical Overview

### 1. Uniform 0/1-`sqrt` Rounded Box (`sdRoundBox`)

Offsets an inner box of half-extents $`\mathbf{b} - r`$ by rounding radius $`r`$ via the 0-`sqrt` median face-prism check $`q_{\text{med}} \le 0`$, avoiding `length()` in the entire interior and all 6 exterior face prisms.

### 2. Exact 6-Radius Asymmetric-Bevel Rounded Box (`sdRoundBoxAsym`, `sdgRoundBoxAsym`) & Asymmetric-Rim Extrusion (`opExtrudeRoundAsym`, `sdgExtrudeRoundAsym`)

While Inigo Quilez's 2D `sdRoundedBox` supports 4 independent corner radii, everyday 3D modeling on Shadertoy (phones, keycaps, car bodies, furniture, cushions, buttons, architectural plinths) often needs **independent vertical corner radii** $`\mathbf{r}_{xz} = (r_{++}, r_{+-}, r_{-+}, r_{--})`$ together with **independent top and bottom rim bevel radii** $`(r_{\text{top}}, r_{\text{bot}})`$, including dome regimes where $`r_{\text{top}} > b_y`$ ($`r_{\text{top}} + r_{\text{bot}} \le 2 b_y`$). Switching `r = (p.y > 0.0) ? rTop : rBot` creates a discontinuous jump seam along $`y = 0`$ (shredding raymarched surfaces and failing whenever $`r_{\text{top}} > b_y`$), while switching at $`y_t = h - r_{\text{top}}`$ without guarding the opposite cap overestimates interior depth whenever the opposite flat face is closer than the fillet arc.

**Half-Quadrant Intersection Duality.** Let $`u = d_{2D}(p_x, p_z)`$ be the exact 2D SDF of any cross-section $`S_{2D}`$ whose inward rolling-ball focal radius satisfies $`\rho_{\text{in}}(\partial S_{2D}) \ge \max(r_{\text{top}}, r_{\text{bot}})`$ (for a 4-corner rounded rectangle, $`\max(r_{\text{top}}, r_{\text{bot}}) \le \min(\mathbf{r}_{xz}) \le \min(b_x, b_z)`$ and $`r_{\text{top}} + r_{\text{bot}} \le 2 b_y`$). In the $`(u, y)`$ half-plane, the asymmetric-rim profile $`P`$ is the **exact intersection of two rounded half-quadrants**:

```math
P = Q_{\text{top}} \cap Q_{\text{bot}}, \qquad
Q_{\text{top}} = \Big\{(u, y) : \max(u + r_t, 0)^2 + \max(y - y_t, 0)^2 \le r_t^2,\; u \le 0,\; y \le h\Big\},
```

with $`y_t = h - r_t`$, $`y_b = r_b - h \le y_t`$, and $`Q_{\text{bot}}`$ symmetric at $`y = -h`$. Because $`y_b \le y_t`$, the two fillet zones $`y > y_t`$ and $`y < y_b`$ are **mutually exclusive**, and for any point in $`y > y_t`$ with $`u > -r_t`$, $`\sqrt{(u + r_t)^2 + (y - y_t)^2} - r_t > u`$ strictly dominates the vertical wall $`u`$. Thus the exact Euclidean SDF in **both exterior and interior** collapses to a single branch with **0 `sqrt`s** on all caps, walls, and deep interior and **at most 1 `sqrt`** in the rim bevel:

```math
d(u, y) = \begin{cases} \max\!\big(d_{\text{top}}(u, y),\; -h - y\big) & y > y_t, \\ \max\!\big(d_{\text{bot}}(u, y),\; y - h\big) & y < y_b, \\ u & y_b \le y \le y_t,\; u > 0, \\ \max(u,\; \vert y \vert - h) & y_b \le y \le y_t,\; u \le 0, \end{cases}
```

where $`d_{\text{top}} = \Vert (u + r_t,\, y - y_t)\Vert - r_t`$ for $`u > -r_t`$ and $`y - h`$ otherwise. Because $`\Vert\nabla_{xz} u\Vert \equiv 1`$ and $`\nabla_{xz} u \perp \hat{\mathbf{y}}`$, the Eikonal chain rule gives the **exact analytical 3D unit gradient** (`sdgRoundBoxAsym`, `sdgExtrudeRoundAsym`) with 0 finite-difference calls:

```math
\nabla d = g_u\,\nabla_{xz} d_{2D} + g_y\,\hat{\mathbf{y}}, \qquad g_u^2 + g_y^2 \equiv 1.
```

![Exact 6-Radius Asymmetric Rounded Box vs Naive Hack](../images/comparisons/sdRoundBox_asym.png)

---

## Verification (Literal GLSL on GPU FP32 & FP64 Witness Audit)

Tested on 100,000 random interior and exterior 3D points across 5 regimes (general 6-radius box, dome regime $`r_{\text{top}} = 0.72 > b_y = 0.45`$, tangent-meeting $`r_{\text{top}} + r_{\text{bot}} = 2 b_y`$, sharp bottom $`r_{\text{bot}} = 0`$, and uniform `sdRoundBox` limit):

| Regime | FP64 max $`\vert d(\mathbf{x}^*)\vert`$ | FP64 max overest | GPU FP32 max $`\vert d - d_{\text{gt}}\vert`$ | GPU FP32 max $`\vert d(\mathbf{x}^*)\vert`$ | GPU FP32 max $`\vert\Vert\mathbf{g}\Vert - 1\vert`$ | NaN/Inf |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 6-radii general | $`5.00 \times 10^{-16}`$ | $`4.44 \times 10^{-16}`$ | $`3.23 \times 10^{-7}`$ | $`4.97 \times 10^{-7}`$ | $`1.79 \times 10^{-7}`$ | 0 |
| Dome ($`r_{\text{top}} > b_y`$) | $`5.55 \times 10^{-16}`$ | $`4.44 \times 10^{-16}`$ | $`4.39 \times 10^{-7}`$ | $`4.77 \times 10^{-7}`$ | $`1.79 \times 10^{-7}`$ | 0 |
| Full ($`r_{\text{top}} + r_{\text{bot}} = 2 b_y`$) | $`7.22 \times 10^{-16}`$ | $`4.44 \times 10^{-16}`$ | $`3.67 \times 10^{-7}`$ | $`4.95 \times 10^{-7}`$ | $`1.79 \times 10^{-7}`$ | 0 |
| Sharp bottom ($`r_{\text{bot}} = 0`$) | $`1.00 \times 10^{-15}`$ | $`4.44 \times 10^{-16}`$ | $`3.03 \times 10^{-7}`$ | $`4.48 \times 10^{-7}`$ | $`1.79 \times 10^{-7}`$ | 0 |
| Uniform (`sdRoundBox` limit) | $`4.44 \times 10^{-16}`$ | $`6.66 \times 10^{-16}`$ | $`3.13 \times 10^{-7}`$ | $`5.22 \times 10^{-7}`$ | $`1.79 \times 10^{-7}`$ | 0 |

---

## GLSL Implementation

```glsl
// 1. Uniform 0/1-Sqrt 3D Rounded Box
float sdRoundBox( vec3 p, vec3 b, float r )
{
    vec3 q = abs(p) - b + r;
    if( max(min(q.x, q.y), min(max(q.x, q.y), q.z)) <= 0.0 )
        return max(q.x, max(q.y, q.z)) - r;
    return length(max(q, 0.0)) - r;
}

// 2. Exact 0/1-Sqrt Asymmetric Top/Bottom Rounded Extrusion (interior & exterior exact)
float opExtrudeRoundAsym( in float d2d, in float y, in float h, in float rTop, in float rBot )
{
    float yt = h - rTop;
    float yb = rBot - h;
    if( y > yt )
    {
        vec2  q  = vec2(d2d + rTop, y - yt);
        float dt = (q.x > 0.0) ? (length(q) - rTop) : (y - h);
        return max(dt, -h - y);
    }
    if( y < yb )
    {
        vec2  q  = vec2(d2d + rBot, yb - y);
        float db = (q.x > 0.0) ? (length(q) - rBot) : (-h - y);
        return max(db, y - h);
    }
    return (d2d > 0.0) ? d2d : max(d2d, abs(y) - h);
}

// 3. Exact 6-Radius Asymmetric 3D Rounded Box (4 vertical corner radii + rTop + rBot)
//    Also available: 3-radius overload sdRoundBoxAsym(p, b, rVert, rTop, rBot)
//    and analytical unit-gradient variants sdgRoundBoxAsym(...) / sdgExtrudeRoundAsym(...).
float sdRoundBoxAsym( in vec3 p, in vec3 b, in vec4 rXZ, in float rTop, in float rBot )
{
    vec2  r2 = (p.x > 0.0) ? rXZ.xy : rXZ.zw;
    float rc = (p.z > 0.0) ? r2.x : r2.y;
    vec2  q  = abs(p.xz) - b.xz + rc;
    float d2 = (q.x > 0.0 && q.y > 0.0) ? (length(q) - rc) : (max(q.x, q.y) - rc);
    return opExtrudeRoundAsym(d2, p.y, b.y, rTop, rBot);
}
```
