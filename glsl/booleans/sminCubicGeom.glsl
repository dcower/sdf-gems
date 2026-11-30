// Corner-Local C2 & C3 Smooth Minimums (sminCubicGeom, sminCatalan2, sminCatalan3)
// Discovered using Gemini 4 Argon (sminCubicGeom L3 Lame fillet) & upgraded with
// 0-sqrt, 0-pow, branchless Catalan Rational C2/G2 & C3/G3 Corner-Local Smooth Minimums
// (sminCatalan2, sminCatalan3, blends, and Binomial-Catalan 3D gradients) using
// Gemini 4 Neon (sdf-gems, 2026)
// Reference: Inigo Quilez, https://iquilezles.org/articles/smin/
//
// Solves the 5-property Smooth-Minimum problem AND eliminates pow(..., 1/3):
//   - Polynomial sminCubic (CD family) is C2-continuous, but FAILS Locality (its
//     blend strip |a - b| < 6k extends to infinity along the medial bisector a = b,
//     underestimating distance by 29.3% forever) and FAILS 3-way Associativity.
//   - Geometrical sminCircularGeom (L2 quarter-circle) is Rigid, Corner-Local,
//     Conservative, and Associative, but FAILS C2 / G2 Curvature Continuity (its
//     second derivative jumps by 1/R at the blend boundaries a = R and b = R,
//     causing visible Mach-band creases in specular reflections).
//   - sminCubicGeom (L3 Lame fillet) achieves all 5 properties, with 1 pow(x, 1/3)
//     and ||grad f||_2 in [2^(-1/6), 1] = [0.8909, 1.0].
//   - sminCatalan2 & sminCatalan3 (Catalan Rational Corner-Local Theorem):
//     Writing max(u, v) = (u+v) * (1 - (1 - sqrt(1 - 4w))/2) with w = u*v/(u+v)^2
//     and truncating the Catalan generating series (1 - sqrt(1 - 4w))/2 = w + w^2 + 2w^3 + ...
//     yields strictly convex, branchless, 0-sqrt, 0-pow, C^inf-across-diagonal
//     corner-local smooth minimums:
//       * sminCatalan2 (R = 11k/3): g2 = s*(1 - w - w^2), exact C2/G2 at boundaries
//         (G2''(t) = 12*t/(1+t)^5 >= 0), 1 - ||grad||^2 = 2*t^3*(4 - t + 4*t^2)/(1+t)^8 >= 0,
//         so ||grad f||_2 in [11*sqrt(2)/16, 1] = [0.9723, 1.0] (2.77% max Eikonal error:
//         3.94x tighter than L3 sminCubicGeom, 10.6x tighter than IQ sminCubic, 0 pow/sqrt!).
//       * sminCatalan3 (R = 21k/5 = 4.2k): g3 = s*(1 - w - w^2 - 2*w^3), exact C3/G3
//         Class-A boundary smoothness (G3''(t) = 60*t^2/(1+t)^7 >= 0, zero curvature
//         AND curvature-derivative jump!), ||grad f||_2 in [21*sqrt(2)/32, 1] = [0.9281, 1.0]
//         (still 1.52x tighter than L3 sminCubicGeom while achieving C3/G3 with 0 pow/sqrt!).
//     Exact 0-sqrt analytical gradients follow the Binomial-Catalan Identity:
//       dg_n/du = alpha^n * sum_{j=0}^n C(n-1+j, j) * beta^j,  alpha = u/s, beta = v/s.

#ifndef SDF_GEMS_SMIN_CUBIC_GEOM_GLSL
#define SDF_GEMS_SMIN_CUBIC_GEOM_GLSL

// 1. Corner-Local C2 Smooth Union (normalized so sminCubicGeom(k, k, k) == 0)
float sminCubicGeom(float a, float b, float k) {
    k *= 4.84732210; // 1.0 / (1.0 - pow(2.0, -1.0 / 3.0))
    vec2 u = max(k - vec2(a, b), 0.0);
    return max(k, min(a, b)) - pow(u.x * u.x * u.x + u.y * u.y * u.y, 1.0 / 3.0);
}

// 2. Corner-Local C2 Smooth Intersection (De Morgan dual)
float smaxCubicGeom(float a, float b, float k) {
    return -sminCubicGeom(-a, -b, k);
}

// 3. Corner-Local C2 Smooth Subtraction (subtracts d1 from d2 with C2 corner fillet)
float opSmoothSubtractionCubicGeom(float d1, float d2, float k) {
    return -sminCubicGeom(d1, -d2, k);
}

// 4. Corner-Local C2 Smooth Union with Analytical 3D Gradient (vec4(d, grad.xyz))
vec4 sdgSmoothUnionCubic(vec4 a, vec4 b, float k) {
    k *= 4.84732210;
    vec2 u = max(k - vec2(a.x, b.x), 0.0);
    float s3 = u.x * u.x * u.x + u.y * u.y * u.y;
    if (s3 <= 0.0) return (a.x < b.x) ? a : b;
    float l3 = pow(s3, 1.0 / 3.0);
    vec2 w = (u * u) / (l3 * l3);
    return vec4(k - l3, w.x * a.yzw + w.y * b.yzw);
}

// ----------------------------------------------------------------------------
// 5. 0-Sqrt, 0-Pow, Branchless C2/G2 Corner-Local Catalan Smooth Minimum (sminCatalan2)
//    Support radius R = (11/3)*k so sminCatalan2(k, k, k) == 0.
//    Strictly corner-local, C2 at seams a=R / b=R, C^inf across a=b, strictly convex,
//    1-Lipschitz for orthogonal/acute walls (||grad f||_2 in [0.9723, 1.0], max Eikonal
//    deviation 2.77% — 3.94x tighter than L3 sminCubicGeom, 0 pow/sqrt).
// ----------------------------------------------------------------------------
float sminCatalan2(float a, float b, float k) {
    if (k <= 0.0) return min(a, b);
    float R = k * (11.0 / 3.0);
    vec2  u = max(R - vec2(a, b), 0.0);
    float s = u.x + u.y;
    float w = (s > 0.0) ? (u.x * u.y) / (s * s) : 0.0;
    return max(R, min(a, b)) - s * (1.0 - w - w * w);
}

float smaxCatalan2(float a, float b, float k) {
    return -sminCatalan2(-a, -b, k);
}

float opSmoothSubtractionCatalan2(float d1, float d2, float k) {
    return -sminCatalan2(d1, -d2, k);
}

// Material-Blending Overload: returns vec2(d, blend_weight_in_0_1)
// blend_weight is 0 for pure a, 1 for pure b, 0.5 at a == b, and C2 smooth at seams.
vec2 sminCatalan2Blend(float a, float b, float k) {
    if (k <= 0.0) return vec2(min(a, b), (a < b) ? 0.0 : 1.0);
    float R = k * (11.0 / 3.0);
    vec2  u = max(R - vec2(a, b), 0.0);
    float s = u.x + u.y;
    if (s <= 0.0) return vec2(min(a, b), (a < b) ? 0.0 : 1.0);
    float invS = 1.0 / s;
    float al = u.x * invS, be = u.y * invS;
    float w  = al * be;
    float d  = R - s * (1.0 - w - w * w);
    float wa = al * al * (1.0 + be * (2.0 + 3.0 * be));
    float wb = be * be * (1.0 + al * (2.0 + 3.0 * al));
    return vec2(d, wb / (wa + wb));
}

// Analytical 3D Gradient via the Binomial-Catalan Identity (0 sqrt, 0 pow):
// Returns vec4(d, grad.xyz).
vec4 sdgSmoothCatalan2(vec4 a, vec4 b, float k) {
    if (k <= 0.0) return (a.x < b.x) ? a : b;
    float R = k * (11.0 / 3.0);
    vec2  u = max(R - vec2(a.x, b.x), 0.0);
    float s = u.x + u.y;
    if (s <= 0.0) return (a.x < b.x) ? a : b;
    float invS = 1.0 / s;
    float al = u.x * invS, be = u.y * invS;
    float w  = al * be;
    float d  = R - s * (1.0 - w - w * w);
    float wa = al * al * (1.0 + be * (2.0 + 3.0 * be));
    float wb = be * be * (1.0 + al * (2.0 + 3.0 * al));
    return vec4(d, wa * a.yzw + wb * b.yzw);
}

// ----------------------------------------------------------------------------
// 6. 0-Sqrt, 0-Pow, Branchless C3/G3 Class-A Corner-Local Catalan Smooth Minimum (sminCatalan3)
//    Support radius R = 4.2*k (21/5) so sminCatalan3(k, k, k) == 0.
//    Strictly corner-local, C3/G3 at seams a=R / b=R (zero curvature AND zero
//    curvature-derivative jump!), C^inf across a=b, strictly convex, 1-Lipschitz
//    (||grad f||_2 in [21*sqrt(2)/32, 1] = [0.9281, 1.0] — still 1.52x tighter than L3!).
// ----------------------------------------------------------------------------
float sminCatalan3(float a, float b, float k) {
    if (k <= 0.0) return min(a, b);
    float R = k * 4.2;
    vec2  u = max(R - vec2(a, b), 0.0);
    float s = u.x + u.y;
    float w = (s > 0.0) ? (u.x * u.y) / (s * s) : 0.0;
    return max(R, min(a, b)) - s * (1.0 - w * (1.0 + w * (1.0 + 2.0 * w)));
}

float smaxCatalan3(float a, float b, float k) {
    return -sminCatalan3(-a, -b, k);
}

float opSmoothSubtractionCatalan3(float d1, float d2, float k) {
    return -sminCatalan3(d1, -d2, k);
}

vec2 sminCatalan3Blend(float a, float b, float k) {
    if (k <= 0.0) return vec2(min(a, b), (a < b) ? 0.0 : 1.0);
    float R = k * 4.2;
    vec2  u = max(R - vec2(a, b), 0.0);
    float s = u.x + u.y;
    if (s <= 0.0) return vec2(min(a, b), (a < b) ? 0.0 : 1.0);
    float invS = 1.0 / s;
    float al = u.x * invS, be = u.y * invS;
    float w  = al * be;
    float d  = R - s * (1.0 - w * (1.0 + w * (1.0 + 2.0 * w)));
    float wa = al * al * al * (1.0 + be * (3.0 + be * (6.0 + 10.0 * be)));
    float wb = be * be * be * (1.0 + al * (3.0 + al * (6.0 + 10.0 * al)));
    return vec2(d, wb / (wa + wb));
}

vec4 sdgSmoothCatalan3(vec4 a, vec4 b, float k) {
    if (k <= 0.0) return (a.x < b.x) ? a : b;
    float R = k * 4.2;
    vec2  u = max(R - vec2(a.x, b.x), 0.0);
    float s = u.x + u.y;
    if (s <= 0.0) return (a.x < b.x) ? a : b;
    float invS = 1.0 / s;
    float al = u.x * invS, be = u.y * invS;
    float w  = al * be;
    float d  = R - s * (1.0 - w * (1.0 + w * (1.0 + 2.0 * w)));
    float wa = al * al * al * (1.0 + be * (3.0 + be * (6.0 + 10.0 * be)));
    float wb = be * be * be * (1.0 + al * (3.0 + al * (6.0 + 10.0 * al)));
    return vec4(d, wa * a.yzw + wb * b.yzw);
}

#endif // SDF_GEMS_SMIN_CUBIC_GEOM_GLSL
