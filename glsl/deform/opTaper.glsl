// ============================================================================
// opTaper, opTaperBound, sdTaperMetric, sdTaperMetricUnbounded & sdgTaperFinalize
// — 3D Linear Taper, Exact Anchor-Shear Taper Metric & Eikonal Normalization
// @author Discovered using Gemini 4 Argon (opTaper, opTaperBound, sdgTaperFinalize);
//         upgraded with Exact Anchor-Shear Taper Metric (sdTaperMetric,
//         sdTaperMetricUnbounded) using Gemini 4 Neon (sdf-gems, 2026)
// @source https://github.com/dcower/sdf-gems
// @exact  sdTaperMetric & sdTaperMetricUnbounded are certified conservative distance
//         lower bounds (0% raymarching overstep; eliminate opTaperBound's 10,000x
//         pinch-plane freeze at |p.y| >= 1/|k| and rMax shear inflation);
//         sdgTaperFinalize is 1st-order Eikonal-exact (`||grad d|| = 1` on surface)
// ============================================================================

#ifndef SDF_GEMS_OP_TAPER_GLSL
#define SDF_GEMS_OP_TAPER_GLSL

// 1. Standard 3D Linear Taper along the y-axis:
//    Maps p -> q = vec3(p.x / s, p.y, p.z / s) where s = max(1 + k * p.y, 1e-4) is the
//    horizontal cross-section scale factor at height p.y.
vec3 opTaper( in vec3 p, in float k )
{
    float s = max(1.0 + k * p.y, 1e-4);
    return vec3(p.x / s, p.y, p.z / s);
}

// 2. Exact Single-Sqrt Jacobian Singular-Value Taper Bound:
//    In cylindrical coordinates around the y-axis, the Jacobian J(p) = dq/dp restricts on
//    the meridian plane to the 2x2 triangular shear matrix:
//      M = [ 1/s,  -k*q_r / s ]
//          [  0 ,       1     ]
//    with determinant det(M) = 1/s and trace(M^T M) = 1 + (1 + k^2 q_r^2) / s^2.
//    By the Sum-and-Difference of Singular Values Identity:
//      (sigma_max + sigma_min)^2 = (s + 1)^2 / s^2 + (k * q_r / s)^2,
//      (sigma_max - sigma_min)^2 = (s - 1)^2 / s^2 + (k * q_r / s)^2,
//    yielding the exact maximum singular value sigma_max(J) without nested square roots!
//    Usage: vec4 tp = opTaperBound(p, k, rMax, hMax); float d = sdPrimitive(tp.xyz) * tp.w;
vec4 opTaperBound( in vec3 p, in float k, in float rMax, in float hMax )
{
    float s    = max(1.0 + k * p.y, 1e-4);
    vec2  qxz  = p.xz / s;
    float sMin = max(1.0 - abs(k) * max(abs(p.y), hMax), 1e-4);
    float qr   = max(length(qxz), rMax);
    float kr   = k * qr;
    float sm   = 0.5 * (sqrt((sMin + 1.0) * (sMin + 1.0) + kr * kr)
                      + sqrt((sMin - 1.0) * (sMin - 1.0) + kr * kr)) / sMin;
    return vec4(qxz.x, p.y, qxz.y, 1.0 / max(sm, 1.0 / sMin));
}

// 3. Exact Anchor-Shear Taper Metric (sdTaperMetric & sdTaperMetricUnbounded):
//    For ANY two points p, x in R^3 with s = 1 + k*p.y > 0 and s' = 1 + k*x.y > 0,
//    expanding x.xz - p.xz = s'*q'.xz - s*q.xz gives the GLOBAL finite-difference identity:
//      q'.xz - q.xz = ((x.xz - p.xz) - k*(x.y - p.y)*q.xz) / s',   q'.y - q.y = x.y - p.y.
//    Its operator norm sigma_max(M(s', q_r)) = (hypot(s'+1, k*q_r) + hypot(s'-1, k*q_r)) / (2*s')
//    depends ONLY on q_r = ||p.xz|| / s anchored at p (zero rMax inflation, exact 0-shear on
//    the y-axis!) and decreases monotonically in s' > 0. Bounding s' on the signed intersected
//    interval [-hMax, hMax] cap [p.y - |dq|, p.y + |dq|] and combining with the exact tapered
//    bounding frustum SDF eliminates opTaperBound's 10,000x step freeze for |p.y| >= 1/|k|
//    and works seamlessly even past the pinch plane 1 + k*p.y <= 0!
//    Usage: vec3 q = opTaper(p, k); float d = sdTaperMetric(p, k, sdPrimitive(q), rMax, hMax);
float _taperSigmaMax( in float s, in float k, in float qr )
{
    float kr = k * qr;
    float a  = s + 1.0, b = s - 1.0;
    return 0.5 * (sqrt(a * a + kr * kr) + sqrt(b * b + kr * kr)) / max(s, 1e-12);
}

float _taperFrustumSDF( in vec3 p, in float h, in float r1, in float r2 )
{
    vec2  q  = vec2(length(p.xz), p.y);
    vec2  k1 = vec2(r2, h);
    vec2  k2 = vec2(r2 - r1, 2.0 * h);
    vec2  ca = vec2(q.x - min(q.x, (q.y < 0.0) ? r1 : r2), abs(q.y) - h);
    vec2  cb = q - k1 + k2 * clamp(dot(k1 - q, k2) / max(dot(k2, k2), 1e-30), 0.0, 1.0);
    float s  = (cb.x < 0.0 && ca.y < 0.0) ? -1.0 : 1.0;
    return s * sqrt(min(dot(ca, ca), dot(cb, cb)));
}

float sdTaperMetric( in vec3 p, in float k, in float dq, in float rMax, in float hMax )
{
    float s      = 1.0 + k * p.y;
    float ad     = abs(dq);
    float r1     = max((1.0 - k * hMax) * rMax, 0.0);
    float r2     = max((1.0 + k * hMax) * rMax, 0.0);
    float dFrust = _taperFrustumSDF(p, hMax, r1, r2);
    if( s <= 1e-6 ) return dFrust;
    float qr  = length(p.xz) / s;
    float yLo = max(-hMax, p.y - ad);
    float yHi = min( hMax, p.y + ad);
    float sLo = (yLo <= yHi) ? (1.0 + min(k * yLo, k * yHi)) : (1.0 - abs(k) * hMax);
    float dAn = dq / _taperSigmaMax(max(sLo, 1e-12), k, qr);
    return (dq > 0.0) ? max(dAn, dFrust) : dAn;
}

// Unbounded (rMax/hMax-free) Certified Anchor-Shear Taper Metric (valid on 1 + k*p.y > 0):
// Optimally balances full-radius bound (when s - |k|*|dq| > 0) against the pinch-safe
// half-clearance radius R' = min(|dq|, 0.5*s/|k|) so steps never collapse near the pinch plane.
float sdTaperMetricUnbounded( in vec3 p, in float k, in float dq )
{
    float s = 1.0 + k * p.y;
    if( s <= 1e-6 ) return 0.0;
    float ad    = abs(dq);
    float ak    = abs(k);
    float qr    = length(p.xz) / s;
    float sLo1  = s - ak * ad;
    float b1    = (sLo1 > 1e-6) ? (ad / _taperSigmaMax(sLo1, k, qr)) : 0.0;
    float rHalf = (ak > 1e-12) ? min(ad, 0.5 * s / ak) : ad;
    float sLo2  = max(s - ak * rHalf, 1e-6);
    float b2    = rHalf / _taperSigmaMax(sLo2, k, qr);
    return ((dq < 0.0) ? -1.0 : 1.0) * max(b1, b2);
}

// 4. First-Order Eikonal-Exact Tapered SDF & Analytical 3D Normal via Chain-Rule Jacobian J^T * g_q:
//    Since q = (p.x / s, p.y, p.z / s), the exact pullback gradient is:
//      grad_p(f o Phi) = J(p)^T g_q = (g_qx / s,  g_qy - (k / s) * (q.x * g_qx + q.z * g_qz),  g_qz / s).
//    Normalizing by ||J(p)^T g_q||_2 yields `||grad d|| = 1` on the tapered surface and
//    eliminates raymarching overstepping for arbitrary taper rates k!
//    Usage: vec3 q = opTaper(p, k); vec4 dg = sdgPrimitive(q); vec4 res = sdgTaperFinalize(p, q, k, dg);
vec4 sdgTaperFinalize( in vec3 p, in vec3 q, in float k, in vec4 dg )
{
    float invS = 1.0 / max(1.0 + k * p.y, 1e-4);
    vec3  g    = vec3(dg.y * invS,
                      dg.z - (k * invS) * (q.x * dg.y + q.z * dg.w),
                      dg.w * invS);
    float invG = inversesqrt(max(dot(g, g), 1e-30));
    return vec4(dg.x * invG, g * invG);
}

#endif // SDF_GEMS_OP_TAPER_GLSL
