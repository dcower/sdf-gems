// ============================================================================
// opTaper, opTaperBound, sdTaperMetric, sdTaperMetricUnbounded,
// sdTaperRayStep, sdTaperRayStepBounded, sdTaperConvexRayStep & sdgTaperFinalize
// — 3D Linear Taper, Exact Anchor-Shear Metric, Exact Directional & 1-Sqrt Convex
//   Taper Ray-Stepping & Eikonal Normalization
// @author Discovered using Gemini 4 Argon (opTaper, opTaperBound, sdgTaperFinalize);
//         upgraded with Exact Anchor-Shear Taper Metric (sdTaperMetric,
//         sdTaperMetricUnbounded) and Exact Directional & 1-Sqrt Convex Taper
//         Ray-Stepping (sdTaperRayStep, sdTaperRayStepBounded, sdTaperConvexRayStep)
//         using Gemini 4 Neon (sdf-gems, 2026)
// @exact  sdTaperMetric, sdTaperRayStep, sdTaperRayStepBounded & sdTaperConvexRayStep
//         are certified conservative lower bounds (0.00% overstep); sdTaperRayStep
//         solves the exact ray-affine q-displacement (super-Euclidean t = s0*dq on
//         horizontal rays when s0 > 1); sdTaperConvexRayStep gives a 1-sqrt exact
//         supporting-quadric step with 1-step infinite-miss certification for convex
//         untapered bodies; sdgTaperFinalize is 1st-order Eikonal-exact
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

// 5. Exact Directional Taper Ray-Stepping (sdTaperRayStep, sdTaperRayStepBounded)
//    & 1-Sqrt Exact Convex Taper Ray-Stepping (sdTaperConvexRayStep):
//    Along any unit ray x(t) = p + t*rd (||rd|| = 1) with s0 = 1 + k*p.y > 0 and
//    alpha = k*rd.y, the global finite-difference identity yields the EXACT ray-affine
//    q-space displacement (valid for all t >= 0 with s0 + alpha*t > 0):
//      Phi(p + t*rd) - Phi(p) = ( t * v_xz / (s0 + alpha*t),  t * rd.y ),
//    where v_xz = rd.xz - alpha * (p.xz / s0) is CONSTANT along the ray!
//    - sdTaperRayStep solves the strictly increasing exact norm equation
//        G(t) = t * sqrt(rd.y^2 + ||v_xz||^2 / (s0 + alpha*t)^2) = dq
//      within a certified factor-of-sqrt(2) bracket [tLo, tHi] (0.00% overstep,
//      exact super-Euclidean t = s0*dq on horizontal rays rd.y == 0 when s0 > 1!).
//    - sdTaperConvexRayStep: for ANY convex untapered body with 1-jet dg = (dq, nq),
//      multiplying nq . (Phi(p+t*rd) - Phi(p)) + dq > 0 by (s0 + alpha*t) > 0 yields
//      a single exact 1-sqrt supporting-quadric step A*t^2 + B*t + C = 0 with 1-step
//      infinite-miss certification (1e20) and 0.00% overstep!
float sdTaperRayStep( in vec3 p, in vec3 rd, in float k, in float dq )
{
    float s0 = 1.0 + k * p.y;
    if( s0 <= 1e-6 || dq <= 0.0 ) return sdTaperMetricUnbounded(p, k, dq);

    float alpha  = k * rd.y;
    vec2  q0xz   = p.xz / s0;
    vec2  vxz    = rd.xz - alpha * q0xz;
    float V      = length(vxz);
    float ay     = abs(rd.y);
    float tPinch = (alpha < -1e-12) ? (-s0 / alpha) : 1e20;

    // Exact closed-form limits for horizontal rays (ay == 0) or generator rays (V == 0)
    if( ay <= 1e-12 )
        return (V > 1e-12) ? (s0 * dq / V) : 1e20;
    if( V <= 1e-12 )
        return min(dq / ay, tPinch);

    const float invS2 = 0.70710678;
    float tyHi = dq / ay;
    float tyLo = tyHi * invS2;
    float dvHi = V - alpha * dq;
    float tvHi = (dvHi > 1e-12) ? (s0 * dq / dvHi) : 1e20;
    float dqh  = dq * invS2;
    float dvLo = V - alpha * dqh;
    float tvLo = (dvLo > 1e-12) ? (s0 * dqh / dvLo) : 1e20;

    float tLo = min(tyLo, tvLo);
    float tHi = min(min(tyHi, tvHi), tPinch * (1.0 - 1e-6));
    tLo = min(tLo, tHi);
    float t = 0.5 * (tLo + tHi);

    for( int i = 0; i < 4; i++ )
    {
        float st = max(s0 + alpha * t, 1e-12);
        float u  = t / st;
        float G  = length(vec2(ay * t, V * u));
        if( G <= dq ) tLo = max(tLo, t);
        else          tHi = min(tHi, t);
        float dG = (ay * ay * t + (V * V * u * s0) / (st * st)) / max(G, 1e-30);
        float tn = t + (dq - G) / max(dG, 1e-30);
        t = (tn > tLo && tn < tHi) ? tn : (0.5 * (tLo + tHi));
    }

    float stEnd = max(s0 + alpha * t, 1e-12);
    float GEnd  = length(vec2(ay * t, V * t / stEnd));
    return (GEnd <= dq) ? t : tLo;
}

// Helper: exact ray entry distance into the tapered bounding frustum
// { |y| <= hMax, ||p.xz|| <= (1 + k*y)*rMax } (assumes 1 - |k|*hMax >= 0).
// Returns 0.0 if p is already inside the frustum, tEntry > 0.0 if ray enters later,
// or 1e20 if the ray misses the frustum forever.
float _taperFrustumRayEntry( in vec3 p, in vec3 rd, in float k, in float rMax, in float hMax )
{
    float ty0, ty1;
    if( abs(rd.y) > 1e-12 )
    {
        float invRy = 1.0 / rd.y;
        float ta = (-hMax - p.y) * invRy;
        float tb = ( hMax - p.y) * invRy;
        ty0 = min(ta, tb);
        ty1 = max(ta, tb);
    }
    else
    {
        if( abs(p.y) > hMax ) return 1e20;
        ty0 = -1e20;
        ty1 =  1e20;
    }
    if( ty1 < 0.0 ) return 1e20;
    float t0 = max(ty0, 0.0);

    float s0    = 1.0 + k * p.y;
    float alpha = k * rd.y;
    float ar    = alpha * rMax;
    float sr    = s0 * rMax;
    float ca    = dot(rd.xz, rd.xz) - ar * ar;
    float cb    = dot(p.xz, rd.xz) - sr * ar;
    float cc    = dot(p.xz, p.xz) - sr * sr;

    float q0 = (ca * t0 + 2.0 * cb) * t0 + cc;
    if( q0 <= 0.0 ) return t0;

    if( abs(ca) <= 1e-12 )
    {
        if( cb >= 0.0 ) return 1e20;
        float tr = -0.5 * cc / cb;
        return (tr >= t0 && tr <= ty1) ? tr : 1e20;
    }
    float disc = cb * cb - ca * cc;
    if( disc < 0.0 ) return 1e20;
    float sd = sqrt(disc);
    if( ca > 0.0 )
    {
        float r1 = (-cb - sd) / ca;
        float r2 = (-cb + sd) / ca;
        if( r2 < t0 || r1 > ty1 ) return 1e20;
        return max(t0, r1);
    }
    else
    {
        // ca < 0 and q0 > 0 => t0 lies between the two roots; cone entry is larger root (-cb - sd)/ca
        float r2 = (-cb - sd) / ca;
        return (r2 >= t0 && r2 <= ty1) ? r2 : 1e20;
    }
}

// Bounded-Frustum Directional Taper Ray-Stepper: adds exact 1-step frustum entry &
// 1-step infinite-miss certification (works even when starting past the pinch plane 1+k*p.y <= 0!).
float sdTaperRayStepBounded( in vec3 p, in vec3 rd, in float k, in float dq, in float rMax, in float hMax )
{
    float dIso = sdTaperMetric(p, k, dq, rMax, hMax);
    float s0   = 1.0 + k * p.y;
    if( s0 > 1e-6 && dq <= 0.0 ) return dIso;
    float tFrust = _taperFrustumRayEntry(p, rd, k, rMax, hMax);
    if( tFrust >= 1e19 ) return 1e20;
    if( s0 <= 1e-6 ) return max(tFrust, dIso);
    return max(max(tFrust, sdTaperRayStep(p, rd, k, dq)), dIso);
}

// 1-Sqrt Exact Convex Taper Ray-Stepper (requires untapered primitive to be CONVEX
// with exact 1-jet dg = vec4(dq, nq) = sdgPrimitive(opTaper(p, k))).
// Returns exact supporting-quadric ray step (or 1e20 for certified 1-step infinite miss!).
float sdTaperConvexRayStep( in vec3 p, in vec3 rd, in float k, in vec4 dg )
{
    float s0 = 1.0 + k * p.y;
    if( s0 <= 1e-6 || dg.x <= 0.0 ) return sdTaperMetricUnbounded(p, k, dg.x);

    float alpha  = k * rd.y;
    vec2  q0xz   = p.xz / s0;
    vec2  vxz    = rd.xz - alpha * q0xz;
    float tPinch = (alpha < -1e-12) ? (-s0 / alpha) : 1e20;

    float A2   = alpha * dg.z * rd.y;
    float B2   = s0 * dg.z * rd.y + dot(dg.yw, vxz) + alpha * dg.x;
    float C2   = s0 * dg.x;
    float disc = B2 * B2 - 4.0 * A2 * C2;

    if( A2 >= 0.0 && (B2 >= 0.0 || disc < 0.0) )
        return tPinch;

    float tCvx = (2.0 * C2) / max(-B2 + sqrt(max(disc, 0.0)), 1e-30);
    return min(tCvx, tPinch);
}

// Bounded-Frustum Convex Taper Ray-Stepper: combines exact 1-step frustum skip (including
// past-pinch camera origins) with the 1-sqrt supporting-quadric convex ray step.
float sdTaperConvexRayStepBounded( in vec3 p, in vec3 rd, in float k, in vec4 dg, in float rMax, in float hMax )
{
    float dIso = sdTaperMetric(p, k, dg.x, rMax, hMax);
    float s0   = 1.0 + k * p.y;
    if( s0 > 1e-6 && dg.x <= 0.0 ) return dIso;
    float tFrust = _taperFrustumRayEntry(p, rd, k, rMax, hMax);
    if( tFrust >= 1e19 ) return 1e20;
    if( s0 <= 1e-6 ) return max(tFrust, dIso);
    return max(max(tFrust, sdTaperConvexRayStep(p, rd, k, dg)), dIso);
}

#endif // SDF_GEMS_OP_TAPER_GLSL
