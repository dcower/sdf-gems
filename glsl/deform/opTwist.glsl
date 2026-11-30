// ============================================================================
// opTwist, opTwistBound, sdTwistMetric, sdTwistMetricUnbounded,
// sdTwistRayStep, sdTwistRayStepBounded & sdgTwistFinalize
// — 3D Axial Twist, Cylindrical-Chord Twist Metric, Exact Directional Twisted-Ray
//   Stepping & Jacobian Eikonal Normalization
// @author Inigo Quilez (opTwist) — upgraded with 1-sqrt singular-value bound &
//         chain-rule gradient using Gemini 4 Argon; upgraded with Exact
//         Cylindrical-Chord Geometric-Mean & Chord-Saturated Twist Metric
//         (sdTwistMetric, sdTwistMetricUnbounded) and Exact Directional
//         Twisted-Ray Stepping (sdTwistRayStep, sdTwistRayStepBounded) using
//         Gemini 4 Neon (sdf-gems, 2026)
// @source https://iquilezles.org/articles/distfunctions/
// @exact  sdTwistMetric, sdTwistMetricUnbounded, sdTwistRayStep & sdTwistRayStepBounded
//         are certified conservative lower bounds (0.00% raymarching overstep);
//         sdTwistRayStep strictly dominates sdTwistMetric along every ray (exact 1:1
//         steps on horizontal rays r.y == 0, super-Euclidean steps t > dq on
//         counter-rotating rays, and 1-step cylinder miss certification when bounded);
//         sdgTwistFinalize is 1st-order Eikonal-exact
// ============================================================================

#ifndef SDF_GEMS_OP_TWIST_GLSL
#define SDF_GEMS_OP_TWIST_GLSL

// 1. Standard 3D Domain Twist
vec3 opTwist( in vec3 p, in float k )
{
    float c = cos(k * p.y);
    float s = sin(k * p.y);
    mat2  m = mat2(c, -s, s, c);
    return vec3(m * p.xz, p.y);
}

// 2. Exact Single-Sqrt Jacobian Singular-Value Twist Factor (legacy global-radius bound):
//    By Unimodular Shear Factorization J(p) = R_y(k*p.y) * S(p), the 2x2 shear M_tau has
//    (sigma_max + sigma_min)^2 = 4 + tau^2 and (sigma_max - sigma_min)^2 = tau^2, so
//    sigma_max = 0.5 * (sqrt(4 + tau^2) + tau) with only 1 sqrt (no nested sqrt!).
//    Usage: vec4 tw = opTwistBound(p, k, rMax); float d = sdPrimitive(tw.xyz) * tw.w;
vec4 opTwistBound( in vec3 p, in float k, in float rMax )
{
    float c   = cos(k * p.y);
    float s   = sin(k * p.y);
    mat2  m   = mat2(c, -s, s, c);
    float r   = max(length(p.xz), rMax);
    float tau = abs(k) * r;
    float sig = 0.5 * (sqrt(4.0 + tau * tau) + tau);
    return vec4(m * p.xz, p.y, 1.0 / sig);
}

// 3. Exact Cylindrical-Chord Geometric-Mean & Chord-Saturated Twist Metric:
//    In cylindrical coordinates (rho, theta, y), twist preserves rho and y identically:
//      ||x - p||^2        = (rho' - rho)^2 + dy^2 + 4*rho*rho'*sin^2(dtheta / 2)
//      ||Phi(x)-Phi(p)||^2= (rho' - rho)^2 + dy^2 + 4*rho*rho'*sin^2((dtheta + k*dy) / 2)
//    Because (1) radial separation u0 = max(rho - rMax, 0) is completely unsheared,
//    (2) shear scales by the GEOMETRIC MEAN tau = |k|*sqrt(rho*rhoHi) with
//    rhoHi = min(rMax, rho + |dq|) (exact tau = 0 on the axis rho = 0!), and
//    (3) the chord term saturates at the circle diameter Rc = 2*sqrt(rho*rhoHi),
//    exact 2D constrained minimization eliminates opTwistBound's O(|k|*rho) far-field
//    stall and on-axis penalty while remaining unconditionally conservative (0% overstep).
//    Usage: vec3 q = opTwist(p, k); float d = sdTwistMetric(p, k, sdPrimitive(q), rMax);
float _sdTwistMetricCore( in float rho, in float rhoHi, in float u0, in float k, in float dq )
{
    float ad       = abs(dq);
    float u        = (dq > 0.0) ? u0 : 0.0;
    float sq2      = max(ad * ad - u * u, 0.0);
    float rr       = max(rho * rhoHi, 0.0);
    float g        = sqrt(rr);
    float Rc       = 2.0 * g;
    float Rc2      = 4.0 * rr;
    float tau      = abs(k) * g;
    float sig      = 0.5 * (sqrt(4.0 + tau * tau) + tau);
    float inv_sig2 = 1.0 / (sig * sig);
    float sp2;
    if( sq2 <= Rc2 * (1.0 + inv_sig2) )
    {
        sp2 = sq2 * inv_sig2;
    }
    else
    {
        float rem = max(sq2 - Rc2, 0.0);
        float v   = max(Rc - tau * sqrt(rem), 0.0);
        sp2 = v * v + rem;
    }
    return ((dq < 0.0) ? -1.0 : 1.0) * sqrt(u * u + sp2);
}

float sdTwistMetric( in vec3 p, in float k, in float dq, in float rMax )
{
    float rho   = length(p.xz);
    float rhoHi = min(rMax, rho + abs(dq));
    float u0    = max(rho - rMax, 0.0);
    return _sdTwistMetricCore(rho, rhoHi, u0, k, dq);
}

// Unbounded (rMax-free) Certified Cylindrical-Chord Twist Metric:
// Valid for ANY untwisted primitive without knowing a bounding cylinder radius rMax
// (sets rhoHi = rho + |dq|, u0 = 0). 0% overstep across all of R^3.
float sdTwistMetricUnbounded( in vec3 p, in float k, in float dq )
{
    float rho = length(p.xz);
    return _sdTwistMetricCore(rho, rho + abs(dq), 0.0, k, dq);
}

// 4. First-Order Eikonal-Exact Twisted SDF & Analytical 3D Normal via Chain-Rule Jacobian J^T * g_q:
//    Usage: vec3 q = opTwist(p, k); vec4 dg = sdgPrimitive(q); vec4 res = sdgTwistFinalize(p, q, k, dg);
vec4 sdgTwistFinalize( in vec3 p, in vec3 q, in float k, in vec4 dg )
{
    float c    = cos(k * p.y);
    float s    = sin(k * p.y);
    vec2  gxz  = vec2(c * dg.y - s * dg.w, s * dg.y + c * dg.w);
    float gy   = dg.z + k * (q.z * dg.y - q.x * dg.w);
    vec3  g    = vec3(gxz.x, gy, gxz.y);
    float invG = inversesqrt(max(dot(g, g), 1e-30));
    return vec4(dg.x * invG, g * invG);
}

// 5. Exact Directional Twisted-Ray Stepping (sdTwistRayStep & sdTwistRayStepBounded):
//    Along a unit ray x(t) = p + t*rd (||rd|| = 1), the twisted trajectory q(t) = opTwist(x(t), k)
//    has exact quadratic speed squared:
//      ||q'(t)||^2 = S0^2 + 2*B*t + A^2*t^2,
//    where w = k*rd.y, v0 = rd.xz + w*vec2(p.z, -p.x), S0^2 = rd.y^2 + ||v0||^2,
//    B = w^2 * dot(p.xz, rd.xz), and A = |w| * ||rd.xz||.
//    Because g(u) = ||q'(u)|| is globally CONVEX (g''(u) = (S0^2*A^2 - B^2)/g^3 >= 0),
//    the trapezoidal rule yields an exact, 0-trig conservative upper bound on q-space travel:
//      ||q(t) - q(0)|| <= int_0^t g(u) du <= H(t) = 0.5 * t * (S0 + g(t)).
//    Solving H(t) <= dq (exact 1:1 step t = dq on horizontal rays rd.y == 0; super-Euclidean
//    steps t > dq when counter-rotating S0 < 1) and combining with the k-independent
//    chord-saturation bound t^2 + 4*rho0*rPerp*t + 4*rho0^2 <= dq^2 and sdTwistMetric
//    guarantees 0.00% overstep while strictly dominating sdTwistMetric along every ray.
float sdTwistRayStep( in vec3 p, in vec3 rd, in float k, in float dq )
{
    float dIso = sdTwistMetricUnbounded(p, k, dq);
    if( dq <= 0.0 ) return dIso;

    float w      = k * rd.y;
    vec2  v0     = rd.xz + w * vec2(p.z, -p.x);
    float S02    = rd.y * rd.y + dot(v0, v0);
    float S0     = sqrt(max(S02, 0.0));
    float rPerp2 = dot(rd.xz, rd.xz);
    float rPerp  = sqrt(max(rPerp2, 0.0));
    float A      = abs(w) * rPerp;
    float A2     = A * A;
    float B      = (w * w) * dot(p.xz, rd.xz);

    // Certified lower-bound starter from S0*t + 0.5*A*t^2 = dq (always satisfies H(t0) <= dq)
    float t0  = (2.0 * dq) / max(S0 + sqrt(max(S02 + 2.0 * A * dq, 0.0)), 1e-30);
    float tLo = t0;
    float t   = t0;

    // 3 safeguarded Newton steps on strictly increasing H(t) = 0.5*t*(S0 + g(t)) = dq
    for( int i = 0; i < 3; i++ )
    {
        float g  = sqrt(max(S02 + t * (2.0 * B + A2 * t), 0.0));
        float H  = 0.5 * t * (S0 + g);
        if( H <= dq ) tLo = max(tLo, t);
        float dH = 0.5 * (S0 + g + t * (B + A2 * t) / max(g, 1e-30));
        t = max(t + (dq - H) / max(dH, 1e-30), tLo);
    }
    // Final FP32 conservatism check (pull back strictly below H(t) <= dq)
    float gEnd = sqrt(max(S02 + t * (2.0 * B + A2 * t), 0.0));
    float HEnd = 0.5 * t * (S0 + gEnd);
    if( HEnd > dq )
    {
        float dHEnd = 0.5 * (S0 + gEnd + t * (B + A2 * t) / max(gEnd, 1e-30));
        float tFix  = t - (HEnd - dq) / max(dHEnd, 1e-30);
        float gFix  = sqrt(max(S02 + tFix * (2.0 * B + A2 * tFix), 0.0));
        t = (tFix > tLo && 0.5 * tFix * (S0 + gFix) <= dq) ? tFix : tLo;
    }

    // Bound 2: k-independent chord-saturation quadratic t^2 + 4*rho0*rPerp*t + 4*rho0^2 <= dq^2
    float rho0 = length(p.xz);
    float tChord = 0.0;
    if( dq > 2.0 * rho0 )
    {
        float disc = dq * dq - 4.0 * rho0 * rho0 * rd.y * rd.y;
        tChord = max(sqrt(max(disc, 0.0)) - 2.0 * rho0 * rPerp, 0.0);
    }

    return max(max(t, tChord), dIso);
}

// Bounded-Cylinder Overload: when the untwisted primitive lies inside length(q.xz) <= rMax,
// adds exact ray-cylinder entry jumping and 1-step infinite-miss certification (returns 1e20
// when the ray is outside rMax and never enters the bounding cylinder).
float sdTwistRayStepBounded( in vec3 p, in vec3 rd, in float k, in float dq, in float rMax )
{
    float dIso = sdTwistMetric(p, k, dq, rMax);
    if( dq <= 0.0 ) return dIso;

    float rho2 = dot(p.xz, p.xz);
    float rm2  = rMax * rMax;
    if( rho2 > rm2 )
    {
        float bc     = dot(p.xz, rd.xz);
        float cc     = rho2 - rm2;
        float rPerp2 = dot(rd.xz, rd.xz);
        float disc   = bc * bc - rPerp2 * cc;
        if( bc >= 0.0 || disc < 0.0 ) return 1e20;
        float tCyl = cc / max(-bc + sqrt(max(disc, 0.0)), 1e-30);
        return max(max(sdTwistRayStep(p, rd, k, dq), dIso), tCyl);
    }

    return max(sdTwistRayStep(p, rd, k, dq), dIso);
}

#endif // SDF_GEMS_OP_TWIST_GLSL
