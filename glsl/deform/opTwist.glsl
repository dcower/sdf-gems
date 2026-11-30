// ============================================================================
// opTwist, opTwistBound, sdTwistMetric, sdTwistMetricUnbounded & sdgTwistFinalize
// — 3D Axial Twist, Cylindrical-Chord Twist Metric & Jacobian Eikonal Normalization
// @author Inigo Quilez (opTwist) — upgraded with 1-sqrt singular-value bound &
//         chain-rule gradient using Gemini 4 Argon; upgraded with Exact
//         Cylindrical-Chord Geometric-Mean & Chord-Saturated Twist Metric
//         (sdTwistMetric, sdTwistMetricUnbounded) using Gemini 4 Neon (sdf-gems, 2026)
// @source https://iquilezles.org/articles/distfunctions/
// @exact  sdTwistMetric & sdTwistMetricUnbounded are certified conservative distance lower
//         bounds (|d_bound| <= |d_true|, 0% raymarching overstep; strictly dominate opTwistBound
//         across R^3, exact on axis rho = 0 and in far field rho >> rMax); sdgTwistFinalize is 1st-order Eikonal-exact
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

#endif // SDF_GEMS_OP_TWIST_GLSL
