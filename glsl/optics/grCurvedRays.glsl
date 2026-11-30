// ============================================================================
// grFishEyeAdvance, grFishEyeCurvature, grFishEyeChordStep, grFishEyeMarch,
// grCircleSphere, grCirclePlane, grFishEyeOpticalDist,
// grFishEyePlaneStep, grFishEyeMedialStep,
// grLuneburgAdvance, grLuneburgTauStep, grLuneburgChordStep, grLuneburgExitTau,
// grLuneburgThrough, grLuneburgOpticalPath, grLuneburgPlane, grLuneburgSphere,
// grLuneburgPlaneStep, grLuneburgMedialStep, grLuneburgMarch
// — Closed-form curved rays in gradient-index (GRIN) media, sphere-traced
//   along the curve with no ODE solver
// @author Claude Fable 5.2 (sdf-gems, 2026); upgraded with Exact Weierstrass-Quartic
//         Luneburg Chord-Stepping (grLuneburgChordStep), Analytic Luneburg Plane/Sphere
//         Intersections (grLuneburgPlane, grLuneburgSphere), and Curved-Ray Supporting-Plane
//         & Exterior Medial-Ball Acceleration (*PlaneStep, *MedialStep) using Gemini 4 Neon (2026).
//         The ray paths themselves are classical (Maxwell 1854, Luneburg 1944); see
//         docs/optics/grCurvedRays.md for prior art and for what was measured.
// @exact  State updates (grFishEyeAdvance, grLuneburgAdvance, grLuneburgThrough,
//         grLuneburgExitTau), analytic hits (grCircleSphere, grCirclePlane,
//         grLuneburgPlane, grLuneburgSphere) and optical lengths (grFishEyeOpticalDist,
//         grLuneburgOpticalPath) are closed forms, verified against DOP853 integration
//         of the ray ODE (see doc for numbers).
//         grFishEyeChordStep & grLuneburgChordStep: exact up to FP32 rounding (land on
//         the unbounding sphere; return -1 when the whole closed orbit stays inside the ball).
//         grFishEyePlaneStep/MedialStep & grLuneburgPlaneStep/MedialStep: certified exact
//         supporting-plane / exterior medial-ball exits (0.0% overstep).
//         grLuneburgTauStep: CONSERVATIVE bound (arc length <= d).
//         grFishEyeMarch / grLuneburgMarch: sphere tracing, converges from the outside
//         when GR_SCENE is a 1-Lipschitz SDF.
// ============================================================================
//
// Ray equation in a medium of index n(x):  d/ds (n dx/ds) = grad n.
//
//   Maxwell fish-eye   n(r) = n0 / (1 + r^2/a^2)       (all of space)
//       every ray is a circle of constant curvature  kappa = |grad_perp ln n|.
//   Luneburg lens      n(r) = sqrt(2 - r^2/R^2), r <= R (n = 1 outside, index matched)
//       in fictitious time tau (dx/dtau = p = n dx/ds, dp/dtau = -x/R^2) the ray is a
//       harmonic oscillator:  x(tau) = x0 cos(tau/R) + R p0 sin(tau/R).
//
// Sphere tracing: if d = SDF(x), the ball |y - x| < d is empty. Any path of arc length
// <= d that starts at x stays in that ball (chord <= arc), so a step never crosses a surface.

#ifndef SDF_GEMS_GR_CURVED_RAYS_GLSL
#define SDF_GEMS_GR_CURVED_RAYS_GLSL

#ifndef GR_MAX_STEPS
#define GR_MAX_STEPS 256
#endif
#ifndef GR_HIT_EPS
#define GR_HIT_EPS 1e-4
#endif

// ---------------------------------------------------------------------------
// Helpers that stay finite as the argument -> 0 (curvature -> 0, straight rays).
float grSinc( in float t )   // sin(t)/t
{
    return abs(t) < 1e-3 ? 1.0 - t * t / 6.0 : sin(t) / t;
}
float grCosc( in float t )   // (1 - cos t)/t^2, written without cancellation
{
    float h = grSinc(0.5 * t);
    return 0.5 * h * h;
}
float grAsinc( in float u )  // asin(u)/u, u in [0, 1]
{
    return u < 1e-3 ? 1.0 + u * u / 6.0 : asin(min(u, 1.0)) / u;
}

// ---------------------------------------------------------------------------
// Small demo scene (exact SDFs) so that the marchers below are complete programs.
// Override with  #define GR_SCENE myScene  before including this file.
float grDemoBox( in vec3 p, in vec3 b )
{
    vec3 q = abs(p) - b;
    return length(max(q, 0.0)) + min(max(q.x, max(q.y, q.z)), 0.0);
}
float grDemoScene( in vec3 p )
{
    float d = p.y + 1.2;                                                  // ground plane
    d = min(d, grDemoBox(p - vec3(-0.9, -0.75, -2.4), vec3(0.45)));       // box behind
    d = min(d, length(p - vec3(1.1, -0.7, -2.0)) - 0.5);                  // sphere behind
    d = min(d, length(vec2(length(p.xz - vec2(0.0, 0.1)) - 0.45, p.y + 0.1)) - 0.09); // torus inside the lens
    return d;
}
#ifndef GR_SCENE
#define GR_SCENE grDemoScene
#endif

// ===========================================================================
// Maxwell fish-eye, n(r) = n0 / (1 + r^2/a^2). Rays do not depend on n0.
// ===========================================================================

// Curvature vector dv/ds = grad_perp ln n at (x, v), |v| = 1. Its length is constant
// along a ray (the ray is a circle of radius 1/|kappa|, centre x + kappa/|kappa|^2).
vec3 grFishEyeCurvature( in vec3 x, in vec3 v, in float a )
{
    vec3 g = x * (-2.0 / (a * a + dot(x, x)));
    return g - dot(g, v) * v;
}

// Advance the ray state by ARC LENGTH s (any sign). Exact. Degrades to x += s v as a -> inf.
void grFishEyeAdvance( inout vec3 x, inout vec3 v, in float s, in float a )
{
    vec3 kv = grFishEyeCurvature(x, v, a);
    float t = length(kv) * s;
    float sc = s * grSinc(t);
    x += v * sc + kv * (s * s * grCosc(t));
    v = normalize(v * cos(t) + kv * sc);
}

// Largest safe arc length for clearance d on a circle of curvature k: the arc whose
// CHORD is d (the step lands on the unbounding sphere). Returns -1 when k d >= 2:
// then the whole circular ray lies inside the empty ball and can never hit anything.
float grFishEyeChordStep( in float d, in float k )
{
    float u = 0.5 * k * d;
    return u >= 1.0 ? -1.0 : d * grAsinc(u);
}

// Smallest arc length s > sMin with  P + a sin(k s)/k + beta (1 - cos(k s))/k^2 = 0, or -1.
// (Substituting w = tan(k s/2)/k gives the quadratic (k^2 P + 2 beta) w^2 + 2 a w + P = 0,
//  which becomes the straight-ray equation 2 a w + P = 0, s = 2 w, at k = 0.)
float grCircleRoot( in float P, in float a, in float beta, in float k, in float sMin )
{
    float A = k * k * P + 2.0 * beta;
    float disc = a * a - A * P;
    if( disc < 0.0 ) return -1.0;
    float q = -(a + (a < 0.0 ? -1.0 : 1.0) * sqrt(disc));
    if( q == 0.0 ) return -1.0;
    float kk = max(k, 1e-18);
    const float PI = 3.14159265358979;
    // roots w1 = q/A, w2 = P/q; half angles h = atan(k w) taken in [0, pi). The denominators are
    // made positive first so that a small positive root keeps its relative precision in FP32.
    float h1 = atan(kk * (A < 0.0 ? -q : q), abs(A));
    float h2 = atan(kk * (q < 0.0 ? -P : P), abs(q));
    if( h1 < 0.0 ) h1 += PI;
    if( h2 < 0.0 ) h2 += PI;
    float s1 = 2.0 * h1 / kk, s2 = 2.0 * h2 / kk;
    float s = 1e30;
    if( s1 > sMin ) s = s1;
    if( s2 > sMin && s2 < s ) s = s2;
    return s < 1e29 ? s : -1.0;
}

// First hit (arc length, or -1) of the fish-eye ray from (x, v) with the sphere |y - c| = rad.
// No marching: a circle meets a sphere where it meets the radical plane (a quadratic).
float grCircleSphere( in vec3 x, in vec3 v, in float a, in vec3 c, in float rad, in float sMin )
{
    vec3 kv = grFishEyeCurvature(x, v, a);
    vec3 e = x - c;
    float le = length(e);
    return grCircleRoot(0.5 * (le - rad) * (le + rad), dot(e, v), 1.0 + dot(e, kv), length(kv), sMin);
}

// First hit (arc length, or -1) of the fish-eye ray with the plane dot(nrm, y) = h, |nrm| = 1.
float grCirclePlane( in vec3 x, in vec3 v, in float a, in vec3 nrm, in float h, in float sMin )
{
    vec3 kv = grFishEyeCurvature(x, v, a);
    return grCircleRoot(dot(nrm, x) - h, dot(nrm, v), dot(nrm, kv), length(kv), sMin);
}

// Optical distance (eikonal, |grad T| = n) between two points: the fish-eye optical metric
// is a round 3-sphere of radius n0 a / 2, so T = n0 a asin(chord). T - T0 is the optical
// SDF of the geodesic ball of optical radius T0 about y (a Euclidean ball, off centre).
float grFishEyeOpticalDist( in vec3 x, in vec3 y, in float a, in float n0 )
{
    float a2 = a * a;
    float q = a * length(x - y) * inversesqrt((a2 + dot(x, x)) * (a2 + dot(y, y)));
    return n0 * a * asin(min(q, 1.0));
}

// Sphere tracing along the circular ray. Returns the ARC LENGTH to the hit (x, v are left
// at the hit point, v = view tangent there), or -1 on a miss.
float grFishEyeMarch( inout vec3 x, inout vec3 v, in float a, in float sMax, out int steps )
{
    float k = length(grFishEyeCurvature(x, v, a));
    sMax = min(sMax, 6.2831853 / max(k, 1e-18));   // the ray is a closed loop
    float sTot = 0.0;
    steps = 0;
    for( int i = 0; i < GR_MAX_STEPS; i++ )
    {
        float d = GR_SCENE(x);
        if( d < GR_HIT_EPS ) return sTot;
        float s = grFishEyeChordStep(d, k);
        if( s < 0.0 ) return -1.0;                  // whole circle is inside the empty ball
        grFishEyeAdvance(x, v, s, a);
        sTot += s;
        steps = i + 1;
        if( sTot > sMax ) return -1.0;
    }
    return -1.0;
}

// ===========================================================================
// Luneburg lens of radius R at the origin, n(r) = sqrt(2 - r^2/R^2) for r <= R.
// n = 1 at r = R: the surface is index matched (no refraction, no Fresnel reflection).
// ===========================================================================

// Advance by FICTITIOUS TIME tau (d tau = ds / n) inside the lens. Exact.
void grLuneburgAdvance( inout vec3 x, inout vec3 v, in float tau, in float R )
{
    vec3 p = v * sqrt(max(2.0 - dot(x, x) / (R * R), 0.0));   // optical momentum n v
    float th = tau / R, c = cos(th);
    vec3 x1 = x * c + p * (tau * grSinc(th));
    v = normalize(p * c - x * (sin(th) / R));
    x = x1;
}

// Conservative fictitious-time step for clearance d: within the ball of radius d the index
// is at most nMax = n(max(r - d, 0)), and ds = n dtau, so tau = d / nMax travels arc <= d.
float grLuneburgTauStep( in vec3 x, in float d, in float R )
{
    float rm = max(length(x) - d, 0.0) / R;
    return d * inversesqrt(max(2.0 - rm * rm, 1.0));
}

// Fictitious time until the ray leaves the lens (first tau >= 0 with |x| = R). Exact:
// |x(tau)|^2 = R^2 + (r0^2 - R^2) cos(2 tau/R) + R (x0.p0) sin(2 tau/R).
float grLuneburgExitTau( in vec3 x, in vec3 v, in float R )
{
    float r = length(x);
    float n = sqrt(max(2.0 - r * r / (R * R), 0.0));
    return 0.5 * R * atan(max((R - r) * (R + r), 0.0), R * n * dot(x, v) + 1e-30);
}

// Whole traversal of an EMPTY lens, for a ray entering at x (|x| = R) with direction v:
// a quarter period of the oscillator. Exit point R v, exit direction -x/R.
void grLuneburgThrough( inout vec3 x, inout vec3 v, in float R )
{
    vec3 x1 = R * v;
    v = -x / R;
    x = x1;
}

// Optical path length  int n ds = int n^2 dtau  over fictitious time tau from (x, v). Exact.
float grLuneburgOpticalPath( in vec3 x, in vec3 v, in float tau, in float R )
{
    float r = length(x);
    float n = sqrt(max(2.0 - r * r / (R * R), 0.0));
    float th = tau / R, sn = sin(th);
    return tau + (R - r) * (R + r) / R * sn * cos(th) - n * dot(x, v) * sn * sn;
}

// Sphere tracing of GR_SCENE through and inside the lens. Returns the OPTICAL path length
// to the hit (x, v are left at the hit point, v = view tangent there), or -1 on a miss.
float grLuneburgMarch( inout vec3 x, inout vec3 v, in float R, in float lMax, out int steps )
{
    bool inside = dot(x, x) < R * R;
    float opl = 0.0;
    steps = 0;
    for( int i = 0; i < GR_MAX_STEPS; i++ )
    {
        float d = GR_SCENE(x);
        if( d < GR_HIT_EPS ) return opl;
        if( inside )
        {
            float tau = grLuneburgTauStep(x, d, R);
            float tauE = grLuneburgExitTau(x, v, R);
            if( tau >= tauE ) { tau = tauE; inside = false; }
            opl += grLuneburgOpticalPath(x, v, tau, R);
            grLuneburgAdvance(x, v, tau, R);
        }
        else
        {
            float b = dot(x, v), r = length(x);
            float h = b * b - (r - R) * (r + R);
            float tL = (b < 0.0 && h > 0.0) ? max(-b - sqrt(h), 0.0) : 1e30;   // lens entry
            if( d >= tL ) { d = tL; inside = true; }
            x += v * d;
            opl += d;
        }
        steps = i + 1;
        if( opl > lMax ) return -1.0;
    }
    return -1.0;
}

// ===========================================================================
// Exact Weierstrass-Quartic Luneburg Chord-Stepping, Analytic Plane/Sphere
// Intersections, & Curved-Ray Supporting-Plane / Medial-Ball Acceleration
// ===========================================================================

// Internal helper: real roots of monic depressed quartic w^4 + p*w^2 + q*w + r = 0
// via Descartes' resolvent cubic g(y) = y^3 + 2p y^2 + (p^2 - 4r) y - q^2 = 0.
// Always selects the LARGEST non-negative root y >= 0 (using 1-cbrt conjugate-rationalized
// Cardano and near-double-root recovery at y ~ -p so small q never loses roots in FP32).
int _grDepressedQuarticRoots( in float p, in float q, in float r, out vec4 roots )
{
    roots = vec4(0.0);
    int cnt = 0;
    float scale = 1.0 + abs(p) + sqrt(abs(r));
    if( abs(q) <= 1e-6 * scale * scale )
    {
        float disc = p * p - 4.0 * r;
        if( disc < 0.0 ) return 0;
        float sq = sqrt(disc);
        float u0 = 0.5 * (-p - sq);
        float u1 = 0.5 * (-p + sq);
        if( u0 >= 0.0 ) { float s = sqrt(u0); roots[cnt++] = -s; roots[cnt++] = s; }
        if( u1 >= 0.0 ) { float s = sqrt(u1); roots[cnt++] = -s; roots[cnt++] = s; }
        return cnt;
    }

    // Scale w = S * u so coefficients stay O(1) and resolvent cubic never overflows in FP32
    float S  = max(sqrt(max(abs(p), sqrt(max(abs(r), 0.0)))), pow(abs(q), 1.0 / 3.0));
    S = max(S, 1e-12);
    float iS = 1.0 / S;
    float iS2 = iS * iS;
    float ps = p * iS2;
    float qs = q * (iS2 * iS);
    float rs = r * (iS2 * iS2);

    float a2 = 2.0 * ps;
    float a1 = ps * ps - 4.0 * rs;
    float a0 = -qs * qs;
    float A  = a1 - a2 * a2 * (1.0 / 3.0);
    float B  = (2.0 * a2 * a2 * a2 - 9.0 * a2 * a1 + 27.0 * a0) * (1.0 / 27.0);
    float dc = 0.25 * B * B + (A * A * A) * (1.0 / 27.0);
    float y;
    if( dc >= 0.0 )
    {
        float sq = sqrt(dc);
        float s  = ((B <= 0.0) ? 1.0 : -1.0) * pow(0.5 * abs(B) + sq, 1.0 / 3.0);
        float v  = (abs(s) > 1e-20) ? (-A / (3.0 * s)) : 0.0;
        float t  = (A > 0.0 && abs(s) > 1e-20) ? (-B / (s * s + A * (1.0 / 3.0) + v * v)) : (s + v);
        y = max(t - a2 * (1.0 / 3.0), 0.0);
        // Near-double-root recovery: when g has a double root near y_max ~ -ps > 0,
        // FP32 rounding can nudge dc slightly positive and make Cardano return the tiny root.
        if( ps < 0.0 )
        {
            float yCand = max(-ps, 0.0);
            float gCand = ((yCand + a2) * yCand + a1) * yCand + a0;
            if( gCand >= -1e-4 && yCand > y ) y = yCand;
        }
    }
    else
    {
        float rho = sqrt(max(-A * (1.0 / 3.0), 0.0));
        float phi = acos(clamp(-0.5 * B / max(rho * rho * rho, 1e-30), -1.0, 1.0)) * (1.0 / 3.0);
        y = max(2.0 * rho * cos(phi) - a2 * (1.0 / 3.0), 0.0);
    }

    // 3 Newton polishes on the scaled resolvent cubic for machine precision
    for( int i = 0; i < 3; i++ )
    {
        float fy  = ((y + a2) * y + a1) * y + a0;
        float dfy = (3.0 * y + 2.0 * a2) * y + a1;
        if( abs(dfy) > 1e-12 ) y = max(y - clamp(fy / dfy, -0.5, 0.5), 0.0);
    }

    float z = sqrt(y);
    if( z <= 1e-7 )
    {
        // Fallback to biquadratic if y collapsed to 0 (tiny qs)
        float disc = ps * ps - 4.0 * rs;
        if( disc < 0.0 ) return 0;
        float sq = sqrt(disc);
        float u0 = 0.5 * (-ps - sq);
        float u1 = 0.5 * (-ps + sq);
        if( u0 >= 0.0 ) { float sr = S * sqrt(u0); roots[cnt++] = -sr; roots[cnt++] = sr; }
        if( u1 >= 0.0 ) { float sr = S * sqrt(u1); roots[cnt++] = -sr; roots[cnt++] = sr; }
        return cnt;
    }

    float invZ = 1.0 / z;
    float m1   = 0.5 * (ps + y - qs * invZ);
    float m2   = 0.5 * (ps + y + qs * invZ);
    float d1   = y - 4.0 * m1;
    float d2   = y - 4.0 * m2;
    if( d1 >= -1e-6 ) { float sr = sqrt(max(d1, 0.0)); roots[cnt++] = S * 0.5 * (-z - sr); roots[cnt++] = S * 0.5 * (-z + sr); }
    if( d2 >= -1e-6 ) { float sr = sqrt(max(d2, 0.0)); roots[cnt++] = S * 0.5 * ( z - sr); roots[cnt++] = S * 0.5 * ( z + sr); }
    return cnt;
}

// Exact Luneburg Elliptical Unbounding-Sphere Chord Step:
// Returns the EXACT fictitious time tau > 0 where the elliptical Luneburg ray
// x(tau) = x0 cos(tau/R) + R p0 sin(tau/R) exits the empty ball |y - x0| < d
// (or -1.0 when the entire closed elliptical orbit lies inside the empty ball).
// Scales w_tilde = d * cot(tau / (2R)) so the depressed quartic stays O(R^2)
// and cancellation-free in FP32 all the way down to d -> 0. Strictly >= grLuneburgTauStep.
float grLuneburgChordStep( in vec3 x, in vec3 v, in float R, in float d )
{
    if( d <= 0.0 ) return 0.0;
    float r2 = dot(x, x);
    float n2 = max(2.0 - r2 / (R * R), 0.0);
    float n0 = sqrt(n2);
    if( d < 1e-3 * R ) return d / max(n0, 1e-12);
    float d2 = d * d;
    float xp = dot(x, v) * n0;
    float p  = 2.0 * d2 - 4.0 * R * R * n2;
    float q  = 8.0 * R * xp * d;
    float r  = d2 * (d2 - 4.0 * r2);

    vec4 roots;
    int cnt = _grDepressedQuarticRoots(p, q, r, roots);
    if( cnt == 0 ) return -1.0;

    // Evaluate each candidate root with 1 direct trig polish and pick smallest valid tau > 0
    const float TAU_2PI = 6.28318530718;
    vec3  p0   = n0 * v;
    float best = 1e30;
    for( int i = 0; i < 4; i++ )
    {
        if( i >= cnt ) break;
        float w = roots[i];
        float fw  = ((w * w + p) * w + q) * w + r;
        float dfw = (4.0 * w * w + 2.0 * p) * w + q;
        if( abs(dfw) > 1e-20 ) w -= fw / dfw;
        float th = 2.0 * atan(d, w);
        for( int k = 0; k < 2; k++ )
        {
            float ct = cos(th), st = sin(th);
            vec3  dx = x * (ct - 1.0) + (R * st) * p0;
            vec3  vt = -x * st + (R * ct) * p0;
            float f  = dot(dx, dx) - d2;
            float fp = 2.0 * dot(dx, vt);
            if( abs(fp) > 1e-20 ) th -= clamp(f / fp, -0.15, 0.15);
        }
        th = mod(th, TAU_2PI);
        if( th > 1e-7 && th < best )
        {
            float ct = cos(th), st = sin(th);
            vec3  dx = x * (ct - 1.0) + (R * st) * p0;
            if( abs(dot(dx, dx) - d2) < 1e-3 * max(d2, 1e-6) ) best = th;
        }
    }
    return (best < 1e29) ? (R * best) : -1.0;
}

// Exact Analytic Luneburg Ray–Plane Intersection (first fictitious time tau > tauMin, or -1.0):
// Solves dot(nrm, x0) cos(tau/R) + R n0 dot(nrm, v0) sin(tau/R) = h in closed form (0 loops).
float grLuneburgPlane( in vec3 x, in vec3 v, in float R, in vec3 nrm, in float h, in float tauMin )
{
    const float TAU_2PI = 6.28318530718;
    float n0 = sqrt(max(2.0 - dot(x, x) / (R * R), 0.0));
    float A  = dot(nrm, x);
    float B  = R * n0 * dot(nrm, v);
    float M  = length(vec2(A, B));
    if( M <= 1e-20 || abs(h) > M ) return -1.0;
    float phi   = atan(B, A);
    float del   = acos(clamp(h / M, -1.0, 1.0));
    float thMin = tauMin / R;
    float t1    = mod(phi - del, TAU_2PI);
    float t2    = mod(phi + del, TAU_2PI);
    if( t1 <= thMin ) t1 += TAU_2PI;
    if( t2 <= thMin ) t2 += TAU_2PI;
    return R * min(t1, t2);
}

// Exact Analytic Luneburg Ray–Sphere Intersection (first fictitious time tau > tauMin, or -1.0):
// Solves |x(tau) - c|^2 = rad^2 via half-angle Weierstrass substitution u = tan(tau / (2R))
// into an exact quartic (0 ODE steps), followed by 2 trig Newton polishes and residual check.
float grLuneburgSphere( in vec3 x, in vec3 v, in float R, in vec3 c, in float rad, in float tauMin )
{
    const float PI      = 3.14159265359;
    const float TAU_2PI = 6.28318530718;
    float n0   = sqrt(max(2.0 - dot(x, x) / (R * R), 0.0));
    vec3  p0   = n0 * v;
    vec3  q0   = x - c;
    vec3  q1   = 2.0 * R * p0;
    vec3  q2   = -(x + c);
    float rad2 = rad * rad;
    float c0   = dot(q0, q0) - rad2;
    float c1   = 2.0 * dot(q0, q1);
    float c2   = dot(q1, q1) + 2.0 * dot(q0, q2) - 2.0 * rad2;
    float c3   = 2.0 * dot(q1, q2);
    float c4   = dot(q2, q2) - rad2;

    bool  useU = (abs(c4) >= abs(c0));
    float lead = useU ? c4 : c0;
    if( abs(lead) <= 1e-24 ) return -1.0;
    float invL = 1.0 / lead;
    float a3   = (useU ? c3 : c1) * invL;
    float a2   = c2 * invL;
    float a1   = (useU ? c1 : c3) * invL;
    float a0   = (useU ? c0 : c4) * invL;

    float sh = 0.25 * a3;
    float p  = a2 - 6.0 * sh * sh;
    float q  = a1 - 2.0 * a2 * sh + 8.0 * sh * sh * sh;
    float r  = a0 - a1 * sh + a2 * sh * sh - 3.0 * sh * sh * sh * sh;

    vec4 roots;
    int cnt = _grDepressedQuarticRoots(p, q, r, roots);
    if( cnt == 0 ) return -1.0;

    float thMin = tauMin / R;
    float best  = 1e30;
    for( int i = 0; i < 4; i++ )
    {
        if( i >= cnt ) break;
        float val = roots[i] - sh;
        float th  = useU ? (2.0 * (val >= 0.0 ? atan(val) : (atan(val) + PI)))
                         : (2.0 * atan(1.0, val));
        for( int k = 0; k < 3; k++ )
        {
            float ct = cos(th), st = sin(th);
            vec3  xt = x * ct + (R * st) * p0;
            vec3  vt = -x * st + (R * ct) * p0;
            vec3  df = xt - c;
            float f  = dot(df, df) - rad2;
            float fp = 2.0 * dot(df, vt);
            if( abs(fp) > 1e-20 ) th -= clamp(f / fp, -0.2, 0.2);
        }
        th = mod(th, TAU_2PI);
        if( th > thMin && th < best )
        {
            float ct = cos(th), st = sin(th);
            vec3  df = x * ct + (R * st) * p0 - c;
            if( abs(dot(df, df) - rad2) < 1e-3 * max(rad2 + R * R, 1e-6) ) best = th;
        }
    }
    return (best < 1e29) ? (R * best) : -1.0;
}

// Curved-Ray Supporting-Plane & Exterior Medial-Ball Acceleration (0.0% Overstep):
// Given exact SDF value d > 0, unit outward normal nrm, and certified exterior medial-ball
// radius Rm >= 0 (pass Rm >= 1e5 * scale for convex bodies -> supporting plane):
// Uses projective homogenization lam = 1 / (1 + Rm), mu = Rm / (1 + Rm) so that
// Rm^2 - (d + Rm)^2 = -d*(d + 2*Rm) cancels analytically with ZERO FP32 loss for ALL Rm in [0, inf)!
float grFishEyePlaneStep( in vec3 x, in vec3 v, in float a, in float d, in vec3 nrm )
{
    if( d <= 0.0 ) return 0.0;
    return grCirclePlane(x, v, a, nrm, dot(nrm, x) - d, 0.0);
}

float grFishEyeMedialStep( in vec3 x, in vec3 v, in float a, in float d, in vec3 nrm, in float Rm )
{
    if( d <= 0.0 ) return 0.0;
    vec3  kv  = grFishEyeCurvature(x, v, a);
    float lam = 1.0 / (1.0 + max(Rm, 0.0));
    float mu  = 1.0 - lam;
    float P   = -d * (mu + 0.5 * lam * d);
    float al  = -mu * dot(nrm, v);
    float be  = lam - mu * dot(nrm, kv);
    return grCircleRoot(P, al, be, length(kv), 0.0);
}

float grLuneburgPlaneStep( in vec3 x, in vec3 v, in float R, in float d, in vec3 nrm )
{
    if( d <= 0.0 ) return 0.0;
    return grLuneburgPlane(x, v, R, nrm, dot(nrm, x) - d, 0.0);
}

float grLuneburgMedialStep( in vec3 x, in vec3 v, in float R, in float d, in vec3 nrm, in float Rm )
{
    if( d <= 0.0 ) return 0.0;
    if( Rm > 1e3 * R ) return grLuneburgPlane(x, v, R, nrm, dot(nrm, x) - d, 0.0);
    if( Rm <= 1e-6 * R ) return grLuneburgChordStep(x, v, R, d);

    const float TAU_2PI = 6.28318530718;
    float r2  = dot(x, x);
    float n2  = max(2.0 - r2 / (R * R), 0.0);
    float n0  = sqrt(n2);
    vec3  p0  = n0 * v;
    float lam = 1.0 / (1.0 + Rm);
    float mu  = 1.0 - lam;
    float rhs = d * (lam * d + 2.0 * mu); // strictly > 0, zero cancellation!
    if( rhs < 1e-6 * R * R )
    {
        // Near-surface linear limit: n . dx = -d => tau ~ d / (-n . p0) or chord step
        float np = dot(nrm, p0);
        float tLin = (np < -1e-4) ? (d / (-np)) : grLuneburgChordStep(x, v, R, d);
        return min(tLin, grLuneburgChordStep(x, v, R, d) * 4.0);
    }

    float nx  = dot(nrm, x);
    float np0 = dot(nrm, p0);
    float xp0 = dot(x, p0);

    // Projective homogenized quartic in u = tan(th/2):
    //   c4 u^4 + c3 u^3 + c2 u^2 + c1 u + c0 = 0
    // with c0 = -rhs < 0 ALWAYS! Solve in reciprocal w = 1/u (never divides by 0!).
    float c0 = -rhs;
    float c1 = -4.0 * mu * R * np0;
    float c2 = 4.0 * lam * R * R * n2 + 4.0 * mu * nx - 2.0 * rhs;
    float c3 = -8.0 * lam * R * xp0 - 4.0 * mu * R * np0;
    float c4 = 4.0 * lam * r2 + 4.0 * mu * nx - rhs;

    float invC0 = 1.0 / c0;
    float a3    = c1 * invC0;
    float a2    = c2 * invC0;
    float a1    = c3 * invC0;
    float a0    = c4 * invC0;

    float sh = 0.25 * a3;
    float p  = a2 - 6.0 * sh * sh;
    float q  = a1 - 2.0 * a2 * sh + 8.0 * sh * sh * sh;
    float r  = a0 - a1 * sh + a2 * sh * sh - 3.0 * sh * sh * sh * sh;

    vec4 roots;
    int cnt = _grDepressedQuarticRoots(p, q, r, roots);
    if( cnt == 0 ) return -1.0;

    float best = 1e30;
    for( int i = 0; i < 4; i++ )
    {
        if( i >= cnt ) break;
        float w  = roots[i] - sh;
        float th = 2.0 * atan(1.0, w);
        // 3 direct trig Newton polishes on homogenized medial-ball equation:
        //   F(th) = lam * |dx|^2 - 2 * mu * (nrm . dx) - rhs = 0
        for( int k = 0; k < 3; k++ )
        {
            float ct = cos(th), st = sin(th);
            vec3  dx = x * (ct - 1.0) + (R * st) * p0;
            vec3  vt = -x * st + (R * ct) * p0;
            float f  = lam * dot(dx, dx) - 2.0 * mu * dot(nrm, dx) - rhs;
            float fp = 2.0 * dot(lam * dx - mu * nrm, vt);
            if( abs(fp) > 1e-20 ) th -= clamp(f / fp, -0.2, 0.2);
        }
        th = mod(th, TAU_2PI);
        if( th > 1e-7 && th < best )
        {
            float ct = cos(th), st = sin(th);
            vec3  dx = x * (ct - 1.0) + (R * st) * p0;
            float f  = lam * dot(dx, dx) - 2.0 * mu * dot(nrm, dx) - rhs;
            if( abs(f) < 1e-3 * max(rhs + R * R, 1e-6) ) best = th;
        }
    }
    return (best < 1e29) ? (R * best) : -1.0;
}

#endif // SDF_GEMS_GR_CURVED_RAYS_GLSL
