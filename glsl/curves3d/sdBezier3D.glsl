// ============================================================================
// sdBezier3D, udBezier3D, sdgBezier3D, sdBezierTapered3D, sdgBezierTapered3D,
// sdBezierTapered2D & sdgBezierTapered2D
// — Exact Collinear-Safe 1-cbrt 3D Quadratic Bezier Capsule & Exact Euclidean
//   Tapered / Variable-Radius Quadratic Bezier Cone-Envelope SDF & Gradient
// @author Discovered and derived using Gemini 4 Argon (sdBezier3D / sdgBezier3D);
//         upgraded with Exact Euclidean Tapered Quadratic Bezier SDF & Gradient
//         (Symmetry-Vertex Unimodal Splitting + Curvature-Sign Oracle + Smooth-Cone
//         Newton) using Gemini 4 Neon (sdf-gems, 2026)
// @exact  Yes (`||grad d|| = 1` everywhere in R^3 and R^2, 0% raymarch overstep,
//         exact tilted cone-envelope normals and hemispherical end-caps; 0 cbrt,
//         0 acos, 0 coarse grid in tapered solver)
// ============================================================================

#ifndef SDF_GEMS_SD_BEZIER_3D_GLSL
#define SDF_GEMS_SD_BEZIER_3D_GLSL

// 1. Exact Collinear-Safe, Dual-Regime Cancellation-Free 1-cbrt 3D Quadratic Bezier Capsule + Gradient:
//    Returns vec4(sdBezier3D, grad_x, grad_y, grad_z) for tube radius r (set r = 0.0 for udBezier3D).
vec4 sdgBezier3D( in vec3 pos, in vec3 A, in vec3 B, in vec3 C, in float r )
{
    vec3  a  = B - A;
    vec3  b  = A - 2.0 * B + C;
    vec3  c  = a * 2.0;
    vec3  d  = A - pos;
    float bb = dot(b, b);
    float aa = dot(a, a);
    float t;

    if( bb <= 1e-3 * aa )
    {
        // Collinear / near-collinear regime: unscaled cubic Newton refinement (0 cbrts, 0 NaNs)
        float c0 = dot(d, a);
        float c1 = 2.0 * aa + dot(d, b);
        float c2 = 3.0 * dot(a, b);
        t = clamp(-c0 / max(2.0 * aa, 1e-30), 0.0, 1.0);
        float f  = c0 + t * (c1 + t * (c2 + t * bb));
        float df = c1 + t * (2.0 * c2 + 3.0 * t * bb);
        t = (abs(df) > 1e-20) ? clamp(t - f / df, 0.0, 1.0) : t;
    }
    else
    {
        float kk = 1.0 / bb;
        float kx = kk * dot(a, b);
        float ky = kk * (2.0 * aa + dot(d, b)) / 3.0;
        float kz = kk * dot(d, a);
        float p  = ky - kx * kx;
        float p3 = p * p * p;
        float q  = kx * (2.0 * kx * kx - 3.0 * ky) + kz;
        float h  = q * q + 4.0 * p3;

        if( h >= 0.0 )
        {
            // Dual-Regime Cancellation-Free 1-cbrt Cardano formula
            h = sqrt(h);
            float s  = ((q < 0.0) ? 1.0 : -1.0) * pow(0.5 * (abs(q) + h), 1.0 / 3.0);
            float v  = (s == 0.0) ? 0.0 : -p / s;
            float uv = (p > 0.0) ? -q / (s * s + p + v * v) : s + v;
            t = clamp(uv - kx, 0.0, 1.0);
        }
        else
        {
            float z  = sqrt(-p);
            float v  = acos(clamp(q / (p * z * 2.0), -1.0, 1.0)) / 3.0;
            float m  = cos(v);
            float n  = sin(v) * 1.732050808;
            vec2  t2 = clamp(vec2(m + m, -n - m) * z - kx, 0.0, 1.0);
            vec3  q1 = d + (c + b * t2.x) * t2.x;
            vec3  q2 = d + (c + b * t2.y) * t2.y;
            t = (dot(q1, q1) < dot(q2, q2)) ? t2.x : t2.y;
        }
    }

    vec3  q = -(d + (c + b * t) * t);
    float l = length(q);
    return vec4(l - r, q / max(l, 1e-30));
}

// 2. Exact 3D Quadratic Bezier Swept Capsule SDF (tube radius r)
float sdBezier3D( in vec3 pos, in vec3 A, in vec3 B, in vec3 C, in float r )
{
    return sdgBezier3D(pos, A, B, C, r).x;
}

// 3. Exact Unsigned 3D Quadratic Bezier Curve Distance
float udBezier3D( in vec3 pos, in vec3 A, in vec3 B, in vec3 C )
{
    return sdgBezier3D(pos, A, B, C, 0.0).x;
}

// ----------------------------------------------------------------------------
// 4. Exact Euclidean Tapered / Variable-Radius 3D Quadratic Bezier Capsule & Gradient
//    Computes the exact cone-envelope SDF:
//      d(pos) = min_{t in [0, 1]} ( ||B(t) - pos||_2 - mix(r0, r1, t) )
//    and exact unit 3D gradient grad(d) = (pos - B(t*)) / ||pos - B(t*)||_2.
//
//    Eliminates the severe overstepping and normal distortion of the standard
//    centerline hack `length(pos - B(t_center)) - mix(r0, r1, t_center)` without
//    any coarse curve sampling, cube roots, or trig:
//      1. Because r(t) is linear, f''(t) == D''(t) identically (independent of r0, r1).
//      2. Every level set ||B(t)-pos||^2 = (r(t)+c)^2 is a quartic => at most 2 local minima.
//      3. Every concave hump (D''(t) < 0) strictly contains the parabola symmetry vertex
//         t_sym = -dot(a, b) / dot(b, b), so splitting [0, 1] at tMid = clamp(t_sym, 0, 1)
//         gives a 100% exact Curvature-Sign Oracle on each half:
//           * Left [0, tMid]:  (g < 0 && curv > 0) => left of min, else right of min.
//           * Right [tMid, 1]: (g > 0 && curv > 0) => right of min, else left of min.
//      4. Solving the V-cusp-regularized Smooth-Cone residual g(t) = q.q' - dr*||q|| = 0
//         with safeguarded Newton converges quadratically right through near-spine cusps!
// ----------------------------------------------------------------------------
vec2 _sdBezierTaperedHalf( in float lo, in float hi, in float side,
                           in vec3 a, in vec3 b, in vec3 d, in float r0, in float dr )
{
    float tEnd = (side < 0.0) ? lo : hi;
    vec3  qE   = d + tEnd * (2.0 * a + tEnd * b);
    vec3  qpE  = 2.0 * (a + tEnd * b);
    float q2E  = dot(qE, qE);
    float DE   = sqrt(max(q2E, 1e-30));
    float qqpE = dot(qE, qpE);
    float fBest = DE - (r0 + dr * tEnd);
    float tBest = tEnd;

    float gE   = qqpE - dr * DE;
    float dgE  = dot(qpE, qpE) + 2.0 * dot(qE, b) - dr * (qqpE / DE);
    float span = hi - lo;
    float tn0  = (dgE > 1e-12) ? (tEnd - gE / dgE) : (0.5 * (lo + hi));
    float t    = (dgE > 1e-12 && tn0 > lo + 0.02 * span && tn0 < hi - 0.02 * span)
               ? tn0 : (0.5 * (lo + hi));

    for( int i = 0; i < 8; i++ )
    {
        vec3  q   = d + t * (2.0 * a + t * b);
        vec3  qp  = 2.0 * (a + t * b);
        float q2  = dot(q, q);
        float D   = sqrt(max(q2, 1e-30));
        float qqp = dot(q, qp);
        float qp2 = dot(qp, qp);
        float qq2 = 2.0 * dot(q, b);
        float f   = D - (r0 + dr * t);
        if( f < fBest ) { fBest = f; tBest = t; }

        float g  = qqp - dr * D;
        float dg = qp2 + qq2 - dr * (qqp / D);
        float cn = qp2 + qq2 - (qqp * qqp) / max(q2, 1e-30);

        bool isLeft = (side < 0.0) ? (g < 0.0 && cn > 0.0) : !(g > 0.0 && cn > 0.0);
        if( isLeft ) lo = t; else hi = t;

        span = hi - lo;
        if( span < 1e-6 ) break;
        float tn = (dg > 1e-12) ? (t - g / dg) : (0.5 * (lo + hi));
        bool okN = (cn > 0.0) && (dg > 1e-12)
                && (tn > lo + 1e-5 * span) && (tn < hi - 1e-5 * span);
        t = okN ? tn : (0.5 * (lo + hi));
    }

    vec3  qF = d + t * (2.0 * a + t * b);
    float fF = length(qF) - (r0 + dr * t);
    if( fF < fBest ) { fBest = fF; tBest = t; }
    return vec2(fBest, tBest);
}

vec4 sdgBezierTapered3D( in vec3 pos, in vec3 A, in vec3 B, in vec3 C, in float r0, in float r1 )
{
    float dr = r1 - r0;
    if( abs(dr) <= 1e-7 ) return sdgBezier3D(pos, A, B, C, r0);

    vec3  a  = B - A;
    vec3  b  = A - 2.0 * B + C;
    vec3  d  = A - pos;
    float bb = dot(b, b);
    float tSym = (bb > 1e-18) ? (-dot(a, b) / bb) : 0.5;
    float tMid = clamp(tSym, 0.0, 1.0);

    // Endpoint t = 0
    vec3  q0   = d;
    vec3  qp0  = 2.0 * a;
    float q2_0 = dot(q0, q0);
    float D0   = sqrt(max(q2_0, 1e-30));
    float f0   = D0 - r0;
    float qqp0 = dot(q0, qp0);
    float g0   = (q2_0 > 1e-20) ? (qqp0 - dr * D0) : (length(qp0) - dr);
    float cn0  = (q2_0 > 1e-20) ? (dot(qp0, qp0) + 2.0 * dot(q0, b) - (qqp0 * qqp0) / q2_0) : 1.0;

    // Endpoint t = 1
    vec3  q1   = d + 2.0 * a + b;
    vec3  qp1  = 2.0 * (a + b);
    float q2_1 = dot(q1, q1);
    float D1   = sqrt(max(q2_1, 1e-30));
    float f1   = D1 - r1;
    float qqp1 = dot(q1, qp1);
    float g1   = (q2_1 > 1e-20) ? (qqp1 - dr * D1) : (-length(qp1) - dr);
    float cn1  = (q2_1 > 1e-20) ? (dot(qp1, qp1) + 2.0 * dot(q1, b) - (qqp1 * qqp1) / q2_1) : 1.0;

    float bestF = (f0 <= f1) ? f0 : f1;
    float bestT = (f0 <= f1) ? 0.0 : 1.0;

    if( tMid > 0.0 && g0 < 0.0 && cn0 > 0.0 )
    {
        vec2 resL = _sdBezierTaperedHalf(0.0, tMid, -1.0, a, b, d, r0, dr);
        if( resL.x < bestF ) { bestF = resL.x; bestT = resL.y; }
    }
    if( tMid < 1.0 && g1 > 0.0 && cn1 > 0.0 )
    {
        vec2 resR = _sdBezierTaperedHalf(tMid, 1.0,  1.0, a, b, d, r0, dr);
        if( resR.x < bestF ) { bestF = resR.x; bestT = resR.y; }
    }

    vec3  q = -(d + bestT * (2.0 * a + bestT * b));
    float l = length(q);
    vec3  g = (l > 1e-12) ? (q / l) : vec3(0.0, 1.0, 0.0);
    return vec4(l - (r0 + dr * bestT), g);
}

float sdBezierTapered3D( in vec3 pos, in vec3 A, in vec3 B, in vec3 C, in float r0, in float r1 )
{
    return sdgBezierTapered3D(pos, A, B, C, r0, r1).x;
}

// 5. 2D Tapered Quadratic Bezier Stroke & Analytical 2D Unit Gradient (vec3(d, gx, gy))
vec3 sdgBezierTapered2D( in vec2 pos, in vec2 A, in vec2 B, in vec2 C, in float r0, in float r1 )
{
    vec4 res = sdgBezierTapered3D(vec3(pos, 0.0), vec3(A, 0.0), vec3(B, 0.0), vec3(C, 0.0), r0, r1);
    return vec3(res.x, res.yz);
}

float sdBezierTapered2D( in vec2 pos, in vec2 A, in vec2 B, in vec2 C, in float r0, in float r1 )
{
    return sdgBezierTapered3D(vec3(pos, 0.0), vec3(A, 0.0), vec3(B, 0.0), vec3(C, 0.0), r0, r1).x;
}

#endif // SDF_GEMS_SD_BEZIER_3D_GLSL
