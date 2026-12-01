# 10. Ray Space, Wavefronts & Accelerated Tracing

[**← Back to Main `sdf-gems` README**](../../README.md) · **GLSL Headers**: [`glsl/optics/`](../../glsl/optics/) (7 headers)

Non-standard raymarching and optical geometry: marching-free ray-clearance fields, finite-speed-of-light retarded tracing, closed-form curved rays in gradient-index media, cached convex Lipschitz bounds, Fermat–Snell refracted wavefronts, Legendrian swallowtail caustics, and integrable billiard porisms.

## Contents

- **Ray-Space Clearance, Relativistic / GRIN Tracing & Cached Bounds** (4)
- **Refracted Wavefronts, Legendrian Caustics & Dynamical Billiards** (3)

## Ray-Space Clearance, Relativistic / GRIN Tracing & Cached Bounds

| Preview | Function | Summary |
| :---: | :--- | :--- |
| <img src="../images/optics/rcPrimitives.png" width="96"> | [**`rcPrimitives`**](rcPrimitives.md)<br>[`glsl`](../../glsl/optics/rcPrimitives.glsl) · **Exact** (torus iterative) | **Also**: `rcSphere`, `rcCapsule`, `rcRoundCone`, `rcBox`, `rcRoundBox`, `rcTorus`, `rcSphereCone`, `rcPlaneCone`, `rcCapsuleCone`, `rcRoundConeCone`, `rcBoxCone`, `rcRoundBoxCone`, `rcSoftShadow`, `rcPenumbra`. Ray-clearance fields `vec2(C, t*)` and **exact 0-loop closed-form signed angular cone-clearance** $`\min_t d/t`$ via Envelope & Reciprocal-Distance Projective Cone Duality ($`w=1/t`$) for plane, sphere, capsule, **tapered round cone** (`MAE 0.000012` vs 1024-step ref, `0` march steps vs `26.4`), box, and rounded box |
| <img src="../images/optics/stRetardedTrace.png" width="96"> | [**`stRetardedTrace`**](stRetardedTrace.md)<br>[`glsl`](../../glsl/optics/stRetardedTrace.glsl) · **Exact** (uniform motion) / Certified bound | **Also**: `stLorentzToRest`, `stDoppler`, `stRetardedStep2`, `stRotatingStep`, `stOscillatingChordStep`, `stOscillatingConvexStep`, `stRotatingChordStep`, `stRotatingConvexStep`, `stGalileanAim`. Retarded-time sphere tracing with a finite speed of light: exact Galilean/Lorentz rest-frame trace plus frequency/spin-independent chord-saturated and concave-secant convex supporting-plane steps (`2.36x–14.9x` fewer steps, `0` hit diff) |
| <img src="../images/optics/grCurvedRays.png" width="96"> | [**`grCurvedRays`**](grCurvedRays.md)<br>[`glsl`](../../glsl/optics/grCurvedRays.glsl) · **Exact** paths / Certified march | **Also**: `grFishEyeAdvance`, `grLuneburgAdvance`, `grCircleSphere`, `grCirclePlane`, `grLuneburgChordStep`, `grLuneburgPlane`, `grLuneburgSphere`, `grFishEyeMedialStep`, `grLuneburgMedialStep`. Closed-form curved rays in Maxwell fish-eye (circles) and Luneburg (ellipse arcs) media, Weierstrass-quartic Luneburg chord-stepping & analytic plane/sphere hits, and projective curved-ray medial-ball/plane acceleration (`2.95×–3.19×` fewer steps, `0.00%` overstep) |
| <img src="../images/optics/lcBounds.png" width="96"> | [**`lcBounds`**](lcBounds.md)<br>[`glsl`](../../glsl/optics/lcBounds.glsl) · Certified bounds (convex-only where stated) | **Also**: `lcLower`, `lcLowerBallUnion`, `lcUpperBallUnion`, `lcUpperClosest`, `lcLowerConvex`, `lcLowerConvexWedge`, `lcUpperConvexTriangles`, `lcIntervalTight`, `lcIntervalConvexTight`, `lcRayStepConvex`, `lcRaySpanConvex`, `lcRaySkip`. Two-sided cached SDF bounds: pairwise empty-ball union radical-circle bounds that strictly beat McShane–Whitney from values alone on any closed set (`0` violations), Self-Certifying Dual-Gram convex wedges & trihedral cones (`<= 4.77e-7` viol, `-17%` to `-43%` interval width), triangle-hull upper bounds, and 2.6–2.9x faster convex half-space ray marching |

## Refracted Wavefronts, Legendrian Caustics & Dynamical Billiards

| Preview | Function | Summary |
| :---: | :--- | :--- |
| <img src="../images/optics/fmRefractedWavefront.png" width="96"> | [**`fmRefractedWavefront`**](fmRefractedWavefront.md)<br>[`glsl`](../../glsl/optics/fmRefractedWavefront.glsl) · **Exact** | **Also**: `fmgRefractedWavefront`, `fmRefractedLens`, `fmgRefractedLens`. Exact Euclidean SDF and analytical gradient of non-paraxial Snell-refracted optical wavefronts $`(T(\mathbf{p}) - t_0)/n_2`$ via the Envelope Theorem ($`\Vert\nabla d\Vert \equiv 1`$), 0-iteration aperture rim Voronoi cone, and 1-`inversesqrt` Halley solver |
| <img src="../images/optics/ctLegendrianWavefront.png" width="96"> | [**`ctLegendrianWavefront`**](ctLegendrianWavefront.md)<br>[`glsl`](../../glsl/optics/ctLegendrianWavefront.glsl) · **Exact** | **Also**: `ctParabolaMultiSDF2D`, `ctParabolaWavefront2D`, `ctEllipseWavefront2D`, `sdSwallowtailPocket2D`, `sdSwallowtailWavefront3D`, `sdSemiCubicalEvolute2D`, `sdParaboloidCaustic3D`. Multi-valued Legendrian wavefront sheets $`(d_1 \le d_2 \le d_3)`$ past the medial shock, Huygens cusp stationarity, Arnold $`A_3`$ swallowtail pockets, and Darboux-convex evolute caustics |
| <img src="../images/optics/biPonceletCaustic.png" width="96"> | [**`biPonceletCaustic`**](biPonceletCaustic.md)<br>[`glsl`](../../glsl/optics/biPonceletCaustic.glsl) · **Exact** (exterior) / Bound | **Also**: `biEllipseCausticParam`, `biEllipsoidCaustics`, `sdPonceletTriangle2D`, `sdPonceletPolygon2D`, `sdWhisperingGallery3D`, `sdConfocalWaveguide3D`. Jacobi-Chasles confocal billiard caustic invariants, 0-trig Cayley Poncelet porism closed polygons ($`N=3,4,6`$ with invariant perimeter $`L_N`$), and 2-`sqrt` 1-Lipschitz confocal whispering-gallery waveguides |
