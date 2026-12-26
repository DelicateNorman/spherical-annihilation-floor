# Audit and limits

## Model and literature

Checked the dynamical sign convention against Guo and Rein, arXiv:math-ph/0010031v2, Eqs. (1.1)–(1.2). Here increasing relative binding energy corresponds to decreasing conventional mechanical energy. The waterbag uses a sharp cutoff. The bounded distributions need not be differentiable. The virial argument uses stationarity along the collisionless flow. No assertion of time-dependent stability is made.

Compared the parallel-ray cylinder with Evans et al., arXiv:1604.05599v2, and the spherical virial argument with An and Evans, arXiv:1012.5180v1. The uncertainties in translating observed stellar data to halo profiles are discussed in arXiv:2609.20944v1. We searched for minimal annihilation signals, J-factor lower bounds, collisionless spherical equilibrium models, radial anisotropy, virial inequalities, Lane–Emden profiles and halo concentration. We did not locate a theorem or explicit earlier question covering this constrained aperture comparison. The search is limited.

Mass and bounding radius are inputs. The distribution is bounded and depends only on relative energy and squared angular momentum. A stellar contribution to the potential, rotation, a point mass, arbitrary velocity anisotropy and velocity-dependent annihilation all fall outside the model. The inequality is not a lower bound on a signal inferred from sky data without additional modeling.

## Derivation checks

- For isotropic distributions, the normalized integral iteration preserves decreasing mass ratios. A vacuum layer near the boundary is allowed, so decreasing ratios need not be strictly decreasing. The reference mass bounds the iterates and regularizes the fixed-point limit at zero.
- For the full sphere, separate velocity inequalities are needed for the two signs of the weight derivative. We checked the radial conditional moment, the directional average, the virial boundary terms and the first variation. The adjoint weight is assembled from two regular radial equations. Its terminal cancellation follows from the symmetric potential kernel.
- The quadratic remainder gives a dimensionless coefficient 0.966833330109414... below 0.97. Thus the published stability factor 0.03 has slack. That factor controls deviations of the spatial density in mean square. It does not quantify stability under time evolution.
- The anisotropic example has a strictly higher density at the center and just inside the edge. The latter implies a strictly smaller enclosed mass near the edge. The proof uses only strict bounds for these two density coefficients. The numerical projection of the example is larger than the waterbag in the sampled apertures. We have not proved this for all apertures for that example.

## Verification details

The interval run uses 430 primary steps, 253 cells for the interior inequalities plus two endpoint enclosures, and 254 steps for the mass-crossing example. The wrong inputs alter the comparison frequency, remainder tolerance, requested gap, adjoint coefficient, endpoint data or density normalization. The checker rejects all seven. This supplies tests of individual certificate conditions and does not mechanically check every line of analysis.

A separate integration using an adaptive high-order initial-value solver gave R ≈ 3.65375373621912, J ≈ 0.59459312135456 and the anisotropic coefficient D_e/A_e^(3/2) ≈ 0.9409063263. The companion boundary-value implementation instead treats each first zero as an unknown parameter. It checks the two physical masses to 10⁻⁸ and compares a direct projection against integration of the excluded band to 5×10⁻⁹ absolute error. These independent computations are diagnostics. Only the interval bounds and analytic estimates enter the theorems.

A separate pass checked the analytic proof and the interval strategy. The comparison operator's domain was made explicit and the two scalar checks were included in the final program.
