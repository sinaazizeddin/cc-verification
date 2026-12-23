# What the exact computation establishes

## 1. Domain and triple mass

For ordered edge distances, with signs kept on their edges, the domain is

- `0 <= x1 <= x2 <= x3 <= 1`;
- `x3 <= x1 + x2`;
- `max(0, 1-x1-x2) <= Y <= 1-x3`.

These are precisely the feasible three-node fractional-cover data. Give
weight `Y` to the triple, `1-xe-Y` to each pair, and `xf+xg-1+Y` to the
singleton at the common endpoint of edges f and g. Their nonnegativity and
unit covering constraints give the domain.

The residual is affine in Y, so checking both endpoints suffices. The two
signs give eight possible sign sequences when the distances are sorted.

## 2. Formula correspondence

In `checks/verify_local.py`:

- `edge` implements b, b', mu, alpha, beta, rho, t, s, and M for one edge.
- `pair` implements exactly the degenerate residual P(e)/2.
- `polynomials` implements D*P(T), where D is the product of all short
  positive distances. D is positive when those distances are positive.
- `passes` gives an exact sufficient test for the polynomial lower bound
  to be nonnegative throughout a tetrahedron.
- `verify_pairs` checks the five closed sign/branch intervals.
- `run` checks all eight sign orders and both Y endpoints.

The constants match the current appendix. Some algebraically equivalent
forms are used in the code, including `beta = 6*x*a` on short positive
edges. This equals `3*x*(1-2*x)` there.

## 3. Rational subdivision

The functions have positive-edge breakpoints 1/2 and 5/6 and a negative-edge
breakpoint 12/13. The partition also splits at x1+x2=1 to fix the lower Y
endpoint. For +++ with a short smallest edge, additional cuts use

- `50*(x3-x2) = 23*x1`;
- `x1+x3 = 1`, when needed;
- `x2+x3 = 1`, when needed.

Every resulting convex cell is an intersection of rational half-spaces.
`triangulate` enumerates vertices by intersections of three bounding planes
and cones from the lexicographically first vertex to nonincident facets.
Facets are triangulated by the same rule.

The half-space cases cover the sorted domain. The code also checks that
the tetrahedron volumes sum to 1/12 for each sign order. This volume
identity is a consistency check on the construction, not a stand-alone
proof of coverage.

If a coefficient test fails, the tetrahedron is barycentrically subdivided
into 24 children, using every order of its four vertices. Each child has
1/24 of its parent's volume. The code checks this identity and permits at
most two subdivision levels. An unresolved test raises an error.

## 4. Polynomial lower bounds

After clearing D, the residual is represented as

`base + sum min(0, Li) + sum max(0, Uj)`.

This includes the capped move terms, the mixed short/long joint-inclusion
term, and the threshold-variance minimum. The reduction uses the budget
bounds 0 <= b <= 2 and the feasible membership probabilities stated in the
paper.

On a tetrahedron substitute `x = sum qi*vi`, with qi nonnegative and
`sum qi = 1`. Homogenize every term to degree 11 by powers of `sum qi`.
The coefficients are integers over one positive integer denominator.

For every minimum, taking the negative part of each coefficient gives a
polynomial lower bound for either branch when qi >= 0. For every maximum,
either branch is a lower bound. The code tries the available maximum-branch
choices and accepts if one choice makes all coefficients of the resulting
lower bound nonnegative. Nonnegative coefficients therefore establish
nonnegativity for every point of the tetrahedron. This is a sufficient
certificate, not a necessary test for nonnegativity.

The pair calculation uses the analogous homogeneous coefficient test on
a one-dimensional interval, at its own polynomial degree.

## 5. Boundaries

A positive distance can occur in a denominator in H. The cleared
polynomial test alone cannot recover the unscaled inequality at zero.
Use the appendix's limiting argument instead.

If x1=0<x2, feasibility forces x2=x3 and Y=1-x3. Replace x1 by epsilon>0
and keep the other values fixed. If that first edge is positive, its move
numerator is exactly zero because x2=x3. If all distances vanish, take
three equal positive distances epsilon and Y=1-epsilon. In each case the
uncleared expressions converge to their specified boundary values.

The branches agree at 1/2 because s=1 and rho=0 there. The functions also
match at 5/6, and the squared correction vanishes at 12/13. Polynomial
checks on closed cells therefore cover the function breakpoints. The
five pair intervals include their endpoints directly.

## 6. Expected result

The current parameter set has:

- 5 pair-interval checks;
- 297 initial tetrahedra and 594 initial endpoint tests;
- 586 accepted tests at depth 0, 189 at depth 1, and 72 at depth 2;
- 847 accepted leaves in total.

The table is grouped by sign order in `results/verification.txt`.
The symbolic audit output is in `results/identities.txt`.
No point grid, floating-point optimization, or numerical tolerance is used
in the positivity certification. Python's integer and Fraction arithmetic
is exact. This remains a computer-assisted mathematical verification,
not a formal proof checked in a proof assistant.
