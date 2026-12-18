"""A test of checks/vcm_equations.py with the linear examples of Hegde et al. (arXiv 1701.04695v3).

Section 4.2 (eq. 4.6) and appendix C (eq. C.1) give one parameter x and two constraints,
    1.5 x - 1 + alpha <= r_1 delta_1      and      -x - 1 <= r_2 delta_2,
thus the models are M_1(x) = 1.5 x + alpha and M_2(x) = -x, with upper bounds U = (1, 1) and no lower bounds.
The paper gives these optimal relaxations:
  - r = (1, 1), alpha = 4 (figure 4, left): delta* = (0, 1). The VCM relaxes the second constraint, although the
    error is in the first constraint.
  - r = (1, 1), alpha = 6 (figure 4, right): delta* = (0, 7/3).
  - r = (2, 1), alpha = 4 (appendix C, figure 13): delta* = (0.75, 0).
The values 1 and 7/3 come from the figure and from the algebra of the example, not from a printed number. The test
also checks that a null coefficient keeps its constraint: with r = (0, 1), only delta_2 can change.
run (from k_ranges): python -m checks.check_vcm_equations
"""
import numpy as np

from checks.vcm_equations import vector_consistency_measure

TOLERANCE = 1e-8


def linear_example(alpha, r):
    """Return the solution of eq. 4.9 for the linear example with error alpha and coefficients r."""
    return vector_consistency_measure(
        c=[alpha, 0.0], G=[[1.5], [-1.0]], L=[-np.inf, -np.inf], U=[1.0, 1.0], R_L=[0.0, 0.0], R_U=r,
        l=[-np.inf], u=[np.inf], r_l=[0.0], r_u=[0.0])


def main():
    cases = [((4.0, [1.0, 1.0]), [0.0, 1.0], "figure 4, alpha = 4"),
             ((6.0, [1.0, 1.0]), [0.0, 7.0 / 3.0], "figure 4, alpha = 6"),
             ((4.0, [2.0, 1.0]), [0.75, 0.0], "appendix C, r = (2, 1)"),
             ((4.0, [0.0, 1.0]), [0.0, 1.0], "null coefficient on the first constraint")]
    for (alpha, r), expected, name in cases:
        result = linear_example(alpha, r)
        delta = result["Delta_U"]
        ok = np.allclose(delta, expected, atol=TOLERANCE)
        print(f"{name}: delta* = {np.round(delta, 6)}, the paper gives {np.round(expected, 6)}, "
              f"x = {result['x'][0]:.6f}, V = {result['value']:.6f}: {'pass' if ok else 'FAIL'}")
        assert ok, name
    print("all cases pass")


if __name__ == "__main__":
    main()
