"""The vector consistency measure (VCM) of Bound-to-Bound Data Collaboration, exactly as Hegde et al. write it
(A. Hegde, W. Li, J. Oreluk, A. Packard, M. Frenklach, "Consistency analysis for massively inconsistent datasets in
Bound-to-Bound Data Collaboration", arXiv 1701.04695v3, 2019).

This module has only the equation of the paper. Our additions (the linear models from direct simulation, the trust
square and the walk) are in checks/vcm_left_out.py, and they call this function without a change.
"""
import numpy as np
from scipy.optimize import linprog


def vector_consistency_measure(c, G, L, U, R_L, R_U, l, u, r_l, r_u):
    """Return the solution of eq. 4.9 of the paper for affine models M_e(x) = c_e + G_e x:

        V(r) = min over x, Delta_L, Delta_U, delta_l, delta_u of
               ||Delta_L||_1 + ||Delta_U||_1 + ||delta_l||_1 + ||delta_u||_1
        s.t.   L_e - R_L^(e) Delta_L^(e) <= M_e(x) <= U_e + R_U^(e) Delta_U^(e)    for e = 1, ..., N
               l_i - r_l^(i) delta_l^(i) <= x_i <= u_i + r_u^(i) delta_u^(i)        for i = 1, ..., n

    c, L, U, R_L and R_U have one value for each model (N). G is N x n. l, u, r_l and r_u have one value for each
    parameter (n). A coefficient of 0 is a null coefficient: the bound cannot change. A bound of -inf or inf is no
    bound. With affine models, eq. 4.9 is a linear program. Each relaxation is the difference of two nonnegative
    variables, thus its absolute value is their sum at the optimum.

    Return a dictionary with x, Delta_L, Delta_U, delta_l, delta_u and the value V(r). A program without a solution
    raises an error."""
    c, G = np.asarray(c, float), np.atleast_2d(np.asarray(G, float))
    L, U, R_L, R_U = (np.asarray(v, float) for v in (L, U, R_L, R_U))
    l, u, r_l, r_u = (np.asarray(v, float) for v in (l, u, r_l, r_u))
    N, n = G.shape
    # the variables: x (free), then the positive part and the negative part of Delta_L, Delta_U, delta_l, delta_u
    sizes = [n, N, N, N, N, n, n, n, n]
    starts = np.cumsum([0] + sizes)
    total = starts[-1]

    def block(index, matrix):
        row = np.zeros((matrix.shape[0], total))
        row[:, starts[index]:starts[index + 1]] = matrix
        return row

    rows, right = [], []
    # L_e - R_L Delta_L <= c_e + G_e x   <=>   -G_e x - R_L (Delta_L+ - Delta_L-) <= c_e - L_e
    finite = np.isfinite(L)
    if finite.any():
        rows.append((block(0, -G) + block(1, -np.diag(R_L)) + block(2, np.diag(R_L)))[finite])
        right.append((c - L)[finite])
    # c_e + G_e x <= U_e + R_U Delta_U   <=>   G_e x - R_U (Delta_U+ - Delta_U-) <= U_e - c_e
    finite = np.isfinite(U)
    if finite.any():
        rows.append((block(0, G) + block(3, -np.diag(R_U)) + block(4, np.diag(R_U)))[finite])
        right.append((U - c)[finite])
    # l_i - r_l delta_l <= x_i   <=>   -x_i - r_l (delta_l+ - delta_l-) <= -l_i
    identity = np.eye(n)
    finite = np.isfinite(l)
    if finite.any():
        rows.append((block(0, -identity) + block(5, -np.diag(r_l)) + block(6, np.diag(r_l)))[finite])
        right.append((-l)[finite])
    # x_i <= u_i + r_u delta_u   <=>   x_i - r_u (delta_u+ - delta_u-) <= u_i
    finite = np.isfinite(u)
    if finite.any():
        rows.append((block(0, identity) + block(7, -np.diag(r_u)) + block(8, np.diag(r_u)))[finite])
        right.append(u[finite])
    objective = np.concatenate([np.zeros(n), np.ones(total - n)])
    bounds = [(None, None)] * n + [(0, None)] * (total - n)
    result = linprog(objective, A_ub=np.vstack(rows), b_ub=np.concatenate(right), bounds=bounds, method="highs")
    if not result.success:
        raise RuntimeError(f"eq. 4.9 has no solution: {result.message}")
    z = result.x
    part = [z[starts[i]:starts[i + 1]] for i in range(len(sizes))]
    return {"x": part[0], "Delta_L": part[1] - part[2], "Delta_U": part[3] - part[4], "delta_l": part[5] - part[6],
            "delta_u": part[7] - part[8], "value": float(result.fun)}
