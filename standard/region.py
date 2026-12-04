"""The ridge-aligned region about a start point, where the surrogates of step 8b must be correct.

The directions come from the singular value decomposition of S scaled to measurement uncertainties per allowed
width: a direction with a large singular value is stiff (the data see it), and one with a small value is sloppy.
Along each direction, the range is the lowest and the highest value with |miss_i + S_i . step| <= u_i for every
measurement of the group (one linear program for each end), made REGION_FACTOR wider about its middle.
Step 8a writes the region of each mechanism (ridge_<mechanism>.npz); steps 8b, 8c, 9 and 10 read it or make it again.
"""
import numpy as np
from scipy.optimize import linprog

REGION_FACTOR = 1.5


def group_extents(miss, S, u, low, high, directions):
    """Return the lowest and the highest value of directions @ step with |miss_i + S_i . step| <= u_i for each row,
    inside the allowed box (one linear program for each end). Call it with the rows of the group only."""
    a_ub = np.vstack([S, -S])
    b_ub = np.concatenate([u - miss, u + miss])
    ends = np.empty((len(directions), 2))
    for k, c in enumerate(directions):
        for column, sign in ((0, 1), (1, -1)):              # linprog minimises: sign -1 gives the highest value
            result = linprog(sign * c, A_ub=a_ub, b_ub=b_ub, bounds=list(zip(low, high)), method="highs")
            if not result.success:
                raise RuntimeError(result.message)
            ends[k, column] = sign * result.fun
    return ends


def widened(ends):
    """Return the low and the high end of each range (rows: low, high), made REGION_FACTOR wider about its middle."""
    middle, half = ends.mean(axis=1), REGION_FACTOR * (ends[:, 1] - ends[:, 0]) / 2
    return middle - half, middle + half


def ridge_region(miss, S, u, low, high):
    """Return the directions (rows of Vt), their singular values, and the low and the high end of
    z = Vt (step / width) along each direction, with width the allowed width of each parameter. The region is not cut
    to the allowed box here; step 8b keeps only the samples inside the box. Call it with the rows of the group."""
    width = high - low
    _, singular, Vt = np.linalg.svd((S / u[:, None]) * width[None, :], full_matrices=False)
    directions = Vt / width[None, :]                                    # z_k = directions[k] @ step
    z_low, z_high = widened(group_extents(miss, S, u, low, high, directions))
    return Vt, singular, z_low, z_high
