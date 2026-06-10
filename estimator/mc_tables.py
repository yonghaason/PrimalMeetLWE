from utils import p_jensen_hardcode_gauss, p_jensen_hardcode_unif

# Exchange-style scores, bucketed the same way the old estimator already used them.
# These are the first hardcoded tables to use instead of runtime Monte Carlo.
GAUSSIAN_EXCHANGE_BY_100DIM = p_jensen_hardcode_gauss
UNIFORM_EXCHANGE_BY_20DIM = p_jensen_hardcode_unif

# Small deterministic posterior uplift by dimension bucket.
# This is a heuristic correction table meant to separate
# "Many-witness" and "Posterior-tilted" outputs without runtime MC.
POSTERIOR_TILT_BY_20DIM = [
    1.000, 1.010, 1.018, 1.025, 1.030, 1.034, 1.037, 1.040, 1.042, 1.044,
    1.046, 1.047, 1.048, 1.049, 1.050, 1.050,
]

def lookup_gaussian_exchange(dim):
    if dim <= 0:
        return 1.0
    idx = min(dim // 100, len(GAUSSIAN_EXCHANGE_BY_100DIM) - 1)
    return GAUSSIAN_EXCHANGE_BY_100DIM[idx]

def lookup_uniform_exchange(dim):
    if dim <= 0:
        return 1.0
    idx = min(dim // 20, len(UNIFORM_EXCHANGE_BY_20DIM) - 1)
    return UNIFORM_EXCHANGE_BY_20DIM[idx]

def lookup_posterior_tilt(dim):
    if dim <= 0:
        return 1.0
    idx = min(dim // 20, len(POSTERIOR_TILT_BY_20DIM) - 1)
    return POSTERIOR_TILT_BY_20DIM[idx]
