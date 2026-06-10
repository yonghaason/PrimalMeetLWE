from math import exp, ceil
import random

def many_witness_success(pair_count, single_pair_success):
    single_pair_success = min(max(single_pair_success, 0.0), 1.0)
    if pair_count <= 0 or single_pair_success <= 0.0:
        return 0.0
    if single_pair_success >= 1.0:
        return 1.0
    return 1.0 - exp(pair_count * (0.0 if single_pair_success == 0.0 else __import__("math").log1p(-single_pair_success)))

def prob_admissible_gaussian_mc(dim, ell_over_sigma, samples, seed):
    rng = random.Random(seed)
    sigma = 1.0
    ell = ell_over_sigma * sigma
    mean_prob = 1.0
    from utils import prob_admissible_gaussian
    for _ in range(dim):
        mean_prob *= prob_admissible_gaussian(2 * ell, sigma)
    repetitions = max(1, ceil(1.0 / mean_prob))
    acc = 0.0
    for _ in range(samples):
        p = 1.0
        for _ in range(dim):
            e = rng.gauss(0.0, sigma)
            p *= max(0.0, 1.0 - abs(e) / (2 * ell))
        acc += many_witness_success(repetitions, p)
    return acc / samples

def prob_admissible_uniform_mc(dim, samples, seed):
    rng = random.Random(seed)
    acc = 0.0
    for _ in range(samples):
        p = 1.0
        for _ in range(dim):
            e = rng.uniform(-1.0, 1.0)
            p *= max(0.0, 1.0 - abs(e) / 2.0)
        mean_prob = (3.0 / 4.0) ** dim
        repetitions = max(1, ceil(1.0 / mean_prob))
        acc += many_witness_success(repetitions, p)
    return acc / samples

def main():
    print("# Paste these arrays into estimator/mc_tables.py if you want to refresh them.")
    gauss = []
    for bucket in range(15):
        dim = max(1, bucket * 100)
        gauss.append(round(prob_admissible_gaussian_mc(dim, 6.0, 2000, 1000 + bucket), 3))
    print("GAUSSIAN_EXCHANGE_BY_100DIM =", gauss)

    unif = []
    for bucket in range(12):
        dim = max(1, bucket * 20)
        unif.append(round(prob_admissible_uniform_mc(dim, 2000, 2000 + bucket), 3))
    print("UNIFORM_EXCHANGE_BY_20DIM =", unif)

if __name__ == "__main__":
    main()
