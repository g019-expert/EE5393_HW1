# ee 5393 - hw1 1(b)

"""stop after exactly 7 reaction firings and record the final x1, x2, x3 values
then compute sample mean and variance for each species

the propensity computation follows directly from the lecture slides
on stochastic kinetics: alpha_i = k * C(X1, n1) * C(X2, n2) * ...
where C(x,n) = "x choose n" = binomial coefficient.
I prompted AI to help me double-check that population variance
(dividing by N)"""

import numpy as np
from math import comb
from collections import Counter
import time

def gillespie_fixed_steps(x0, num_steps, num_trials):
    """
    run gillespie for num_steps reaction firings.

    crn
      R1: 2X1 + X2 -> 4X3,  k1 = 1
      R2: X1 + 2X3 -> 3X2,  k2 = 2
      R3: X2 + X3  -> 2X1,  k3 = 3
    """
    results = np.zeros((num_trials, 3), dtype=int)
    stuck_ct = 0

    for trial in range(num_trials):
        x = list(x0)

        for step in range(num_steps):
            x1, x2, x3 = x[0], x[1], x[2]

            # using binomial coefficients (discrete)
            # C(x,n)
            a1 = 1.0 * comb(x1, 2) * comb(x2, 1) if x1 >= 2 and x2 >= 1 else 0.0
            a2 = 2.0 * comb(x1, 1) * comb(x3, 2) if x1 >= 1 and x3 >= 2 else 0.0
            a3 = 3.0 * comb(x2, 1) * comb(x3, 1) if x2 >= 1 and x3 >= 1 else 0.0

            A = a1 + a2 + a3

            if A == 0:
                stuck_ct += 1
                break

            # pick which reaction is fired
            r = np.random.random()
            if r < a1 / A:
                x[0] -= 2; x[1] -= 1; x[2] += 4   # R1 fires
            elif r < (a1 + a2) / A:
                x[0] -= 1; x[1] += 3; x[2] -= 2   # R2 fires
            else:
                x[0] += 2; x[1] -= 1; x[2] -= 1   # R3 fires

        results[trial, :] = x

    if stuck_ct > 0:
        print(f"  warning: {stuck_ct} trials got stuck before {num_steps} steps")

    return results


def print_histogram(data, name, max_width=40):
    """simple text histogram for the distribution of a species"""
    counts = Counter(data)
    total = len(data)
    sorted_vals = sorted(counts.keys())
    max_count = max(counts.values())

    print(f"\n  distribution of {name} after 7 steps:")
    print(f"  {'value':>6s}  {'count':>7s}  {'prob':>7s}  bar")
    print(f"  {'-'*6}  {'-'*7}  {'-'*7}  {'-'*max_width}")

    for val in sorted_vals:
        ct = counts[val]
        prob = ct / total
        bar_len = int(ct / max_count * max_width)
        bar = '#' * bar_len
        print(f"  {val:6d}  {ct:7d}  {prob:7.4f}  {bar}")


if __name__ == "__main__":
    np.random.seed(42)

    x0 = [9, 8, 7]
    num_steps = 7
    num_trials = 100000

    print("EE 5393 hw1 1(b)")
    print(f"initial state: S = {x0}")
    print(f"number of steps: {num_steps}")
    print(f"number of trials: {num_trials}")

    # reactions
    print(f"\nreactions:")
    print(f"R1: 2X1 + X2 -> 4X3,  k1 = 1")
    print(f"R2: X1 + 2X3 -> 3X2,  k2 = 2")
    print(f"R3: X2 + X3  -> 2X1,  k3 = 3")

    t_start = time.time()
    results = gillespie_fixed_steps(x0, num_steps, num_trials)
    t_end = time.time()

    print(f"results ({num_trials} trials):")

    for i, name in enumerate(["X1", "X2", "X3"]):
        data = results[:, i]
        mean_val = np.mean(data)
        var_val = np.var(data, ddof=0)  # population variance
        std_val = np.std(data, ddof=0)
        min_val = np.min(data)
        max_val = np.max(data)

        print(f"\n  {name}:")
        print(f"mean = {mean_val:.4f}")
        print(f"variance = {var_val:.4f}")
        print(f"std dev = {std_val:.4f}")
        print(f"min = {min_val}")
        print(f"max = {max_val}")

        # histogram
        print_histogram(data, name)

    total_init = sum(x0)
    avg_total = np.mean(np.sum(results, axis=1))
    print()
    print(f"initial total molecules: {total_init}")
    print(f"avg final total molecules: {avg_total:.2f}")
    print(f"runtime: {t_end - t_start:.3f} sec")