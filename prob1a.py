# ee 5393 - hw1 1(a)

"""
I wrote the core gillespie loop myself based on my understanding of
the lecture slides and the aleae source code from prof. riedel.
I prompted AI to help me figure out the correct way to compute
the propensity functions using binomial coefficients (the "choose"
function) instead of just using concentration powers, since in the
discrete model we use C(x,n) not x^n as gillespie explains in his 2006 paper
"""

import numpy as np
from math import comb
import time

def gillespie_sim_1a(x0, num_trials):
    """
    crn:
      R1: 2X1 + X2 -> 4X3,  k1 = 1
      R2: X1 + 2X3 -> 3X2,  k2 = 2
      R3: X2 + X3  -> 2X1,  k3 = 3

    outcomes: (outcomes are not mutually exclusive as
    multiple thresholds can be crossed on the same step
      C1: x1 >= 150
      C2: x2 < 10
      C3: x3 > 100

    return count of each and average state
    """

    c1_ct = 0
    c2_ct = 0
    c3_ct = 0
    total_events = 0
    sum_state = np.zeros(3)

    for trial in range(num_trials):
        x = list(x0)  # initial state copy

        done = False
        events = 0

        while not done:
            x1, x2, x3 = x[0], x[1], x[2]

            # alpha1 = 1 * C(x1, 2) * C(x2, 1) = x1*(x1-1)/2 * x2
            if x1 >= 2 and x2 >= 1:
                a1 = 1.0 * comb(x1, 2) * comb(x2, 1)
            else:
                a1 = 0.0

            # alpha2 = 2 * C(x1, 1) * C(x3, 2) = 2 * x1 * x3*(x3-1)/2
            if x1 >= 1 and x3 >= 2:
                a2 = 2.0 * comb(x1, 1) * comb(x3, 2)
            else:
                a2 = 0.0

            # alpha3 = 3 * C(x2, 1) * C(x3, 1) = 3 * x2 * x3
            if x2 >= 1 and x3 >= 1:
                a3 = 3.0 * comb(x2, 1) * comb(x3, 1)
            else:
                a3 = 0.0

            A = a1 + a2 + a3  # total propensity

            if A == 0: # system is stuck
                done = True
                continue

            # choose which reaction fires
            r = np.random.random()
            if r < a1 / A:
                # R1 fires: 2X1 + X2 -> 4X3
                x[0] -= 2
                x[1] -= 1
                x[2] += 4
            elif r < (a1 + a2) / A:
                # R2 fires: X1 + 2X3 -> 3X2
                x[0] -= 1
                x[1] += 3
                x[2] -= 2
            else:
                # R3 fires: X2 + X3 -> 2X1
                x[0] += 2
                x[1] -= 1
                x[2] -= 1

            events += 1

            # outcomes check
            if x[0] >= 150:
                c1_ct += 1
                done = True
            if x[1] < 10:
                c2_ct += 1
                done = True
            if x[2] > 100:
                c3_ct += 1
                done = True

        total_events += events
        sum_state += np.array(x)

    avg_state = sum_state / num_trials
    avg_events = total_events / num_trials

    return c1_ct, c2_ct, c3_ct, avg_state, avg_events


if __name__ == "__main__":
    np.random.seed(42)

    x0 = [110, 26, 55]
    num_trials = 10000

    print("ee 5393 hw1  1(a)")
    print(f"initial state: S = {x0}")
    print(f"# of trials: {num_trials}")
    print(f"reactions:")
    print(f"R1: 2X1 + X2 -> 4X3,  k1 = 1")
    print(f"R2: X1 + 2X3 -> 3X2,  k2 = 2")
    print(f"R3: X2 + X3  -> 2X1,  k3 = 3")
    print()

    t_start = time.time()
    c1, c2, c3, avg, avg_ev = gillespie_sim_1a(x0, num_trials)
    t_end = time.time()

    print(f"After {num_trials} trials:")
    print(f"Pr(C1) = x1 >= 150 : {c1}/{num_trials} = {c1/num_trials:.4f}")
    print(f"Pr(C2) = x2 <  10  : {c2}/{num_trials} = {c2/num_trials:.4f}")
    print(f"Pr(C3) = x3 >  100 : {c3}/{num_trials} = {c3/num_trials:.4f}")
    print()
    print(f"avg final state: [{avg[0]:.2f}, {avg[1]:.2f}, {avg[2]:.2f}]")
    print(f"avg events/trial: {avg_ev:.2f}")
    print(f"total runtime: {t_end - t_start:.3f} sec")
    print()
