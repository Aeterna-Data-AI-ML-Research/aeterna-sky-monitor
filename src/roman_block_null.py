"""One-sided block sign-flip tests for a frozen Roman waveform."""

import math
import random
from collections import defaultdict


def block_sign_test(hours, contributions, *, modes=1, alpha=.01, width=.5,
                    draws=16384, seed=20261212):
    if len(hours) != len(contributions) or not len(hours):
        raise ValueError("Expected matched nonempty time and contribution arrays")
    if width <= 0 or modes < 1 or not 0 < alpha < 1 or draws < 8192:
        raise ValueError("Invalid sign-test configuration")
    origin = min(hours)
    blocks = defaultdict(list)
    for t, value in zip(hours, contributions):
        blocks[math.floor((t-origin)/width)].append(float(value))
    scores = [math.fsum(blocks[k]) for k in sorted(blocks)]
    occupied = len(scores)
    active = [x for x in scores if x != 0]
    min_adjusted = min(1., math.ldexp(float(modes), -len(active)))
    minimum = math.floor(math.log2(modes / alpha)) + 1
    threshold = math.fsum(scores)
    tol = 1e-12 * max(1., math.fsum(abs(x) for x in scores))
    if occupied <= 14:
        patterns = [0.]
        for value in scores:
            patterns = [t + value for t in patterns] + [t - value for t in patterns]
        n = len(patterns)
        exceed = sum(t >= threshold - tol for t in patterns)
        p = exceed/n
        method = "EXACT"
    else:
        rng = random.Random(seed)
        n = draws
        exceed = sum(math.fsum(x if rng.getrandbits(1) else -x for x in scores)
                     >= threshold - tol for _ in range(n))
        p = (exceed+1)/(n+1)
        method = "MONTE_CARLO"
    adjusted = min(1., modes*p)
    outcome = ("UNDERPOWERED" if min_adjusted >= alpha else
               "PASS" if adjusted < alpha and threshold > 0 else "FAIL")
    return dict(occupied_blocks=occupied, active_blocks=len(active), minimum_blocks=minimum,
                method=method, draws=n, exceedances=exceed, alpha=alpha, modes=modes,
                minimum_adjusted_p=min_adjusted, p=p, adjusted_p=adjusted, outcome=outcome,
                block_width_h=width)
