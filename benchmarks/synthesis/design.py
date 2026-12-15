"""Fixed design for the two coefficient sources and two time algorithms."""
import itertools
import random

ARMS = ("ck_repeat", "ck_auto", "lanyon_repeat", "lanyon_auto")
CASES = ("fresh", "reused")
VELOCITIES = ((0., 0.), (.125, 0.), (0., -.125), (.125, -.0625),
              (-.15625, .09375), (.09375, .140625))
SEED = 412657
RATIOS = (("ck_repeat", "ck_auto"), ("lanyon_repeat", "lanyon_auto"),
          ("lanyon_repeat", "ck_repeat"), ("lanyon_auto", "ck_auto"))


def schedule():
    rng = random.Random(SEED)
    ids = list(range(24))
    rng.shuffle(ids)
    families = {}
    for case in CASES:
        families[case] = list(itertools.permutations((1, 2, 3)))
        rng.shuffle(families[case])
    for process in range(6):
        starts = [0, 0, 1, 1]
        rng.shuffle(starts)
        orders = {}
        for case in CASES:
            pattern = (0, *families[case][process])
            orders[case] = [[ARMS[(x+j)%4] for x in pattern] for j in range(4)]
            rng.shuffle(orders[case])
        for j in range(4):
            i = ids[4*process+j]
            yield dict(process=process, velocity=list(VELOCITIES[i//4]), phase=i%4,
                       order={case:orders[case][j] for case in CASES[::1-2*starts[j]]})
