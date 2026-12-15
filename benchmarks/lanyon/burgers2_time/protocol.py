"""Clock calibration, order balance and raw paired decision rules."""

from collections import Counter
import ctypes as ct
from itertools import permutations
from statistics import median


SEEDS = (79193, 83527)
BLOCKS = 12
REQUIRED_MARGIN = 0.02
MINIMUM_TICKS = 2


def require(condition, message):
    if not condition:
        raise ValueError(message)


def timing_stats(values):
    positive = [value for value in values if value > 0]
    return {"samples": len(values), "min": min(values), "median": median(values), "max": max(values),
            "zero_fraction": (len(values) - len(positive)) / len(values),
            "smallest_positive": min(positive) if positive else None,
            "histogram": dict(sorted(Counter(values).items()))}


def configure_timer(lib):
    ptr = ct.c_void_p
    lib.ck_burgers2_timebase.argtypes = [ct.POINTER(ct.c_uint32), ct.POINTER(ct.c_uint32)]
    lib.ck_burgers2_timebase.restype = ct.c_int
    lib.ck_burgers2_adjacent_ticks.argtypes = []
    lib.ck_burgers2_adjacent_ticks.restype = ct.c_uint64
    lib.ck_burgers2_solve_ticks.argtypes = [ptr, ct.c_int, ptr, ptr, ptr, ptr, ct.POINTER(ct.c_int)]
    lib.ck_burgers2_solve_ticks.restype = ct.c_uint64
    lib.ck_burgers2_touch.argtypes = [ptr, ptr, ct.c_size_t]
    lib.ck_burgers2_touch.restype = None


def calibrate(lib):
    numer, denom = ct.c_uint32(), ct.c_uint32()
    require(lib.ck_burgers2_timebase(ct.byref(numer), ct.byref(denom)) == 0, "Mach timebase query failed")
    status = ct.c_int()
    empty_solve = ct.cast(lib.ck_burgers2_empty_call, ct.c_void_p)
    adjacent, empty = [], []
    for i in range(4112):
        reads = lib.ck_burgers2_adjacent_ticks()
        wrapper = lib.ck_burgers2_solve_ticks(empty_solve, 0, None, None, None, None, ct.byref(status))
        if i >= 16:
            adjacent.append(reads)
            empty.append(wrapper)
    adjacent_stats = timing_stats(adjacent)
    ns_per_tick = numer.value / denom.value
    positive = adjacent_stats["smallest_positive"]
    measured = positive * ns_per_tick if positive is not None else None
    return {"clock": "mach_absolute_time", "numerator": numer.value, "denominator": denom.value,
            "ns_per_tick": ns_per_tick, "smallest_positive_interval_ns": measured,
            "adjacent_read_ticks": adjacent_stats, "empty_solve_wrapper_ticks": timing_stats(empty),
            "overhead_subtracted": False, "empty_solve_status": status.value,
            "pass": status.value == 0 and 0 < ns_per_tick < 100 and measured is not None and 0 < measured < 100}


def balanced_orders(labels, rng):
    n = len(labels)
    if n <= 3:
        patterns = list(permutations(range(n)))
    else:
        # Williams squares use reversed rows as well for odd counts.
        row = [0]
        for j in range(1, n):
            row.append((j + 1) // 2 if j % 2 else n - j // 2)
        patterns = [tuple((j + offset) % n for j in row) for offset in range(n)]
        if n % 2:
            patterns += [pattern[::-1] for pattern in patterns]
    require(n >= 2 and BLOCKS % len(patterns) == 0, "The design does not fit the fixed number of blocks")
    orders = [tuple(labels[j] for j in pattern) for pattern in patterns] * (BLOCKS // len(patterns))
    rng.shuffle(orders)
    verify_ordering(orders, labels)
    return orders


def verify_ordering(orders, labels):
    n = len(labels)
    require(len(orders) == BLOCKS and all(len(row) == n and set(row) == set(labels) for row in orders),
            "Each block must run every candidate once")
    if n <= 3:
        counts = Counter(map(tuple, orders))
        expected = set(permutations(labels))
        require(set(counts) == expected and set(counts.values()) == {BLOCKS // len(expected)},
                "The complete order permutations are unbalanced")
    for column in zip(*orders):
        require(set(Counter(column).values()) == {BLOCKS // n}, "Unbalanced position counts")
    adjacency = Counter(pair for row in orders for pair in zip(row, row[1:]))
    require(len(adjacency) == n * (n - 1) and set(adjacency.values()) == {BLOCKS // n},
            "Unbalanced ordered adjacency counts")


def compare_pairs(runs, control, contender, eligible):
    comparisons = []
    for run in runs:
        for block in run["blocks"]:
            a = block["calls"][control]
            b = block["calls"][contender]
            if not a["valid"] or not b["valid"]:
                eligible = False
            first, second = a["ticks"], b["ticks"]
            margin = max(MINIMUM_TICKS, REQUIRED_MARGIN * max(first, second))
            comparisons.append({"seed": run["seed"], "block": block["number"],
                                "control_ticks": first, "contender_ticks": second,
                                "tick_gap": first - second, "required_tick_margin": margin})
    require(len(comparisons) == 2 * BLOCKS, "Expected two complete, separate timing processes")
    if not eligible:
        return {"eligible": False, "decision": "descriptive", "pairs": comparisons}
    gaps = [pair["tick_gap"] for pair in comparisons]
    margins = [pair["required_tick_margin"] for pair in comparisons]
    if all(delta > margin for delta, margin in zip(gaps, margins)):
        decision = "contender faster"
    elif all(-delta > margin for delta, margin in zip(gaps, margins)):
        decision = "control faster"
    else:
        decision = "inconclusive"
    ratios = []
    for pair in comparisons:
        ratio = pair["contender_ticks"] / pair["control_ticks"]
        pair["contender_over_control"] = ratio
        ratios.append(ratio)
    return {"eligible": True, "decision": decision, "contender_over_control": timing_stats(ratios),
            "pairs": comparisons}
