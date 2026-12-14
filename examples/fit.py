"""Fit two small circular convolutions to synthetic transport snapshots."""

import json
from fractions import Fraction
from itertools import product


# Four signed sensor values and the next observed nonnegative field.
PAIRS = [([8, 0, 0, 0], [3, 4, 1, 0]), ([-4, 0, 8, 0], [0, 0, 3, 4])]


def forward(xs, a, b):
    hidden = [max(0, (1 - a) * x + a * xs[i-1]) for i, x in enumerate(xs)]
    return [(1 - b) * x + b * hidden[i-1] for i, x in enumerate(hidden)]


def loss(weights):
    return sum((y - target)**2 for xs, ys in PAIRS
               for y, target in zip(forward(xs, *weights), ys))


def fit():
    # Enumerate a dyadic grid to preserve the exact simplex constraint.
    grid = [Fraction(k, 16) for k in range(17)]
    a, b = min(product(grid, repeat=2), key=loss)

    def layer(w, activation):
        return {"activation": activation, "taps": [
            {"offset": [0], "weight": str(1-w)},
            {"offset": [-1], "weight": str(w)},
        ]}

    return {"shape": [4], "layers": [layer(a, "relu"), layer(b, "identity")],
            "input": [-2, 3, 0, 5]}


if __name__ == "__main__":
    print(json.dumps(fit(), indent=2))
