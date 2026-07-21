# Numerical reproductions

Run from the repository root:

```text
python3 experiments/reproduce.py --check
python3 experiments/analyze_telemetry.py --check
python3 -m unittest -v experiments/test_reproductions.py
```

`reproduce.py` uses only the Python standard library. Piecewise-data and boundary scenarios use
`fractions.Fraction`; smooth sine scenarios use Python binary64 because their initialization and
analytic references require transcendental functions. Results are committed in `results/`, and
three dependency-free SVG views are committed in `figures/`.

These programs reproduce the project-selected mathematical definitions independently of Lean.
They are not an extracted Lean implementation, a generated-C driver, or a floating-point
correctness certificate. See `docs/REAL-VS-FLOAT.md` for the full boundary.
