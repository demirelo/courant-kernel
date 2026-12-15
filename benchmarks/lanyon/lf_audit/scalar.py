"""Exact arithmetic oracle for pinned scalar Lax–Friedrichs components."""

from dataclasses import dataclass, replace
from fractions import Fraction
import math
import random
import struct


SEED = 270441
RANDOM_PAIRS = 12
TOLERANCE = Fraction(1, 10**12)
CLASSIFICATIONS = {"standard_lf", "scalar_dg_named"}
REQUIRED_ZERO_WITNESSES = {
    ("inviscid_burgers_1d", "x"),
    ("inviscid_burgers_2d", "x"),
    ("inviscid_burgers_2d", "y"),
}


@dataclass(frozen=True)
class Observation:
    status: int
    speed1: float
    speed2: float
    minus: float
    plus: float
    flux_left: float
    flux_right: float
    guarded: bool

    @classmethod
    def native(cls, result):
        return cls(result.status, result.speed1, result.speed2, result.minus["f"], result.plus["f"],
                   result.flux_left["f"], result.flux_right["f"], result.guarded)


@dataclass(frozen=True)
class Oracle:
    jump: Fraction
    flux_left: Fraction
    flux_right: Fraction
    alpha: Fraction

    @property
    def flux_jump(self):
        return self.flux_right - self.flux_left

    def symmetric_split(self, alpha=None):
        speed = self.alpha if alpha is None else alpha
        dissipation = speed * self.jump
        return ((self.flux_jump - dissipation) / 2, (self.flux_jump + dissipation) / 2)

    def conditional_split(self, speed1, speed2):
        """Solve the two wave equations at the actual signed speeds."""
        if not (math.isfinite(speed1) and math.isfinite(speed2)):
            return None
        a, b = Fraction(speed1), Fraction(speed2)
        if a == b:
            if self.flux_jump != a * self.jump:
                return None
            return (min(a, 0) * self.jump, max(a, 0) * self.jump)
        w1 = (b * self.jump - self.flux_jump) / (b - a)
        w2 = (self.flux_jump - a * self.jump) / (b - a)
        return (min(a, 0) * w1 + min(b, 0) * w2, max(a, 0) * w1 + max(b, 0) * w2)


def exact(kind, left, right, velocity=None):
    l, r = Fraction(left), Fraction(right)
    if kind == "burgers":
        return Oracle(r - l, l**2 / 2, r**2 / 2, max(abs(l), abs(r)))
    if kind == "advection" and velocity is not None:
        a = Fraction(velocity)
        return Oracle(r - l, a * l, a * r, abs(a))
    raise ValueError(f"Unsupported scalar oracle {kind!r} or missing velocity")


def _within(value, expected):
    return math.isfinite(value) and abs(Fraction(value) - expected) <= TOLERANCE * (1 + abs(expected))


def _pair_within(a, b, expected):
    return expected is not None and _within(a, expected[0]) and _within(b, expected[1])


def score(observed, oracle):
    ok_status = observed.status == 0
    dminus, dplus = observed.minus, observed.plus
    s1, s2 = observed.speed1, observed.speed2
    finite_fluctuations = math.isfinite(dminus) and math.isfinite(dplus)
    conditioned = oracle.conditional_split(s1, s2)
    speed_finite = math.isfinite(s1) and math.isfinite(s2)
    exact_zero_applicable = oracle.jump == 0 or oracle.alpha == 0
    checks = {
        "admissible": ok_status,
        "fluctuations_finite": finite_fluctuations,
        "pin_flux_left": _within(observed.flux_left, oracle.flux_left),
        "pin_flux_right": _within(observed.flux_right, oracle.flux_right),
        "fluctuation_sum": (finite_fluctuations
                            and abs(Fraction(dminus) + Fraction(dplus) - oracle.flux_jump)
                            <= TOLERANCE * (1 + abs(oracle.flux_jump))),
        "conditional_split": _pair_within(dminus, dplus, conditioned),
        "reference_split": _pair_within(dminus, dplus, oracle.symmetric_split()),
        "speed_magnitude": speed_finite and abs(s1) == oracle.alpha and abs(s2) == oracle.alpha,
        "speed_signs": speed_finite and ((s1 <= 0 <= s2) if oracle.alpha == 0 else (s1 < 0 < s2)),
        "exact_zero": (dminus == 0.0 and dplus == 0.0) if exact_zero_applicable else None,
    }
    return {**checks, "passed": all(result for result in checks.values() if result is not None)}


def _finite_json(x):
    if math.isfinite(x):
        return x
    return "NaN" if math.isnan(x) else "+Inf" if x > 0 else "-Inf"


def _rational(x):
    return [x.numerator, x.denominator]


def _oracle_report(oracle):
    return {"flux_left": _rational(oracle.flux_left), "flux_right": _rational(oracle.flux_right),
            "flux_jump": _rational(oracle.flux_jump), "speed_magnitude": _rational(oracle.alpha),
            "minus": _rational(oracle.symmetric_split()[0]), "plus": _rational(oracle.symmetric_split()[1])}


def _observed_report(observation, oracle):
    result = {field: _finite_json(getattr(observation, field))
              for field in ("speed1", "speed2", "minus", "plus", "flux_left", "flux_right")}
    conditioned = oracle.conditional_split(observation.speed1, observation.speed2)
    return {**result, "status": observation.status, "guard_applied": observation.guarded,
            "exact_given_returned_speeds": None if conditioned is None else [_rational(x) for x in conditioned],
            "checks": score(observation, oracle)}


def _reference_observation(oracle):
    minus, plus = oracle.symmetric_split()
    return Observation(0, -float(oracle.alpha), float(oracle.alpha), float(minus), float(plus),
                       float(oracle.flux_left), float(oracle.flux_right), False)


def negative_controls():
    """The independent tests can distinguish four different component errors."""
    oracle = exact("burgers", -0.25, 0.875)
    reference = _reference_observation(oracle)
    small_alpha = Fraction(1, 4)
    small_split = tuple(float(x) for x in oracle.symmetric_split(small_alpha))
    wrong_flux_oracle = replace(oracle, flux_right=oracle.flux_right + Fraction(1, 16))
    wrong_flux_split = tuple(float(x) for x in wrong_flux_oracle.symmetric_split())
    equal = exact("burgers", -0.375, -0.375)
    cases = (
        ("exchanged_splits", oracle, replace(reference, minus=reference.plus, plus=reference.minus),
         {"fluctuation_sum": True, "speed_magnitude": True, "speed_signs": True,
          "conditional_split": False, "reference_split": False}),
        ("incorrect_speed_signs", oracle, replace(reference, speed1=reference.speed2, speed2=reference.speed1),
         {"fluctuation_sum": True, "conditional_split": True, "speed_magnitude": True, "speed_signs": False}),
        ("consistent_wrong_magnitude_min_instead_of_max", oracle,
         replace(reference, speed1=-float(small_alpha), speed2=float(small_alpha), minus=small_split[0], plus=small_split[1]),
         {"fluctuation_sum": True, "conditional_split": True, "speed_signs": True,
          "speed_magnitude": False, "reference_split": False}),
        ("changed_flux_term", oracle,
         replace(reference, flux_right=float(wrong_flux_oracle.flux_right), minus=wrong_flux_split[0], plus=wrong_flux_split[1]),
         {"fluctuation_sum": False, "conditional_split": False, "pin_flux_right": False,
          "pin_flux_left": True, "speed_magnitude": True}),
        ("small_nonzero_equal_state", equal, replace(_reference_observation(equal), plus=2**-48),
         {"fluctuation_sum": True, "conditional_split": True, "reference_split": True, "exact_zero": False}),
    )
    if not score(reference, oracle)["passed"]:
        raise ValueError("Exact positive oracle control failed")
    reports = []
    for name, expected, mutated, must in cases:
        observed = _observed_report(mutated, expected)
        actual = observed["checks"]
        if actual["passed"] or any(actual[key] != should_pass for key, should_pass in must.items()):
            raise ValueError(f"Oracle control {name!r} failed: {actual}")
        reports.append({"name": name, "required_checks": must, "exact": _oracle_report(expected), "observed": observed})
    return reports


def state_pairs():
    fixed = (
        ("zero_equal", 0.0, 0.0),
        ("signed_zero", -0.0, 0.0),
        ("equal_positive", 0.625, 0.625),
        ("equal_negative", -0.375, -0.375),
        ("mixed_sign", -0.25, 0.875),
        ("opposite_equal_magnitude", -0.75, 0.75),
        ("one_zero", 0.0, -0.625),
        ("both_positive", 0.25, 0.75),
        ("both_negative", -0.8125, -0.125),
    )
    randomizer = random.Random(SEED)
    seeded = [(f"seeded_{index:02d}", randomizer.randint(-1024, 1024) / 512, randomizer.randint(-1024, 1024) / 512)
              for index in range(RANDOM_PAIRS)]
    for name, left, right in (*fixed, *seeded):
        yield name, left, right
        if left != right or name == "signed_zero":
            yield name + "_reversed", right, left


def _velocity_key(model, axis):
    return "a" if len(model.axes) == 1 else "a" + axis


def _coordinates(model):
    return (dict(zip(model.axes, (-3/16, 1/16, 5/16))),
            dict(zip(model.axes, (7/16, -5/16, 3/16))))


def _parameters(model):
    velocities = {_velocity_key(model, axis): val for axis, val in zip(model.axes, (3/8, -5/8, 7/8))}
    diagonals = dict(zip(model.axes, (3/16, 1/4, 5/16)))
    defaults = {}
    for key in model.parameters:
        if key in velocities:
            defaults[key] = velocities[key]
        elif key in ("D", "nu"):
            defaults[key] = 3/16
        elif (key.startswith("D") or key.startswith("nu_")) and all(a in diagonals for a in key[-2:]):
            a, b = key[-2:]
            defaults[key] = diagonals[a] if a == b else (1/64 if a < b else -1/64)
        else:
            raise ValueError(f"Unknown scalar parameter {key}")
    return defaults


def inputs(model, axis, left, right, velocity=None):
    """Return the exact dyadic fixtures accepted by compiled point interfaces."""
    c_left, c_right = _coordinates(model)
    params = _parameters(model)
    if model.kind == "advection":
        if velocity is None:
            raise ValueError("Advection fixture needs an explicit normal velocity")
        params[_velocity_key(model, axis)] = velocity
    elif model.kind != "burgers" or velocity is not None:
        raise ValueError("Invalid Burgers fixture normal velocity")
    return {**c_left, **params, "f": float(left)}, {**c_right, **params, "f": float(right)}


def _same_bits(a, b):
    return struct.pack("<d", a) == struct.pack("<d", b)


def _row(pin, call, axis, case, left, right, velocity):
    ql, qr = inputs(pin.model, axis, left, right, velocity)
    oracle = exact(pin.model.kind, left, right, velocity)
    raw = Observation.native(call(axis, ql, qr, guarded=False))
    guarded = Observation.native(call(axis, ql, qr, guarded=True))
    invariant = ["speed1", "speed2", "flux_left", "flux_right"]
    if oracle.alpha != 0:
        invariant.extend(("minus", "plus"))
    preserving = raw.status == guarded.status and all(
        _same_bits(getattr(raw, field), getattr(guarded, field)) for field in invariant)
    return {"case": case, "f_left": left, "f_right": right, "normal_velocity": velocity,
            "zero_speed": oracle.alpha == 0, "exact": _oracle_report(oracle),
            "raw": _observed_report(raw, oracle), "guarded": _observed_report(guarded, oracle),
            "guard_preserves_pin_values": preserving,
            "guard_application_matches": not raw.guarded and guarded.guarded == (oracle.alpha == 0)}


def _zero_witness(row):
    raw, guarded = row["raw"], row["guarded"]
    return (row["zero_speed"] and raw["checks"]["admissible"] and raw["checks"]["speed_magnitude"]
            and raw["checks"]["speed_signs"] and raw["checks"]["pin_flux_left"] and raw["checks"]["pin_flux_right"]
            and raw["minus"] == raw["plus"] == "NaN" and not raw["guard_applied"]
            and not raw["checks"]["fluctuation_sum"] and not raw["checks"]["conditional_split"]
            and not raw["checks"]["passed"] and guarded["checks"]["passed"] and row["guard_preserves_pin_values"]
            and row["guard_application_matches"])


def _aggregate(rows, path):
    names = rows[0][path]["checks"].keys()
    return {name: {label: sum(row[path]["checks"][name] is value for row in rows)
                   for label, value in (("pass", True), ("fail", False), ("not_applicable", None))}
            for name in names}


def _parameter_controls(pin, call):
    kind, axis = pin.model.kind, pin.axes[0]
    ql, qr = inputs(pin.model, axis, -0.25, 0.875, 5/16 if kind == "advection" else None)
    results = []
    for key in pin.model.parameters:
        if key in ("D", "nu") or ((key.startswith("D") or key.startswith("nu_")) and key[-2] == key[-1]):
            raw = call(axis, {**ql, key: 0.0}, {**qr, key: 0.0}, guarded=False)
            results.append({"parameter": key, "illegal_value": 0.0, "axis": axis,
                            "status": raw.status, "parameter_predicate_rejected": raw.status == 4})
    return results


def run_pin(pin, compiled_call):
    """Run the raw and guarded directional probes for one verified scalar pin."""
    if pin.classification not in CLASSIFICATIONS or pin.model.kind not in ("burgers", "advection"):
        raise ValueError(f"Unsupported scalar interface {pin.entry.variant}: {pin.classification}")
    variant, kind = pin.entry.variant, pin.model.kind
    axes, zero_witnesses = {}, []
    for axis in pin.axes:
        rows, consumed = [], set()
        if (variant, axis) in REQUIRED_ZERO_WITNESSES:
            zero = _row(pin, compiled_call, axis, "zero_equal", 0.0, 0.0, None)
            if not _zero_witness(zero):
                raise ValueError(f"Cannot reproduce raw unmodified zero-state failure for {variant}/{axis}: {zero}")
            rows.append(zero)
            consumed.add(("zero_equal", None))
            zero_witnesses.append({"axis": axis, "row": 0})
        velocities = (5/16, -7/16, 0.0) if kind == "advection" else (None,)
        for velocity in velocities:
            for label, left, right in state_pairs():
                if (label, velocity) not in consumed:
                    rows.append(_row(pin, compiled_call, axis, label, left, right, velocity))
        axes[axis] = {"coordinates": list(_coordinates(pin.model)), "parameters": _parameters(pin.model),
                      "normal_velocity_parameter": _velocity_key(pin.model, axis) if kind == "advection" else None,
                      "rows": rows, "raw": _aggregate(rows, "raw"), "guarded": _aggregate(rows, "guarded"),
                      "guard_invariant_violations": sum(not row["guard_preserves_pin_values"] for row in rows),
                      "guard_application_violations": sum(not row["guard_application_matches"] for row in rows)}
    return {"repository": pin.entry.repository, "revision": pin.entry.revision, "variant": variant,
            "classification": pin.classification, "source_sha256": pin.source_sha256,
            "git_blob_sha1": pin.entry.expected_blob, "kind": kind, "seed": SEED, "random_pairs": RANDOM_PAIRS,
            "absolute_and_relative_tolerance": _rational(TOLERANCE), "axes": axes,
            "parameter_controls": _parameter_controls(pin, compiled_call), "zero_witnesses": zero_witnesses}


def verify_required_zero_witnesses(reports):
    """Require raw known failures on inviscid Burgers 1D x and 2D x/y."""
    seen = set()
    for report in reports:
        if report["repository"] != "BurgersEquation":
            continue
        for record in report["zero_witnesses"]:
            axis = record["axis"]
            row = report["axes"][axis]["rows"][record["row"]]
            witness = (report["variant"], axis)
            if witness in seen or witness not in REQUIRED_ZERO_WITNESSES or row["case"] != "zero_equal" or not _zero_witness(row):
                raise ValueError(f"Invalid or duplicate zero witness: {witness}")
            seen.add(witness)
    if seen != REQUIRED_ZERO_WITNESSES:
        raise ValueError(f"Missing raw zero failure witnesses: {sorted(REQUIRED_ZERO_WITNESSES - seen)}")
    return sorted(seen)
