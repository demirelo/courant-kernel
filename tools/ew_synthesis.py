"""Derive two explicitly used Euler fluctuations from the exact LF flux."""

import argparse
import json
from dataclasses import asdict, dataclass, replace
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import bg_synthesis as exact
import eu_synthesis as eu


ROOT = eu.ROOT
C_SOURCE = "benchmarks/lanyon/ew_generated/generated.inc"
LEAN_SOURCE = "CourantKernel/GeneratedEulerWaves.lean"
MANIFEST = ROOT / "benchmarks/lanyon/ew_generated/synthesis.json"
Input, Node, Output, Stage = eu.Input, eu.Node, eu.Output, eu.Stage


@dataclass(frozen=True)
class Graph:
    stages: tuple[Stage, ...]

    def stage(self, name):
        return next(stage for stage in self.stages if stage.name == name)

    def canonical_bytes(self):
        validate(self)
        return exact.canonical_bytes({"format": 1, "components": eu.COMPONENTS, "axes": eu.AXES,
                                      "endpoints": "copied", **asdict(self)})


@dataclass(frozen=True)
class Candidate:
    name: str
    coefficients_match: bool
    two_direct_waves: bool
    cost: int | None
    rejection: str | None


@dataclass(frozen=True)
class Result:
    graph: Graph
    coefficients: tuple
    candidates: tuple[Candidate, ...]
    selected: str


def solve_coefficients():
    # Solve w- = LF - F_left and w+ = F_right - LF separately in
    # the independent basis (F_right - F_left, speed * (U_right - U_left)).
    lf_l, lf_r, lf_d = (value for _, value in eu.solve_coefficients())
    subtract_left = (lf_l - 1, lf_r, lf_d)
    subtract_lf = (-lf_l, 1 - lf_r, -lf_d)
    equations = ((-1, 0), (1, 0), (0, 1))
    pairs = tuple(exact._eliminate([entry + (rhs,) for entry, rhs in zip(equations, target, strict=True)], 2)
                  for target in (subtract_left, subtract_lf))
    minus, plus = pairs
    exact.require(minus[0] + plus[0] == 1 and minus[1] + plus[1] == 0 and minus[1] < 0 < plus[1],
                  "Fluctuation coefficients violate the wave sum or dissipation signs")
    return pairs


_WAVE_INPUTS = ("left_u", "right_u", "left_flux", "right_flux", "speed")


def _wave(form, coefficients):
    minus, plus = coefficients
    exact.require(minus[0] == plus[0] == -minus[1] == plus[1], "Unsupported wave normalization")
    half = str(minus[0])
    header = (("half", "const", half), ("jump", "sub", "right_u", "left_u"),
              ("flux_jump", "sub", "right_flux", "left_flux"), ("dissipation", "mul", "speed", "jump"))
    if form == "split_shared":
        return eu._stage("wave", _WAVE_INPUTS, (
            *header, ("half_flux", "mul", "half", "flux_jump"), ("half_dissipation", "mul", "half", "dissipation"),
            ("minus", "sub", "half_flux", "half_dissipation"), ("plus", "add", "half_flux", "half_dissipation"),
        ), ("minus", "plus"))
    if form == "shared_face":
        return eu._stage("wave", _WAVE_INPUTS, (
            *header[:2], header[-1], ("flux_sum", "add", "left_flux", "right_flux"),
            ("balance", "sub", "flux_sum", "dissipation"), ("shared_flux", "mul", "half", "balance"),
            ("minus", "sub", "shared_flux", "left_flux"), ("plus", "sub", "right_flux", "shared_flux"),
        ), ("minus", "plus"))
    minus_steps = (("minus_term", "sub", "flux_jump", "dissipation"), ("minus", "mul", "half", "minus_term"))
    if form == "independent_factored":
        plus_steps = (("plus_jump", "sub", "right_u", "left_u"), ("plus_flux", "sub", "right_flux", "left_flux"),
                      ("plus_dissipation", "mul", "speed", "plus_jump"),
                      ("plus_term", "add", "plus_flux", "plus_dissipation"))
    else:
        plus_steps = (("plus_term", "add", "flux_jump", "dissipation"),)
    return eu._stage("wave", _WAVE_INPUTS, (
        *header, *minus_steps, *plus_steps, ("plus", "mul", "half", "plus_term"),
    ), ("minus", "plus"))


def _graph(wave):
    internal = eu._stage("internal", ("left_flux", "right_flux"),
                         (("internal", "sub", "right_flux", "left_flux"),), ("internal",))
    carry = eu._stage("carry", ("incoming", "internal"),
                      (("carry", "add", "incoming", "internal"),), ("carry",))
    directional = eu._stage("directional", ("cells", "carry", "outgoing"), (
        ("zero", "const", "0"), ("negative_cells", "sub", "zero", "cells"),
        ("sum", "add", "carry", "outgoing"), ("rate", "mul", "negative_cells", "sum"),
    ), ("rate",))
    accumulated = eu._stage("accumulated", ("prior", "rate"), (("combined", "add", "prior", "rate"),),
                            (("rate", "combined"),))
    return Graph((wave, internal, carry, directional, accumulated))


_SHAPE = {stage.name: (stage.inputs, tuple(out.name for out in stage.outputs))
          for stage in _graph(_wave("factored_shared", solve_coefficients())).stages}


def validate(graph):
    exact.require(tuple(stage.name for stage in graph.stages) == tuple(_SHAPE),
                  "Missing, duplicated or misordered Euler-wave stages")
    for stage in graph.stages:
        inputs, outputs = _SHAPE[stage.name]
        exact.require(stage.inputs == inputs, f"Invalid typed inputs for {stage.name}")
        seen = {arg.name for arg in stage.inputs}
        for node in stage.nodes:
            exact.require(isinstance(node.name, str) and node.name.isascii() and node.name.isidentifier()
                          and node.name not in seen and node.type == "scalar",
                          f"Duplicate or invalid node: {stage.name}.{node.name}")
            if node.op == "const":
                exact.require(node.args in (("0",), ("1/2",)), f"Invalid rational literal in {stage.name}")
            else:
                exact.require(node.op in ("add", "sub", "mul") and len(node.args) == 2 and
                              all(arg in seen for arg in node.args),
                              f"Invalid, missing or cyclic operand in {stage.name}.{node.name}")
            seen.add(node.name)
        exact.require(tuple(out.name for out in stage.outputs) == outputs and all(out.node in seen for out in stage.outputs),
                      f"Invalid Euler-wave outputs for {stage.name}")


def _checks(stage, coefficients):
    x = {arg.name: exact.Polynomial.variable(arg.name) for arg in stage.inputs}
    actual = exact._symbolic(stage, x)
    df = x["right_flux"] - x["left_flux"]
    dq = x["speed"] * (x["right_u"] - x["left_u"])
    expected = tuple(exact.Polynomial.constant(a) * df + exact.Polynomial.constant(b) * dq for a, b in coefficients)
    correct = (actual["minus"], actual["plus"]) == expected and actual["minus"] + actual["plus"] == df
    # A disguised shared face still solves both exact wave equations.
    # Reject it independently by looking for the full LF polynomial at
    # every live node of the wave graph, regardless of its name.
    definitions = {node.name: node for node in stage.nodes}
    live = {out.node for out in stage.outputs}
    for node in reversed(stage.nodes):
        if node.name in live and node.op != "const":
            live.update(node.args)
    half = exact.Polynomial.constant(Fraction(1, 2))
    lf = half * (x["left_flux"] + x["right_flux"] - dq)
    probe = replace(stage, outputs=tuple(Output(name, name) for name in sorted(live & definitions.keys())))
    numerical_flux_created = any(value == lf for value in exact._symbolic(probe, x).values())
    output_nodes = {out.node for out in stage.outputs}
    direct = len(output_nodes) == 2 and all(name in definitions and definitions[name].op != "const" for name in output_nodes)
    return correct, direct and not numerical_flux_created


def _check_update(graph):
    def term(partition):
        stage = graph.stage(partition)
        args = {arg.name: exact.Polynomial.variable(arg.name) for arg in stage.inputs}
        return args, next(iter(exact._symbolic(stage, args).values()))

    values, internal = term("internal")
    exact.require(internal == values["right_flux"] - values["left_flux"], "Invalid internal flux change")
    values, carry = term("carry")
    exact.require(carry == values["incoming"] + values["internal"], "Invalid wave carry")
    values, rate = term("directional")
    exact.require(rate == (exact.Polynomial.constant(0) - values["cells"]) * (values["carry"] + values["outgoing"]),
                  "Invalid directional rate")
    values, accumulated = term("accumulated")
    exact.require(accumulated == values["prior"] + values["rate"], "Invalid accumulated rate")


def mutate_graph(graph, kind):
    """Produce a typed sign or oriented-flux counterexample."""
    validate(graph)
    stage = graph.stage("wave")
    if kind == "sign":
        name, mutation = "minus_term", lambda node: replace(node, op="add")
    elif kind == "axis":
        name, mutation = "flux_jump", lambda node: replace(node, args=node.args[::-1])
    elif kind == "unused":
        changed = replace(stage, nodes=(*stage.nodes, Node("zero", "scalar", "const", ("0",))),
                          outputs=(stage.outputs[0], Output("plus", "zero")))
        return replace(graph, stages=(changed, *graph.stages[1:]))
    else:
        raise ValueError(f"Unknown Euler wave mutation: {kind}")
    changed = replace(stage, nodes=tuple(mutation(n) if n.name == name else n for n in stage.nodes))
    return replace(graph, stages=(changed, *graph.stages[1:]))


def _candidates(coefficients):
    forms = ("factored_shared", "split_shared", "independent_factored", "shared_face")
    graphs = {name: _graph(_wave(name, coefficients)) for name in forms}
    graphs.update({f"wrong_{name}": mutate_graph(graphs["factored_shared"], name) for name in ("sign", "axis", "unused")})
    return graphs


@lru_cache(maxsize=1)
def search():
    coefficients = solve_coefficients()
    graphs = _candidates(coefficients)
    reports = []
    for name, graph in graphs.items():
        validate(graph)
        _check_update(graph)
        correct, direct = _checks(graph.stage("wave"), coefficients)
        reason = (None if correct and direct else "Both waves must be materialized without a shared LF flux"
                  if correct or not direct else "Independent signed wave coefficient mismatch")
        cost = sum(eu.COST[node.op] for node in graph.stage("wave").nodes) if reason is None else None
        reports.append(Candidate(name, correct, direct, cost, reason))
    eligible = [candidate for candidate in reports if candidate.cost is not None]
    exact.require(len({candidate.cost for candidate in eligible}) >= 2, "Wave search needs distinct eligible costs")
    winner = min(eligible, key=lambda candidate: (candidate.cost, candidate.name))
    return Result(graphs[winner.name], coefficients, tuple(reports), winner.name)


def synthesize():
    return search().graph


_SOURCE_BINDINGS = (
    "docs/EULER-WAVE-SYNTHESIS.md",
    "lean-toolchain",
    "solver/euler.c",
    "solver/euler.h",
    "tools/bg_synthesis.py",
    "tools/eu_synthesis.py",
    "tools/eu_emit_c.py",
    "tools/eu_emit_lean.py",
    "tools/ew_synthesis.py",
    "tools/ew_emit_c.py",
    "tools/ew_emit_lean.py",
    "CourantKernel/GeneratedEuler.lean",
    "Tests/R39Signatures.lean",
    "specs/R39-STATEMENTS-v1.txt",
    "benchmarks/lanyon/upstream.json",
    "benchmarks/lanyon/euler/probe.c",
    "benchmarks/lanyon/euler/euler_pinned.inc",
    "benchmarks/lanyon/eu_generated/generated.inc",
    "benchmarks/lanyon/ew_generated/sweeps.c.inc",
    "benchmarks/lanyon/ew_generated/test_ew_synthesis.py",
)


def manifest_bytes(pin_path=None):
    import ew_emit_c as c
    import ew_emit_lean as lean

    result = search()
    graph = result.graph
    c_bytes = c.render(graph).encode()
    generated = {C_SOURCE: c_bytes, LEAN_SOURCE: lean.render(graph).encode()}
    for path, data in generated.items():
        exact.require((ROOT / path).read_bytes() == data, f"Generated Euler-wave source differs from {path}")

    pin = json.loads((ROOT / "benchmarks/lanyon/upstream.json").read_bytes())["CompressibleEuler"]
    exact.require(pin["revision"] == c.REVISION and
                  pin["variants"]["compressible_euler_2d"]["C"] == c.PIN_GIT_BLOB,
                  "Euler pin differs from the offline inventory")
    pin_bytes = c.pin_source(pin_path)
    prefix_c, prefix_p, suffix = c._sections()
    shared = c.shared_sweeps().encode()
    issued = {"generated": c.generated_source(), "public": c.public_source(pin_path=pin_path)}
    splices = {}
    for name, prefix in (("generated", prefix_c), ("public", prefix_p)):
        unit = issued[name]
        exact.require(unit.startswith(prefix) and unit.endswith(shared + suffix),
                      f"Splice altered an authenticated section: {name}")
        replacement = unit[len(prefix):-len(suffix)]
        splices[name] = {"prefix_bytes": len(prefix), "prefix_sha256": c.sha256(prefix),
                         "replacement_bytes": len(replacement), "replacement_sha256": c.sha256(replacement),
                         "suffix_bytes": len(suffix), "suffix_sha256": c.sha256(suffix),
                         "issued_source_sha256": c.sha256(unit)}

    graphs = _candidates(result.coefficients)
    eligible = [row for row in result.candidates if row.cost is not None]
    equal_state = eu.evaluate(graph.stage("wave"), {"left_u": 3, "right_u": 3, "left_flux": -5,
                                                   "right_flux": -5, "speed": Fraction(7, 4)})
    exact.require(equal_state == {"minus": 0, "plus": 0}, "Nonzero fluctuation on equal states")

    return exact.canonical_bytes({
        "format": 1,
        "graph_sha256": c.sha256(graph.canonical_bytes()),
        "generated_sha256": {path: c.sha256(data) for path, data in generated.items()},
        "sources_sha256": {p: c.sha256((ROOT / p).read_bytes()) for p in _SOURCE_BINDINGS},
        "public_pin": {"revision": c.REVISION, "git_blob": c.PIN_GIT_BLOB, "sha256": c.sha256(pin_bytes),
                       "path": c.PIN_REL.as_posix(), "local_constant_parameters": {"gamma": "1.4"}},
        "splice": {"shared_sweeps_sha256": c.sha256(shared), "sources": splices,
                   "compiled_flags": ("-std=c11", "-O3", "-flto", "-fno-fast-math", "-ffp-contract=off"),
                   "public_includes": ("upstream.c", "euler_pinned.inc")},
        "search": {
            "selected": result.selected,
            "eligible_count": len(eligible),
            "eligible_costs": sorted({row.cost for row in eligible}),
            "independent_wave_basis": ("right physical flux minus left physical flux",
                                       "speed times right state minus left state"),
            "coefficient_equations": ("LF minus left physical flux", "right physical flux minus LF"),
            "coefficients": dict(zip(("minus", "plus"), result.coefficients, strict=True)),
            "constraints": ("independent exact waves", "wave sum equals flux jump", "dissipation signs",
                            "two distinct computed roots", "no full numerical flux intermediate"),
            "equal_state": equal_state,
            "candidates": [{**asdict(row), "schedule": asdict(graphs[row.name].stage("wave"))}
                           for row in result.candidates],
            "cost": {"scope": "static scalar arithmetic in the wave stage per component",
                     "weights": {"const": 0, "add": 1, "sub": 1, "mul": 1},
                     "rank": ["arithmetic count", "candidate name"]},
        },
        "source_recomputation_counts": c.recomputation_counts(pin_path),
    })


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=MANIFEST)
    parser.add_argument("--pin", type=Path, help="Path to the exact public C blob")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    try:
        data = manifest_bytes(args.pin)
        if args.check:
            exact.require(args.output.read_bytes() == data, f"Stale Euler-wave synthesis: {args.output}")
        else:
            args.output.write_bytes(data)
    except (ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    from ew_synthesis import main as generate_manifest

    generate_manifest()
