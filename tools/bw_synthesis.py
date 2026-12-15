"""Select the frozen direct-wave Burgers graph under a strict order constraint."""

import argparse
from dataclasses import asdict, dataclass, replace
from fractions import Fraction
from pathlib import Path

import bg_synthesis as bg


ROOT = bg.ROOT
C_SOURCE = "benchmarks/lanyon/bw_generated/generated.c"
LEAN_SOURCE = "CourantKernel/GeneratedBurgersWaves.lean"
MANIFEST = ROOT / "benchmarks/lanyon/bw_generated/synthesis.json"
Input, Read, Node, Output, Stage = bg.Input, bg.Read, bg.Node, bg.Output, bg.Stage
_NAMES = {"reconstruct": ("left", "right"), "direct_face": ("minus", "plus"), "physical": ("flux",),
          "boundary": ("cut_minus", "cut_plus", "transfer"), "direct_update": ("next",)}


@dataclass(frozen=True)
class Graph(bg.Graph):
    def canonical_bytes(self):
        validate(self)
        return bg.canonical_bytes({"format": 1, **asdict(self)})


def _direct_update(k):
    base = bg._direct_update(k)
    reads = (Read("q", 0, "periodic_or_clamp"), None, Read("left_trace", 0, "active_cell"),
             Read("right_trace", 0, "active_cell"), Read("plus", -1, "periodic_or_cut"),
             Read("minus", 0, "periodic_or_cut"))
    return replace(base, inputs=tuple(replace(arg, read=read) for arg, read in zip(base.inputs, reads, strict=True)))


def _boundary():
    return bg._stage("boundary", (Input("periodic", "bool"), "seam_minus", "seam_plus", "physical_left",
                                  "physical_right"), (
        ("zero", "const", "0"),
        ("cut_minus", "select", "periodic", "seam_minus", "zero"),
        ("cut_plus", "select", "periodic", "seam_plus", "zero"),
        ("open_transfer", "sub", "physical_left", "physical_right"),
        ("transfer", "select", "periodic", "zero", "open_transfer"),
    ), ("cut_minus", "cut_plus", "transfer"))


def _primitives(k):
    return bg._reconstruct(), bg._direct_face(k), bg._physical(k), _boundary(), _direct_update(k)


def _replacement_stencil(stage, name, **changes):
    items = tuple(replace(arg, read=replace(arg.read, **changes)) if arg.name == name else arg for arg in stage.inputs)
    return replace(stage, inputs=items)


def validate(graph):
    bg.require(graph.schedule == "direct_waves" and tuple(stage.name for stage in graph.stages) == tuple(_NAMES),
               "Wave constraint requires the direct-wave partitions")
    baseline = _primitives(Fraction(1, 2))
    expected = {stage.name: (stage.inputs,) for stage in baseline}
    expected["reconstruct"] += (_replacement_stencil(baseline[0], "prev", offset=1).inputs,)
    expected["direct_face"] += (_replacement_stencil(baseline[1], "right", wrap="same_seam_cell").inputs,)
    for stage in graph.stages:
        bg.require(stage.inputs in expected[stage.name], f"Invalid typed inputs or spatial reads for {stage.name}")
        types = {arg.name: arg.type for arg in stage.inputs}
        for node in stage.nodes:
            bg.require(isinstance(node.name, str) and node.name.isascii() and node.name.isidentifier()
                       and node.name not in types, f"Invalid or duplicate node {stage.name}.{node.name}")
            if node.op == "const":
                bg.require(node.type == "scalar" and node.args in (("0",), ("1/2",)),
                           f"Invalid constant for {stage.name}")
            else:
                bg.require(node.op in bg.OPS, f"Unknown operation {node.op}")
                inputs, result = bg.OPS[node.op]
                bg.require(tuple(types.get(arg) for arg in node.args) == inputs and node.type == result,
                           f"Missing, cyclic or mistyped operands for {stage.name}.{node.name}")
            types[node.name] = node.type
        bg.require(tuple(out.name for out in stage.outputs) == _NAMES[stage.name]
                   and all(types.get(out.node) == "scalar" for out in stage.outputs),
                   f"Invalid output mapping for {stage.name}")


def synthesize(mode="direct", *, schedule=None):
    result = bg.search()
    if mode == "optimized":
        bg.require(schedule in (None, result.selected), "Wrong schedule for optimized mode")
        return result.graph
    bg.require(mode == "direct" and schedule in (None, "native_fluctuations"),
               "Explicit ordered fluctuations require the native_fluctuations candidate")
    direct = next(candidate for candidate in result.candidates if candidate.name == "native_fluctuations")
    bg.require(direct.conservative_identity and direct.coefficients_match and direct.diagonal_consistency
               and direct.total is not None and direct.schedule == "direct_waves",
               "The exact coefficient solver rejected the native ordered candidate")
    graph = Graph(_primitives(bg.Specification().flux_coefficient), direct.schedule)
    validate(graph)
    return graph


def mutate_graph(graph, kind):
    validate(graph)
    stage_name = {"sign": "direct_face", "neighbor": "reconstruct", "volume": "direct_update",
                  "seam": "direct_face", "limiter": "reconstruct", "cut": "boundary"}[kind]
    stage = graph.stage(stage_name)
    if kind == "neighbor":
        changed = _replacement_stencil(stage, "prev", offset=1)
    elif kind == "seam":
        changed = _replacement_stencil(stage, "right", wrap="same_seam_cell")
    else:
        name = {"sign": "negative", "volume": "volume", "limiter": "lo_positive", "cut": "cut_plus"}[kind]
        node = stage.node(name)
        if kind == "sign":
            mutation = replace(node, op="add")
        elif kind == "volume":
            mutation = replace(node, args=node.args[::-1])
        elif kind == "limiter":
            mutation = replace(node, op="lt")
        else:
            mutation = replace(node, args=(*node.args[:2], "physical_left"))
        changed = replace(stage, nodes=tuple(mutation if item is node else item for item in stage.nodes))
    result = replace(graph, stages=tuple(changed if item is stage else item for item in graph.stages))
    validate(result)
    return result


def manifest_bytes():
    import bw_emit_c
    import bw_emit_lean

    direct, optimized = synthesize(), synthesize("optimized")
    frozen = bg.MANIFEST.read_bytes()
    bg.require(frozen == bg.manifest_bytes(), "Frozen shared-face synthesis failed its regeneration check")
    generated = {C_SOURCE: bw_emit_c.render(direct).encode("utf-8"),
                 LEAN_SOURCE: bw_emit_lean.render(direct).encode("utf-8"),
                 bg.C_SOURCE: bw_emit_c.render(optimized).encode("utf-8"),
                 bg.LEAN_SOURCE: (ROOT / bg.LEAN_SOURCE).read_bytes()}
    for path, source in generated.items():
        file = ROOT / path
        bg.require(file.is_file() and file.read_bytes() == source, f"Generated source differs from {path}")
    frozen_candidates = bg.search().candidates
    rejected = []
    for candidate in frozen_candidates:
        if candidate.name != "native_fluctuations":
            try:
                synthesize("direct", schedule=candidate.name)
            except ValueError:
                rejected.append(candidate.name)
            else:
                raise ValueError(f"Wave constraint accepted a different order: {candidate.name}")
    selected = next(candidate for candidate in frozen_candidates if candidate.name == "native_fluctuations")
    pinned = ("docs/BURGERS-WAVE-SYNTHESIS.md", "lean-toolchain", "solver/burgers.c",
              "solver/burgers.h", "solver/burgers_internal.h", "solver/burgers_spatial.h",
              "CourantKernel/BurgersLine.lean", "CourantKernel/BurgersEvolution.lean",
              "Tests/R37Signatures.lean", "Tests/BurgersWavesDeployment.lean", "specs/R37-STATEMENTS-v1.txt",
              "tools/bg_synthesis.py",
              "tools/bg_emit_c.py", "tools/bw_synthesis.py", "tools/bw_emit_c.py", "tools/bw_emit_lean.py",
              "benchmarks/lanyon/bw_generated/test_synthesis.py")
    return bg.canonical_bytes({
        "format": 1,
        "selection": {"mode": "direct", "chosen": selected.name, "candidate": asdict(selected),
                      "optimized_winner": bg.search().selected, "rejected_under_direct_constraint": rejected,
                      "constraint": "two signed waves, volume subtraction, and original arithmetic order"},
        "graph_sha256": {"direct": bg._sha(direct.canonical_bytes()),
                         "optimized": bg._sha(optimized.canonical_bytes())},
        "shared_face_manifest_sha256": bg._sha(frozen),
        "generated_sha256": {path: bg._sha(source) for path, source in generated.items()},
        "sources_sha256": {path: bg._sha((ROOT / path).read_bytes()) for path in pinned},
    })


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=MANIFEST)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    try:
        encoded = manifest_bytes()
        if args.check:
            bg.require(args.output.is_file() and args.output.read_bytes() == encoded,
                       f"Generated synthesis manifest differs from {args.output}")
        else:
            args.output.write_bytes(encoded)
    except (ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    from bw_synthesis import main as generate_manifest

    generate_manifest()
