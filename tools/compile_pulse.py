#!/usr/bin/env python3
"""Generate and verify one periodic advection solver from a rational JSON specification."""

import argparse
import ctypes as ct
from dataclasses import replace
from fractions import Fraction
import json
from pathlib import Path
import shlex
import stat
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns

import pulse_c
import pulse_graph
import pulse_lean
import pulse_verification as checks


ROOT = Path(__file__).resolve().parents[1]
FP_FLAGS = ("-O3","-fno-fast-math","-ffp-contract=off")
C_FLAGS = ("-std=c11",*FP_FLAGS,"-Wall","-Wextra","-Wpedantic","-Werror")
WAVE1 = ("wave1.c","wave1.h","wave1_internal.h","wave1_spatial.h")
INPUT_MAX = 2**22
COMMAND_TIMEOUT = 180
DEPENDENCY_REFRESH = ("lake","build","--wfail","CourantKernel")
COMPILER_BINARIES = {"pulse","pulse.dylib","pulse.so","PulseFloat"}
SOURCE_FILES = (
    "docs/PULSE-COMPILER-PRD.md","tools/compile_pulse.py","tools/pulse_verification.py",
    "tools/pulse_graph.py","tools/pulse_c.py","tools/pulse_lean.py","tools/check_axiom_manifest.py",
    "lean-toolchain","lakefile.toml","lake-manifest.json",*(f"solver/{name}" for name in WAVE1),
)


def sha(path):
    return checks.sha256(path.read_bytes())


def json_bytes(value):
    return (json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+"\n").encode("utf-8")


def unique_pairs(items):
    result = {}
    for key,value in items:
        checks.require(key not in result,f"Duplicate manifest key: {key}")
        result[key] = value
    return result


def read_json(path):
    def reject(token):
        raise ValueError(f"Nonfinite JSON value: {token}")

    return json.loads(path.read_bytes(),object_pairs_hook=unique_pairs,parse_constant=reject)


def run(command, *, cwd=ROOT, check=True):
    return subprocess.run(command,cwd=cwd,check=check,capture_output=True,text=True,timeout=COMMAND_TIMEOUT)


def clean_text(text, build=None):
    if build is not None:
        text = text.replace(str(build),"$BUILD")
    return text.replace(str(ROOT),"$REPO")


def compiler_actions(cc,args,folder):
    dry = run([cc,"-###",*args],cwd=folder).stderr
    actions = [shlex.split(line) for line in dry.splitlines() if '"-cc1"' in line]
    unsafe = {"-ffast-math","-menable-unsafe-fp-math","-menable-no-infs","-menable-no-nans","-fno-signed-zeros",
              "-fapprox-func","-freciprocal-math","-funsafe-math-optimizations","-fassociative-math",
              "-ffinite-math-only","-ffp-contract=fast","-ffp-contract=on"}
    checks.require(len(actions)==2 and all("-ffp-contract=off" in args and not unsafe.intersection(args) for args in actions),
                   "Clang actions do not use the expected strict floating-point options")
    targets = {args[args.index("-triple")+1] for args in actions}
    checks.require(len(targets)==1,"Clang compiled the C driver and solver for different targets")
    return {"command":["clang",*args],"target":targets.pop(),"fp_contract":"off","translation_units":len(actions)}


def write_c(folder,graph):
    (folder/"Pulse.c").write_text(pulse_c.render(graph),encoding="utf-8")
    for name in WAVE1:
        (folder/name).write_bytes((ROOT/"solver"/name).read_bytes())


def compile_native(folder,cc, *, demo=True):
    version = run([cc,"--version"]).stdout.splitlines()[0]
    checks.require("clang version" in version.lower(),"Use Clang for strict native compilation")
    shared = "pulse.dylib" if sys.platform == "darwin" else "pulse.so"
    variants = [["-fPIC","-shared","-o",shared]]
    if demo:
        variants.append(["-DCK_PULSE_MAIN","-o","pulse"])
    builds = {}
    for args in variants:
        full = [*C_FLAGS,"-I",".",*args,"Pulse.c","wave1.c","-lm"]
        record = compiler_actions(cc,full,folder)
        result = run([cc,*full],cwd=folder,check=False)
        checks.require(result.returncode==0,clean_text(result.stderr,folder))
        builds[args[-1]] = record
    return checks.setup(ct.CDLL(str(folder/shared))),{"version":version,"builds":builds}


def source_hashes():
    paths = set(SOURCE_FILES)
    paths.update(str(path.relative_to(ROOT)) for path in (ROOT/"CourantKernel").rglob("*.lean"))
    return {path:sha(ROOT/path) for path in sorted(paths)}


def dependencies():
    mathlib = ROOT/".lake/packages/mathlib"
    checks.require(mathlib.is_dir() and (ROOT/".lake/build/lib/lean/CourantKernel/LimitedWave.olean").is_file(),
                   "Build the repository Lean dependencies before running this compiler")
    versions = run(["lake","env","lean","--version"]).stdout.strip()
    return {"lean_toolchain":(ROOT/"lean-toolchain").read_text().strip(),"lean_version":versions,
            "mathlib_revision":run(["git","rev-parse","HEAD"],cwd=mathlib).stdout.strip(),
            "refresh_command":list(DEPENDENCY_REFRESH),
            "reused":["Lean toolchain","Mathlib package and compiled modules","CourantKernel compiled dependency modules"]}


def check_standard_axioms(folder):
    run([sys.executable,"-B","tools/check_axiom_manifest.py"])
    command = ["lake","env","lean","-DwarningAsError=true","CourantKernel/AxiomAudit.lean"]
    result = run(command,check=False)
    checks.require(result.returncode==0,clean_text(result.stdout+result.stderr,folder))
    return {"passed":True,"command":command,"stdout_sha256":checks.sha256(result.stdout.encode("utf-8"))}


def graph_plan(case,problem,graph):
    plan = pulse_graph.evaluate_plan(problem,graph)
    observed = {"steps":plan.steps,**{key:checks.bits(getattr(plan,key)) for key in checks.PLAN_FIELDS}}
    checks.require(observed == checks.independent_plan(case),"Graph schedule differs from the independent plan")


def problem_case(problem):
    n,_,a,t,target = problem.config()
    initial = problem.initial_values()
    shape = problem.initial
    exact_initial = checks.pulse_averages(n,shape.left,shape.right,shape.height)
    checks.require(checks.field_bits(initial)==checks.field_bits(exact_initial),"Spec initialization disagrees with exact pulse overlaps")
    exact = checks.pulse_averages(n,shape.left,shape.right,shape.height,problem.velocity*problem.final_time)
    return checks.Case("input_pulse",n,a,t,target,initial,exact)


def is_deployment_problem(problem):
    pulse = problem.initial
    return (problem.cells,abs(problem.velocity),problem.final_time,problem.target_cfl,pulse.left,pulse.right,pulse.height) == (
        64,1,2,Fraction(9,10),Fraction(1,4),Fraction(1,2),1)


def cost(costs,key,fn,*args,**kwargs):
    began = perf_counter_ns()
    outcome = fn(*args,**kwargs)
    costs[key] = perf_counter_ns()-began
    return outcome


def replay_lean(graph,folder,cases):
    return pulse_lean.replay_float_batch(graph,folder,[case.lean() for case in cases],root=ROOT)


def write_case(folder, case, generated, wave1, lean):
    folder.mkdir(parents=True,exist_ok=True)
    checked = checks.check_case(case,generated,wave1,lean)
    (folder/"initial.f64le").write_bytes(checks.field_bytes(case.initial))
    for label,(_,states) in (("generated",generated),("wave1",wave1),("lean",lean)):
        (folder/f"trace-{label}.f64le").write_bytes(checks.trace_bytes(states))
    (folder/"final.f64le").write_bytes(checks.trace_bytes(generated[1][-1:]))
    (folder/"verification.json").write_bytes(json_bytes(checked))
    return checked


def verify_console(folder, case, generated):
    with TemporaryDirectory(prefix="pulse-console-") as scratch:
        path = Path(scratch)/"trace.f64le"
        cmd = [str(folder/"pulse"),str(case.cells),case.velocity.hex(),case.final_time.hex(),case.target_cfl.hex(),
               str(folder/"initial.f64le"),str(path)]
        report = run(cmd,cwd=folder,check=False)
        checks.require(report.returncode==0,clean_text(report.stdout+report.stderr,folder))
        words = report.stdout.split()
        checks.require(len(words) == 1+len(checks.PLAN_FIELDS),"Unexpected demo plan output")
        seen = {"steps":int(words[0]),**dict(zip(checks.PLAN_FIELDS,(checks.bits(float.fromhex(x)) for x in words[1:]),strict=True))}
        checks.require(seen == generated[0],"Standalone demo plan differs from observed native plan")
        trace = path.read_bytes()
        checks.require(trace == checks.trace_bytes(generated[1]),"Standalone demo output differs from observed native fields")
        (folder/"trace-demo.f64le").write_bytes(trace)
    return seen


def install_demo(folder,case):
    script = ("#!/bin/sh\nset -eu\noutput=${1:-}\n"
              "case $output in\n"
              "  '') output=$(mktemp -d)/demo.f64le ;;\n"
              "  /*) ;;\n"
              "  *) output=$PWD/$output ;;\n"
              "esac\n"
              "cd \"$(dirname \"$0\")\"\n"
              "printf 'Writing %s\\n' \"$output\"\n"
              f"exec ./pulse {case.cells} {case.velocity.hex()} {case.final_time.hex()} {case.target_cfl.hex()} initial.f64le \"$output\"\n")
    launch = folder/"demo.sh"
    launch.write_text(script,encoding="utf-8")
    launch.chmod(0o755)
    (folder/"README.md").write_text(
        "# Generated periodic advection demo\n\n"
        "Run `./demo.sh` to advance the supplied pulse. The script prints the location of its trace.\n"
        "Pass a fresh destination path to choose where the trace is written.\n"
        "The trace contains the initial field followed by every complete step. Each field contains one\n"
        "little-endian binary64 cell average per cell, in increasing index order.\n\n"
        "`verification.json` records the checked plan, field digests and invariant checks.\n"
        "`Pulse.lean` proves the exact real update. `PulseFloat.lean` supplies executable Float checks.\n"
        "The C program uses the same runtime plan driver for all supported inputs.\n\n"
        "The project records the Lean toolchain and reused Mathlib build. Changes to the library sources,\n"
        "generator or compiler require fresh verification before using the resulting artifact as evidence.\n"
        f"The command checks at most {INPUT_MAX:,} cell values in each complete trace.\n",encoding="utf-8")


def manifest_files(folder):
    result = {}
    for path in sorted(folder.rglob("*")):
        checks.require(not path.is_symlink(),"Bundle contains a symbolic link")
        if path.is_dir():
            continue
        rel = path.relative_to(folder).as_posix()
        checks.require(stat.S_ISREG(path.stat().st_mode),"Bundle contains a nonregular file")
        if rel != "manifest.json":
            result[rel] = sha(path)
    return result


def reproducible_files(paths):
    stable_names = {"specification.json","graph.json","Pulse.c","Pulse.lean","PulseFloat.lean","PulseFloat.c",
                    "PulseAudit.lean","README.md","demo.sh",
                    "verification.json","suite.json",*WAVE1}
    return {file:digest for file,digest in paths.items() if Path(file).name in stable_names or file.endswith(".f64le")}


def manifest_record(folder,mode,sources,toolchain,c_build,proof,lean_record):
    hashes = manifest_files(folder)
    stable = reproducible_files(hashes)
    return {"format":1,"mode":mode,"sources":sources,"toolchain":toolchain,"native_build":c_build,
            "proof":proof,"lean_float":lean_record,"artifacts":hashes,"reproducible_artifacts":stable,
            "reproduction_key":checks.sha256(json_bytes(stable))}


def mutate_node(graph,stage_name,node_name,**changes):
    stage = graph.stage(stage_name)
    nodes = tuple(replace(node,**changes) if node.name == node_name else node for node in stage.nodes)
    return replace(graph,stages=tuple(replace(s,nodes=nodes) if s == stage else s for s in graph.stages))


def mutate_offset(graph):
    stage = graph.stage("reconstruct")
    inputs = tuple(replace(arg,read=replace(arg.read,offset=1)) if arg.name == "q_prev" else arg for arg in stage.inputs)
    return replace(graph,stages=tuple(replace(s,inputs=inputs) if s == stage else s for s in graph.stages))


def trace_mutations(graph,cc,canonical):
    source = pulse_c.render(graph)
    wrong_seam = "pulse_waves(right[n-1], left[0]"
    checks.require(source.count(wrong_seam)==1,"Cannot identify the periodic seam in the generated C")
    mutations = {"sign":mutate_node(graph,"update","next",op="add"),
                 "offset":mutate_offset(graph),
                 "slope":mutate_node(graph,"reconstruct","slope",op="sub"),
                 "predictor":mutate_node(graph,"reconstruct","factor",op="add"),
                 "within_cell":mutate_node(graph,"update","trace_jump",args=("left_here","right_here")),
                 "seam":graph}
    fixtures = {case.name:case for case in checks.cases()}
    witnesses = tuple(fixtures[k] for k in ("nonsymmetric_5","limiter_ties","seam_initial","seam_crossing"))
    result = {}
    with TemporaryDirectory(prefix="pulse-mutants-") as temp:
        for label,mutant in mutations.items():
            folder = Path(temp)/label
            folder.mkdir()
            write_c(folder,mutant)
            if label == "seam":
                (folder/"Pulse.c").write_text(source.replace(wrong_seam,"pulse_waves(right[n-1], left[1]",1),encoding="utf-8")
            lib,_ = compile_native(folder,cc,demo=False)
            gaps,mismatches = {},[]
            for case in witnesses:
                plan,states = checks.trace_native(lib,case)
                gaps[case.name] = checks.trace_gap(case,plan,states)
                try:
                    checks.compare_bits(canonical[case.name][1],states,label)
                except ValueError:
                    mismatches.append(case.name)
            checks.require(mismatches and max(gaps.values())>checks.FIELD_TOL,
                           f"{label} mutation escaped the independent reference")
            result[label] = {"rejected":True,"mutant_graph_sha256":checks.sha256(mutant.canonical_bytes()),
                             "mutant_source_sha256":sha(folder/"Pulse.c"),"reference_gaps":gaps,
                             "trace_mismatch_cases":mismatches}
    return result


def reject_mutation(action,message):
    try:
        action()
    except ValueError as error:
        checks.require(message in str(error),f"Mutation was rejected for another reason: {error}")
        return True
    raise ValueError(f"Mutation escaped rejection: {message}")


def stored_trace_mutation(folder):
    archive = folder/"cases/deployment_positive"
    record = read_json(archive/"verification.json")
    cells,frames = record["cells"],record["frames"]
    generated = archive/"trace-generated.f64le"
    original = checks.read_trace(generated,cells,frames)
    original_digest = sha(generated)
    step,cell,xor_mask = 1,0,1
    data = bytearray(generated.read_bytes())
    data[8*(step*cells+cell)] ^= xor_mask
    references = {}
    with TemporaryDirectory(prefix="pulse-trace-bit-") as temp:
        path = Path(temp)/generated.name
        path.write_bytes(data)
        changed = checks.read_trace(path,cells,frames)
        checks.require(original[step][cell]^changed[step][cell]==xor_mask,"Stored mutation did not flip the intended bit")
        for name in ("wave1","lean"):
            reference_path = archive/f"trace-{name}.f64le"
            baseline = checks.read_trace(reference_path,cells,frames)
            checks.compare_bits(baseline,original,name)
            message = f"{name} step {step} cell {cell} differs in binary64 bits"
            rejected = reject_mutation(lambda:checks.compare_bits(baseline,changed,name),message)
            references[name] = {"sha256":sha(reference_path),"rejected":rejected,"reason":message}
        mutant_digest = sha(path)
    checks.require(sha(generated)==original_digest,"Stored-bit control modified the original trace")
    return {"rejected":True,"step":step,"cell":cell,"xor_mask":xor_mask,"original_sha256":original_digest,
            "mutant_sha256":mutant_digest,"references":references}


def extra_mutations(folder,graph,manifest_args):
    real = pulse_lean.render_real(graph)
    begin = real.index("theorem advance_eq_limitedWave")
    prefix,proof = real[:begin],real[begin:]
    marker = ":= by\n"
    checks.require(marker in proof,"Could not locate the generated proof body")
    broken = prefix+proof.replace(marker,marker+"  exact False.elim (by trivial)\n",1)
    with TemporaryDirectory(prefix="pulse-broken-proof-") as temp:
        path = Path(temp)/"Broken.lean"
        path.write_text(broken,encoding="utf-8")
        output = run(["lake","env","lean","-DwarningAsError=true",str(path)],check=False)
        checks.require(output.returncode != 0 and "error:" in output.stdout+output.stderr,"Broken Lean proof passed")
    original = manifest_record(folder,"suite",*manifest_args)
    bad = {**original,"artifacts":{**original["artifacts"],"graph.json":"0"*64}}
    with TemporaryDirectory(prefix="pulse-manifest-mutation-") as temp:
        path = Path(temp)/"manifest.json"
        path.write_bytes(json_bytes(original))
        read_manifest(folder,path)
        path.write_bytes(json_bytes(bad))
        reason = "Artifact contents differ from manifest"
        mismatch = reject_mutation(lambda:read_manifest(folder,path),reason)
    return {"proof":{"rejected":True,"mutant_source_sha256":checks.sha256(broken.encode("utf-8"))},
            "stored_bit":stored_trace_mutation(folder),
            "manifest":{"rejected":mismatch,"changed_field":"artifacts.graph.json","reason":reason}}


def strip_elapsed(value):
    if isinstance(value,dict):
        return {k:strip_elapsed(v) for k,v in value.items() if not k.endswith(("_seconds","_ns","_elapsed"))}
    if isinstance(value,(list,tuple)):
        return [strip_elapsed(v) for v in value]
    return value


def check_artifacts(folder,expected):
    checks.require(isinstance(expected,dict) and manifest_files(folder)==expected,"Artifact contents differ from manifest")


def read_manifest(folder,path):
    record = read_json(path)
    expected_keys = {"format","mode","sources","toolchain","native_build","proof","lean_float","artifacts",
                     "reproducible_artifacts","reproduction_key"}
    checks.require(isinstance(record,dict) and set(record)==expected_keys and type(record["format"]) is int
                   and record["format"]==1 and record["mode"] in ("build","suite"),
                   "Unexpected manifest schema or mode")
    check_artifacts(folder,record["artifacts"])
    checks.require(isinstance(record["lean_float"],dict) and "PulseFloat" in record["artifacts"] and
                   record["lean_float"].get("binary_sha256")==record["artifacts"]["PulseFloat"],
                   "Lean Float binary digest differs from the artifact manifest")
    return record


def check_cost_record(record,mode):
    keys = {"dependency_refresh_ns","generation_ns","native_compilation_ns","standard_axiom_check_ns","generated_proof_check_ns",
            "lean_float_total_ns","native_execution_ns","verification_ns"}
    if mode == "build":
        keys.add("demo_execution_ns")
    checks.require(isinstance(record,dict) and set(record)==keys|{"lean_float_detail"} and
                   all(type(record[k]) is int and record[k]>0 for k in keys),"Invalid generation cost record")
    lean = record["lean_float_detail"]
    checks.require(isinstance(lean,dict) and set(lean)=={"emit_seconds","check_seconds","compile_seconds","execute_seconds"}
                   and all(type(x) is float and x>0 for x in lean.values())
                   and sum(lean.values()) <= record["lean_float_total_ns"]/1e9,"Invalid Lean Float cost record")


def build(folder,cc,spec=None):
    costs = {}
    raw = spec.read_bytes() if spec is not None else None
    graph = pulse_graph.default_graph()
    if raw is None:
        measured_cases = checks.cases()
        problem = None
    else:
        problem = pulse_graph.parse_spec(raw)
        computed = pulse_graph.evaluate_plan(problem,graph)
        checks.require(problem.cells*(computed.steps+1) <= INPUT_MAX,
                       f"Complete trace would exceed the {INPUT_MAX:,}-value verification limit")
        measured_cases = (problem_case(problem),)
        graph_plan(measured_cases[0],problem,graph)
    sources = source_hashes()
    folder = Path(folder).resolve()
    folder.mkdir(parents=True,exist_ok=False)
    cost(costs,"dependency_refresh_ns",run,DEPENDENCY_REFRESH)
    toolchain = dependencies()

    def emit():
        (folder/"graph.json").write_bytes(graph.canonical_bytes())
        if problem is not None:
            (folder/"input.json").write_bytes(raw)
            (folder/"specification.json").write_bytes(problem.canonical_bytes())
            install_demo(folder,measured_cases[0])
        write_c(folder,graph)
        (folder/"Pulse.lean").write_text(pulse_lean.render_real(graph),encoding="utf-8")
        (folder/"PulseFloat.lean").write_text(pulse_lean.render_float(graph),encoding="utf-8")

    cost(costs,"generation_ns",emit)
    lib,c_metadata = cost(costs,"native_compilation_ns",compile_native,folder,cc)
    with TemporaryDirectory(prefix="pulse-lean-") as path:
        scratch = Path(path)
        standard = cost(costs,"standard_axiom_check_ns",check_standard_axioms,scratch)
        real_proof = cost(costs,"generated_proof_check_ns",pulse_lean.check_real,graph,scratch,root=ROOT)
        lean,lean_metadata = cost(costs,"lean_float_total_ns",replay_lean,graph,scratch,measured_cases)
        for filename in ("Pulse.lean","PulseFloat.lean"):
            checks.require((scratch/filename).read_bytes()==(folder/filename).read_bytes(),
                           f"Replayed {filename} differs from the emitted source")
        for filename in ("PulseFloat.c","PulseFloat","PulseAudit.lean"):
            (folder/filename).write_bytes((scratch/filename).read_bytes())
        (folder/"PulseFloat").chmod(0o755)
        checks.require(sha(folder/"PulseFloat")==lean_metadata["binary_sha256"] and
                       sha(folder/"PulseFloat.c")==lean_metadata["backend_source_sha256"],"Lean backend artifact digest differs")
    proof = {"standard":standard,"generated":strip_elapsed(real_proof)}
    manifest_args = (sources,toolchain,c_metadata,proof,strip_elapsed(lean_metadata))

    def traces():
        return {case.name:(checks.trace_native(lib,case),checks.trace_native(lib,case,"wave1")) for case in measured_cases}

    native = cost(costs,"native_execution_ns",traces)
    if spec is not None:
        case = measured_cases[0]
        generated = native[case.name][0]
        if is_deployment_problem(problem):
            checks.require(generated[0]["steps"]==143,"The deployment specification must use exactly 143 steps")
        (folder/"initial.f64le").write_bytes(checks.field_bytes(case.initial))
        cost(costs,"demo_execution_ns",verify_console,folder,case,generated)

    def verify():
        result = []
        for case,lean_trace in zip(measured_cases,lean,strict=True):
            dest = folder if spec is not None else folder/"cases"/case.name
            result.append(write_case(dest,case,*native[case.name],lean_trace))
        if spec is None:
            generated = {key:value[0] for key,value in native.items()}
            mutations = {**trace_mutations(graph,cc,generated),**extra_mutations(folder,graph,manifest_args)}
            suite = {"passed":True,"case_count":len(result),"cases":result,"convergence":checks.convergence(result),
                     "mutations":mutations,"field_tolerance":checks.FIELD_TOL,"mean_tolerance":checks.MEAN_TOL,
                     "range_tolerance":checks.RANGE_TOL,"tv_tolerance":checks.TV_TOL}
            (folder/"suite.json").write_bytes(json_bytes(suite))

    cost(costs,"verification_ns",verify)
    costs["lean_float_detail"] = {key:value for key,value in lean_metadata.items()
                                  if key.endswith(("_seconds","_ns","_elapsed"))}
    check_cost_record(costs,"build" if spec is not None else "suite")
    (folder/"costs.json").write_bytes(json_bytes(costs))
    checks.require(source_hashes()==sources,"A source changed during the build")
    manifest = manifest_record(folder,"build" if spec is not None else "suite",*manifest_args)
    (folder/"manifest.json").write_bytes(json_bytes(manifest))
    return manifest


def verify_bundle(folder,cc):
    folder = Path(folder).resolve()
    record = read_manifest(folder,folder/"manifest.json")
    check_cost_record(read_json(folder/"costs.json"),record["mode"])
    checks.require(record["sources"]==source_hashes(),"A manifest source digest differs. Rebuild with current sources.")
    stable = reproducible_files(record["artifacts"])
    checks.require(record["reproducible_artifacts"]==stable and record["reproduction_key"]==checks.sha256(json_bytes(stable)),
                   "Reproduction digest differs from manifest")
    with TemporaryDirectory(prefix="pulse-verify-") as scratch:
        rebuilt = build(Path(scratch)/"bundle",cc,folder/"input.json" if record["mode"]=="build" else None)
        for key in ("format","mode","sources","toolchain","native_build","proof","reproduction_key"):
            checks.require(json_bytes(record[key])==json_bytes(rebuilt[key]),f"Manifest field differs from fresh regeneration: {key}")
        archive_lean = {k:v for k,v in record["lean_float"].items() if k!="binary_sha256"}
        fresh_lean = {k:v for k,v in rebuilt["lean_float"].items() if k!="binary_sha256"}
        checks.require(json_bytes(archive_lean)==json_bytes(fresh_lean),"Manifest field differs from fresh regeneration: lean_float")
        checks.require(record["reproducible_artifacts"]==rebuilt["reproducible_artifacts"],
                       "Freshly generated artifacts differ from the archive")
        archive,fresh = (build["artifacts"] for build in (record,rebuilt))
        checks.require(archive.keys()==fresh.keys(),"Archive file list does not match the fresh build")
        exempt = COMPILER_BINARIES|{"costs.json"}
        checks.require(all(archive[k]==fresh[k] for k in archive.keys()-exempt),
                       "Archive contains an artifact that differs from the fresh build")
        for path in sorted(archive.keys()&COMPILER_BINARIES):
            if archive[path]!=fresh[path]:
                print(f"Non-reproducible compiler binary hash for {path} (archive {archive[path]}, fresh {fresh[path]})")
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command",required=True)
    make = commands.add_parser("build",help="Compile and verify one input pulse")
    make.add_argument("spec",type=Path)
    make.add_argument("--output",type=Path,required=True)
    suite = commands.add_parser("suite",help="Run all accuracy and mutation controls")
    suite.add_argument("--output",type=Path,required=True)
    replay = commands.add_parser("verify",help="Replay an archive in a fresh directory")
    replay.add_argument("directory",type=Path)
    for command in (make,suite,replay):
        command.add_argument("--cc",default="clang")
    args = parser.parse_args(argv)
    try:
        if args.command == "verify":
            outcome = verify_bundle(args.directory,args.cc)
        else:
            outcome = build(args.output,args.cc,args.spec if args.command=="build" else None)
    except (ValueError,OSError,subprocess.SubprocessError) as error:
        if isinstance(error,subprocess.CalledProcessError):
            detail = error.stderr or error.stdout or str(error)
        else:
            detail = str(error)
        print(f"Pulse compiler failed: {detail}",file=sys.stderr)
        return 1
    print(f"Verified {outcome['mode']} {outcome['reproduction_key']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
