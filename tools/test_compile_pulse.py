"""Pulse compiler checks for case coverage, native plans, and manifest integrity."""

import ctypes as ct
from fractions import Fraction
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import compile_pulse as compiler
import pulse_graph
import pulse_verification as checks


class TestPulseCases(unittest.TestCase):
    def test_complete_fixture_set(self):
        all_cases = checks.cases()
        self.assertEqual(len({c.name for c in all_cases}),17)
        self.assertIn(-0.0,all_cases[4].initial)
        self.assertEqual(checks.bits(all_cases[4].initial[1]),1<<63)
        for case in all_cases:
            plan = checks.independent_plan(case)
            self.assertEqual(len(case.initial),case.cells)
            self.assertGreaterEqual(plan["steps"],1)
            if case.name.startswith("deployment_"):
                self.assertEqual(plan["steps"],143)
                self.assertEqual(case.initial,case.exact)

    def test_periodic_overlap_reference(self):
        self.assertEqual(checks.pulse_averages(4,Fraction(7,8),Fraction(1,8),1),(0.5,0.0,0.0,0.5))
        self.assertEqual(checks.pulse_averages(4,Fraction(3,4),Fraction(7,8),1,Fraction(1,4)),(0.5,0.0,0.0,0.0))

    def test_short_and_explicit_normalize_identically(self):
        examples = compiler.ROOT/"examples"
        short = pulse_graph.load_spec(examples/"pulse-short.json")
        explicit = pulse_graph.load_spec(examples/"pulse-explicit.json")
        self.assertEqual(short.canonical_bytes(),explicit.canonical_bytes())
        self.assertEqual(compiler.problem_case(short),compiler.problem_case(explicit))
        self.assertTrue(compiler.is_deployment_problem(short))
        self.assertTrue(compiler.is_deployment_problem(explicit))
        self.assertFalse(compiler.is_deployment_problem(pulse_graph.Problem(
            64,Fraction(1),Fraction(2),Fraction(9,10),pulse_graph.Pulse(Fraction(1,8),Fraction(1,2),Fraction(1)))))

    def test_manifest_changed_field_and_trace_bit(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            (folder/"graph.json").write_bytes(b"{}\n")
            digest = compiler.manifest_files(folder)
            compiler.check_artifacts(folder,digest)
            with self.assertRaisesRegex(ValueError,"Artifact contents differ"):
                compiler.check_artifacts(folder,{**digest,"graph.json":"0"*64})
            with self.assertRaisesRegex(ValueError,"Artifact contents differ"):
                compiler.check_artifacts(folder,{**digest,"extra":"0"*64})
        good = ((checks.bits(-0.0),checks.bits(1.0)),)
        with self.assertRaisesRegex(ValueError,"step 0 cell 0"):
            checks.compare_bits(good,((checks.bits(0.0),checks.bits(1.0)),),"mutant")

    def test_convergence_rejects_plateaus_and_insufficient_order(self):
        groups = tuple((sign,n) for sign in ("positive","negative") for n in checks.CONVERGENCE_GRIDS)
        rows = [{"name":f"sine_{sign}_{n}","mean_absolute_error":1/n} for sign,n in groups]
        with self.assertRaisesRegex(ValueError,"final order is below 1.5"):
            checks.convergence(rows)
        for row in rows:
            row["mean_absolute_error"] = 1/64
        with self.assertRaisesRegex(ValueError,"did not converge monotonically"):
            checks.convergence(rows)


class TestStrictNative(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scratch = TemporaryDirectory(prefix="pulse-native-test-")
        cls.addClassCleanup(cls.scratch.cleanup)
        cls.path = Path(cls.scratch.name)
        compiler.write_c(cls.path,pulse_graph.default_graph())
        cls.lib,_ = compiler.compile_native(cls.path,"clang")

    def test_runtime_plan_retry_and_exact_product_gate(self):
        target = math.nextafter(1.0,0.0)
        retry_a,retry_t = map(float.fromhex,("0x1.f7b80b134d20ap+14","0x1.657b9c8b66bbfp-15"))
        invalid_a,invalid_t = map(float.fromhex,("0x1.c49e1b0f3afb2p+19","0x1.ebc1bceb22074p-10"))
        cfg = checks.Config(321,1.0,retry_a,retry_t,target)
        plan = checks.PlanValues()
        self.assertEqual(self.lib.ck_pulse_plan_eval(ct.byref(cfg),ct.byref(plan)),0)
        self.assertEqual(plan.steps,442)
        self.assertLessEqual(Fraction(retry_a)*Fraction(plan.scale),1)
        invalid = checks.Config(9,1.0,invalid_a,invalid_t,target)
        dx = 1.0/invalid.cells
        steps = math.ceil(((abs(invalid_a)/dx)*invalid_t)/target)
        dt = invalid_t/steps
        scale = dt/dx
        self.assertEqual(steps,15650)
        self.assertEqual(abs(invalid_a)*scale,1.0)
        self.assertLessEqual(Fraction(abs(invalid_a))*Fraction(dt),Fraction(dx))
        self.assertGreater(Fraction(abs(invalid_a))*Fraction(scale),1)
        rejected = checks.Case("exact_dyadic_rejection",9,invalid_a,invalid_t,target,(0.0,)*9)
        with self.assertRaisesRegex(ValueError,"Exact CFL of stored parameters exceeds 1"):
            checks.independent_plan(rejected)
        self.assertEqual(self.lib.ck_pulse_plan_eval(ct.byref(invalid),ct.byref(plan)),1)
        self.assertEqual(plan.steps,442)

    def test_negative_zero_speed_bits(self):
        case = checks.Case("negative_zero_velocity",5,-0.0,0.37,0.9,(-0.0,-0.25,0.125,0.0,0.25))
        a = checks.trace_native(self.lib,case)
        ref = checks.trace_native(self.lib,case,"wave1")
        self.assertEqual(a[0]["negative_speed"],1<<63)
        self.assertEqual(a[0]["positive_speed"],0)
        self.assertEqual(a,ref)

    def test_independent_flux_and_invariant_gates(self):
        case = checks.cases()[4]
        plan,states = checks.trace_native(self.lib,case)
        final = tuple(map(checks.decode,states[1]))
        for error,message in ((0.125,"Independent flux formulation disagrees"),
                              (2.0e-12,"violated mean, range or periodic variation limits")):
            with self.subTest(error=error):
                mutated = (plan,(states[0],checks.field_bits(tuple(x+error for x in final))))
                with self.assertRaisesRegex(ValueError,message):
                    checks.check_case(case,mutated,mutated,mutated)

    def test_runtime_trace_and_standalone_demo(self):
        case = checks.cases()[0]
        actual = checks.trace_native(self.lib,case)
        baseline = checks.trace_native(self.lib,case,"wave1")
        checks.compare_bits(actual[1],baseline[1],"wave1")
        self.assertLessEqual(checks.trace_gap(case,actual[0],actual[1]),checks.FIELD_TOL)
        (self.path/"initial.f64le").write_bytes(checks.field_bytes(case.initial))
        self.assertEqual(compiler.verify_console(self.path,case,actual),actual[0])


class TestPulseCLI(unittest.TestCase):
    def cli(self,*args):
        return subprocess.run([sys.executable,"-B",str(compiler.ROOT/"tools/compile_pulse.py"),*map(str,args)],
                              cwd=compiler.ROOT,capture_output=True,text=True,timeout=300)

    def check_passed(self,result):
        self.assertEqual(result.returncode,0,result.stderr)

    def test_build_and_verified_replay_with_file_mutations(self):
        spec = compiler.ROOT/"examples/pulse-short.json"
        with TemporaryDirectory(prefix="pulse-cli-test-") as temp:
            root = Path(temp)
            bundle = root/"build"
            build = self.cli("build",spec,"--output",bundle)
            self.check_passed(build)
            record = compiler.read_json(bundle/"verification.json")
            self.assertEqual(record["plan_bits"]["steps"],143)
            self.assertEqual(record["frames"],144)
            self.assertGreater(compiler.read_json(bundle/"costs.json")["dependency_refresh_ns"],0)
            self.assertEqual(compiler.sha(bundle/"trace-generated.f64le"),record["trace_sha256"])

            changed = root/"changed"
            shutil.copytree(bundle,changed)
            trace = changed/"trace-generated.f64le"
            original = trace.read_bytes()
            trace.write_bytes(bytes((original[0]^1,))+original[1:])
            rejected = self.cli("verify",changed)
            self.assertEqual(rejected.returncode,1,rejected.stdout)
            self.assertIn("Artifact contents differ from manifest",rejected.stderr)
            trace.write_bytes(original)

            manifest = changed/"manifest.json"
            source = manifest.read_bytes()
            modified = compiler.read_json(manifest)
            modified["artifacts"]["graph.json"] = "0"*64
            manifest.write_bytes(compiler.json_bytes(modified))
            rejected = self.cli("verify",changed)
            self.assertEqual(rejected.returncode,1,rejected.stdout)
            self.assertIn("Artifact contents differ from manifest",rejected.stderr)
            manifest.write_bytes(source)

            # The supplied executable is unreadable as a program. Replay must build
            # its own image, validate the saved checksum and disclose the difference.
            demo = changed/"pulse"
            demo.write_bytes(b"this archived binary cannot execute\n")
            modified = compiler.read_json(manifest)
            modified["artifacts"]["pulse"] = compiler.sha(demo)
            manifest.write_bytes(compiler.json_bytes(modified))
            verified = self.cli("verify",changed)
            self.check_passed(verified)
            self.assertIn("Non-reproducible compiler binary hash for pulse ",verified.stdout)
            self.assertIn(modified["reproduction_key"],verified.stdout)

    def test_suite_and_archived_mutation_evidence(self):
        with TemporaryDirectory(prefix="pulse-suite-test-") as temp:
            suite = Path(temp)/"suite"
            self.check_passed(self.cli("suite","--output",suite))
            record = compiler.read_json(suite/"suite.json")
            self.assertTrue(record["passed"])
            self.assertEqual(record["case_count"],17)
            control = record["mutations"]["stored_bit"]
            archive = suite/"cases/deployment_positive"
            self.assertTrue(control["rejected"])
            self.assertEqual(control["original_sha256"],compiler.sha(archive/"trace-generated.f64le"))
            self.assertNotEqual(control["original_sha256"],control["mutant_sha256"])
            for provider in ("wave1","lean"):
                witness = control["references"][provider]
                self.assertTrue(witness["rejected"])
                self.assertEqual(witness["sha256"],compiler.sha(archive/f"trace-{provider}.f64le"))
                self.assertEqual(witness["reason"],f"{provider} step 1 cell 0 differs in binary64 bits")
            self.assertEqual(record["mutations"]["manifest"]["reason"],"Artifact contents differ from manifest")


if __name__ == "__main__":
    unittest.main()
