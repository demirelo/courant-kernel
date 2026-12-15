"""Check R39 search, issued source identity and live signed components."""

from dataclasses import replace
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools"))
import eu_synthesis as eu
import ew_emit_c as emit
import ew_synthesis as ew


def exact_wave(left_u, right_u, left_flux, right_flux, speed):
    face_flux = (left_flux + right_flux - speed * (right_u - left_u)) / 2
    return {"minus": face_flux - left_flux, "plus": right_flux - face_flux}


class Synthesis(unittest.TestCase):
    def test_costs_and_exact_rejections(self):
        report = ew.search()
        rows = {row.name: row for row in report.candidates}
        self.assertEqual(set(rows), {"factored_shared", "split_shared", "independent_factored",
                                     "shared_face", "wrong_sign", "wrong_axis", "wrong_unused"})
        self.assertEqual({row.cost for row in rows.values() if row.cost is not None}, {7, 10})
        self.assertEqual(report.selected, "factored_shared")
        self.assertTrue(rows["shared_face"].coefficients_match)
        self.assertFalse(rows["shared_face"].two_direct_waves)
        self.assertFalse(rows["wrong_unused"].two_direct_waves)
        for row in ("wrong_sign", "wrong_axis", "wrong_unused"):
            self.assertFalse(rows[row].coefficients_match)
            self.assertIsNone(rows[row].cost)
        self.assertEqual(report.coefficients, ((Fraction(1, 2), Fraction(-1, 2)),
                                               (Fraction(1, 2), Fraction(1, 2))))

    def test_exact_distinct_waves_and_zero_jumps(self):
        samples = ((Fraction(1, 3), Fraction(-2, 5), Fraction(-3, 2), Fraction(5, 7), Fraction(4, 3)),
                   (Fraction(-2, 5), Fraction(-2, 5), Fraction(5, 7), Fraction(5, 7), Fraction(4, 3)),
                   (Fraction(-2, 5), Fraction(1, 3), Fraction(5, 7), Fraction(5, 7), Fraction(4, 3)),
                   (Fraction(-2, 5), Fraction(-2, 5), Fraction(5, 7), Fraction(-3, 2), Fraction(4, 3)),
                   (Fraction(-2, 5), Fraction(1, 3), Fraction(5, 7), Fraction(-3, 2), Fraction(0)))
        graph = ew.synthesize()
        for sample in samples:
            args = dict(zip(("left_u", "right_u", "left_flux", "right_flux", "speed"), sample, strict=True))
            self.assertEqual(eu.evaluate(graph.stage("wave"), args), exact_wave(*sample))
        args = dict(zip(("left_u", "right_u", "left_flux", "right_flux", "speed"), samples[0], strict=True))
        for kind in ("sign", "axis", "unused"):
            candidate = ew.mutate_graph(graph, kind)
            self.assertNotEqual(eu.evaluate(candidate.stage("wave"), args), exact_wave(*samples[0]))
        stage = graph.stage("wave")
        graph = replace(graph, stages=(replace(stage, nodes=tuple(reversed(stage.nodes))), *graph.stages[1:]))
        with self.assertRaises(ValueError):
            ew.validate(graph)

    def test_source_splices_regeneration_and_call_controls(self):
        source = emit.render(ew.synthesize()).encode()
        self.assertEqual(source, emit.SOURCE.read_bytes())
        gen_prefix, public_prefix, tail = emit._sections()
        gen, public = emit.generated_source(), emit.public_source()
        self.assertEqual(gen, gen_prefix + source + tail)
        self.assertTrue(public.startswith(public_prefix))
        self.assertTrue(public.endswith(tail))
        shared = emit.shared_sweeps().encode()
        for issued in (gen, public):
            self.assertTrue(issued.endswith(shared + tail))
            self.assertEqual(issued.count(shared), 1)
            self.assertNotIn(emit._LAX, issued)
        driver = emit.DRIVER.read_bytes()
        self.assertEqual(tail, driver[driver.index(emit._UPDATE):])
        marker = b"#define ck_euler_solve lanyon_euler_solve\n"
        probe = emit.PROBE.read_bytes()
        self.assertTrue(public_prefix.startswith(probe[:probe.index(marker) + len(marker)]))
        for axis in "xy":
            for sign in ("minus", "plus", "internal"):
                kind = f"{axis}_{sign}"
                changed = emit.generated_source(sweep_mutation=kind)
                self.assertNotEqual(changed, gen)
                self.assertTrue(changed.endswith(emit.shared_sweeps(kind).encode() + tail))
                if sign != "internal":
                    changed = emit.public_source(wave_mutation=kind)
                    self.assertEqual(sum(a != b for a, b in zip(changed.splitlines(), public.splitlines(), strict=True)), 1)
        with self.assertRaises(ValueError):
            emit.public_source(wave_mutation="wrong")
        with self.assertRaises(ValueError):
            emit.generated_source(sweep_mutation="wrong")

    def test_public_pin_and_source_counts(self):
        pin = emit.pin_source()
        self.assertEqual(emit.git_blob(pin), emit.PIN_GIT_BLOB)
        with tempfile.TemporaryDirectory() as folder:
            altered = Path(folder) / "upstream.c"
            altered.write_bytes(pin + b"\n")
            with self.assertRaisesRegex(ValueError, "git blob"):
                emit.public_source(pin_path=altered)
        counts = emit.recomputation_counts()["axes"]
        for axis in "xy":
            self.assertEqual(counts[axis]["pinned"], {
                "flux_component_differences": 16, "wave_family_calls": 2, "speed_family_calls": 2,
                "flux_component_expressions_inlined": 32, "acoustic_face_radius_expressions": 20,
                "sqrt_expressions": 80, "cached_face_speed_maxima": 1,
            })
            self.assertEqual(counts[axis]["direct"]["flux_component_differences"], 4)
            self.assertEqual(counts[axis]["direct"]["sqrt_expressions"], 0)
            self.assertEqual(counts[axis]["direct"]["cached_face_speed_maxima"], 1)


_C_TEST = b"""
#include <assert.h>

static void oracle(const ck_euler_state *v, bool y, ck_euler_state *f, double *speed)
{
    const double rho = v->q[0], mx = v->q[1], my = v->q[2], e = v->q[3];
    const double p = (1.4 - 1.0) * (e - (mx * mx + my * my) / (2.0 * rho));
    const double normal = y ? my : mx;
    f->q[0] = normal;
    f->q[1] = mx * normal / rho + (y ? 0.0 : p);
    f->q[2] = my * normal / rho + (y ? p : 0.0);
    f->q[3] = (e + p) * normal / rho;
    *speed = fabs(normal / rho) + sqrt(1.4 * p / rho);
}

int main(void)
{
    const ck_euler_state q[] = {{{1.5, -0.375, 0.875, 3.25}}, {{0.875, 0.75, -0.25, 2.75}},
                                {{1.125, -0.0, 0.0, 2.0}}, {{1.125, 0.0, -0.0, 2.0}},
                                {{1.0, 0.25, 0.5, 3}}, {{2.0, -0.5, 0.5, 4}}};
    for (int axis = 0; axis < 2; ++axis) {
        for (size_t l = 0; l < sizeof(q) / sizeof(q[0]); ++l) {
            for (size_t r = 0; r < sizeof(q) / sizeof(q[0]); ++r) {
                const face_state left = physical(q[l], axis, pressure(&q[l]));
                const face_state right = physical(q[r], axis, pressure(&q[r]));
                ck_euler_state fl, fr, wm, wp;
                double sl, sr, speed = 0.0;
                oracle(q + l, axis, &fl, &sl);
                oracle(q + r, axis, &fr, &sr);
                const double alpha = fmax(sl, sr);
                ew_waves(left, right, axis, &speed, &wm, &wp);
                assert(fabs(speed - alpha) <= 5e-13);
                for (size_t k = 0; k < 4; ++k) {
                    const double numerical = (fl.q[k] + fr.q[k] - alpha * (q[r].q[k] - q[l].q[k])) / 2.0;
                    assert(fabs(wm.q[k] - (numerical - fl.q[k])) <= 5e-13);
                    assert(fabs(wp.q[k] - (fr.q[k] - numerical)) <= 5e-13);
                    if (l == r || (l == 2 && r == 3)) {
                        assert(wm.q[k] == 0.0 && wp.q[k] == 0.0);
                    }
                }
            }
        }
    }
    const ck_euler_config cfg = {.nx=1, .ny=1, .final_time=0.01, .workers=1};
    ck_euler_report report;
    ck_euler_state out;
    assert(ck_euler_solve(&cfg, q, &out, &report) == CK_EULER_OK);
    assert(memcmp(q, &out, sizeof(out)) == 0);
    assert(report.steps == 1 && report.retries == 0 && report.flattened == 0);
    for (size_t k = 0; k < 4; ++k) {
        assert(report.boundary_change[k] == 0.0);
    }
    return 0;
}
"""


@unittest.skipUnless(shutil.which("clang"), "Clang required for strict C replay")
class Native(unittest.TestCase):
    def test_both_signed_components_against_lf(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            (folder / "upstream.c").write_bytes(emit.pin_source())
            units = (("generated", emit.generated_source()), ("public", emit.public_source()))
            for name, issued in units:
                with self.subTest(provider=name):
                    src, exe = folder / f"{name}.c", folder / name
                    src.write_bytes(issued + _C_TEST)
                    warnings = ("-Wall", "-Wextra", "-Werror") if name == "generated" else ()
                    flags = ("-std=c11", "-O3", "-flto", "-fno-fast-math", "-ffp-contract=off", *warnings)
                    subprocess.run(["clang", *flags, "-I", str(ROOT / "solver"), "-I",
                                    str(ROOT / "benchmarks/lanyon/euler"), str(src), "-lm", "-o", str(exe)],
                                   check=True)
                    subprocess.run([str(exe)], check=True)


if __name__ == "__main__":
    unittest.main()
