"""Deterministic checks that run without the upstream cache."""
from fractions import Fraction as Q
from pathlib import Path
from shutil import which
from tempfile import TemporaryDirectory
import unittest

from models import constraint_fluxes, model_for, reference
from native import Compiler
from rational import Polynomial
from run import audit_variant, exact_verdict
from inventory import Entry, blob_hash
from subset import Body, Unsupported, check_expansion, flux_tokens, source_text, tokens

ADV = model_for("AdvectionDiffusion", "linear_advection_2d")
MHD = model_for("IdealMHD", "hyperbolic_ideal_mhd_3d")
FIXTURE = """
#include <math.h>
#include <stdlib.h>
#include <stdbool.h>
typedef struct { double x; double y; } linear_advection_2d_coordinates;
typedef struct { double ax; double ay; } linear_advection_2d_parameters;
typedef struct { double f; } linear_advection_2d_state;
typedef struct { double flux_f; } linear_advection_2d_flux;
static bool linear_advection_2d_parameters_valid(const linear_advection_2d_parameters *P)
{
    return P->ax != 0.0 && P->ay != 0.0;
}
static bool linear_advection_2d_state_valid(const linear_advection_2d_state *U)
{
    return U->f != 0.0;
}
static inline void linear_advection_2d_x_flux(
    const linear_advection_2d_coordinates *C, const linear_advection_2d_parameters *P,
    const linear_advection_2d_state *U, linear_advection_2d_flux *flux)
{
    double x = C->x;
    double y = C->y;
    double ax = P->ax;
    double ay = P->ay;
    double f = U->f;
    flux->flux_f = ax * f;
}
static inline void linear_advection_2d_y_flux(
    const linear_advection_2d_coordinates *C, const linear_advection_2d_parameters *P,
    const linear_advection_2d_state *U, linear_advection_2d_flux *flux)
{
    double x = C->x;
    double y = C->y;
    double ax = P->ax;
    double ay = P->ay;
    double f = U->f;
    flux->flux_f = ay * f;
}
"""


def pin_for(text):
    return Entry("AdvectionDiffusion", "0" * 40, "linear_advection_2d", "C",
                 blob_hash(text.encode("ascii")))


def exact_x(text):
    cpp, _ = source_text(text.encode("ascii"))
    outputs, _ = Body(ADV, flux_tokens(cpp, ADV, "x")[1]).run()
    return exact_verdict(outputs, reference(ADV, "x"))["status"]


class ParserTest(unittest.TestCase):
    def test_require_hash_before_parser_or_compiler(self):
        rows = audit_variant(pin_for(FIXTURE), b"broken", None)
        self.assertEqual([row["status"] for row in rows], ["hash_mismatch", "hash_mismatch"])

    def test_compiler_substitution(self):
        with self.assertRaisesRegex(Unsupported, "preprocessor changed"):
            check_expansion(FIXTURE, FIXTURE.replace("ax * f", "(ax) * f"), ADV)

    def test_source_directives(self):
        for directive in ("#define ax ay", "#if 1", '#include "bad.h"'):
            with self.subTest(directive=directive), self.assertRaisesRegex(Unsupported, "directive"):
                source_text((directive + "\n" + FIXTURE).encode())

    def test_missing_assignment_and_wrong_binding(self):
        for original, replacement, reason in (
            ("flux->flux_f = ax * f;", "", "missing flux output"),
            ("double ax = P->ax;", "double ax = P->ay;", "wrong local binding"),
            ("double ax = P->ax;", "double ax = U->ax;", "wrong local binding"),
            ("double x = C->x;", "", "missing local loads"),
            ("flux->flux_f = ax * f;", "flux->flux_f = ax * f; flux->flux_f = ax;", "duplicate"),
            ("flux->flux_f = ax * f;", "if (ax) { flux->flux_f = ax * f; }", "definition"),
        ):
            with self.subTest(reason=reason), self.assertRaisesRegex(Unsupported, reason):
                exact_x(FIXTURE.replace(original, replacement))

    def test_sign_axis_and_coefficient(self):
        self.assertEqual(exact_x(FIXTURE), "equal")
        for replacement in ("-ax * f", "ay * f", "0.5 * ax * f"):
            with self.subTest(replacement=replacement):
                self.assertEqual(exact_x(FIXTURE.replace("ax * f", replacement)), "mismatch")

    def test_divisor_checked_before_cancellation(self):
        valid = "double rho = U->rho; flux->flux_rho = (rho * rho) / (2.0 * rho * rho);"
        for divisor in ("rho-rho", "rho+rho", "rho/rho", "0.0*rho", "1.0+rho"):
            body = f"double rho = U->rho; flux->flux_rho = 0.0 / ({divisor});"
            with self.subTest(divisor=divisor), self.assertRaisesRegex(Unsupported, "illegal divisor"):
                Body(MHD, tokens(body)).run()
        # Complete an accepted body to assert denominator obligations survive normalization.
        loads = "".join(f"double {name} = {pointer}->{name};"
                        for role, pointer in (("coordinates", "C"), ("parameters", "P"), ("state", "U"))
                        for name in MHD.fields[role] if name != "rho")
        body = loads + valid + "".join(f"flux->{field} = 0.0;" for field in MHD.fields["flux"]
                                if field != "flux_rho")
        outputs, obligations = Body(MHD, tokens(body)).run()
        self.assertEqual(obligations, ["2 != 0", "rho > 0"])
        self.assertEqual(outputs["flux_rho"], Polynomial.constant(Q(1, 2)))

    def test_reject_unmodeled_arithmetic(self):
        for replacement in ("++ax * f", "ax * --f", "ax * (1/2)", "sqrt(ax) * f", "0.1 * ax * f",
                            "ax * 1.0f * f"):
            with self.subTest(replacement=replacement), self.assertRaises(Unsupported):
                exact_x(FIXTURE.replace("ax * f", replacement))

    @unittest.skipUnless(which("clang"), "clang is required for native checks")
    def test_compiled_coefficient_mutation(self):
        mutant = FIXTURE.replace("ax * f", "0.5 * ax * f")
        with TemporaryDirectory(prefix="ck-flux-test-") as directory:
            compiler = Compiler("clang", Path(directory).resolve())
            x, y = audit_variant(pin_for(mutant), mutant.encode("ascii"), compiler)
        self.assertEqual(x["exact"]["status"], "mismatch")
        self.assertEqual(x["compiled"]["credited_samples"], 40)
        self.assertEqual(x["compiled"]["status"], "mismatch")
        self.assertEqual(Q(x["compiled"]["worst_term_scaled_error"]["value"]), Q(1, 2))
        self.assertEqual(y["status"], "pass")


class FormulaTest(unittest.TestCase):
    def test_advection_burgers_and_vlasov(self):
        adv_data = {"ax": Q(-2), "ay": Q(3), "f": Q(4)}
        self.assertEqual(reference(ADV, "x", adv_data), {"flux_f": -8})
        self.assertEqual(reference(ADV, "y", adv_data), {"flux_f": 12})
        burgers = model_for("BurgersEquation", "viscous_burgers_isotropic_3d")
        for axis in burgers.axes:
            self.assertEqual(reference(burgers, axis, {"f": Q(-3, 2)}), {"flux_f": Q(9, 8)})
        vlasov = model_for("ElectrostaticVlasov", "es_vlasov_2x3v")
        values = {"q": Q(-3, 2), "m": Q(2), "f": Q(2), "vy": Q(-3), "Ez": Q(-5)}
        inactive = {"flux_Ex": 0, "flux_Ey": 0, "flux_Ez": 0}
        self.assertEqual(reference(vlasov, "y", values), inactive | {"flux_f": -6})
        self.assertEqual(reference(vlasov, "vz", values), inactive | {"flux_f": Q(15, 2)})

    def test_euler_and_mhd(self):
        euler = model_for("CompressibleEuler", "compressible_euler_2d")
        values = {"rho": Q(2), "momx": Q(2), "momy": Q(-1), "energy": Q(6), "gas_gamma": Q(3, 2)}
        self.assertEqual(reference(euler, "x", values),
                         {"flux_rho": 2, "flux_momx": Q(35, 8), "flux_momy": -1, "flux_energy": Q(67, 8)})
        self.assertEqual(reference(euler, "y", values),
                         {"flux_rho": -1, "flux_momx": -1, "flux_momy": Q(23, 8), "flux_energy": Q(-67, 16)})
        iso = model_for("CompressibleEuler", "isothermal_euler_1d")
        self.assertEqual(reference(iso, "x", {"rho": Q(2), "mom": Q(-3), "vt": Q(3, 2)}),
                         {"flux_rho": -3, "flux_mom": 9})
        values.update(momz=Q(3), Bx=Q(1), By=Q(2), Bz=Q(-1), energy=Q(10), chi=Q(1, 2), psi=Q(-1, 4))
        self.assertEqual(reference(MHD, "y", values),
                         dict(zip(MHD.fields["flux"],
                                  (-1, -3, Q(5, 4), Q(1, 2), Q(-5, 2), Q(-1, 4), Q(-5, 2), Q(-35, 8), Q(1, 2)),
                                  strict=True)))

    def test_maxwell_cyclic_and_relativistic(self):
        model = model_for("MaxwellEquations", "maxwell_3d")
        values = {"Ex": Q(1), "Ey": Q(2), "Ez": Q(3), "Bx": Q(-2), "By": Q(4), "Bz": Q(1), "c": Q(3, 2)}
        handwritten = ((0, Q(9, 4), -9, 0, -3, 2),
                       (Q(-9, 4), 0, Q(-9, 2), 3, 0, -1),
                       (9, Q(9, 2), 0, -2, 1, 0))
        for axis, expected in zip(model.axes, handwritten, strict=True):
            self.assertEqual(tuple(reference(model, axis, values).values()), expected)
        gr = model_for("GeneralRelativisticMaxwell", "gr_hyperbolic_maxwell_3d")
        values = dict(zip(gr.state, map(Q, (2, -1, 1, 1, 2, -3, 2, -1, "3/2", "1/4", "-1/2", 1)),
                          strict=True))
        values.update(c=Q(2), chi=Q(1, 2), gamma=Q(3, 4))
        physical = reference(gr, "y", values)
        self.assertEqual(tuple(physical.values()),
                         (21, 4, 4, Q(5, 2), Q(-3, 4), Q(-5, 2), Q(1, 8), Q(15, 4), 0, 0, 0, 0))
        alternate = constraint_fluxes("y", values)
        self.assertEqual(alternate, {"flux_phi": Q(-1, 2), "flux_psi": Q(6)})
        self.assertEqual({field: physical[field] - value for field, value in alternate.items()},
                         {"flux_phi": Q(5, 8), "flux_psi": Q(-9, 4)})


if __name__ == "__main__":
    unittest.main()
