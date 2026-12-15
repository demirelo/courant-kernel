"""Connect the emitted Burgers expressions to the real integrals in R20."""
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
HEADER = ROOT / "solver/burgers_volume_generated.h"
GENERATOR = ROOT / "tools/synthesize_burgers.py"

# The C literals encode the nearest binary64 values of the R20 rational
# coefficients. The Lean check uses the exact values before rounding.
RATIONALS = (Fraction(1, 3), Fraction(1, 5), Fraction(2), Fraction(4, 5))
LITERALS = {float(q).hex(): q for q in RATIONALS}


def parse_formulas(source):
    """Parse the full restricted output format, including the assignment targets."""
    lines = iter(line.strip() for line in source.splitlines()
                 if line.strip() and not re.fullmatch(r"/\* [^*]* \*/", line))

    def expect(value):
        if next(lines, None) != value:
            raise ValueError(f"Expected {value!r} in generated volume header")

    expect("#ifndef CK_BURGERS_VOLUME_GENERATED_H")
    expect("#define CK_BURGERS_VOLUME_GENERATED_H")
    expressions = {}
    for degree in (1, 2):
        count = degree + 1
        args = [f"double a{i}" for i in range(count)] + [f"double *v{i}" for i in range(count)]
        expect(f"static inline void ck_burgers_volume_p{degree}({', '.join(args)})")
        expect("{")
        expect("*v0 = 0.0;")
        for mode in range(1, count):
            match = re.fullmatch(rf"\*v{mode} = (.+);", next(lines, ""))
            if not match:
                raise ValueError("Missing modal assignment")
            terms = []
            for term in match[1].split(" + "):
                raw = re.fullmatch(r"a([012]) \* a([012])", term)
                weighted = re.fullmatch(r"(\S+) \* \(a([012]) \* a([012])\)", term)
                if raw:
                    coeff, (i, j) = Fraction(1), raw.groups()
                elif weighted and weighted[1] in LITERALS:
                    coeff, i, j = LITERALS[weighted[1]], weighted[2], weighted[3]
                else:
                    raise ValueError(f"Unknown coefficient or product {term!r}")
                if max(int(i), int(j)) > degree:
                    raise ValueError("Unavailable mode")
                terms.append(f"({coeff}) * (a{i} * a{j})")
            expressions[degree, mode] = " + ".join(terms)
        expect("}")
    expect("#endif")
    if next(lines, None) is not None:
        raise ValueError("Unexpected trailing content")
    return expressions


def lean_source(source):
    text = ["import CourantKernel.ModalFlux", "open CourantKernel.BurgersDG CourantKernel.ModalFlux"]
    for (degree, mode), rhs in parse_formulas(source).items():
        params = "a0 a1" + (" a2" if degree == 2 else "")
        k = "a2" if degree == 2 else "0"
        factor = "3*x*" if mode == 2 else ""
        lemma = "quadratic_test" if mode == 2 else "linear_test"
        text.append(f"""example ({params} : ℝ) :
    (∫ x in (-1 : ℝ)..1, {factor}(node a0 a1 {k} x)^2/2) = {rhs} := by
  rw [{lemma}]
  ring""")
    return "\n".join(text) + "\n"


def check_lean(source):
    with tempfile.TemporaryDirectory() as tmp:
        checker = Path(tmp) / "VolumeCheck.lean"
        checker.write_text(lean_source(source))
        return subprocess.run(["lake", "env", "lean", str(checker)], cwd=ROOT,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


class VolumeCertificateTests(unittest.TestCase):
    def test_generated_header(self):
        subprocess.run(["python3", str(GENERATOR), "--check"], cwd=ROOT, check=True)
        result = check_lean(HEADER.read_text())
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_wrong_location(self):
        original = HEADER.read_text()
        changed = original.replace("(a1 * a2)", "(a0 * a2)", 1)
        self.assertNotEqual(original, changed)
        result = check_lean(changed)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("unsolved goals", result.stdout)

    def test_changed_bit(self):
        old = float(Fraction(1, 3)).hex()
        changed = HEADER.read_text().replace(old, "0x1.5555555555556p-2", 1)
        with self.assertRaisesRegex(ValueError, "Unknown coefficient"):
            parse_formulas(changed)


if __name__ == "__main__":
    unittest.main()
