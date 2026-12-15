"""Require the original API, two normals and transverse flow."""
from unittest import TestCase
from unittest.mock import patch

import euler_audit as audit


class Supplement(TestCase):
    def test_missing_axis(self):
        model = audit.native_lf.model_for("CompressibleEuler", "compressible_euler_2d")
        with self.assertRaisesRegex(ValueError, "two Euler wave directions"):
            audit.rows_for(model, {"x": {}})

    def test_transverse_flow_required(self):
        model = audit.native_lf.model_for("CompressibleEuler", "compressible_euler_2d")
        point = audit.vector.gas.pairs(model, "x")["rest_equal"][0]
        directions = {axis: {"axis": axis, "pairs": {"rest": {"left": point, "right": point}}}
                      for axis in model.axes}
        with patch.object(audit.vector, "summary", return_value={}):
            with self.assertRaisesRegex(ValueError, "prediction failed"):
                audit.rows_for(model, directions)
