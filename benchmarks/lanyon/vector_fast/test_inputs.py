"""Input identity and bitwise assertions before timing."""
from collections import Counter
from dataclasses import replace
import unittest

import inputs
import measure
import synthesis


class TimedInputs(unittest.TestCase):
    def test_all_batches(self):
        seen = set()
        for seed in inputs.SEEDS:
            orders = Counter()
            zero = set()
            for batch in inputs.batches(seed):
                mode, faces = batch["mode"], batch["faces"]
                self.assertNotIn(batch["sha256"], seen)
                seen.add(batch["sha256"])
                if batch["index"]:
                    orders[mode, batch["order"]] += 1
                axis = Counter((m.prefix, a) for m, a, *_ in faces)
                self.assertEqual((len(axis), set(axis.values())), (72, {4}))
                for model, normal, left, right, fl, fr in faces:
                    self.assertTrue(all(type(v) is float for q in (left, right, fl, fr) for v in q.values()))
                    if model.kind == "vlasov" and left["f"] and fl["f"] == 0:
                        zero.add(mode)
            self.assertEqual(orders, {(m, o): 6 for m in ("stress", "normal") for o in ("AB", "BA")})
            self.assertEqual(zero, {"normal", "stress"})
        self.assertEqual(len(seen), 52)

    def test_comparator(self):
        batch = next(inputs.batches(inputs.SEEDS[0]))
        args = next(args for args in batch["faces"] if args[0].kind == "vlasov" and args[4]["f"] == 0)
        result, cert = ref = synthesis.synthesize(*args)
        inputs.assert_equal(ref, ref)
        with self.assertRaises(ValueError):
            inputs.assert_equal(ref, (result, cert | {"speed_hex": "wrong"}))
        with self.assertRaises(ValueError):
            inputs.assert_equal(ref, (replace(result, speed1=-result.speed1), cert))

    def test_reject_mutated_batch_or_order(self):
        seed = inputs.SEEDS[0]
        batches = list(inputs.batches(seed))
        measure.verify_commitment(seed, batches)
        first = batches[0]
        first["order"] = "BA" if first["order"] == "AB" else "AB"
        with self.assertRaisesRegex(ValueError, "schedule"):
            measure.verify_commitment(seed, batches)
        first["faces"][0][4].clear()
        with self.assertRaisesRegex(ValueError, "data changed"):
            measure.check_data(first)
