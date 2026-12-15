"""Negative controls for the trace format and both fixture readers."""

import struct
import subprocess

import records


def rejects(action, expected_message):
    try:
        action()
    except ValueError as exc:
        records.require(expected_message in str(exc), f"Unexpected rejection: {exc}")
        return
    raise ValueError(f"Invalid control passed without {expected_message!r}")


def protocol(folder, case, native_path, native, report):
    original = native_path.read_bytes()
    steps, n = report["steps"], report["cells"]
    row_size = 24 + 8 * n
    path = folder / "altered-trace.bin"
    checked = []

    def altered(name, payload, error):
        path.write_bytes(payload)
        rejects(lambda: records.compare(native, records.load(path, n, steps), case.initial), error)
        checked.append(name)

    def replace_word(offset, word):
        return original[:offset] + struct.pack("<Q", word) + original[offset + 8:]

    altered("truncated", original[:-1], "Incomplete or trailing")
    altered("missing_frame", original[:-row_size], "Incomplete or trailing")
    altered("trailing_byte", original + b"\x00", "Incomplete or trailing")
    altered("duplicate_step", replace_word(row_size, 0), "altered step ordinal")
    altered("changed_field", replace_word(row_size + 24, 1), "Nonzero bit mismatch for field")
    altered("changed_transfer", replace_word(row_size + 8, 1), "Nonzero bit mismatch for transfer")
    altered("changed_cumulative", replace_word(row_size + 16, 1), "Nonzero bit mismatch for cumulative")
    altered("nonfinite_field", replace_word(row_size + 24, 0x7ff8000000000000), "Nonfinite comparison data for field")
    altered("nonfinite_transfer", replace_word(row_size + 8, 0x7ff0000000000000), "Nonfinite comparison data for transfer")
    altered("nonfinite_cumulative", replace_word(row_size + 16, 0x7ff0000000000000), "Nonfinite comparison data for cumulative")
    quantities = (("field", 24, native["field"][1, 0]), ("transfer", 8, native["transfer"][1]),
                  ("cumulative", 16, native["cumulative"][1]))
    for label, offset, original_value in quantities:
        zero = replace_word(row_size + offset, int(records.bits(original_value), 16) ^ (1 << 63))
        path.write_bytes(zero)
        flipped = records.compare(native, records.load(path, n, steps), case.initial)["zero_signs"]
        records.require(all(report["differences"] == int(other == label) for other, report in flipped.items()),
                        f"A sign-only zero mutation for {label} was missed or misclassified")
        checked.append(f"{label}_zero_sign_only")
    for key in ("dt_bits", "scale_bits", "speed_bound_bits"):
        altered_plan = {**report, key: f"{int(report[key], 16) ^ 1:016x}"}
        rejects(lambda: records.schedule(case, altered_plan), "independently reconstructed plan")
        checked.append(f"changed_plan_{key}")
    return checked


def input_rejections(folder, initial, native_command, lean_command):
    valid = initial.read_bytes()
    bad = {"short_input": valid[:-1], "trailing_input": valid + b"\x00",
           "nan_input": struct.pack("<d", float("nan")) + valid[8:],
           "infinite_input": struct.pack("<d", float("inf")) + valid[8:],
           "above_bound_input": struct.pack("<d", 1.125) + valid[8:]}
    checked = {}
    for name, prefix in (("native", native_command), ("lean", lean_command)):
        checked[name] = []
        for label, payload in bad.items():
            source = folder / f"{label}.bin"
            target = folder / f"{name}-{label}.bin"
            source.write_bytes(payload)
            result = subprocess.run([*prefix, source, target], capture_output=True, check=False)
            records.require(result.returncode == 1 and not target.exists() and result.stderr,
                            f"{name} accepted or wrote a trace for {label}")
            checked[name].append(label)
    return checked
