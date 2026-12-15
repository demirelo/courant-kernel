"""Negative controls for the native and Lean execution trace interface."""

import struct
import subprocess

from trace import compare, load, require, schedule


def mutated(raw, offset, word):
    return raw[:offset] + struct.pack("<Q", word) + raw[offset + 8:]


def rejected(action, message):
    try:
        action()
    except ValueError as error:
        require(message in str(error), f"Wrong rejection: {error}")
        return str(error)
    raise ValueError(f"Mutation was accepted instead of reporting {message}")


def protocol_controls(folder, case, native_path, lean_path, steps, report, time_text, cfl_text):
    n = case.initial.shape[0]
    record_bytes = 8 + n * n * 6 * 8
    raw = lean_path.read_bytes()
    native = load(native_path, n, steps)
    index = record_bytes + 8
    word, = struct.unpack_from("<Q", raw, index)
    require(word & 0x7fffffffffffffff == 0, "Expected a zero fixture for the bit-mutation checks")
    changes = (
        ("truncated_word", raw[:-1], "Incomplete or trailing"),
        ("missing_record", raw[:record_bytes] + raw[2 * record_bytes:], "Incomplete or trailing"),
        ("trailing_byte", raw + b"\0", "Incomplete or trailing"),
        ("duplicate_ordinal", mutated(raw, record_bytes, 0), "Missing, repeated or altered"),
        ("wrong_ordinal", mutated(raw, record_bytes, steps + 1), "Missing, repeated or altered"),
        ("nonfinite_word", mutated(raw, index, 0x7ff0000000000000), "Nonfinite comparison state"),
        ("altered_finite_word", mutated(raw, index, 1), "Nonzero bit mismatch"),
    )
    checks = {}
    for name, data, want in changes:
        target = folder / (name + ".bin")
        target.write_bytes(data)
        checks[name] = rejected(lambda: compare(native, load(target, n, steps), case.initial), want)
    changed_sign = folder / "altered_zero_sign.bin"
    changed_sign.write_bytes(mutated(raw, index, word ^ (1 << 63)))
    normal = compare(native, load(lean_path, n, steps), case.initial)
    flipped = compare(native, load(changed_sign, n, steps), case.initial)
    expected = -1 if native[1, 0, 0, 0].view("<u8") != word else 1
    require(flipped["zero_sign_differences"] - normal["zero_sign_differences"] == expected,
            "Zero sign mutation did not change the count by one")
    checks["zero_sign_mutation"] = {"accepted": True, "zero_sign_count_change": expected}
    bad_plan = report | {"scale_bits": f"{int(report['scale_bits'], 16) ^ 1:016x}"}
    checks["altered_plan_scale"] = rejected(lambda: schedule(bad_plan, n, time_text, cfl_text),
                                            "Observed time plan differs")
    return checks


def reject_inputs(folder, native, lean, case, steps, scale_bits, time_text, cfl_text):
    data = case.initial.astype("<f8").tobytes()
    n = str(case.initial.shape[0])
    changes = {"missing_byte": data[:-1], "trailing_byte": data + b"\0",
               "nonfinite_word": mutated(data, 0, 0x7ff8000000000000)}
    result = {}
    for name, raw in changes.items():
        source = folder / ("bad_input_" + name + ".bin")
        source.write_bytes(raw)
        case_result = {}
        for label, args in (("native", (native, n, time_text, cfl_text)),
                            ("lean", (lean, n, str(steps), str(scale_bits)))):
            trace = folder / (label + "_rejected_" + name + ".bin")
            process = subprocess.run([*args, source, trace], capture_output=True, text=True)
            require(process.returncode != 0 and not trace.exists(), f"{label} accepted bad input {name}")
            case_result[label] = {"exit_code": process.returncode, "message": process.stderr.strip()}
        result[name] = case_result
    return result
