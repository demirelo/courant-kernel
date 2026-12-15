"""Compile the allowlisted 2D Euler wave-propagation pin without rewriting it."""

from dataclasses import fields, replace
import hashlib
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lf_audit"))

import native_lf


ENTRY = native_lf.Entry("CompressibleEuler", "a736aa5f8b17efd225c4692404e2442361d06729",
                        "compressible_euler_2d", "C", "0ccb1cf3ad6bdbca3d6a7bcedb54cb122b63814f")
PIN_SHA256 = "57c04f1aedeb877363c1814a1d79aa792cd6423fc3e95b9393b179c0333393a6"
AXES = ("x", "y")
METHOD = "wave_propagation"
ROUTINE_PREFIX = f"{ENTRY.variant}_{METHOD}"
GENERATOR_CLASSIFICATION = "standard_lf"


def _check_predicate(text, role):
    name = f"{ENTRY.variant}_{role}_valid"
    signatures = re.findall(rf"\bstatic\s+inline\s+bool\s+{name}\s*\(([^;{{}}]*)\)\s*\{{", text)
    expected = (f"const {ENTRY.variant}_{role}",)
    if len(signatures) != 1 or native_lf.function_types(signatures[0]) != expected:
        raise ValueError(f"Unexpected Euler predicate signature for {name}")


def check_pin(pin):
    """Check immutable source identity, method, axes, and exported signatures."""
    if pin.entry != ENTRY:
        raise ValueError("Euler source is outside the pinned allowlist")
    if (pin.source_sha256 != PIN_SHA256 or hashlib.sha256(pin.source).hexdigest() != PIN_SHA256
            or native_lf.blob_hash(pin.source) != ENTRY.expected_blob):
        raise ValueError("Pinned Euler source bytes or digest changed")
    model = native_lf.model_for(ENTRY.repository, ENTRY.variant)
    if pin.model != model:
        raise ValueError("Pinned Euler state model changed")
    if pin.classification != METHOD or pin.scalar_equivalent_to is not None:
        raise ValueError("Expected the original wave-propagation classification")
    if pin.routine_prefix != ROUTINE_PREFIX:
        raise ValueError("Expected the original wave-propagation routine prefix")
    if pin.axes != AXES or tuple(api.axis for api in pin.interfaces) != AXES:
        raise ValueError("Pinned Euler directions must be x and y in order")

    text, includes = native_lf.source_text(pin.source)
    if includes != pin.includes:
        raise ValueError("Pinned Euler source includes differ from compiler metadata")
    native_lf.check_structs(text, model)
    missing = tuple(name for axis in AXES
                    for name in native_lf.routine_names(f"{ENTRY.variant}_lax_friedrichs", axis))
    if pin.standard_api_missing != missing or any(native_lf.definition(text, name) is not None for name in missing):
        raise ValueError("Expected the public standard LF entry points to be absent")
    for role in ("state", "parameters"):
        _check_predicate(text, role)
    for api in pin.interfaces:
        parts = ("wave_family", "speed_family", "left_fluctuation", "right_fluctuation")
        wave_routines = native_lf.routine_names(ROUTINE_PREFIX, api.axis, parts)
        physical_flux = f"{ENTRY.variant}_{api.axis}_flux"
        if (api.speed, api.minus, api.plus, api.physical_flux) != (*wave_routines[1:], physical_flux):
            raise ValueError(f"Unexpected Euler call names in {api.axis} direction")
        for name, output in zip(wave_routines, ("wave_family", "speed_family", "fluctuation", "fluctuation"),
                                strict=True):
            native_lf.check_signature(model, text, ROUTINE_PREFIX, name, output)
        signature = native_lf.definition(text, physical_flux)
        types = tuple(f"const {ENTRY.variant}_{role}" for role in ("coordinates", "parameters", "state"))
        if signature is None or native_lf.function_types(signature) != (*types, f"{ENTRY.variant}_flux"):
            raise ValueError(f"Unexpected Euler physical flux signature in {api.axis} direction")


def check_copy(original, copy):
    """Permit code generation through one field change and check the emitted calls."""
    check_pin(original)
    if type(copy) is not type(original):
        raise ValueError("Generation requires a copy of the original pin type")
    changed = [part.name for part in fields(original) if getattr(original, part.name) != getattr(copy, part.name)]
    if changed != ["classification"] or copy.classification != GENERATOR_CLASSIFICATION:
        raise ValueError("The generator copy may change only classification to standard_lf")
    source = native_lf.adapter(copy)
    expected = [f"{ENTRY.variant}_state_valid", f"{ENTRY.variant}_state_valid",
                f"{ENTRY.variant}_parameters_valid"]
    for api in original.interfaces:
        expected.extend((api.speed, api.physical_flux, api.physical_flux, api.minus, api.plus))
    calls = re.findall(rf"\b({ENTRY.variant}_\w+)\s*\(", source)
    if calls != expected:
        raise ValueError("Generated adapter calls differ from the original Euler wave-propagation interfaces")
    return source


def compile_euler(compiler, pin):
    """Reuse the native generator while exposing the true method and source identity."""
    copy = replace(pin, classification=GENERATOR_CLASSIFICATION)
    adapter = check_copy(pin, copy)
    compiled = compiler.compile(copy)
    if compiled.pin != copy or compiled.metadata["adapter_sha256"] != hashlib.sha256(adapter.encode("ascii")).hexdigest():
        raise ValueError("Compiled Euler adapter differs from the checked source")
    metadata = {**compiled.metadata, **pin.record(), "generator_classification": GENERATOR_CLASSIFICATION}
    return native_lf.Compiled(pin, compiled.call, metadata)
