"""Pin the original campaign and the later reporting and signed-zero corrections separately."""

from pulse_protocol import HERE, require, sha, read

FREEZE = "d5f7b6613cc4174c937ce3a73fcf74347c966c9e418c8cf50a6ec16623e85125"
ORIGINAL = "52b1786852b047a42ef88b7a318fd931a7c8b4358b29f7c45adb70c7119fe5af"
CORRECTED = "9f59c3367a1b678d0d20424fac093f33b0f945bca3139a216cb5201f7a5295ec"
RUNS = (
    "e99736ef3026d20c9ed7cb28a610215a474bc80693c73f8c54aea53355613bf8",
    "0b2ae1abe5bf9875cffe3970669f61430ae361a0b04ab7ea422d90c07f18e9d6",
)


PORTABLE = {
    "tools/pulse_c.py": ("pulse_c.py.txt", "89dcd62242ac707db034e71119b30be82d0ffc4da405a42c67fcca1e22945d52"),
    "solver/wave1.c": ("wave1.c.txt", "6e7422e83cb4cd20b046377f5677a33e8b975a02dd915b93f70a6c6d46c21695"),
    "benchmarks/lanyon/pulse/pulse_machine.py": ("pulse_machine.py.txt", "f2b4335d388c802763cdf0b4239b7226d9b4246bb6ac996919027d469661e038"),
}


def verify_revision(folder, current, freeze):
    """Permit only this fully identified, completed historical run for offline replay."""
    path = folder / "freeze.json"
    require(path.is_file() and sha(path) == FREEZE and read(path) == freeze, "changed historical freeze")
    for i, h in enumerate(RUNS, 1):
        require(sha(folder / f"run-{i}.json") == h, "changed historical measurements")
    key = "benchmarks/lanyon/pulse/pulse_protocol.py"
    require(current[key] == CORRECTED, "unreviewed reporting change")
    require(sha(HERE / "m4-max/pulse_protocol.py.txt") == ORIGINAL, "original protocol drift")
    current[key] = ORIGINAL
    # Only the historical source bytes may satisfy the original freeze.
    # Separately pin the current implementation so later edits fail closed.
    for name, (archive, portable) in PORTABLE.items():
        require(current[name] == portable, "unreviewed signed-zero change")
        original = sha(HERE / "m4-max" / archive)
        require(original == freeze["sources"][name], "original pulse source drift")
        current[name] = original
