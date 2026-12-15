"""Pin the original campaign and the sole reporting correction separately."""

from pulse_protocol import HERE, require, sha, read

FREEZE = "d5f7b6613cc4174c937ce3a73fcf74347c966c9e418c8cf50a6ec16623e85125"
ORIGINAL = "52b1786852b047a42ef88b7a318fd931a7c8b4358b29f7c45adb70c7119fe5af"
CORRECTED = "9f59c3367a1b678d0d20424fac093f33b0f945bca3139a216cb5201f7a5295ec"
RUNS = (
    "e99736ef3026d20c9ed7cb28a610215a474bc80693c73f8c54aea53355613bf8",
    "0b2ae1abe5bf9875cffe3970669f61430ae361a0b04ab7ea422d90c07f18e9d6",
)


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
