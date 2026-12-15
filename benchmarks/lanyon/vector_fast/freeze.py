"""Commit the exact campaign inputs and code identities before collecting times."""
import json
from pathlib import Path
import measure
import inputs
import fast
import synthesis


def prepare():
    document = {"sources": measure.source_hashes(), "batches": {}}
    seen = set()
    for seed in measure.SEEDS:
        batches = measure.check_batches(inputs.batches(seed))
        for batch in batches:
            measure.check_data(batch)
            measure.require(batch["sha256"] not in seen, "repeated batch")
            seen.add(batch["sha256"])
        document["batches"][seed] = measure.schedule(batches)
    return document


if __name__ == "__main__":
    with Path(__file__).with_name("freeze.json").open("x") as out:
        json.dump(prepare(), out, sort_keys=True, indent=2)
        out.write("\n")
