#!/usr/bin/env python3
"""Attest the SHA-256 identities of the frozen R0-R40 statement bundles."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
from typing import Mapping


FROZEN_BUNDLES: Mapping[str, str] = {
    "specs/R0-STATEMENTS-v2.txt":
        "bc6e28c790ae1a3b65eca114b4b0326550c8f0d4bad577fb696fdabbf1b9e523",
    "specs/R1-STATEMENTS-v2.txt":
        "1f37f996142570ba3559fb67950a4ac2c04de2d630be7798574cd01185685dae",
    "specs/R2-STATEMENTS-v3.txt":
        "2bb83aa1608831fd244a3a28152dce811bb9c41af1c13ad94282f5c8e09f496e",
    "specs/R3-STATEMENTS-v2.txt":
        "e0ed8143d0f416c05d3d9103297f65ddafd105b242fb1b0010c53b944caaa054",
    "specs/R4-STATEMENTS-v2.txt":
        "dcbb020ca0dda15b7f551b58bff1e675adcbd623c9326e01b131a96bff960483",
    "specs/R5-STATEMENTS-v2.txt":
        "bdfb10c8774c122c292f451ae21d8b1c13884e6202babaddb938f10cbdde0e55",
    "specs/R6-STATEMENTS-v1.txt":
        "0b3fd87dc3e4dac9fac47b9caae869efb571ac9573dcd14a173aaf3727591fd7",
    "specs/R7-STATEMENTS-v1.txt":
        "9a7c0667f56bbcbba5cc827512adb4dd6e7a5811d323a256b842be8fadae2b39",
    "specs/R8-STATEMENTS-v1.txt":
        "ec348ae94416c1fad6c6a7d575425aafab9444130e39447d9106fba8d338fd25",
    "specs/R9-STATEMENTS-v1.txt":
        "9a68ce9673acc3c39370ea468e452b7c66d398793584ca87f6e9526738e6520d",
    "specs/R10-STATEMENTS-v1.txt":
        "5c60c374b31ba34dd8ef2d389539b6a85cf4103dc6b1bb99c54e4e1ac860026a",
    "specs/R11-STATEMENTS-v1.txt":
        "a7c257bf0e56b6bd3cede6873583c9a5bc948ccfbfdcf335369c5a27acfcd1d8",
    "specs/R12-STATEMENTS-v1.txt":
        "37096473c7eb7d56caa719c3adab36da4bf261900d585db3a33ea9f151258b6a",
    "specs/R13-STATEMENTS-v1.txt":
        "037f84bcd02c8b0c3ee91738fb253cec24e67ab01b2ca3a1b2b48af00c26d7be",
    "specs/R14-STATEMENTS-v1.txt":
        "7ab9c7e377632ad380998f58cc28934302ae7038e0dbc91ce1bb7104207595ed",
    "specs/R15-STATEMENTS-v1.txt":
        "bb417060ee804ef519492ae7429faa3bae630cdfb7103f1ade21bfb5f524f00c",
    "specs/R16-STATEMENTS-v1.txt":
        "85ad06543aef55f540bad00bee2e7de2a5daa84912e6c5314b019a4222e79bca",
    "specs/R17-STATEMENTS-v1.txt":
        "94584214562c88b9fa7a0f6a8883d7804513acd49a012fb071a3eedfb5b975b4",
    "specs/R18-STATEMENTS-v1.txt":
        "0030c42388c75a6cb44e6edd4a010cd788333fc0a8b3a6b872fa4f311ec64d3b",
    "specs/R19-STATEMENTS-v1.txt":
        "f5addf93d1279f25e4d491cad025432050c6e5182c4bcedfd8a697c3e71bb7c7",
    "specs/R20-STATEMENTS-v1.txt":
        "9b17851b443c635d06a71b6df92d282fc9abe3a2bb4d821f83d233606ed1de76",
    "specs/R21-STATEMENTS-v1.txt":
        "97e73607e592fc8c17f3061c1ea92b3bde2c8be18b3884568a162d084c982fdd",
    "specs/R22-STATEMENTS-v1.txt":
        "f93b4a0844bb5e2a16695125b53b9eb3c19b574913dcad4e4a7da4ff822a309c",
    "specs/R23-STATEMENTS-v1.txt":
        "0710f3d153898f2e3d2c6a1a44a2796d183182b93eed9afb802087069094a06c",
    "specs/R24-STATEMENTS-v1.txt":
        "04383e67b3c0c5d0f6bf6943f51dc18e43180fb5001c58967201f7ee750014c8",
    "specs/R25-STATEMENTS-v1.txt":
        "634978379fa984d0e070844b6b871d120a5e4eafdf2392e5971fdc7bcc3a2f38",
    "specs/R26-STATEMENTS-v1.txt":
        "a93b4537d0d8f103bd3b64d297165244ac49252af9f2fb4e6312975e98f0ef34",
    "specs/R27-STATEMENTS-v1.txt":
        "6278313adce1a4181f3e55efa8f5e7f5ee6a891ba5b6ef29740be4fcf8014c4c",
    "specs/R28-STATEMENTS-v1.txt":
        "b5429c328ec6f2de584eebb35680123184a17f388713191d5574f6ab7270a8be",
    "specs/R29-STATEMENTS-v1.txt":
        "eccf123d8c7e4fedcb5d373927f8e5ad79e0de5470b5f60ecf101826c045414c",
    "specs/R30-STATEMENTS-v1.txt":
        "c90f4fc81de28f017954185cbd0a776e95f013161b19c0ccdade1d6bbca8964b",
    "specs/R31-STATEMENTS-v1.txt":
        "22ffac65cef0ac4e4678ea540ba75b2da4f88629ce8d8220169f2d88e65428e3",
    "specs/R32-STATEMENTS-v1.txt":
        "73d50c1961eb2d61e18baf367809dd302566919034a65f742ab9122475d59a49",
    "specs/R33-STATEMENTS-v1.txt":
        "c6c32689479cf91fc1b05baf83b1d432d340e194c2f164745fda7f40feac49cb",
    "specs/R34-STATEMENTS-v1.txt":
        "85c03e816e27a81846c50d3f46703202db5d3cf5bcf06b30c013d5e313607f90",
    "specs/R35-STATEMENTS-v1.txt":
        "dd584fe9801ee18ab2ebb337b3f3816bfca951e0036688aae763b4f4878587d4",
    "specs/R36-STATEMENTS-v1.txt":
        "e520d565c0fda862e25f2f1ab297c499a8c3761c4d9898646208d952442e0b16",
    "specs/R37-STATEMENTS-v1.txt":
        "dcf0bf938d97b840dac131527f5df5a95463789332c578b4af9a54b3d6e72969",
    "specs/R38-STATEMENTS-v1.txt":
        "75a7367793aa04ceae6ecdc6fcc611226700969df8f1380a4a2b54e14b99145d",
    "specs/R39-STATEMENTS-v1.txt":
        "a0df6f0e1d4faa8793a063c29c5ceacbc4d1857b52e15539234d879b2d2cb78e",
    "specs/R40-STATEMENTS-v1.txt":
        "77a46db7b2951011cfbeffd61ed3209d26f44813893d7d63c662c9786ba3215b",
}


def verify_contracts(root: Path) -> list[str]:
    """Return deterministic errors for missing or changed frozen bundles."""

    root = Path(root)
    errors: list[str] = []
    for relative_path, expected_digest in FROZEN_BUNDLES.items():
        bundle_path = root / relative_path
        if not bundle_path.is_file():
            errors.append(f"missing frozen bundle: {relative_path}")
            continue

        actual_digest = hashlib.sha256(bundle_path.read_bytes()).hexdigest()
        if actual_digest != expected_digest:
            errors.append(
                f"digest mismatch: {relative_path} "
                f"(expected {expected_digest}, got {actual_digest})"
            )
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify the frozen R0-R40 statement-bundle SHA-256 digests."
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path.cwd(),
        help="repository root to attest (default: current working directory)",
    )
    args = parser.parse_args(argv)
    root = args.root.resolve()
    errors = verify_contracts(root)
    if errors:
        print("Repository contract attestation failed:", flush=True)
        for error in errors:
            print(f"- {error}", flush=True)
        return 1

    print(f"Repository contract attestation passed: {len(FROZEN_BUNDLES)} bundles")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
