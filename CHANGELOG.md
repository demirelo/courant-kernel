# Changelog

All notable changes to Courant Kernel are recorded here. The frozen statement
bundles under `specs/` are immutable by SHA-256 digest; any change to their
bytes is recorded below as an amendment with old→new digests.

## [Unreleased]

### Fixed
- Repo-audit fix wave: the axiom-manifest source checker now discovers `protected` and
  attribute-decorated theorems (and documents the deliberate exclusion of `private` theorems),
  tracks named sections without popping enclosing namespaces, and ignores comment markers
  inside string literals; the methodology-event checker rejects dashless dates; the binary64
  reproduction scenarios now gate on sup-norm distance to their analytic references; the
  checker regression suite's stale theorem count (129) was updated to 132; the three
  `Examples.lean` theorems are disclosed in the theorem inventory and API overview as
  `EXAMPLES-EXTENSION`.

## [0.2.0] - 2026-07-22

### Changed
- Renamed the Lake package and Lean namespace `CertifiedNumerics` → `CourantKernel`.
  This is a packaging rename with no change to any mathematical statement or proof.

### Frozen-bundle amendment
The six signed statement bundles were re-signed after the namespace rename
(the only byte change is `namespace CertifiedNumerics` → `namespace CourantKernel`):

| Bundle | Old version → new | Old SHA-256 → new SHA-256 |
|---|---|---|
| R0 | v1 → v2 | 72c35a216301fdcfe8145e52d352fd3b551976144a17dc8d47baa41eea0a6d7e → bc6e28c790ae1a3b65eca114b4b0326550c8f0d4bad577fb696fdabbf1b9e523 |
| R1 | v1 → v2 | cf4812367587841bb520a9a1829eaa7bf6c2aa528ed607ab9aa612fb5a08458f → 1f37f996142570ba3559fb67950a4ac2c04de2d630be7798574cd01185685dae |
| R2 | v2 → v3 | d89ea98e6ab39cbddfbd59b2f19f1b0b6b7fcb1e6014812f3845c52b5fced606 → 2bb83aa1608831fd244a3a28152dce811bb9c41af1c13ad94282f5c8e09f496e |
| R3 | v1 → v2 | b1930a6cf03262edd586ac2f60cc8961edd7497dd5d47b568b0ed4333c330d5b → e0ed8143d0f416c05d3d9103297f65ddafd105b242fb1b0010c53b944caaa054 |
| R4 | v1 → v2 | bf0097afecdb14c31da247b96be155a62621668a98988d5b83de85fd46979b58 → dcbb020ca0dda15b7f551b58bff1e675adcbd623c9326e01b131a96bff960483 |
| R5 | v1 → v2 | 2c28314c172c64cadeec257112245d6ca5c7b213162b1380ff7f7d606d014a45 → bdfb10c8774c122c292f451ae21d8b1c13884e6202babaddb938f10cbdde0e55 |
