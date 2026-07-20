# R0 canonical evidence bundle

**Bundle version:** `R0-evidence-v2`

**Digest:** `sha256:7f0f9c76a8a8be5adcf95f4310ec7af6efdafc45a2dabcf90aed180d09b00b9d`

The prior reviewed snapshot was `R0-evidence-v1`,
`sha256:df08bf9c38e6fb5da9d085436bb0ac1469361948939f8b0fcded209a18ac9eab`.

This bundle identifies the exact release-candidate evidence reviewed by the post-proof R0 gates.
It is distinct from the immutable statement-bundle digest, which binds only the two signed theorem
signatures in `specs/R0-calibration.md`.

## Canonical encoding

Initialize SHA-256. For each path below in the displayed order, append the UTF-8 bytes of the path,
one zero byte, and then the raw file bytes. Do not add separators, normalize line endings, or include
this manifest. The displayed order is canonical.

1. `.github/workflows/ci.yml`
2. `CertifiedNumerics.lean`
3. `CertifiedNumerics/AxiomAudit.lean`
4. `CertifiedNumerics/Lanyon/LinearAdvection1D.lean`
5. `Tests/Bootstrap.lean`
6. `Tests/R0AxiomAudit.lean`
7. `Tests/R0Flux.lean`
8. `Tests/R0Minmod.lean`
9. `docs/THEOREM-INVENTORY.md`
10. `lake-manifest.json`
11. `lakefile.toml`
12. `lean-toolchain`
13. `specs/PRODUCTION-PROTOCOL.md`
14. `specs/R0-calibration.md`
15. `specs/SOURCE-MAP.md`

The bundle covers the public declarations and proofs, axiom-audit metaprogram, negative fixtures,
acceptance tests, CI entry points, exact toolchain lock, signed-statement context, source mapping,
claim boundaries, inventory, and governing telemetry protocol. Review-result records are necessarily
outside the artifact they describe: `audits/*.md`, `logs/*.csv`, and this manifest are excluded and
remain append-only or report-only provenance.
