# Project identity and compatibility boundary

The public project name is **Courant Kernel**. The name connects the Courant number governing the
stability conditions in this repository with Lean's small trusted proof kernel. The project was
originally published as **Certified Numerics** and was renamed after the CN-07 release.

The public repository slug is `demirelo/courant-kernel`. GitHub redirects the former
`demirelo/certified-numerics` location.

## Compatibility identifiers

The rename does not change the proved Lean API or frozen evidence formats:

- the Lake package, library root, Lean namespace, import paths, and source directory remain
  `CertifiedNumerics`;
- exact declaration bundles and theorem names retain `CertifiedNumerics` where it is part of a
  checked identifier;
- the machine-readable schema IDs `certified-numerics-reproduction-v1` and
  `certified-numerics-telemetry-summary-v1` remain unchanged; and
- cryptographic hashes in release audits continue to identify the exact pre-rename artifacts they
  originally bound.

These are compatibility and provenance identifiers, not the current project name. A future
breaking API release may introduce a `CourantKernel` Lean namespace, but this documentation-only
rename deliberately does not create aliases or migrate imports.
