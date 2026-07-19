# CN-00 prior-art log

**Exact search date:** 2026-07-19 (all database and repository checks recorded for this freeze)
**Purpose:** scope due diligence for a finite-volume, real-arithmetic mechanization and an instrumented statement-formalization case study. This is a search record, not an absence proof.

## Search policy

An item was included when it supplied at least one of: a mechanized numerical-analysis result; a formal finite-volume, conservation-law, TVD, upwind, minmod, or related scheme; a source-conformance anchor for the selected project scheme; or a method for measuring theorem-statement intent, review, or formalization defects. Generic LLM-reliability claims, unrelated numerical methods, and floating-point-only results were not treated as direct scheme precedents, but relevant citations were retained when they informed the protocol boundary. A result was selected for reuse only if its source and scope were inspectable; no external result is silently imported into the Lean project by CN-00.

## Database and repository checks

| Target | Representative queries or scoped search | Positive result | Negative or limiting result |
|---|---|---|---|
| Lean / Mathlib — [Mathlib4 source repository](https://github.com/leanprover-community/mathlib4) | `finite volume`, `finite-volume`, `TVD`, `Harten`, `upwind`, `Rusanov`, `minmod`, `conservation law`, plus source and theorem-name variants | Mathlib is the dependency target and supplies general real, finite, order, and algebra infrastructure for later work. | A local case-insensitive search of Mathlib commit [`fabf563a7c95a166b8d7b6efca11c8b4dc9d911f`](https://github.com/leanprover-community/mathlib4/tree/fabf563a7c95a166b8d7b6efca11c8b4dc9d911f) found no direct finite-volume/TVD/Harten/upwind development in the scoped results. This is a scoped search result, not an absence proof. |
| Rocq / Coq — [official Rocq Package Index documentation](https://rocq-prover.org/docs/opam-layout); [Rocq opam archive](https://github.com/rocq-prover/opam) | `finite volume Coq`, `TVD Coq`, `Harten Coq`, `upwind Coq`, `verified numerical analysis Coq`, `real arithmetic Coq` | The search surfaced mechanized real-arithmetic and numerical-analysis work retained as methodological context, especially the Boldo and Daumas--Lester--Muñoz anchors below. | No directly reused finite-volume statement or driver was selected from the checked results. The result set does not justify a universal negative claim. |
| Isabelle/HOL — [Archive of Formal Proofs](https://isa-afp.org/), including its search facility | `finite volume Isabelle`, `TVD Isabelle`, `upwind Isabelle`, `verified numerical analysis Isabelle`, `rounding error Isabelle` | The search vocabulary located the broader verified-numerics and numerical-analysis ecosystem. | No directly reused finite-volume/TVD artifact was selected for this project; general library overlap is not treated as scheme equivalence. |
| HOL Light — [official project entry](https://hol-light.github.io/) and [source repository](https://github.com/jrh13/hol-light) | `finite volume HOL Light`, `upwind HOL Light`, `TVD HOL Light`, `numerical analysis HOL Light` | Harrison's formal numerical-analysis anchor is relevant to rigorous numerical computation. | No directly reused finite-volume driver or minmod formalization was selected. |
| PVS — [NASA NASALib](https://github.com/nasa/pvslib) | `finite volume PVS`, `upwind PVS`, `TVD PVS`, `numerical analysis PVS`, `real arithmetic PVS` | The [NASA NASALib repository](https://github.com/nasa/pvslib) contains numerical-analysis support including `analysis`, `interval_arith`, `exact_real_arith`, `Riemann`, and `ODEs`; this is methodological context, not a finite-volume or minmod match. | No directly reused component or fully discrete scheme was selected from the checked results. |
| arXiv — [arXiv search](https://arxiv.org/search/) | `finite volume formal verification`, `TVD theorem prover`, `verified numerical analysis`, `formal theorem statement`, `LLM Lean formalization`, `intent specification formalization` | The classical, mechanized-numerics, and AI/formalization anchors listed below were found or confirmed as relevant search results. The June 2026 papers are direct precedents for instrumented intent-to-spec work. | These papers establish context and methods, not a claim that the Certified Numerics scheme is their implementation or that this project is first. |
| GitHub — [GitHub code search](https://github.com/search) and [lanyonai/AdvectionDiffusion](https://github.com/lanyonai/AdvectionDiffusion) | `finite volume Lean`, `TVD Lean`, `Harten Lean`, `upwind Lean`, `minmod Lean`, `lanyonai/AdvectionDiffusion` | The frozen Lanyon repository commit supplies concrete physical-flux, wave/fluctuation, diffusive-flux, and minmod-reconstruction components. | The two generated C files have empty driver locations: `linear_advection_1d.c` lines 434--440 and `advection_diffusion_iso_1d.c` lines 515--521 say `Insert simulation drivers here` and return. No published end-to-end driver is used. |
| Community forums — [Lean Zulip](https://leanprover.zulipchat.com/), [Coq Discourse](https://coq.discourse.group/), and [Isabelle community](https://isabelle.in.tum.de/community.html) | Lean Zulip searches `finite volume`, `TVD`, `upwind`, `minmod`, `statement formalization`; Coq Discourse searches `finite volume`, `verified numerics`; Isabelle community searches `numerical analysis`, `formalization` | Discussions informed terminology, likely library names, and the distinction between component certificates and global scheme properties. | No forum discussion is treated as a source-equivalence result. No directly reused finite-volume driver was selected from the scoped discussions; this is not an absence claim. |

The search covered the requested proof assistants, Mathlib, arXiv, GitHub, and community forums on the stated date. Search-engine ranking, forum visibility, and repository indexing can change; this log freezes the queries and interpretation used for CN-00.

## Classical numerical-analysis anchors

These are classical mathematical anchors for later statements, not claims of new analysis:

- Harten, *High resolution schemes for hyperbolic conservation laws*, JCP 49 (1983), [DOI 10.1016/0021-9991(83)90136-5](https://doi.org/10.1016/0021-9991(83)90136-5).
- Crandall--Majda, Math. Comp. 34 (1980), [DOI 10.1090/S0025-5718-1980-0551288-3](https://doi.org/10.1090/S0025-5718-1980-0551288-3).
- LeVeque, *Finite Volume Methods for Hyperbolic Problems* (2002), [DOI 10.1017/CBO9780511791253](https://doi.org/10.1017/CBO9780511791253).
- Gottlieb--Shu--Tadmor, SIAM Review 43 (2001), [DOI 10.1137/S003614450036757X](https://doi.org/10.1137/S003614450036757X).

## Mechanized numerical-analysis anchors

- Boldo et al., [arXiv:1001.4898](https://arxiv.org/abs/1001.4898).
- Boldo et al., [arXiv:1112.1795](https://arxiv.org/abs/1112.1795), and the associated [DOI 10.1007/s10817-012-9255-4](https://doi.org/10.1007/s10817-012-9255-4).
- Immler--Hölzl, [DOI 10.1007/978-3-642-32347-8_26](https://doi.org/10.1007/978-3-642-32347-8_26).
- Immler, [DOI 10.1007/s10817-017-9448-y](https://doi.org/10.1007/s10817-017-9448-y).
- Harrison, [DOI 10.1023/A:1008712907154](https://doi.org/10.1023/A:1008712907154).
- Daumas--Lester--Muñoz, [arXiv:0708.3721](https://arxiv.org/abs/0708.3721), and [DOI 10.1109/TC.2008.213](https://doi.org/10.1109/TC.2008.213).

These anchors motivate real-arithmetic certificates and mechanized numerical reasoning. They are not evidence of a published Lanyon-driver correspondence.

## AI-assisted formalization and statement-quality anchors

- *Autoformalization with LLMs*, [arXiv:2205.12615](https://arxiv.org/abs/2205.12615).
- *ProofNet*, [arXiv:2302.12433](https://arxiv.org/abs/2302.12433).
- *LeanDojo*, [arXiv:2306.15626](https://arxiv.org/abs/2306.15626).
- *Lean Copilot*, [arXiv:2404.12534](https://arxiv.org/abs/2404.12534).
- *FormalAlign*, [arXiv:2410.10135](https://arxiv.org/abs/2410.10135).
- *Formalizing Numerical Analysis: An Agent Pipeline and Quality Audit Beyond Kernel Acceptance*, [arXiv:2606.14000](https://arxiv.org/abs/2606.14000).
- *Beyond Compilation: Evaluating Faithful Natural-Language-to-Lean Statement Formalization*, [arXiv:2606.31002](https://arxiv.org/abs/2606.31002).

The last two June 2026 papers are direct precedents for measuring the gap between natural-language intent and accepted or reviewed formal statements. Certified Numerics therefore frames its instrumentation as a pre-specified replication/application in a finite-volume case study, not as the first evidence about that gap. The small-sample limitation and descriptive nature of the telemetry are frozen in [`PRODUCTION-PROTOCOL.md`](PRODUCTION-PROTOCOL.md).
