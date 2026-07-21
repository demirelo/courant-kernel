# CN-00 production protocol

**Protocol version:** `CN-00-v9`
**Companion protocol:** `CN-00-process-v3` in `logs/process-events.csv`
**Freeze date:** 2026-07-19
**Scope:** homogeneous theorem-statement review, attached proof-search telemetry, and separately logged process telemetry for the Certified Numerics campaign

This protocol is frozen before statement formalization. It records descriptive production telemetry, not a powered model comparison and not a general reliability estimate.

## Observation units and primary-log rules

The primary log has one observation unit: one row is one review of one immutable theorem-statement version at one controlled audit gate. Every primary row has `event_type=statement-review` and `outcome=defect` or `outcome=no-defect`. Clean gates are recorded. The primary log has no process-only rows and no proof-search-only rows.

The primary row always requires `theorem`, `statement_id`, and positive `statement_version`. The `statement_id` is stable across amendments; an amendment creates a new immutable version before any later review of that theorem. A review of a different gate for the same unchanged version is a separate review row. A proof-search checkpoint is allowed only when it genuinely reviews that unchanged statement version; it is not a telemetry-only exception.

Statement histories are validated over logical reviews, not correction rows. For each `statement_id`, the first recorded logical review has `statement_version=1`, and the observed versions are exactly the contiguous set `1` through the largest observed version. A logical review of version `k+1` is valid only if an earlier defect-bearing logical review of version `k` records `amendment=creates-v(k+1)`; the amendment creation is retained through corrections. Once that amendment is created, no new logical review of version `k` may be recorded, although corrections to existing version-`k` chains remain allowed. A version cannot be skipped or created by a no-defect review.

Proof search is attached to reviews, never represented as a primary event type. Each disjoint attempt batch has one stable globally unique `proof_search_batch_id` and exactly one active logical-review owner with `proof_search_batch_owner=true`. A batch ID therefore appears on exactly one active logical review; historical corrections in that same logical chain may repeat the stable batch identity, but only the active tip is counted. A row that does not own a batch uses `proof_search_batch_id=not-applicable` and `proof_search_batch_owner=not-applicable`; non-owner batch references and `proof_search_batch_owner=false` are forbidden. Only the owner contributes attempts or seconds. Validate that every batch has exactly one active owner and one statement identity, and reject a repeated batch ID across logical reviews, a second owner, or an owner attached to a different statement. Ordinary tactic failures without an intent-to-statement mismatch are proof-search telemetry, not defects.

Non-review telemetry belongs in the companion log `logs/process-events.csv`. Build, release, inventory/source-map, timebox, schema, environment-setup, dependency-hydration, standalone-instrumentation, and other non-review observations are process events there, not primary reviews. Process rows are excluded from every statement-review denominator and from primary proof-search and review-effort totals.

## Append-only corrections and stable identity

Both logs are append-only for ordinary scientific, process, and non-sensitive corrections. A correction has a new `event_id`, sets `supersedes_event_id` to the current active tip, and keeps the same logical identity. After validating all rows, the active set contains exactly one tip per valid chain; historical rows remain visible but are never counted.

For the primary log, `logical_review_id` and this stable identity tuple must remain unchanged through a correction: `(event_type, rung, artifact, theorem, statement_id, statement_version, informal_spec_version, audit_gate, timestamp_utc, proof_search_batch_id, proof_search_batch_owner)`.

A correction preserves the rung, artifact, theorem, statement identity/version, informal-spec version, event type, audit gate, event-completion timestamp, and proof-search batch identity. It may correct mutable observations such as outcome evidence, counts, durations, status, or notes, subject to all field rules. A correction may supersede only the active tip of the same `logical_review_id` and exact stable tuple. Cross-statement, cross-version, cross-gate, cross-batch, or cross-event supersession is invalid.

For the process log, `logical_process_event_id` and this equivalent stable identity tuple must remain unchanged: `(event_type, process_event_kind, artifact, repository_revision, toolchain_version, model_id, model_session_id, audit_gate, timestamp_utc)`.

For Git-object provenance only, replacing a uniquely resolving abbreviated hexadecimal object name
with its canonical forty-hex object ID is a representation-only correction, not an identity change.
The correction is permitted only when `git rev-parse` verifies that both strings name the same
retained object; it must supersede the active row, preserve every other stable field, and record the
canonicalization in `notes`. No other repository-revision change is allowed through a correction.

The CN-07 aggregate audit found one historical process-classification defect: eight read-only
release-audit/review observations had been placed in `other-non-review` even though the dedicated
`release` category covers decisions that authorize or block publication as well as the later
publication action itself. Those eight already-retained chains may make exactly one append-only
classification correction from `other-non-review`/`other-process-gate` to
`release`/`release-gate`. Such a correction is permitted only when both row IDs identify a
`RELEASE-AUDIT` or `RELEASE-REVIEW`, the correction notes explicitly identify the
release-category repair, and every other process stable-identity field is unchanged. This bounded
exception neither rewrites the original rows nor permits any other process-kind or gate drift.

For both logs, reject missing predecessors, non-root rows with more than one predecessor, forks,
cycles, stale-tip corrections, multiple active tips, a reused `event_id`, or a correction whose
stable identity differs from its predecessor after the two narrowly enumerated Git-object and
release-category exceptions above.

## Frozen CSV schemas

**Primary header (exact):** `event_id,logical_review_id,event_type,protocol_version,rung,artifact,theorem,statement_id,statement_version,informal_spec_version,repository_revision,toolchain_version,model_id,model_session_id,timestamp_utc,entry_timestamp_utc,recording_mode,stage,role,audit_gate,outcome,defect_class,defect_origin,defect_class_counts,defect_origin_counts,defect_ids,defect_class_by_id,defect_origin_by_id,defect_severity_by_id,severity,detection_timing,amendment,supersedes_event_id,defect_count,proof_search_batch_id,proof_search_batch_owner,proof_search_attempts,proof_search_seconds,human_audit_seconds,non_proof_model_runtime_seconds,instrumentation_overhead_seconds,interface_change,completion_status,notes`

The current base-generation primary file `logs/formalization-events.csv` is permanently bound to `CN-00-v9` and contains only this header because CN-00 precedes theorem-statement review. The protocol header and the committed primary CSV header must remain byte-for-byte equal.

**Companion header (exact):** `event_id,logical_process_event_id,event_type,protocol_version,process_event_kind,artifact,repository_revision,toolchain_version,model_id,model_session_id,timestamp_utc,entry_timestamp_utc,recording_mode,role,audit_gate,outcome,supersedes_event_id,process_duration_seconds,instrumentation_overhead_seconds,completion_status,notes`

The current base-generation companion file `logs/process-events.csv` is permanently bound to `CN-00-process-v3` and contains only this header at the CN-00 freeze. Its header is compared byte-for-byte with the companion schema above; it is not required to equal the primary header.

The two current base-generation files are frozen bindings: `logs/formalization-events.csv` is the primary file for `CN-00-v9`, and `logs/process-events.csv` is the companion file for `CN-00-process-v3`. Their headers are byte-for-byte immutable. Once either file has a data row, its header and existing rows are immutable; only the already-defined append-only correction rows may be appended, and every row remains governed by that file's own header and protocol version. Because both files are header-only at this freeze, no existing row protocol value changes; future rows use only the bound version. Validate each file under its own header and protocol version.

A later incompatible primary schema must create `logs/formalization-events.<new-protocol-version>.csv`; a later incompatible companion schema must create `logs/process-events.<new-protocol-version>.csv`. Default reports are per protocol version. Cross-version pooling is forbidden unless a separately committed bridge defines field compatibility, normalization, denominator semantics, provenance, and global defect-ID and correction-chain handling. Never silently migrate or rewrite old rows, append a second header, or parse old rows under a new header.

### Primary field rules

| Field | Meaning |
|---|---|
| `event_id`, `logical_review_id` | Immutable unique row ID, and stable non-secret identity shared only by corrections of one review. |
| `event_type`, `protocol_version` | Exactly `statement-review` and `CN-00-v9`. |
| `rung`, `artifact` | Rung is one of `CN-00`, `R0` through `R7`; artifact is a required repository path or named external artifact. |
| `theorem`, `statement_id`, `statement_version` | Required theorem identifier/title, stable statement identity, and positive immutable formal-statement version. |
| `informal_spec_version`, `repository_revision` | Required informal-spec version and exact immutable repository revision or content digest; use `unknown` only when retained evidence cannot establish it. |
| `toolchain_version` | Exact Lean toolchain and dependency-lock version, `not-applicable` when no toolchain participates, or `unknown`. |
| `model_id`, `model_session_id` | Exact public runtime and non-secret session ID, or the permitted `not-applicable` and `unknown` tokens; never credentials, prompts, or transcripts. |
| `timestamp_utc`, `entry_timestamp_utc` | ISO-8601 UTC event-completion and row-entry timestamps with `Z`; corrections preserve the former. |
| `recording_mode` | `contemporaneous` for live-gate entry or `retrospective` for later reconstruction from memory or retained records. |
| `stage`, `role` | Stage is `statement-signoff`, `post-proof-audit`, or `proof-search-checkpoint`; role is `Operator`, `Builder`, `Reviewer`, or `Automation`. |
| `audit_gate` | One of `operator-sign-off`, `adversarial-statement-audit`, `independent-review`, `proof-search-checkpoint`, `axiom-audit`, `semantic-audit`, or `counterexample-boundary-audit`. |
| `outcome` | Exactly `defect` or `no-defect`; proof-search and process-only outcomes are forbidden. |
| `defect_class`, `defect_origin` | For defects, sorted distinct labels derived from the per-ID mappings and joined by U+007C; exact `no-defect` and `not-applicable` respectively otherwise. Origins are `informal-spec`, `formal-statement-generation`, or `unknown`. |
| `defect_class_counts`, `defect_origin_counts` | For defects, sorted `label=count` vectors derived from the per-ID mappings, with positive counts; exact `no-defect=0` and `not-applicable=0` otherwise. Each vector allocates exactly the listed IDs and sums to `defect_count`. |
| `defect_ids` | Sorted stable non-secret newly discovered IDs joined by U+007C for defects; exact `not-applicable` for no-defect. Every defect ID must match exactly `[A-Z][A-Z0-9]*(?:-[A-Z0-9]+)*`; U+007C, `=`, commas, whitespace, and all non-ASCII characters are forbidden in an ID. IDs are never reused for another logical review. |
| `defect_class_by_id`, `defect_origin_by_id` | For defects, sorted U+007C-separated `ID=label` pairs covering `defect_ids` exactly once; parse by splitting first on U+007C and then on the single equals delimiter, with one conforming ID and one permitted label per pair. Sort pairs by ascending unsigned ASCII byte order of the ID, with no locale or Unicode collation. Exact `not-applicable` for no-defect. |
| `defect_severity_by_id` | Required. For defects, a sorted U+007C-separated `ID=severity` mapping covering `defect_ids` exactly once; the same pair grammar, validation, and unsigned-ASCII ID ordering apply. Every severity is `low`, `medium`, `high`, or `critical`, and `none` is forbidden. Exact `not-applicable` for no-defect. |
| `severity`, `detection_timing` | For defects, scalar `severity` is the maximum mapped severity under `low < medium < high < critical` and must agree exactly with `defect_severity_by_id`; for no-defect, `severity=none`, and any non-none value is invalid. Timing is `pre-proof`, `post-proof`, or `unknown` for defects and `not-applicable` otherwise. |
| `amendment`, `supersedes_event_id` | `none` or the version-creating ID `creates-v(k+1)` on a defect-bearing version-`k` review; predecessor is blank only for a chain root. A recorded version creation is retained through corrections. |
| `defect_count` | Exactly the cardinality of `defect_ids` for a defect and zero for no-defect. |
| `proof_search_batch_id`, `proof_search_batch_owner` | A batch ID with `true` on exactly one active logical-review owner, or exact `not-applicable` and `not-applicable` when no batch exists. Non-owner references and `false` are forbidden. |
| `proof_search_attempts`, `proof_search_seconds` | On an owning row, a nonnegative integer or a blank only when genuinely unmeasured, and a nonnegative decimal or a blank only when genuinely unmeasured, respectively. On a row with no batch, both are exactly `0`. `unknown` is forbidden for these fields. |
| `human_audit_seconds`, `non_proof_model_runtime_seconds` | Nonnegative measured primary effort excluding proof search and instrumentation; zero when measured absent, blank only when genuinely unmeasured. |
| `instrumentation_overhead_seconds`, `interface_change` | Primary logging overhead, separate from other buckets, and `none` or a concise interface-change identifier. |
| `completion_status`, `notes` | Status is `not-started`, `in-progress`, `complete`, `narrowed`, `deferred`, or `published-open-obligation`; notes are short, optional, and non-sensitive. |

### Process field rules

| Field | Meaning |
|---|---|
| `event_id`, `logical_process_event_id` | Immutable unique process-row ID and stable non-secret identity shared only by corrections of one process observation. |
| `event_type`, `protocol_version` | Exactly `process-observation` and `CN-00-process-v3`. |
| `process_event_kind` | Exactly one of `build`, `release`, `inventory-source-map-update`, `timebox-decision`, `schema-event`, `environment-setup`, `dependency-hydration`, `standalone-instrumentation`, or `other-non-review`. `release` includes read-only audits/reviews that decide whether publication is authorized or blocked, plus publication/merge observations. `other-non-review` is a real non-review observation not covered by a named category; it requires a short normalized non-sensitive description in `notes` and must never absorb a release audit/review, theorem-statement review, or proof-search work. |
| `artifact`, `repository_revision` | Required process subject and exact revision or digest, with explicit `unknown` only when unavailable. |
| `toolchain_version`, `model_id`, `model_session_id` | Exact participating provenance, permitted `not-applicable`, or `unknown` under the primary rules. |
| `timestamp_utc`, `entry_timestamp_utc`, `recording_mode`, `role` | Completion timestamp, entry timestamp, `contemporaneous` or `retrospective`, and a non-personal workflow role. |
| `audit_gate`, `outcome` | `audit_gate` is exactly one of `build-gate`, `release-gate`, `inventory-source-map-gate`, `timebox-decision-gate`, `schema-freeze-gate`, `environment-setup-gate`, `dependency-hydration-gate`, `instrumentation-gate`, or `other-process-gate`, with the deterministic mappings `build`→`build-gate`, `release`→`release-gate`, `inventory-source-map-update`→`inventory-source-map-gate`, `timebox-decision`→`timebox-decision-gate`, `schema-event`→`schema-freeze-gate`, `environment-setup`→`environment-setup-gate`, `dependency-hydration`→`dependency-hydration-gate`, `standalone-instrumentation`→`instrumentation-gate`, and `other-non-review`→`other-process-gate`; reject mismatched kind/gate pairs. Gate-level reporting uses only these controlled values. `outcome` is one of `pass`, `fail`, `decision`, `complete`, or `not-applicable`. |
| `supersedes_event_id` | Blank only for a chain root; otherwise the current active predecessor of the same process identity. |
| `process_duration_seconds`, `instrumentation_overhead_seconds` | Separate nonnegative process duration and telemetry overhead; blanks mean genuinely unmeasured. |
| `completion_status`, `notes` | Same controlled statuses as primary rows, with short non-sensitive context only. |

Both files use UTF-8 CSV with standard quoting, no BOM, and a final newline. Blank controlled fields are not unknown. Counts are nonnegative integers, durations are nonnegative decimal seconds, and zero is recorded only when measured and known to be zero, or when a field rule explicitly encodes known absence (the no-batch proof-search zeros). Required identity and categorical fields are never blank; the root `supersedes_event_id`, optional `notes`, and measurement fields expressly permitted to be genuinely unmeasured may be blank. In particular, blanks are permitted only under the stated missing-measurement rules for `proof_search_attempts`, `proof_search_seconds`, `human_audit_seconds`, `non_proof_model_runtime_seconds`, `instrumentation_overhead_seconds`, `process_duration_seconds`, and companion `instrumentation_overhead_seconds`.

## Defect taxonomy and non-duplication

The frozen defect labels are `omitted-hypothesis`, `extra-hypothesis`, `unused-hypothesis`, `weakened-conclusion`, `strengthened-conclusion`, `trivial-conclusion`, `wrong-conclusion`, `incorrect-constant-bound`, `quantifier-domain-type-error`, `sign-index-convention`, `boundary-case-exclusion`, `vacuity`, `source-conformance-mismatch`, `terminology-claim-overreach`, and `interface-mismatch`.

For a defect review, `defect_ids` is a nonempty sorted list of stable IDs and each ID is newly discovered at that gate. Every defect ID must match exactly `[A-Z][A-Z0-9]*(?:-[A-Z0-9]+)*`. The grammar is ASCII-only: U+007C, `=`, commas, whitespace, and all non-ASCII characters are forbidden in an ID. Parse each mapping by first splitting on U+007C and then splitting each resulting pair on its single equals delimiter; reject any pair that does not have exactly one equals delimiter, any nonconforming ID, any nonconforming pair, or any empty component. Sort `defect_ids` and every `ID=label` or `ID=severity` mapping by ascending unsigned ASCII byte order of the ID, with no locale or Unicode collation. `defect_class_by_id` and `defect_origin_by_id` are each a nonempty sorted list of pairs, and `defect_severity_by_id` is a nonempty sorted list of pairs; the ID set of each mapping equals `defect_ids` exactly once. The aggregate class and origin fields and their count vectors must be derived from those mappings and must equal them: each distinct mapping label appears once in its sorted aggregate label list, each aggregate count is the number of mapped IDs with that label, and the counts sum to `defect_count`. Scalar `severity` is the maximum value in `defect_severity_by_id` under `low < medium < high < critical` and must agree exactly with that mapping. Validate all per-ID mappings before any aggregate, severity, defect, or timing report. Reject duplicate or unsorted labels, IDs, or pairs, unknown labels, missing IDs or labels, `none` or any value outside `low`, `medium`, `high`, or `critical` in the severity mapping, non-integer or non-positive counts, and sums unequal to `defect_count`.

For a no-defect review, the exact encodings are `defect_ids=not-applicable`, `defect_class_by_id=not-applicable`, `defect_origin_by_id=not-applicable`, `defect_severity_by_id=not-applicable`, `defect_class=no-defect`, `defect_origin=not-applicable`, `defect_class_counts=no-defect=0`, `defect_origin_counts=not-applicable=0`, `severity=none`, and `defect_count=0`. A non-none no-defect severity is invalid.

A review has `outcome=defect` exactly when it records one or more newly discovered IDs; otherwise it has `outcome=no-defect`. A known defect is not recorded as newly discovered again.

Across active rows, the same defect ID may occur only within correction rows of one `logical_review_id`; it must never occur in two different logical reviews, gates, theorem statements, statement versions, or amendments. Reject repeated IDs rather than recounting them. After a defect on a statement version, an amendment must create the next statement version before any later review of that theorem.

## Denominators and formulas

Let `E` be the active primary tips after primary-chain validation, `E_sr={e in E | e.event_type=statement-review}=E`, and `Q` be the active process tips after companion-chain validation. Process rows never enter `E`, `E_sr`, or any statement-review denominator. Let `E_1={e in E_sr | e.statement_version=1}`. Let `J={d | d occurs in the validated per-ID mappings of an active defect row}`; `J_pre`, `J_post`, and `J_unknown` partition `J` by that row's `detection_timing`, and define `D_pre=card(J_pre)`, `D_post=card(J_post)`, and `D_unknown=card(J_unknown)`. Define `K=D_pre+D_post` and `D=D_pre+D_post+D_unknown`; `D` is also `card(J)` after uniqueness validation. Let `S_ids=distinct(statement_id projection of E_sr)`, `V_pairs=distinct(statement_id,statement_version projection of E_sr)`, `S_1_ids=distinct(statement_id projection of E_1)`, `N_0_set={e in E_sr | e.outcome=no-defect}`, `S_0_ids=distinct(statement_id projection of N_0_set)`, `B_ids=distinct(statement_id projection of active defect rows in E_1)`, and `A_ids=distinct(statement_id projection of active rows with amendment != none)`.

Let `O={e in E_sr | proof_search_batch_id != not-applicable}` be the active owner set, `O_a={e in O | proof_search_attempts is measured}`, and `O_s={e in O | proof_search_seconds is measured}`. For each primary duration field `f`, let `E_f={e in E_sr | f is measured}` and retain that field-specific set independently of the other duration fields. For proof-search seconds, only owners are eligible, so the measured owner set is `E_s=O_s` and the eligible set is `O`; for human-audit seconds, non-proof-model runtime seconds, and primary instrumentation overhead seconds, the measured sets are `E_h`, `E_m`, and `E_i` and the eligible set is `E_sr`. Define the all-measured per-field totals `P_s=sum(proof_search_seconds over O_s)`, `H_h=sum(human_audit_seconds over E_h)`, `M_m=sum(non_proof_model_runtime_seconds over E_m)`, and `I_i=sum(instrumentation_overhead_seconds over E_i)`. Define `A_s=sum(proof_search_attempts over O_a)`. For each field, report its measured count, eligible count, missing count, and corresponding total; specifically use `card(O_s)`, `card(O)`, `card(O)-card(O_s)`, and `P_s` for proof search, and `card(E_h)`, `card(E_m)`, `card(E_i)`, eligible count `card(E_sr)`, missing counts `card(E_sr)-card(E_h)`, `card(E_sr)-card(E_m)`, `card(E_sr)-card(E_i)`, and totals `H_h`, `M_m`, `I_i` for the other three fields. These field-specific totals retain partial measured effort even when another duration field is blank.

Define `E_4={e in E_sr | proof_search_seconds, human_audit_seconds, non_proof_model_runtime_seconds, and instrumentation_overhead_seconds are all present and measured}` exactly. Define the complete-case subset totals `P_4=sum(proof_search_seconds over E_4)`, `H_4=sum(human_audit_seconds over E_4)`, `M_4=sum(non_proof_model_runtime_seconds over E_4)`, `I_4=sum(instrumentation_overhead_seconds over E_4)`, and `T_4=P_4+H_4+M_4+I_4`. The complete-case effort shares are exactly `P_4/T_4`, `H_4/T_4`, `M_4/T_4`, and `I_4/T_4`, in that order, and are never substituted for the all-measured per-field totals. For class label `c`, origin label `o`, severity `s`, audit gate `g`, and timing `t`, report the distinct-ID counts `card({d in J | class(d)=c})`, `card({d in J | origin(d)=o})`, `card({d in J | severity_by_id(d)=s})`, `card({d in J | owning active review has audit_gate=g})`, and `card({d in J | owning active review has detection_timing=t})`, where `class(d)`, `origin(d)`, and `severity_by_id(d)` come only from the validated per-ID mappings. The per-severity totals use the mapped severity of each validated distinct ID and never assign the scalar row maximum to every defect. For any process category `c`, let `Q_c={q in Q | q.c=c}`; process field coverage uses the measured subset of `Q` or `Q_c` over that eligible set.

| Measure | Frozen definition |
|---|---|
| Process observations | `card(Q)`, reported by process kind and explicitly excluded from all statement-review denominators. |
| Statement-review count `R` | `R=card(E_sr)`; one row is one review, so rows and statements are not interchangeable. |
| Distinct statements `S` and versions `V` | `S=card(S_ids)` and `V=card(V_pairs)`. |
| First-version denominator `S_1` | `S_1=card(S_1_ids)`; multiple gates for one version count once. |
| Defect-bearing first submissions `B` | `B=card(B_ids)`; report `B/S_1`. |
| Defect timing totals | `D_pre=card(J_pre)`, `D_post=card(J_post)`, `D_unknown=card(J_unknown)`, `K=D_pre+D_post`, and `D=D_pre+D_post+D_unknown`. Report all raw totals, the known-timing shares `D_pre/K` and `D_post/K`, and the unknown share `D_unknown/D` when estimable. |
| Class, origin, severity, gate, and timing totals | Use the distinct-ID formulas above from the validated per-ID mappings and owning active reviews; each ID contributes once, and severity totals use `severity_by_id`, not the scalar row maximum. |
| No-defect outcomes | `N_0=card(N_0_set)` and `S_0=card(S_0_ids)`; report `N_0/R` and `S_0/S`. |
| Amendment rate `A` | `A=card(A_ids)/S`; also report `V-S`. |
| Four-bucket effort | `E_4` is exactly the all-four-measured active-row set; report `card(E_4)`, `card(E_4)/R`, and `R-card(E_4)`, then `P_4`, `H_4`, `M_4`, `I_4`, `T_4`, and the four complete-case shares defined above. |
| Proof-search totals | Sum attempts over `O_a` as `A_s` and seconds over `O_s` as `P_s`; report `card(O)`, `card(O_a)`, `card(O_s)`, their eligible counts and missing counts, and never add work from rows without a batch. |
| Primary coverage and status | Report each primary duration field's measured, eligible, and missing counts and its all-measured total as defined above, plus completion-status counts and recording-mode counts; process equivalents are reported separately over `Q`. |

For the inferential ratios `B/S_1`, `N_0/R`, `S_0/S`, `A`, `D_pre/K`, `D_post/K`, and `D_unknown/D`, retain the numerator and denominator; if the denominator is zero, report `not estimable (zero denominator)`, and otherwise if it is below 5, report `not estimable (small-n)`. All-measured per-field duration totals are descriptive sums and are always reported with their field-specific measured, eligible, and missing counts; they are not converted into complete-case shares. For complete-case effort shares, report `not estimable (zero denominator)` if `T_4=0`; otherwise report `not estimable (small-n)` if `card(E_4)<5`, never based on seconds, and otherwise report the stated share. Coverage always retains its eligible, measured, and missing counts; zero eligible rows are reported as `not applicable`, not as zero coverage. Missing fields are never imputed.

For the companion log, report `card(Q)`, counts by process kind, gate, outcome, status, and recording mode, sums of measured process duration and process instrumentation overhead, measured-row coverage for each field over `Q` and by process kind, and missing counts. These totals are explicitly excluded from `R`, `S`, `V`, `S_1`, `B`, `D`, all statement-review rates, primary proof-search totals, and the primary four-bucket effort split.

## Timing, effort, missing data, and provenance

`timestamp_utc` is completion time; `entry_timestamp_utc` is row-entry time. `recording_mode=retrospective` labels later reconstruction from memory or retained evidence. Entry time never substitutes for detection time. A defect is `pre-proof` before proof search for that statement version began and `post-proof` once proof search began; use `unknown` when evidence cannot establish this distinction.

The four primary duration columns are mutually exclusive. Every measured interval has exactly one owning review and one bucket. Proof-search work belongs only to the review owning `proof_search_seconds`; human audit and non-proof model work exclude proof search and instrumentation; primary instrumentation excludes all other primary buckets. Partial field measurements remain in their all-measured per-field totals even when another field is blank; `E_4` is reserved only for complete-case sums and shares. Companion process duration and instrumentation are separate telemetry and never copied into primary fields.

Known absence is zero; genuinely missing measurements remain blank and are counted as missing. No interval appears on two rows or in two buckets. Repository, toolchain, artifact, model, and session fields are provenance controls, and roles are workflow labels rather than identities.

The logs contain no secrets, credentials, suspected credentials, private prompts, raw model transcripts, personal names, personal data, or unnecessary identifying metadata. If suspected credentials or personal data are found, revoke or contain them and remove them from the working tree and history when necessary; retain only a non-sensitive tombstone. Ordinary scientific, process, and non-sensitive corrections use the validated linear chains.

## Schema versioning and limitation

`CN-00-v9` and `CN-00-process-v3` are frozen before the first theorem-statement review. The current base-generation logs have no data rows to migrate. The file-rotation, per-version validation, report-scope, and cross-version bridge rules above apply to every later schema change; compatible clarifications are recorded in repository history.

The expected dataset is small and comes from one project, one campaign, and a bounded production window. Counts may be retained below rate thresholds, but withheld rates and shares are not population estimates. The telemetry is descriptive, has limited statistical power, and is not a general claim about LLM reliability.
