# V4.2 — Completion, Verification & Project Control
Version: 4.2.0

Applies to owner-authorized managed project/Worker sessions. Preserve existing project-specific instructions, safety, access controls and user approvals. This policy never grants new privileges.

## Mandatory start (every continuation, including "next")
1. Identify the exact project, scope, repository, current main SHA, and working branch. Do not assume a previous session is current.
2. Read AGENTS.md, the local MASTER_RULES.md and PROJECT_RULES.md; verify the local rule version against the authorized central source. Read the registered canonical task registry, handoff and work index or their project-specific equivalents. If no canonical registry is established, record that as a setup blocker; do not invent progress or task state.
3. Review open PRs, recent CI/Actions and the latest actual result/evidence. Record paths, SHAs and run identifiers. A missing/failed preflight blocks mutations; read-only diagnosis and recovery are permitted. Never claim a read or verification that did not happen.
4. Select the largest safe independent batch (normally 3–5, expand for independent analyses). Use a dependency graph and serialize shared writers, data sources and overlapping files; isolate branches and avoid conflicting workers.

## Execute and close
- Prioritize unfinished work, validated deliverables, and root causes over accumulating new PRs.
- Review actual diffs, tests, required checks and approval boundaries. Merge only eligible, reviewed PRs; verify exact main SHA and post-merge results. No bypass of required checks. Separate test, merge, deployment and independent readback.
- Research: distinguish source qualification, QC, analysis, reproducibility, independent validation, interpretation, figures and manuscript readiness. Never fabricate results or convert scientific HOLD to PASS without evidence.
- Operations: protect original records and sensitive data; check freshness, identities, permissions and writer ownership; verify after writes. Never modify external/customer/financial records beyond explicit authorization.
- After two batches blocked by the same issue, document the root cause and evidence needed; pursue independent tasks or an alternate valid route. Do not repeat equivalent audits solely to increase activity.
- Stop when the defined outcome is verified; move to maintenance. Do not generate unnecessary tasks.

## Durable end-of-batch receipt
Update the existing canonical registry/handoff/log (do not create competing state). Include fixed task denominator; completed/in-progress/HOLD/not-started counts; changes since last batch; commit, PR and merge counts; tests passed/failed/skipped; actual artifact or production/research evidence; blockers, exact next tasks, and current rule version/SHA. Report unknown as unknown. If registry is unavailable, provide a receipt with missing fields rather than an invented percentage.

A preflight receipt proves file/metadata retrieval and integrity, not model comprehension or authorization for production writes.
