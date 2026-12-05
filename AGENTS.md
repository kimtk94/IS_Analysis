# Agent instructions for IS_Analysis

## Codex review verification

- Do not run `scripts/setup_codex_env.sh` during code review or PR review.
- Do not install packages during the agent/review phase.
- Run `bash scripts/codex_smoke_test.sh` for the committed fixture smoke test.
- If dependencies are missing, report `ENVIRONMENT_NOT_READY`; do not retry pip or apt installation.
- Use only the committed fixtures under `tests/fixtures` for review-time validation; runtime tar files may be materialized under `/tmp` or another local `SMOKE_ROOT`.
- Do not download or inspect full raw pQTL/GWAS data during PR review. Colab download helpers are for user-run setup only.

## Setup phase

- `bash scripts/setup_codex_env.sh` is intended only for environment setup, where network access is available.


<!-- managed-project-governance:start -->
## Managed project execution protocol (V4.2)
For owner-authorized managed Worker/continuation tasks, first read
[MASTER_RULES](.project-governance/MASTER_RULES.md),
[PROJECT_RULES](.project-governance/PROJECT_RULES.md), and
[scope mapping](.project-governance/PROJECT_SCOPE.json). Preserve existing
project-specific guidance. Verify the current central rule version and main
SHA using the authorized central repository and the read-only preflight:
`python .project-governance/preflight.py --repo OWNER/REPO --central AUTHORIZED_CENTRAL_REPO --project SCOPE_ID`.
Use the registered canonical registry/handoff/index and review recent PRs and
Actions. If preflight fails, do read-only diagnosis; do not mutate project
state until required evidence is available. Do not invent progress.
<!-- managed-project-governance:end -->
