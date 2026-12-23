#!/usr/bin/env bash
set -euo pipefail

# Prevent GitHub Actions from automatically disabling scheduled workflows after
# 60 days of repository inactivity by recording a lightweight empty commit on
# the default branch and re-enabling any workflows disabled by inactivity.

DRY_RUN="${DRY_RUN:-false}"
if [ "${1:-}" = "--dry-run" ] || [ "${ACT:-}" = "true" ]; then
  DRY_RUN="true"
fi

TARGET_BRANCH="${KEEPALIVE_BRANCH:-${GITHUB_REF_NAME:-main}}"
REPO="${GITHUB_REPOSITORY:-}"

re_enable_workflows() {
  if [ -z "${REPO}" ] || [ -z "${GH_TOKEN:-}" ]; then
    echo "Skipping workflow re-enable check (GITHUB_REPOSITORY or GH_TOKEN not set)."
    return 0
  fi

  if [ "${DRY_RUN}" = "true" ]; then
    echo "[dry-run] Would check and re-enable any disabled_inactivity workflows in ${REPO}."
    return 0
  fi

  local disabled_ids
  disabled_ids="$(gh api "repos/${REPO}/actions/workflows" \
    --jq '.workflows[] | select(.state == "disabled_inactivity") | .id')"

  if [ -z "${disabled_ids}" ]; then
    echo "No workflows disabled due to inactivity."
    return 0
  fi

  for wf_id in ${disabled_ids}; do
    echo "Re-enabling workflow ${wf_id} in ${REPO}..."
    gh api -X PUT "repos/${REPO}/actions/workflows/${wf_id}/enable"
  done
}

push_keepalive_commit() {
  if [ "${DRY_RUN}" = "true" ]; then
    echo "[dry-run] Would create empty keepalive commit on branch '${TARGET_BRANCH}' with [skip ci]."
    return 0
  fi

  git config user.name "github-actions[bot]"
  git config user.email "41898282+github-actions[bot]@users.noreply.github.com"

  git commit --allow-empty -m "chore: keep repository workflows active [skip ci]"
  git push origin "HEAD:${TARGET_BRANCH}"
}

re_enable_workflows
push_keepalive_commit
