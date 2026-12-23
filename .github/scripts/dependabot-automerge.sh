#!/usr/bin/env bash
set -euo pipefail

# Manually approve and enable squash auto-merge for eligible open Dependabot
# pull requests (minor and patch updates targeting main or develop).

DRY_RUN="${DRY_RUN:-false}"
if [ "${1:-}" = "--dry-run" ] || [ "${ACT:-}" = "true" ]; then
  DRY_RUN="true"
fi

PR_NUMBER="${PR_NUMBER:-}"

if [ "${DRY_RUN}" = "true" ]; then
  echo "[dry-run] Verified manual Dependabot auto-merge dispatch (pr_number=${PR_NUMBER:-all})"
  exit 0
fi

REPO="${GITHUB_REPOSITORY:?GITHUB_REPOSITORY must be set}"

if [ -n "${PR_NUMBER}" ]; then
  if ! [[ "${PR_NUMBER}" =~ ^[0-9]+$ ]]; then
    echo "::error::Invalid pr_number '${PR_NUMBER}'. Expected a positive integer."
    exit 1
  fi
  pr_json=$(gh api "repos/${REPO}/pulls/${PR_NUMBER}")
  prs_jsonl=$(printf '%s\n' "$pr_json" | jq -c '{number, html_url, state, user: .user.login, base_ref: .base.ref, head_sha: .head.sha}')
else
  prs_jsonl=$(gh api --paginate "repos/${REPO}/pulls?state=open&per_page=100" | jq -c '.[] | {number, html_url, state, user: .user.login, base_ref: .base.ref, head_sha: .head.sha}')
fi

if [ -z "${prs_jsonl}" ]; then
  echo "No matching open pull requests found."
  exit 0
fi

failed=0
while IFS= read -r pr; do
  num=$(printf '%s' "$pr" | jq -r '.number')
  url=$(printf '%s' "$pr" | jq -r '.html_url')
  state=$(printf '%s' "$pr" | jq -r '.state')
  user=$(printf '%s' "$pr" | jq -r '.user')
  base_ref=$(printf '%s' "$pr" | jq -r '.base_ref')
  head_sha=$(printf '%s' "$pr" | jq -r '.head_sha')

  if [ "$state" != "open" ]; then
    echo "Skipping PR #${num}: state is '${state}', expected 'open'."
    continue
  fi
  if [ "$user" != "dependabot[bot]" ]; then
    echo "Skipping PR #${num}: author is '${user}', expected 'dependabot[bot]'."
    continue
  fi
  if [ "$base_ref" != "main" ] && [ "$base_ref" != "develop" ]; then
    echo "Skipping PR #${num}: base branch is '${base_ref}', expected 'main' or 'develop'."
    continue
  fi

  commit_json=$(gh api "repos/${REPO}/commits/${head_sha}")
  commit_author=$(printf '%s' "$commit_json" | jq -r '.author.login // empty')
  if [ "$commit_author" != "dependabot[bot]" ]; then
    echo "Skipping PR #${num}: head commit author is '${commit_author}', expected 'dependabot[bot]'."
    continue
  fi

  commit_msg=$(printf '%s' "$commit_json" | jq -r '.commit.message')
  types=$(printf '%s\n' "$commit_msg" | awk '
    { sub(/\r$/, "") }
    $0 == "updated-dependencies:" { in_block = 1; next }
    in_block && $0 == "..." { in_block = 0; next }
    in_block && /^[[:space:]]*update-type:[[:space:]]*/ {
      sub(/^[[:space:]]*update-type:[[:space:]]*/, "")
      sub(/[[:space:]]*$/, "")
      print
    }
  ')

  if [ -z "$types" ]; then
    echo "Skipping PR #${num}: no Dependabot update-type metadata found in head commit."
    continue
  fi

  eligible=true
  while IFS= read -r ut; do
    if [ "$ut" != "version-update:semver-minor" ] && [ "$ut" != "version-update:semver-patch" ]; then
      echo "Skipping PR #${num}: update-type '${ut}' is not minor/patch."
      eligible=false
      break
    fi
  done <<< "$types"

  if [ "$eligible" != "true" ]; then
    continue
  fi

  echo "Approving and enabling auto-merge for PR #${num} (${url}) -> ${base_ref}"
  if ! gh pr review --approve "$url"; then
    echo "::warning::Failed to approve PR #${num} (${url})"
    failed=1
    continue
  fi
  if ! gh pr merge --auto --squash "$url"; then
    echo "::warning::Failed to enable auto-merge for PR #${num} (${url})"
    failed=1
    continue
  fi
done <<< "$prs_jsonl"

exit "$failed"
