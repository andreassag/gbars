#!/usr/bin/env bash
set -euo pipefail

TAG="${GITHUB_REF_NAME:?GITHUB_REF_NAME must be set}"
TARGET="${TARGET:?TARGET must be set}"
NATIVE_COMPLETIONS="${NATIVE_COMPLETIONS:-false}"

STAGE="gbars-${TAG}-${TARGET}"
mkdir -p "${STAGE}/completions"
cp "target/${TARGET}/release/gbars" "${STAGE}/"
cp LICENSE-APACHE LICENSE-MIT README.md "${STAGE}/"

if [ "${NATIVE_COMPLETIONS}" = "true" ]; then
  "${STAGE}/gbars" completions bash > "${STAGE}/completions/gbars.bash"
  "${STAGE}/gbars" completions zsh  > "${STAGE}/completions/_gbars"
  "${STAGE}/gbars" completions fish > "${STAGE}/completions/gbars.fish"
fi

mkdir -p release-assets
tar -czf "release-assets/${STAGE}.tar.gz" "${STAGE}"
