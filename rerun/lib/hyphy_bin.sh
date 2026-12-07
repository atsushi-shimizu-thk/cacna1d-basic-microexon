#!/usr/bin/env bash
# @kind: tool  print the path of the hyphy binary to use (current env first, then env platyec)
if [ -n "${HYPHY_BIN:-}" ] && [ -x "${HYPHY_BIN}" ]; then echo "${HYPHY_BIN}"; exit 0; fi
if command -v hyphy >/dev/null 2>&1; then command -v hyphy; exit 0; fi
if command -v conda >/dev/null 2>&1; then
  b=$(conda info --base 2>/dev/null)
  if [ -n "${b}" ] && [ -x "${b}/envs/platyec/bin/hyphy" ]; then echo "${b}/envs/platyec/bin/hyphy"; exit 0; fi
fi
echo "hyphy_not_found"; exit 1
