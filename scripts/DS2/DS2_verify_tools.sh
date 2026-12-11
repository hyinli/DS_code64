#!/usr/bin/env bash
# DS_code64 DS2: verify installed tool versions. Output is a table for user回传.
set -uo pipefail

MM="$HOME/micromamba/bin/micromamba"
printf '%-20s %s\n' "TOOL" "VERSION"
printf '%-20s %s\n' "--------------------" "------------------------------"

fail=0
check_cli() {
  local name="$1"; shift
  local out rc
  out="$($MM run -n ds_code64 "$@" --version 2>&1)"
  rc=$?
  out="$(printf '%s' "$out" | head -n 1)"
  if [[ $rc -ne 0 || -z "$out" ]]; then
    out="MISSING"
    fail=1
  fi
  printf '%-20s %s\n' "$name" "$out"
}
check_py() {
  local mod="$1"
  local out rc
  out="$($MM run -n ds_code64 python -c "import ${mod}; print(${mod}.__version__)" 2>&1)"
  rc=$?
  out="$(printf '%s' "$out" | tail -n 1)"
  if [[ $rc -ne 0 || -z "$out" ]]; then
    out="MISSING"
    fail=1
  fi
  printf '%-20s %s\n' "$mod" "$out"
}

check_cli python python
check_cli sra-tools fasterq-dump
check_cli fastp fastp
check_cli STAR STAR
check_cli bowtie2 bowtie2
check_cli samtools samtools
check_cli ViennaRNA RNAfold
check_py pysam
check_py Bio
check_py pandas
check_py numpy
check_py scipy
check_py statsmodels

rver="$($MM run -n ds_code64_r R --version 2>&1)"
rrc=$?
rver="$(printf '%s' "$rver" | head -n 1)"
if [[ $rrc -ne 0 || -z "$rver" ]]; then
  rver="MISSING"
  fail=1
fi
printf '%-20s %s\n' "R" "$rver"

if [[ "$fail" -eq 0 ]]; then
  echo "VERIFY_RESULT=PASS"
else
  echo "VERIFY_RESULT=FAIL"
fi
