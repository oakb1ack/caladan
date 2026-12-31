#!/usr/bin/env bash
set -eu
data=$(mktemp -d)
trap 'rm -rf "$data"' EXIT
export COVERAGE_FILE="$data/.coverage"
export COVERAGE_RCFILE="$PWD/tools/coverage.ini"

status=0
python -m coverage run tools/test.py "$@" || status=$?
python -m coverage combine
python -m coverage html
exit "$status"
