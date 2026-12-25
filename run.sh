#!/usr/bin/env bash
set -euo pipefail
umask 077
ulimit -s unlimited
exec "${PYTHON:-python3}" "$(dirname "$0")/bridge/rate.py" "$@"
