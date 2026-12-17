#!/usr/bin/env bash
set -e

# Resolve repository root relative to this script's location.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"

gcc -O2 -o "$REPO_ROOT/bin/gbye.1.1.linux" "$REPO_ROOT/src/gbye.1.1.linux.c" -lm
echo "Built $REPO_ROOT/bin/gbye.1.1.linux successfully."
