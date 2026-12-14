#!/usr/bin/env bash
set -Eeuo pipefail
BIN_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PROJECT_DIR=$(cd -- "$BIN_DIR/.." && pwd)
exec bash "$PROJECT_DIR/scripts/00_check_environment.sh" "$@"

