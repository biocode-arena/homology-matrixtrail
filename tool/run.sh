#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
  echo "usage: $0 queries.faa db.faa out.tsv threads" >&2
  exit 2
fi
root=$(cd "$(dirname "$0")" && pwd)
exec "$root/homology_search" "$1" "$2" "$3" "$4"

