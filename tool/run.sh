#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 3 ]; then echo 'usage: run.sh manifest.tsv out.fa threads' >&2; exit 2; fi
script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$script_dir/assembler31" ] || [ ! -x "$script_dir/assembler51" ] || [ ! -x "$script_dir/merge" ]; then
  "$script_dir/build.sh"
fi
exec python3 "$script_dir/runner.py" "$1" "$2" "$3"
