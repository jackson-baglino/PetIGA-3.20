#!/bin/bash
# Fetch the public dataset of Kachmar & Ehlmann (2026) from CaltechDATA (10.22002/a9brj-t5d68), check every md5
# against the record, and split it: model inputs in data/inputs/, the authors' code and example outputs in
# data/reference_hidden/ (the modeler must not read them; the verifier compares against them).
set -euo pipefail
cd "$(dirname "$0")/data"
mkdir -p inputs reference_hidden
curl -s "https://data.caltech.edu/api/records/a9brj-t5d68/files" | python3 -I -c "
import json,sys
for e in json.load(sys.stdin)['entries']: print(e['key']+'\t'+e['links']['content']+'\t'+e.get('checksum',''))" > manifest.tsv
while IFS=$'\t' read -r k u c; do
  case "$k" in EXAMPLE_*|*.m) d=reference_hidden ;; *) d=inputs ;; esac
  curl -sL --max-time 300 -o "$d/$k" "$u" </dev/null
  h=$(md5 -q "$d/$k" 2>/dev/null || md5sum "$d/$k" | cut -d' ' -f1)
  [ "md5:$h" = "$c" ] && echo "OK  $k" || { echo "MD5 MISMATCH $k"; exit 1; }
done < manifest.tsv
