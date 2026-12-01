#!/bin/bash
# Which HPA antibodies were tested by YCharOS (knockout characterisation reports on Zenodo)?
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
D=${RUN:-$REPO/run}/ycharos; mkdir -p "$D/pdf" "$D/txt"; cd "$D"
for p in $(seq 1 12); do curl -s "https://zenodo.org/api/records?communities=ycharos&size=25&page=$p" > p$p.json; sleep 1; done
python3 -I - <<'PY'
import json, glob
ids = set()
with open('records.tsv', 'w') as f:
    for fn in sorted(glob.glob('p*.json')):
        for r in json.load(open(fn)).get('hits', {}).get('hits', []):
            if r['id'] in ids: continue
            ids.add(r['id'])
            for fi in r.get('files', []):
                if fi['key'].lower().endswith('.pdf'):
                    f.write(f"{r['id']}\t{r['metadata']['title']}\t{fi['key']}\t{fi['links']['self']}\t{fi['size']}\n")
PY
i=0; while IFS=$'\t' read -r id t key url sz; do i=$((i+1)); o="pdf/${id}_$i.pdf"; [ -s "$o" ] || curl -s -o "$o" "$url"; pdftotext -layout "$o" "txt/${id}_$i.txt"; done < records.tsv
{ echo -e "antibody\treport"; grep -oE "HPA0[0-9]{5}" txt/*.txt | awk -F: '{print $2"\t"$1}' | sort -u -k1,1; } > "$REPO/results/ycharos_hpa.tsv"
echo "reports: $(wc -l < records.tsv)" >> "$REPO/results/ycharos_hpa.tsv"
