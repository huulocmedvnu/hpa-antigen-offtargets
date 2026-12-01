"""Writes docs/catalogue.json for the catalogue browser (docs/index.html) from results/."""
import csv
import json
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")


def rows(name):
    with open(os.path.join(RES, name)) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def wb_short(s):
    if not s:
        return ""
    if s.startswith("Band of predicted size") and "additional" in s:
        return "Additional bands"
    if s.startswith("Single band corresponding"):
        return "Single band, predicted size"
    if s.startswith("Single band differing") or s.startswith("Single band larger") or s.startswith("Single band smaller"):
        return "Single band, other size"
    if s.startswith("No bands"):
        return "No bands"
    return s.split(".")[0]


cat = rows("catalogue.tsv")
entries = []
for r in cat:
    pred = [t for t in r["tissues_predicted"].split(";") if t]
    pos = [t for t in r["tissues_predicted_positive"].split(";") if t]
    entries.append([r["antibody"], r["target"], r["target_name"], r["validation"], r["off_target"], r["off_target_name"],
                    int(r["shared_8mers"]), pred, pos, wb_short(r["western_blot"])])
cs = {r["measure"]: int(r["value"]) for r in rows("catalogue_summary.tsv")}
cd = {r["measure"]: int(r["value"]) for r in rows("catalogue_summary_decoy.tsv")}
prim = {(r["split"], r["set"]): r for r in rows("primary.tsv")}
k8 = open(os.path.join(RES, "kmers_k8.log")).read()
m = re.search(r"antigen: (\d+) antibodies, (\d+) with a shared 8-mer", k8)
c = prim[("confirmation", "shared_ge2")]
summary = {
    "antibodies": int(m.group(1)), "antibodies_shared": int(m.group(2)), "pairs": len(entries),
    "catalogue_antibodies": len({e[0] for e in entries}),
    "positive_antibodies": cs["antibodies_raw_positive_in_such_tissue"],
    "curated_calls": cs["curated_detected_calls_target_mrna_absent"],
    "curated_flagged": cs["of_which_coincide_with_offtarget_explained_raw_positive"],
    "curated_flagged_decoy": cd["of_which_coincide_with_offtarget_explained_raw_positive"],
    "or_confirmation": c["OR"], "or_lo": c["ci_lo"], "or_hi": c["ci_hi"],
}
with open(os.path.join(ROOT, "docs", "catalogue.json"), "w") as f:
    json.dump({"summary": summary, "columns": ["antibody", "target", "target_name", "reliability", "off_target",
                                               "off_target_name", "shared_8mers", "tissues_predicted",
                                               "tissues_positive", "western_blot"], "entries": entries},
              f, separators=(",", ":"))
print(len(entries), "entries")
