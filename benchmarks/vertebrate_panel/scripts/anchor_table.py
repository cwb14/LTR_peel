#!/usr/bin/env python3
"""Final calls of one test run split by how they were admitted, with RepeatMasker labels and reference hits.

TSD-only calls are split by whether the element ends in TG..CA. Calls admitted by similarity (pass-2) are split
by the evidence of the element they were matched to (the anchor), and TSD-only anchors again by TG..CA.
Reads results/ACC.VARIANT/{cands.tsv.gz,percall.tsv.gz,fate.tsv} written by report_run.sh.
Also prints what requiring TG..CA of TSD-only anchors, or of TSD-only calls too, would remove.
"""
import argparse
import collections
import csv
import gzip
import os
import sys

# Folder that holds out/, results/ and refs/. Set PANEL_DIR, or keep them beside this scripts/ folder.
T = os.environ.get("PANEL_DIR") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def tgca(motif):
    """True for a recorded end motif of the form tg...ca (case-insensitive)."""
    m = motif.upper().replace(".", "")
    return m.startswith("TG") and m.endswith("CA")


def rm_label(left, right):
    if left == right == "LTR":
        return "LTR"
    if "LINE" in (left, right):
        return "LINE"
    return "other"


def tabulate(res_dir):
    cands = {}
    with gzip.open(os.path.join(res_dir, "cands.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cands[(r["round"], f"{r['seqid']}:{r['start']}-{r['end']}")] = r
    rounds = sorted({k[0] for k in cands}, key=int)
    lab = {}
    with gzip.open(os.path.join(res_dir, "percall.tsv.gz"), "rt") as fh:
        for p in csv.DictReader(fh, delimiter="\t"):
            lab[f"{p['seqid']}:{p['start']}-{p['end']}"] = rm_label(p["ltrL_rm_broad"], p["ltrR_rm_broad"])
    with open(os.path.join(res_dir, "fate.tsv")) as fh:
        ref_rows = [r for r in csv.DictReader(fh, delimiter="\t")]
    # reference elements are credited to the final call that matched them (fate.tsv final_id)
    refs = collections.Counter(r["final_id"] for r in ref_rows if r["last_stage"] == "9")
    rows = collections.defaultdict(collections.Counter)
    seen = set()
    for (rd, name), r in cands.items():
        if r["fate"] != "final" or r["final_id"] in seen:
            continue
        seen.add(r["final_id"])
        if r["evidence"] == "tsd":
            key = ("TSD only", "TG..CA" if tgca(r["motif"]) else "other ends")
        elif r["evidence"] == "pass2":
            t = r["pass2_target"].split("#")[0]
            tr = next((cands[(x, t)] for x in rounds if (x, t) in cands), None)
            if tr is None:
                key = ("similar to", "earlier-round element")
            elif tr["evidence"] == "tsd":
                key = ("similar to TSD-only anchor", "TG..CA" if tgca(tr["motif"]) else "other ends")
            else:
                key = ("similar to", tr["evidence"] + " anchor")
        else:
            key = ("own evidence", r["evidence"])
        rows[key][lab.get(r["final_id"], "other")] += 1
        rows[key]["refs"] += refs.get(r["final_id"], 0)
    missing = sum(v for k, v in refs.items() if k not in seen)
    if missing:
        print(f"warning: {missing} found reference elements have no final candidate row", file=sys.stderr)
    return rows, len(ref_rows), sum(refs.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("acc", help="accession or human_sub")
    ap.add_argument("variant", nargs="+", help="one or more test variants, e.g. base v3 v4")
    a = ap.parse_args()
    for var in a.variant:
        res = os.path.join(T, "results", f"{a.acc}.{var}")
        if not os.path.exists(os.path.join(res, "cands.tsv.gz")):
            print(f"error: no report for {a.acc}.{var} (run report_run.sh first)", file=sys.stderr)
            sys.exit(1)
        rows, n_ref, n_found = tabulate(res)
        tot = collections.Counter()
        print(f"# {a.acc}.{var}  reference elements {n_ref}, found {n_found} ({100 * n_found / max(n_ref, 1):.1f}%)")
        print("admitted_by\tdetail\tcalls\tRM_LTR\tRM_LINE\tRM_other\tref_elements")
        for key in sorted(rows):
            c = rows[key]
            n = c["LTR"] + c["LINE"] + c["other"]
            print(f"{key[0]}\t{key[1]}\t{n}\t{c['LTR']}\t{c['LINE']}\t{c['other']}\t{c['refs']}")
            for k in ("LTR", "LINE", "other", "refs"):
                tot[k] += c[k]
        n_all = tot["LTR"] + tot["LINE"] + tot["other"]
        print(f"all\t\t{n_all}\t{tot['LTR']}\t{tot['LINE']}\t{tot['other']}\t{tot['refs']}")
        for name, keys in (("TG..CA required of TSD-only anchors", [("similar to TSD-only anchor", "other ends")]),
                           ("TG..CA required of TSD-only anchors and TSD-only calls",
                            [("similar to TSD-only anchor", "other ends"), ("TSD only", "other ends")])):
            d = collections.Counter()
            for k in keys:
                d.update(rows.get(k, {}))
            n = d["LTR"] + d["LINE"] + d["other"]
            print(f"# if {name}: removes {n} calls ({d['LTR']} LTR, {d['LINE']} LINE, {d['other']} other), "
                  f"leaves {n_all - n} calls, recall {100 * (n_found - d['refs']) / max(n_ref, 1):.1f}%")


if __name__ == "__main__":
    main()
