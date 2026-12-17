#!/usr/bin/env python3
"""What do the calls admitted on a weak protein hit alone actually hit?

For one finished test run (after report_run.sh) this reads the protein-hit databases kept in
intermediates.tar.gz (*.bounded.fa.db, table legacy_hits) and, for every final call whose only evidence is
"weak_hmm", takes the order of its best-scoring model (LTR, LINE, TIR, ...). Prints the calls by that order
against the RepeatMasker label of their two LTRs, i.e. what a rule "weak hits count only for LTR models"
would keep and drop.
"""

import argparse
import collections
import csv
import glob
import gzip
import os
import sqlite3
import tarfile
import tempfile

# Folder that holds out/, results/ and refs/. Set PANEL_DIR, or keep them beside this scripts/ folder.
T = os.environ.get("PANEL_DIR") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def order_of(model):
    p = model.split(":")[0].split("/")
    if len(p) > 1 and p[1] in ("LTR", "LINE", "TIR", "DIRS", "PLE", "Helitron", "Maverick", "pararetrovirus"):
        return p[1]
    return p[1] if len(p) > 1 else p[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("acc")
    ap.add_argument("variant")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", "/tmp"), help="where to unpack the databases")
    a = ap.parse_args()
    run, res = f"{T}/out/{a.acc}.{a.variant}", f"{T}/results/{a.acc}.{a.variant}"
    best = {}  # candidate name -> (score, order)
    with tempfile.TemporaryDirectory(dir=a.tmp) as d:
        with tarfile.open(f"{run}/intermediates.tar.gz") as tf:
            dbs = [m for m in tf.getmembers() if m.name.endswith(".db")]
            if not dbs:
                raise SystemExit(f"error: no .db files in {run}/intermediates.tar.gz (run predates that change)")
            tf.extractall(d, members=dbs)
        for db in glob.glob(f"{d}/*/*.db"):
            rnd = os.path.basename(os.path.dirname(db)).rsplit("_r", 1)[1].split(".")[0]
            con = sqlite3.connect(db)
            cols = [r[1] for r in con.execute("pragma table_info(legacy_hits)")]
            sc = "score" if "score" in cols else cols[11]
            for base, model, score in con.execute(f"select base_seq, query_name, {sc} from legacy_hits"):
                k = (rnd, base)
                if k not in best or score > best[k][0]:
                    best[k] = (score, order_of(model))
            con.close()
    pc = {
        f'{r["seqid"]}:{r["start"]}-{r["end"]}': r
        for r in csv.DictReader(gzip.open(f"{res}/percall.tsv.gz", "rt"), delimiter="\t")
    }
    tab = collections.defaultdict(collections.Counter)
    nohit = 0
    for r in csv.DictReader(gzip.open(f"{res}/cands.tsv.gz", "rt"), delimiter="\t"):
        if r["fate"] != "final" or r["evidence"] != "weak_hmm":
            continue
        p = pc.get(r["final_id"])
        if p is None:
            continue
        b = best.get((r["round"], f'{r["seqid"]}:{r["start"]}-{r["end"]}'))
        if b is None:
            nohit += 1
            continue
        L, R = p["ltrL_rm_broad"], p["ltrR_rm_broad"]
        lab = "LTR" if L == R == "LTR" else "LINE" if "LINE" in (L, R) else "none" if L == R == "none" else "other"
        tab[b[1]][lab] += 1
    print("\t".join(["run", "best_model_order", "weak_hmm_calls", "rm_LTR", "rm_LINE", "rm_none", "rm_other"]))
    for o, c in sorted(tab.items(), key=lambda x: -sum(x[1].values())):
        print(
            "\t".join(
                [f"{a.acc}.{a.variant}", o, str(sum(c.values()))]
                + [str(c[k]) for k in ("LTR", "LINE", "none", "other")]
            )
        )
    if nohit:
        print(f"# {nohit} weak_hmm calls had no row in legacy_hits under their name")


if __name__ == "__main__":
    main()
