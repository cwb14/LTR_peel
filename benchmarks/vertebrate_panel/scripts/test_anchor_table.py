"""Tests for anchor_table.py on a tiny synthetic results folder."""
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anchor_table as at  # noqa: E402

CAND_COLS = ["round", "seqid", "start", "end", "fate", "evidence", "motif", "pass2_target", "final_id"]
CALL_COLS = ["seqid", "start", "end", "ltrL_rm_broad", "ltrR_rm_broad"]
REF_COLS = ["ref_seqid", "ref_start", "ref_end", "last_stage", "final_id"]


def write_tsv(path, cols, rows, gz=True):
    opener = gzip.open if gz else open
    with opener(path, "wt") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(dict(zip(cols, r)))


def make_results(tmp_path):
    cands = [
        # a TSD-only anchor with TG..CA ends and one without, both final
        ("1", "c1", "100", "600", "final", "tsd", "tg...ca", ".", "c1:100-600"),
        ("1", "c1", "1000", "1500", "final", "tsd", "NA", ".", "c1:1000-1500"),
        # a domain-bearing element
        ("1", "c1", "2000", "9000", "final", "hmm", "tg...ca", ".", "c1:2000-9000"),
        # similarity calls matched to each kind of anchor
        ("1", "c1", "20000", "20500", "final", "pass2", "NA", "c1:100-600#LTR/unknown/unknown", "c1:20000-20500"),
        ("1", "c1", "30000", "30500", "final", "pass2", "NA", "c1:1000-1500#LTR/unknown/unknown", "c1:30000-30500"),
        ("2", "c1", "40000", "47000", "final", "pass2", "NA", "c1:2000-9000", "c1:40000-47000"),
        # a dropped candidate is ignored
        ("1", "c1", "50000", "50500", "unclassified", ".", "NA", ".", "."),
    ]
    calls = [
        ("c1", "100", "600", "LTR", "LTR"), ("c1", "1000", "1500", "LINE", "none"),
        ("c1", "2000", "9000", "LTR", "LTR"), ("c1", "20000", "20500", "LTR", "LTR"),
        ("c1", "30000", "30500", "LINE", "LINE"), ("c1", "40000", "47000", "none", "none"),
    ]
    refs = [
        ("c1", "100", "600", "9", "c1:100-600"), ("c1", "30000", "30500", "9", "c1:30000-30500"),
        ("c1", "60000", "60500", "3", "."),
    ]
    write_tsv(tmp_path / "cands.tsv.gz", CAND_COLS, cands)
    write_tsv(tmp_path / "percall.tsv.gz", CALL_COLS, calls)
    write_tsv(tmp_path / "fate.tsv", REF_COLS, refs, gz=False)
    return str(tmp_path)


def test_tgca():
    assert at.tgca("tg...ca") and at.tgca("TG...CA")
    assert not at.tgca("NA") and not at.tgca("ct...ac") and not at.tgca("tg...tt")


def test_rm_label():
    assert at.rm_label("LTR", "LTR") == "LTR"
    assert at.rm_label("LINE", "none") == "LINE"
    assert at.rm_label("LTR", "none") == "other"


def test_tabulate_groups_and_reference_credit(tmp_path):
    rows, n_ref, n_found = at.tabulate(make_results(tmp_path))
    assert (n_ref, n_found) == (3, 2)
    assert rows[("TSD only", "TG..CA")]["LTR"] == 1 and rows[("TSD only", "TG..CA")]["refs"] == 1
    assert rows[("TSD only", "other ends")]["LINE"] == 1
    assert rows[("own evidence", "hmm")]["LTR"] == 1
    assert rows[("similar to TSD-only anchor", "TG..CA")]["LTR"] == 1
    bad = rows[("similar to TSD-only anchor", "other ends")]
    assert bad["LINE"] == 1 and bad["refs"] == 1
    # the anchor is found even though the similarity call is from a later round
    assert rows[("similar to", "hmm anchor")]["other"] == 1
    assert sum(c["LTR"] + c["LINE"] + c["other"] for c in rows.values()) == 6
