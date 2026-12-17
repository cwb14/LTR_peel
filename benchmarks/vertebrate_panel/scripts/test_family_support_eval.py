"""Tests for family_support_eval.py on tiny synthetic inputs. Run: pytest -q test_family_support_eval.py"""
import csv
import gzip
import random

import family_support_eval as fs
import pytest

HDR = ["round", "seqid", "start", "end", "length", "fate", "evidence", "has_domain", "ltr5_start", "ltr5_end",
       "ltr3_start", "ltr3_end", "parent_start", "parent_end", "caller_ltr5_len", "caller_ltr3_len"]


def cand(seqid, start, fate="unclassified", length=1000, k2l=False):
    end = start + length - 1
    ltr = [start, start + 99, end - 99, end] if k2l else ["NA"] * 4
    return [1, seqid, start, end, length, fate, "hmm" if k2l else ".", int(k2l)] + ltr + [start, end, 100, 100]


# F1-F3: one family at three loci (F3b is a second candidate at the F3 locus). J1, J2: a pair of
# SINE pieces whose "LTRs" match each other but not what lies between. D: admitted by the current rules.
# N: unannotated, 4 kb from F3, shares a short stretch with it (a homologous neighbour of F3).
CANDS = {"F1": cand("s1", 10001), "F2": cand("s1", 100001), "F3": cand("s1", 200001),
         "F3b": cand("s1", 200051, length=1100), "J1": cand("s1", 300001), "J2": cand("s1", 400001),
         "D": cand("s1", 500001, fate="final", k2l=True), "tiny": cand("s1", 600001, length=250),
         "N": cand("s1", 205001)}


def cid(name):
    r = CANDS[name]
    return f"r1|{r[1]}:{r[2]}-{r[3]}"


def paf(q, t, qs, qe, ts, te, strand="+", dv=0.15):
    ql, tl = CANDS[q][4], CANDS[t][4]
    return "\t".join(str(v) for v in (cid(q), ql, qs, qe, strand, cid(t), tl, ts, te, 100, qe - qs, 0,
                                      "tp:A:S", f"dv:f:{dv}")) + "\n"


FAM = ["F1", "F2", "F3"]
PAF = "".join(paf(a, b, 0, 1000, 0, 1000, "+-"[i % 2]) for i, a in enumerate(FAM) for b in FAM if a != b)
PAF = PAF.replace(paf("F1", "F3", 0, 1000, 0, 1000), paf("F1", "F3", 0, 1000, 0, 1000) + paf("F1", "F3b", 0, 1000, 50, 1050)
                  + paf("F1", "F1", 0, 100, 900, 1000))
# F2's LTR also matches the SINE piece J1, so only 2 of its 3 LTR partners match its internal region
PAF = PAF.replace(paf("F2", "F3", 0, 1000, 0, 1000, "-"), paf("F2", "F3", 0, 1000, 0, 1000, "-") + paf("F2", "J1", 0, 100, 0, 100))
PAF = PAF.replace(paf("F3", "F2", 0, 1000, 0, 1000), paf("F3", "F2", 0, 1000, 0, 1000) + paf("F3", "N", 300, 400, 300, 400)
                  + paf("F3", "F3b", 50, 1000, 0, 950))
PAF += paf("J1", "J2", 0, 100, 0, 100) + paf("J1", "J2", 900, 1000, 900, 1000) + paf("J1", "F1", 400, 500, 400, 500)
PAF += paf("J2", "J1", 0, 100, 0, 100)
PAF += paf("D", "F1", 0, 1000, 0, 1000) + paf("D", "F2", 0, 1000, 0, 1000) + paf("D", "F3", 100, 520, 100, 520)

FATE = """ref_seqid\tref_start\tref_end\trm_class\tdiv_mean\tloss_reason
s1\t10001\t11000\tERVL-MaLR\t12.0\tunclassified
s1\t300051\t302500\tERV1\t22.0\tunclassified
s1\t500001\t501000\tERV1\t3.0\t.
s1\t700001\t705000\tERV1\t7.0\tno_candidate
"""


def rm_line(s, e, name, cls):
    return f"  900   2.0  0.0  0.0  s1  {s}  {e} (1000) +  {name}  {cls}      1  {e - s + 1}    (0)  1\n"


RM = "   SW  perc\nscore  div.\n\n" + "".join(
    rm_line(CANDS[f][2], CANDS[f][2] + 99, "THE1B", "LTR/ERVL-MaLR") + rm_line(CANDS[f][3] - 99, CANDS[f][3], "THE1B", "LTR/ERVL-MaLR")
    for f in FAM + ["D"]) + "".join(
    rm_line(CANDS[j][2], CANDS[j][2] + 99, "AluSx", "SINE/Alu") + rm_line(CANDS[j][3] - 99, CANDS[j][3], "AluY", "SINE/Alu")
    for j in ("J1", "J2"))


def test_ltr_lengths():
    assert fs.ltr_lengths({"ltr5_start": "11", "ltr5_end": "110", "ltr3_start": "901", "ltr3_end": "1010"}) == (100, 110, "k2l")
    row = {"ltr5_start": "NA", "ltr5_end": "NA", "ltr3_start": "NA", "ltr3_end": "NA", "start": "130", "end": "2000",
           "parent_start": "100", "parent_end": "2000", "caller_ltr5_len": "200", "caller_ltr3_len": "180"}
    assert fs.ltr_lengths(row) == (170, 180, "caller")           # 30 bp trimmed off the left end
    row.update(start="290")                                      # trimmed past the caller's LTR: keep its length
    assert fs.ltr_lengths(row) == (200, 180, "caller")
    assert fs.ltr_lengths({"ltr5_start": "NA", "caller_ltr5_len": "NA"}) is None


def test_union_and_loci():
    assert fs.union_len([(0, 10), (5, 20), (30, 40)]) == 30
    assert fs.union_len([]) == 0
    items = [("s1", 100, 200), ("s1", 150, 400), ("s1", 15000, 16000), ("s1", 60000, 61000), ("s2", 100, 200)]
    assert fs.count_loci(items, 20000) == 3
    assert fs.count_loci(items, 0) == 4
    a, b = {"seqid": "s1", "start": 100, "end": 200}, {"seqid": "s1", "start": 20100, "end": 20500}
    assert fs.same_locus(a, b, 20000) and not fs.same_locus(a, b, 1000)
    assert not fs.same_locus(a, dict(b, seqid="s2"), 20000)


def test_part_overlap_both_strands():
    # block: query 100-900 on target 1100-1900; query part 0-300, target part 1000-1250
    assert fs.part_overlap((100, 900, 1100, 1900, "+"), (0, 300), (1000, 1250)) == ((100, 250), (1100, 1250))
    # reverse strand: query 100-300 lies on target 1700-1900
    assert fs.part_overlap((100, 900, 1100, 1900, "-"), (0, 300), (1800, 2000)) == ((100, 200), (1800, 1900))
    assert fs.part_overlap((100, 900, 1100, 1900, "+"), (0, 300), (1500, 1600)) is None
    assert fs.part_overlap((100, 900, 1100, 1900, "+"), (950, 990), (0, 5000)) is None


def test_pair_stats_and_cov():
    p = {"seq_len": 1000, "ltr5_len": 100, "ltr3_len": 100, "int_len": 800}
    iq, it, lf, lb, dv = fs.pair_stats([(0, 1000, 0, 1000, "+", 0.1)], p, p)
    assert (iq, it, lf, lb) == (800, 800, 1.0, 100) and dv == pytest.approx(0.1)
    # reverse strand full length: the 5' LTR lies on the other element's 3' LTR
    assert fs.pair_stats([(0, 1000, 0, 1000, "-", None)], p, p)[:4] == (800, 800, 1.0, 100)
    # LTR-only blocks: no internal support
    iq, it, lf, lb, dv = fs.pair_stats([(0, 100, 0, 100, "+", None), (900, 1000, 900, 1000, "+", None)], p, p)
    assert (iq, it, lf) == (0, 0, 1.0) and dv is None
    # two blocks over one internal stretch count once; a longer partner makes the query the shorter one
    big = {"seq_len": 5000, "ltr5_len": 100, "ltr3_len": 100, "int_len": 4800}
    iq, it, lf, lb, dv = fs.pair_stats([(100, 500, 100, 500, "+", 0.2), (300, 500, 300, 500, "+", 0.2)], p, big)
    assert (iq, it, lf) == (400, 400, 0.0)
    assert fs.int_cov(iq, it, 800, 4800, "shorter") == pytest.approx(0.5)
    assert fs.int_cov(iq, it, 800, 4800, "both") == pytest.approx(400 / 4800)


def test_passes():
    assert fs.passes(2, 2, 100, 2) and not fs.passes(1, 5, 5, 2)
    assert fs.passes(3, 30, 100, 2, min_spec=0.3) and not fs.passes(3, 29, 100, 2, min_spec=0.3)
    assert not fs.passes(3, 0, 0, 2, min_spec=0.1)
    assert fs.passes(3, 3, 3, 2, near=2, max_near=2) and not fs.passes(3, 3, 3, 2, near=3, max_near=2)
    assert fs.passes(3, 8, 8, 2, n_veto=2, max_veto_frac=0.2) and not fs.passes(3, 7, 7, 2, n_veto=2, max_veto_frac=0.2)


def test_locus_reps():
    c = [{"id": i, "seqid": sid, "start": s, "end": e, "n": n} for i, sid, s, e, n in
         (("a", "s1", 100, 500, 2), ("b", "s1", 400, 900, 5), ("c", "s1", 850, 990, 5), ("d", "s1", 2000, 2500, 1),
          ("e", "s2", 100, 500, 1))]
    assert [r["id"] for r in fs.locus_reps(c, lambda r: r["n"])] == ["b", "d", "e"]   # b beats c on length
    assert fs.locus_reps([], lambda r: 0) == []


def test_pair_label():
    assert fs.pair_label("LTR", "LTR") == "both_LTR"
    assert fs.pair_label("LINE", "LTR") == "any_LINE"
    assert fs.pair_label("SINE", "SINE") == "both_SINE"
    assert fs.pair_label("none", "none") == "both_none"
    assert fs.pair_label("SINE", "LTR") == "other"


@pytest.fixture
def run(tmp_path):
    """prep, pairs and eval on the synthetic pool; returns the output folder."""
    rng = random.Random(0)
    work = tmp_path / "run" / "x_r1.work"
    work.mkdir(parents=True)
    with gzip.open(work / "x_r1.bounded.fa.gz", "wt") as fh:
        for r in CANDS.values():
            fh.write(f">{r[1]}:{r[2]}-{r[3]}\n{''.join(rng.choice('ACGT') for _ in range(r[4]))}\n")
        fh.write(">s1:900001-901000\n" + "A" * 1000 + "\n")           # not in the candidate table
    with gzip.open(tmp_path / "cands.tsv.gz", "wt") as fh:
        fh.write("\t".join(HDR) + "\n")
        for r in CANDS.values():
            fh.write("\t".join(str(v) for v in r) + "\n")
        fh.write("\t".join(str(v) for v in cand("s1", 800001, fate="non_LTR_order")) + "\n")
    (tmp_path / "fate.tsv").write_text(FATE)
    (tmp_path / "rm.out").write_text(RM)
    (tmp_path / "x.paf").write_text(PAF)
    w = str(tmp_path / "work")
    fs.main(["prep", "--cands", str(tmp_path / "cands.tsv.gz"), "--run-dir", str(tmp_path / "run"),
             "--fate-tsv", str(tmp_path / "fate.tsv"), "--out-dir", w, "--chunks", "2"])
    fs.main(["pairs", "--parts", w + "/parts.tsv", "--paf", str(tmp_path / "x.paf"), "-o", w + "/pairs.tsv.gz",
             "--queries-out", w + "/qsum.tsv"])
    fs.main(["eval", "--parts", w + "/parts.tsv", "--pairs", w + "/pairs.*.gz", "--qsum", w + "/qsum.tsv",
             "--fate-tsv", str(tmp_path / "fate.tsv"), "--rm-out", str(tmp_path / "rm.out"),
             "--out-dir", str(tmp_path / "res"), "--k", "1,2,3", "--x", "0.5"])
    return tmp_path


def table(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_prep(run):
    parts = {r["id"]: r for r in table(run / "work" / "parts.tsv")}
    assert set(parts) == {cid(n) for n in CANDS if n != "tiny"}       # 50 bp internal: skipped
    assert parts[cid("F1")]["ltr_src"] == "caller" and parts[cid("D")]["ltr_src"] == "k2l"
    assert parts[cid("F1")]["int_len"] == "800" and parts[cid("F3b")]["int_len"] == "900"
    # chunk 0 = the admitted one and the match of the lost reference
    assert {i for i, r in parts.items() if r["chunk"] == "0"} == {cid("F1"), cid("D")}
    assert parts[cid("F1")]["lost_ref"] == "1" and parts[cid("J1")]["lost_ref"] == "0"
    names = [ln[1:].strip() for f in sorted((run / "work").glob("queries.*.fa")) for ln in open(f) if ln[0] == ">"]
    assert sorted(names) == sorted(parts)
    assert sum(ln[0] == ">" for ln in open(run / "work" / "targets.fa")) == len(parts)


def test_pairs(run):
    pairs = {(r["q"], r["t"]): r for r in table(run / "work" / "pairs.tsv.gz")}
    assert (cid("F1"), cid("F1")) not in pairs                         # self hit dropped
    assert (cid("J1"), cid("J2")) not in pairs                         # LTR-only pair: nothing internal
    assert pairs[(cid("F1"), cid("F2"))]["int_q_bp"] == "800"
    assert pairs[(cid("F1"), cid("F3b"))]["int_t_bp"] == "800"         # of a 900 bp internal
    q = {r["q"]: r for r in table(run / "work" / "qsum.tsv")}
    assert len(q) == len(CANDS) - 1                                    # queries without hits get a row too
    assert (q[cid("F1")]["n_far"], q[cid("F1")]["n_both"]) == ("3", "3")
    assert (q[cid("J1")]["n_ltr"], q[cid("J1")]["n_int"], q[cid("J1")]["n_both"]) == ("1", "0", "0")
    assert q[cid("F3b")]["n_rec"] == "0"


def test_eval(run):
    rows = {(r["cov_mode"], r["K"]): r for r in table(run / "res" / "summary.tsv")}
    base = rows[("current_rules_final", "NA")]
    assert base["cands_admitted"] == "1" and base["both_LTR_pct"] == "100.0"
    assert rows[("all_unclassified", "NA")]["both_SINE_pct"] == "28.6"  # J1, J2 of seven
    k2 = rows[("shorter", "2")]
    # F3 and F3b are one locus, so every family member has exactly two supporting loci
    assert (k2["refs_all"], k2["refs_lost_unclassified"], k2["refs_rescued"]) == ("4", "2", "1")
    assert (k2["cands_admitted"], k2["loci_admitted"], k2["both_LTR_pct"]) == ("3", "3", "100.0")
    assert (k2["loci_new"], k2["loci_both_LTR_pct"]) == ("3", "100.0")
    assert k2["rescued_pct_of_lost"] == "50.0" and k2["rescued_pct_of_all"] == "25.00"
    assert k2["final_supported_pct"] == "100.0"                        # D: F1 and F2 (its F3 block misses the LTRs)
    assert rows[("shorter", "3")]["cands_admitted"] == "0" and rows[("shorter", "3")]["refs_rescued"] == "0"
    assert rows[("shorter", "1")]["cands_admitted"] == "3"             # F3b was a target but had no hits of its own
    bins = {(r["cov_mode"], r["K"], r["group"], r["value"]): r for r in table(run / "res" / "rescued_by_bin.tsv")}
    assert bins[("shorter", "2", "div_bin", "10-15")]["refs_rescued"] == "1"
    assert bins[("shorter", "2", "div_bin", "20+")]["refs_rescued"] == "0"
    assert bins[("shorter", "2", "rm_class", "ERV1")]["refs_all"] == "3"
    c = {r["id"]: r for r in table(run / "res" / "candidates.tsv.gz")}
    assert c[cid("F1")]["support_shorter_0.5"] == "2" and c[cid("J1")]["support_shorter_0.5"] == "0"
    assert c[cid("F1")]["label"] == "both_LTR" and c[cid("J2")]["label"] == "both_SINE"
    assert c[cid("F1")]["matches_lost_ref"] == "1" and c[cid("F2")]["matches_lost_ref"] == "0"
    assert c[cid("F1")]["median_dv"] == "0.1500"


def test_min_dv_drops_near_identical_supporters(run):
    w = str(run / "work")
    args = ["eval", "--parts", w + "/parts.tsv", "--pairs", w + "/pairs.tsv.gz", "--qsum", w + "/qsum.tsv",
            "--fate-tsv", str(run / "fate.tsv"), "--rm-out", str(run / "rm.out"), "--k", "2", "--x", "0.5"]
    fs.main(args + ["--out-dir", str(run / "res_dv"), "--min-dv", "0.2"])    # every synthetic pair has dv 0.15
    rows = {r["cov_mode"]: r for r in table(run / "res_dv" / "summary.tsv")}
    assert rows["shorter"]["cands_admitted"] == "0" and rows["shorter"]["refs_rescued"] == "0"
    fs.main(args + ["--out-dir", str(run / "res_dv2"), "--min-dv", "0.1"])
    assert {r["cov_mode"]: r for r in table(run / "res_dv2" / "summary.tsv")}["shorter"]["cands_admitted"] == "3"
    # F2: 2 of 3 LTR partners support it, the others 2 of 2 (F3b shares a locus with F3 but is a partner)
    fs.main(args + ["--out-dir", str(run / "res_sp"), "--min-spec", "0.8"])
    assert {r["cov_mode"]: r for r in table(run / "res_sp" / "summary.tsv")}["shorter"]["cands_admitted"] == "2"
    c = {r["id"]: r for r in table(run / "res_sp" / "candidates.tsv.gz")}
    assert (c[cid("F2")]["ltr_partners"], c[cid("F2")]["partners_shorter_0.5"]) == ("3", "2")
    assert (c[cid("F1")]["ltr_partners"], c[cid("F1")]["partners_shorter_0.5"]) == ("3", "3")
    # F3 has one homologous neighbour that does not overlap it (N); F3b overlaps it and does not count
    assert (c[cid("F3")]["near_hits"], c[cid("F1")]["near_hits"]) == ("1", "0")
    fs.main(args + ["--out-dir", str(run / "res_near"), "--max-near", "0"])
    assert {r["cov_mode"]: r for r in table(run / "res_near" / "summary.tsv")}["shorter"]["cands_admitted"] == "2"


def test_veto_by_non_ltr_partners(run):
    """F2 also matches V, a candidate the pipeline called LINE: 1 of its 3 partners, above the 0.2 limit."""
    w = str(run / "work")
    head = (run / "work" / "parts.tsv").read_text().splitlines()[0]
    v = dict(zip(head.split("\t"), ["r1|s1:700001-701000", 1, "s1", 700001, 701000, "non_LTR_order", ".", 1, 1000,
                                    100, 100, 800, "caller", 0, 0]))
    (run / "veto_parts.tsv").write_text(head + "\n" + "\t".join(str(v[c]) for c in head.split("\t")) + "\n")
    (run / "veto.paf").write_text("\t".join(str(x) for x in (cid("F2"), 1000, 0, 1000, "+", v["id"], 1000, 0, 1000,
                                                             100, 1000, 0, "dv:f:0.15")) + "\n")
    fs.main(["pairs", "--parts", w + "/parts.tsv", str(run / "veto_parts.tsv"), "--paf", str(run / "veto.paf"),
             "-o", w + "/veto.tsv.gz", "--queries-out", w + "/veto_qsum.tsv"])
    assert v["id"] not in {r["q"] for r in table(run / "work" / "veto_qsum.tsv")}      # targets are not queries
    args = ["eval", "--parts", w + "/parts.tsv", "--pairs", w + "/pairs.tsv.gz", "--qsum", w + "/qsum.tsv",
            "--fate-tsv", str(run / "fate.tsv"), "--rm-out", str(run / "rm.out"), "--k", "2", "--x", "0.5",
            "--veto-pairs", w + "/veto.tsv.gz", "--veto-parts", str(run / "veto_parts.tsv")]
    fs.main(args + ["--out-dir", str(run / "res_veto")])
    assert {r["cov_mode"]: r for r in table(run / "res_veto" / "summary.tsv")}["shorter"]["cands_admitted"] == "2"
    c = {r["id"]: r for r in table(run / "res_veto" / "candidates.tsv.gz")}
    assert (c[cid("F2")]["veto_partners_shorter_0.5"], c[cid("F1")]["veto_partners_shorter_0.5"]) == ("1", "0")
    fs.main(args + ["--out-dir", str(run / "res_veto2"), "--max-veto-frac", "0.5"])
    assert {r["cov_mode"]: r for r in table(run / "res_veto2" / "summary.tsv")}["shorter"]["cands_admitted"] == "3"
