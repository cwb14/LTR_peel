"""Tests for fate.py on a tiny synthetic LTR_peel run (two detection rounds, one sequence).

Run with: pytest -q test_fate.py
"""
import csv
import os
import random
import sys
import tarfile

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fate  # noqa: E402

P = "T_LTRs"
ELEMENT_HEADER = ["seq_id", "seq_len", "status", "ltr5_start", "ltr5_end", "ltr3_start", "ltr3_end",
                  "ltr5_len", "ltr3_len", "identity", "k2p", "bitscore", "motif", "tsd", "tsd_offset"]


def scn(s, e, ltr=300, sim=95.0, chunk=None):
    """One stitched SCN row for c1:s-e with LTRs of `ltr` bp."""
    cols = [s, e, e - s + 1, s, s + ltr - 1, ltr, e - ltr + 1, e, ltr, sim, 0]
    return "  ".join(str(c) for c in cols) + (f"  {chunk}" if chunk else "") + " c1\n"


def element(s, e, label, ltr=300, tsd=".", extra=()):
    """One element-table row: LTR columns are relative to the element."""
    n = e - s + 1
    row = [f"c1:{s}-{e}#{label}", n, "pass", 1, ltr, n - ltr + 1, n, ltr, ltr, "0.95", "0.05",
           "250", "tg...ca", tsd, "0,0" if tsd != "." else "NA"]
    return "\t".join(str(c) for c in list(row) + list(extra)) + "\n"


def table(header, rows, hash_header=True):
    return ("#" if hash_header else "") + "\t".join(header) + "\n" + "".join(rows)


def gff_element(n, s, e, label, ltr=300):
    fid = f"{P}_LTRRT_{n:05d}"
    attrs = (f"ID={fid};Name=c1:{s}-{e};classification={label};family={P}_fam{n:05d};"
             f"family_size=1;identity=0.95;confidence=high")
    return (f"c1\tLTR_peel\tLTR_retrotransposon\t{s}\t{e}\t.\t+\t.\t{attrs}\n"
            f"c1\tLTR_peel\tlong_terminal_repeat\t{s}\t{s + ltr - 1}\t.\t+\t.\tID={fid}.lLTR;Parent={fid}\n"
            f"c1\tLTR_peel\tlong_terminal_repeat\t{e - ltr + 1}\t{e}\t.\t+\t.\tID={fid}.rLTR;Parent={fid}\n")


GY = "LTR/Gypsy/chromo"
UNK = "LTR/unknown/unknown"

# name: (start, end) of the raw candidate in round 1
R1 = {"A": (1000, 6000), "B": (10000, 10300), "C": (20000, 23000), "D": (30000, 34000),
      "E": (40000, 50000), "F": (60000, 65000), "G": (70000, 75000), "H": (80000, 86000),
      "H2": (85000, 95000), "I": (100000, 112000), "I2": (103000, 108000), "J": (120000, 125000),
      "K": (130000, 135000), "L": (140000, 145000), "M": (150000, 155000),
      "Q": (180000, 185000)}
R2 = {"N": (152000, 158000), "O": (170000, 175000)}


def files():
    """{relative path: text} of the synthetic run."""
    w1, w2 = f"{P}_r1.work/{P}_r1.", f"{P}_r2.work/{P}_r2."
    f = {}
    # ---- round 1: callers, length filter, sdust ----
    f[w1 + "ltrharvest.stitched.scn"] = "".join(scn(*R1[k]) for k in R1)
    f[w1 + "ltrfinder.stitched.scn"] = scn(*R1["A"], chunk="c1__chunk1__1-500000")
    f[w1 + "fastltr.stitched.scn"] = ""
    f[w1 + "ltrtools.stitched.filtered.scn"] = "".join(scn(*R1[k]) for k in R1 if k != "B")
    f[w1 + "ltrtools.stitched.sdust.scn"] = "".join(scn(*R1[k]) for k in R1 if k not in "BC")
    f[w1 + "sdust.tsv"] = table(
        ["name", "ret_len", "acgt_bp", "dust_bp", "dust_frac", "verdict"],
        [f"c1:{s}-{e}\t{e - s + 1}\t{e - s + 1}\t0\t{'0.9000' if k == 'C' else '0.0100'}\t"
         f"{'drop' if k == 'C' else 'keep'}\n" for k, (s, e) in R1.items() if k != "B"])
    f[w1 + "ltrtools.intact_for_tesorter.fa"] = "".join(
        f">c1:{s}-{e}\nACGT\n" for k, (s, e) in R1.items() if k not in "BC")
    # ---- round 1: bounded (D has none; E is cut down; F is trimmed by 10 bp) ----
    bounded = {k: R1[k] for k in R1 if k not in "BCD"}
    bounded["E"] = (44000, 47000)
    bounded["F"] = (60010, 64990)
    f[w1 + "bounded.fa"] = "".join(f">c1:{s}-{e}\nACGT\n" for s, e in bounded.values())
    cls_header = ["TE", "Order", "Superfamily", "Clade", "Complete", "Strand", "Domains"]
    hmm = dict.fromkeys(("A", "H", "H2", "I2", "J", "K", "L", "M"), ("LTR", "Gypsy", "chromo"))
    hmm["F"] = ("LINE", "unknown", "unknown")
    rows = [f"c1:{bounded[k][0]}-{bounded[k][1]}\t{o}\t{sf}\t{cl}\tyes\t+\tRT|{cl}\n"
            for k, (o, sf, cl) in hmm.items()]
    f[w1 + "bounded.fa.rexdb.cls.tsv"] = table(cls_header, rows)
    f[w1 + "bounded.fa.cls.tsv"] = table(
        cls_header, rows + [f"c1:{R1[k][0]}-{R1[k][1]}\tLTR\tunknown\tunknown\tnone\t?\tnone\n"
                            for k in ("I", "Q")])      # I: pass-2 match, Q: weak HMM hit only
    f[w1 + "bounded.fa.rexdb.dom.tsv"] = table(
        ["id", "length", "evalue", "coverge", "probability", "score"],
        [f"c1:{bounded[k][0]}-{bounded[k][1]}|Class_I/LTR/Ty3_gypsy:Ty3-RT\t100\t1e-20\t80\t0.9\t0.5\n"
         for k in hmm if k != "F"]
        + [f"c1:{bounded['F'][0]}-{bounded['F'][1]}|Class_I/LINE:LINE-RT\t100\t1e-20\t80\t0.9\t0.5\n"])
    f[f"{P}_r1.work/minimap2_pass2/pass2.tsv"] = (
        f"c1:{R1['G'][0]}-{R1['G'][1]}\tfail\t0.9000\t0.1000\t0.1000\tc1:1000-6000\n"
        f"c1:{R1['I'][0]}-{R1['I'][1]}\tpass\t0.9500\t0.9000\t0.9000\tc1:1000-6000\n")
    classified = {k: GY for k in hmm if k != "F"}
    classified["I"] = classified["Q"] = UNK
    f[w1 + "kmer2ltr.tsv"] = table(
        ELEMENT_HEADER, [element(*bounded[k], label, tsd="ACGTA" if k == "A" else ".")
                         for k, label in classified.items()], hash_header=False)
    f[w1 + "conflicts.tsv"] = table(
        ["dropped", "kept", "kind", "dropped_hallmarks", "dropped_bitscore", "dropped_domains",
         "kept_hallmarks", "kept_bitscore", "kept_domains"],
        ["c1:80000-86000\tc1:85000-95000\tcrossing\tnone\t100\t1\tTSD\t300\t4\n"])
    f[w1 + "withdrawn_outers.tsv"] = table(["withdrawn", "inners"],
                                           ["c1:100000-112000\tc1:103000-108000\n"])
    f[w1 + "genic.mask.bed"] = "c1\t999\t1100\nc1\t1050\t1200\nc1\t300000\t300500\n"
    f[w1 + "trf_long.bed"] = "#chrom\tstart0\tend\tperiod\tcopies\nc1\t199999\t205000\t118\t42.4\n"
    out1 = [k for k in classified if k not in ("H", "I")]
    out_header = ELEMENT_HEADER + ["domains", "nest_status"]
    f[f"{P}_r1_ltr.tsv"] = table(out_header, [element(*bounded[k], classified[k], extra=(".", "."),
                                                      tsd="ACGTA" if k == "A" else ".")
                                              for k in out1])
    # ---- round 2: N is new and beats M at reconcile; O is not nested, so Step 7 skips it ----
    f[w2 + "fastltr.stitched.scn"] = "".join(scn(*R2[k]) for k in R2)
    f[w2 + "ltrtools.stitched.filtered.scn"] = f[w2 + "fastltr.stitched.scn"]
    f[w2 + "ltrtools.stitched.sdust.scn"] = f[w2 + "fastltr.stitched.scn"]
    f[w2 + "ltrtools.intact_for_tesorter.fa"] = ">c1:152000-158000\nACGT\n"
    f[w2 + "bounded.fa"] = ">c1:152000-158000\nACGT\n"
    f[w2 + "bounded.fa.cls.tsv"] = table(cls_header, ["c1:152000-158000\tLTR\tGypsy\tchromo\tyes\t+\tRT|chromo\n"])
    f[w2 + "kmer2ltr.tsv"] = table(ELEMENT_HEADER, [element(152000, 158000, GY)], hash_header=False)
    f[w2 + "conflicts.tsv"] = table(["dropped", "kept", "kind"], [])
    f[f"{P}_r2_ltr.tsv"] = table(out_header, [element(152000, 158000, GY, extra=(".", "."))])
    # ---- pooled, FP check, re-boundarying, final ----
    depth_header = ELEMENT_HEADER + ["strand", "family", "confidence", "domains", "nest_status"]
    pooled = {k: bounded[k] for k in ("A", "H2", "I2", "J", "K", "L", "Q")}
    pooled["N"] = R2["N"]
    tail = ("+", "fam", "high", ".", ".")
    f[f"{P}_depth0_ltr.tsv"] = table(depth_header, [element(*pooled[k], GY, extra=tail) for k in pooled])
    final = {k: pooled[k] for k in pooled if k not in "JK"}
    final["L"] = (136000, 145000)                       # moved by re-boundarying
    f[f"{P}_depth0_clean_ltr.tsv"] = table(depth_header, [element(*final[k], GY, extra=tail) for k in final])
    f[f"{P}_rejoined.tsv"] = table(["old_key", "new_key", "tenant", "ltr"], [])
    f[f"{P}_reboundary.tsv"] = table(
        ["old_seq_id", "new_seq_id", "family", "method", "templates", "decision", "reason", "ext5", "ext3"],
        [f"c1:140000-145000#{GY}\tc1:136000-145000#{GY}\tfam\ttemplates\t.\tmoved\t.\t4000\t0\n",
         f"c1:1000-6000#{GY}\t.\tfam\ttemplates\t.\trejected\tno_support\t5\t0\n"])
    f[f"{P}_all_ltr.consensus_id0.75_cluster.tsv"] = "".join(
        f"c1:{pooled[rep][0]}-{pooled[rep][1]}#{GY}\tc1:{pooled[m][0]}-{pooled[m][1]}#{GY}\n"
        for rep, m in (("A", "A"), ("A", "H2"), ("J", "J"), ("K", "K"), ("L", "L"), ("N", "N"),
                       ("I2", "I2"), ("Q", "Q")))
    fp_header = ["rep", "n", "reconstitution", "dominance", "entropy", "cross_superfamily",
                 "n_unknown", "n_mixture", "clade_composition"]
    f[f"{P}_fpcheck.fp_families.tsv"] = table(
        fp_header, [f"c1:120000-125000#{GY}\t12\t0.20\t0.30\t1.5\t0\t10\t0\tunknown:10\n"],
        hash_header=False)
    f[f"{P}_fpcheck.family_scores.tsv"] = table(
        fp_header[:8] + ["verdict", "clade_composition"],
        [f"c1:120000-125000#{GY}\t12\t0.20\t0.30\t1.5\t0\t10\t0\tfalse_positive\tunknown:10\n"],
        hash_header=False)
    f[f"{P}_fpcheck.tandem.tsv"] = table(
        ["element", "up", "dn", "verdict"],
        [f"c1:{s}-{e}#{GY}\t{'0.900' if k == 'K' else '0.000'}\t{'0.800' if k == 'K' else '0.000'}\t"
         f"{'tandem' if k == 'K' else 'keep'}\n" for k, (s, e) in pooled.items()])
    f[f"{P}_all_depth_LTR_cleaned.gff3"] = "##gff-version 3\n" + "".join(
        gff_element(i, *final[k], GY) for i, k in enumerate(final, 1))
    return f


def write_loose(root, mapping):
    for rel, text in mapping.items():
        path = os.path.join(root, rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            fh.write(text)


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory):
    """Layout of a test job: tables in intermediates.tar.gz, the final GFF3 beside it."""
    stage = tmp_path_factory.mktemp("stage")
    out = tmp_path_factory.mktemp("out")
    mapping = files()
    gff = f"{P}_all_depth_LTR_cleaned.gff3"
    write_loose(str(stage), {k: v for k, v in mapping.items() if k != gff})
    with tarfile.open(os.path.join(str(out), "intermediates.tar.gz"), "w:gz") as tar:
        for rel in sorted(mapping):
            if rel != gff:
                tar.add(os.path.join(str(stage), rel), arcname=rel)
    write_loose(str(out), {gff: mapping[gff]})
    return str(out)


@pytest.fixture(scope="module")
def tracer(run_dir):
    return fate.Tracer(fate.Run(P).load(run_dir))


def test_parse_locus():
    assert fate.parse_locus("c1:10-20#LTR/Gypsy/x") == (("c1", 10, 20), "LTR/Gypsy/x")
    assert fate.parse_locus("genome:chr.1_a:5-9") == (("chr.1_a", 5, 9), "")
    assert fate.parse_locus("c1:20-10")[0] == ("c1", 10, 20)
    assert fate.parse_locus(".") is None


def test_overlap_stats():
    assert fate.overlap_stats(1, 100, 51, 150) == (50, 0.5, 0.5)
    assert fate.overlap_stats(1, 100, 1, 50) == (50, 0.5, 1.0)
    assert fate.overlap_stats(1, 10, 11, 20) == (0, 0.0, 0.0)


def test_interval_index_matches_brute_force():
    rng = random.Random(7)
    spans = [(s, s + rng.randint(1, 400)) for s in (rng.randint(1, 5000) for _ in range(300))]
    idx = fate.IntervalIndex()
    for i, (s, e) in enumerate(spans):
        idx.add(("c", s, e), i)
    idx.build()
    for _ in range(200):
        qs = rng.randint(1, 5400)
        qe = qs + rng.randint(0, 300)
        got = sorted(item for item, _, _ in idx.overlapping("c", qs, qe))
        want = sorted(i for i, (s, e) in enumerate(spans) if s <= qe and e >= qs)
        assert got == want
    assert idx.overlapping("other", 1, 10) == []


# reference span -> (last_stage, loss_reason)
CASES = {
    "A final": ((1000, 6000), 9, "."),
    "B length filter": ((10000, 10300), 1, "length_filter"),
    "C sdust": ((20000, 23000), 2, "sdust_low_complexity"),
    "D no bounded element": ((30000, 34000), 3, "kmer2ltr_or_step8a"),
    "E cut down by Kmer2LTR": ((40000, 50000), 3, "bounded_differently"),
    "F non-LTR": ((60000, 65000), 4, "non_LTR_order"),
    "G unclassified": ((70000, 75000), 4, "unclassified"),
    "H overlap conflict": ((80000, 86000), 5, "overlap_conflict"),
    "I withdrawn outer": ((100000, 112000), 5, "withdrawn_outer"),
    "J FP family": ((120000, 125000), 7, "fp_family"),
    "K tandem": ((130000, 135000), 7, "tandem_array"),
    "L moved off by re-boundarying": ((140000, 145000), 8, "reboundary_moved"),
    "M lost at reconcile": ((150000, 155000), 6, "reconcile_overlap"),
    "N found in round 2": ((152000, 158000), 9, "."),
    "O not nested in round 2": ((170000, 175000), 3, "step7_not_extracted"),
    "Q final on a weak HMM hit": ((180000, 185000), 9, "."),
    "nothing there": ((250000, 255000), 0, "no_candidate"),
}


@pytest.mark.parametrize("name", sorted(CASES))
def test_last_stage_and_reason(tracer, name):
    (s, e), stage, reason = CASES[name]
    got = tracer.trace("c1", s, e)
    assert (got["last_stage"], got["loss_reason"]) == (stage, reason), got["loss_detail"]


def test_details(tracer):
    a = tracer.trace("c1", 1000, 6000)
    assert a["callers"] == "ltrfinder,ltrharvest" and a["best_round"] == 1
    assert a["evidence"] == "hmm+tsd" and a["has_domain"] == "1"
    assert (a["final_id"], a["final_d_start"], a["final_d_end"]) == ("c1:1000-6000", 0, 0)
    assert a["gene_mask_bp"] == "201"                 # two overlapping BED rows, merged
    assert "dust_frac=0.9000" in tracer.trace("c1", 20000, 23000)["loss_detail"]
    e = tracer.trace("c1", 40000, 50000)["loss_detail"]
    assert "bounded=c1:44000-47000" in e and "bounded_fate=bounded:unclassified" in e
    h = tracer.trace("c1", 80000, 86000)["loss_detail"]
    assert "winner=c1:85000-95000" in h and "winner_class=LTR/Gypsy/chromo" in h
    j = tracer.trace("c1", 120000, 125000)["loss_detail"]
    assert "family_rep=c1:120000-125000" in j and "n=12" in j and "dominance=0.30" in j
    l = tracer.trace("c1", 140000, 145000)
    assert "final=c1:136000-145000" in l["loss_detail"] and l["final_match"] == "cover"
    m = tracer.trace("c1", 150000, 155000)
    assert "overlaps=c1:152000-158000" in m["loss_detail"] and "its_round=2" in m["loss_detail"]
    n = tracer.trace("c1", 152000, 158000)
    assert n["best_round"] == 2 and n["stage_by_round"] == "r1:0;r2:6" and n["callers"] == "fastltr"
    assert tracer.trace("c1", 200500, 201499)["trf_long_bp"] == "1000"
    assert tracer.trace("c1", 180000, 185000)["evidence"] == "weak_hmm"
    assert tracer.trace("c1", 100000, 112000)["evidence"] == "pass2"
    assert tracer.trace("c9", 1, 100)["last_stage"] == 0


def test_looser_levels(tracer):
    half = tracer.trace("c1", 1000, 3400)             # the final call covers it, RO is 0.48
    assert half["last_stage"] == 0 and half["cover_last_stage"] == 9
    assert half["final_match"] == "cover" and half["final_d_end"] == 2600
    with_ltrs = tracer.trace("c1", 900, 6100, (900, 1250, 5750, 6100))
    assert with_ltrs["last_stage"] == 9 and with_ltrs["ltr_last_stage"] == 9
    shifted = tracer.trace("c1", 1000, 6000, (2000, 2300, 3000, 3300))
    assert shifted["ltr_last_stage"] == 0 and tracer.trace("c1", 1000, 6000)["ltr_last_stage"] == "NA"


def test_tar_and_loose_files_agree(run_dir, tmp_path):
    write_loose(str(tmp_path), files())
    loose = fate.Tracer(fate.Run(P).load(str(tmp_path)))
    packed = fate.Tracer(fate.Run(P).load(run_dir))
    for (s, e), _, _ in CASES.values():
        assert loose.trace("c1", s, e) == packed.trace("c1", s, e)


def test_command_line(run_dir, tmp_path, capsys):
    refs = tmp_path / "refs.tsv"
    with open(refs, "w") as fh:
        fh.write("chrom\tbeg\tend\tclass\tdiv\n")
        for _name, ((s, e), _, _) in sorted(CASES.items()):
            fh.write(f"c1\t{s}\t{e}\t{'ERV' if s < 100000 else 'Gypsy'}\t{s / 20000:.1f}\n")
    out, cands = tmp_path / "fate.tsv", tmp_path / "cands.tsv"
    fate.main(["--run-dir", run_dir, "--prefix", P, "--refs", str(refs), "--ref-cols", "chrom,beg,end",
               "--ref-keep", "class,div", "--group-by", "class", "--out", str(out),
               "--candidates-out", str(cands)])
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    assert len(rows) == len(CASES) and rows[0]["class"] == "ERV"
    assert {(int(r["ref_start"]), int(r["last_stage"])) for r in rows} == \
           {(s, stage) for (s, _), stage, _ in CASES.values()}
    summary = capsys.readouterr().out
    assert "ERV\t9\tfinal\t.\t1\t" in summary and "Gypsy\t7\tpooled\tfp_family\t1\t" in summary

    pool = {(int(r["round"]), int(r["start"])): r for r in csv.DictReader(open(cands), delimiter="\t")}
    assert len(pool) == 14                             # 13 bounded in round 1, 1 in round 2
    a = pool[(1, 1000)]
    assert (a["fate"], a["ltr5_end"], a["ltr3_start"], a["tsd"]) == ("final", "1299", "5701", "ACGTA")
    assert (a["family_rep"], a["family_size"], a["callers"]) == ("c1:1000-6000", "2", "ltrfinder,ltrharvest")
    assert pool[(1, 44000)]["fate"] == "unclassified" and pool[(1, 44000)]["parent_start"] == "40000"
    assert pool[(1, 44000)]["identity"] == "NA" and pool[(1, 44000)]["tsd"] == "."
    assert pool[(1, 60010)]["fate"] == "non_LTR_order" and pool[(1, 60010)]["order"] == "LINE"
    assert pool[(1, 80000)]["conflict_winner"] == "c1:85000-95000"
    assert pool[(1, 100000)]["evidence"] == "pass2" and pool[(1, 100000)]["fate"] == "withdrawn_outer"
    assert pool[(1, 120000)]["fate"] == "fp_family" and pool[(1, 120000)]["family_verdict"] == "false_positive"
    assert pool[(1, 140000)]["final_id"] == "c1:136000-145000"
    assert pool[(2, 152000)]["fate"] == "final"


def test_bad_input_fails_fast(run_dir, tmp_path):
    refs = tmp_path / "refs.tsv"
    refs.write_text("seqid\tstart\tend\nother\t1\t100\n")
    with pytest.raises(SystemExit) as err:
        fate.main(["--run-dir", run_dir, "--prefix", P, "--refs", str(refs), "--out", str(tmp_path / "o.tsv")])
    assert "none of the 1 reference seqids" in str(err.value)
    with pytest.raises(SystemExit) as err:
        fate.main(["--run-dir", run_dir, "--prefix", "WRONG", "--candidates-out", str(tmp_path / "c.tsv")])
    assert "no LTR_peel table with prefix" in str(err.value)
