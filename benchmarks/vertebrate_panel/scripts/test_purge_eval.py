"""Tests for purge_eval.py on a tiny synthetic run (no real data).

Run:  python -m pytest -p no:cacheprovider test_purge_eval.py
"""
import gzip
import io
import os
import sys
import tarfile

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import purge_eval as pe  # noqa: E402

P = "T_LTRs"
HDR = ("#seq_id seq_len status ltr5_start ltr5_end ltr3_start ltr3_end ltr5_len ltr3_len flank5_len flank3_len "
       "aln_len n_sites n_ts n_tv n_gapcols identity p_dist k2p k2p_se bitscore flank_margin_bits cigar motif "
       "k2p_time orientation tsd tsd_offset tsd_input strand family confidence domains nest_status").split()
LEN = 5000


def start_of(k):
    return 10000 + 20000 * k


def name_of(k, label, shift=0):
    s = start_of(k) + shift
    return f"chr1:{s}-{start_of(k) + LEN - 1}#{label}"


def row(name, domains=".", tsd=".", motif="tg...ca", identity="0.98"):
    d = dict.fromkeys(HDR, ".")
    d.update({"#seq_id": name, "seq_len": str(LEN), "status": "pass", "ltr5_start": "1", "ltr5_end": "400",
              "ltr3_start": "4601", "ltr3_end": "5000", "ltr5_len": "400", "ltr3_len": "400",
              "identity": identity, "motif": motif, "tsd": tsd, "domains": domains})
    return "\t".join(d[h] for h in HDR)


@pytest.fixture
def run(tmp_path):
    """Families: A 12 x Retrovirus with domains, scattered internals (purged today, real);
    B 10 x unknown, no domains, scattered internals (purged, false); C 10 x Gypsy/chromo-outgroup (safe);
    D 10 x unknown whose internals co-cluster (recovered); S1, S2 singletons. C0 and S2 are tandem-flagged.
    TSDs: every A member and B0..B3 (so B has a TSD share of 0.4 and no domains); none in C, D, S."""
    fam = {"A": ("LTR/Retrovirus/unknown", 12, "RT|Retrovirus@1-2;INT|Retrovirus@3-4"),
           "B": ("LTR/unknown/unknown", 10, "."),
           "C": ("LTR/Gypsy/chromo-outgroup", 10, "RT|chromo-outgroup@1-2"),
           "D": ("LTR/unknown/unknown", 10, ".")}
    names, k = {}, 0
    for f, (label, n, _) in fam.items():
        for i in range(n):
            names[f"{f}{i}"] = name_of(k, label)
            k += 1
    for s in ("S1", "S2"):
        names[s] = name_of(k, "LTR/unknown/unknown")
        k += 1
    pre = ["\t".join(HDR)] + [row(nm, fam[key[0]][2] if key[0] in fam else ".",
                                  tsd="ACGTA" if key[0] == "A" or key in ("B0", "B1", "B2", "B3") else ".")
                              for key, nm in names.items()]
    cons = [f"{names[f + '0']}\t{names[f + str(i)]}" for f, (_, n, _) in fam.items() for i in range(n)]
    cons += [f"{names[s]}\t{names[s]}" for s in ("S1", "S2")]
    internal = [f"{nm}\t{nm}" for key, nm in names.items() if key[0] != "D"]
    internal += [f"{names['D0']}\t{names['D' + str(i)]}" for i in range(10)]
    scores = ["rep\tn\treconstitution\tdominance\tentropy\tcross_superfamily\tn_unknown\tn_mixture\tverdict\t"
              "clade_composition",
              f"{names['A0']}\t12\t0.0000\t0.0000\t0.0000\tFalse\t12\t0\tfalse_positive\tRetrovirus/unknown:12",
              f"{names['B0']}\t10\t0.0000\t0.0000\t0.0000\tFalse\t10\t0\tfalse_positive\tunknown/unknown:10",
              f"{names['D0']}\t10\t1.0000\t0.0000\t0.0000\tFalse\t10\t0\trecovered\tunknown/unknown:10",
              f"{names['C0']}\t10\t0.0000\t1.0000\t0.0000\tFalse\t0\t0\tsafe\tGypsy/chromo-outgroup:10"]
    tandem = ["#element\tup\tdn\tverdict"] + [
        f"{nm}\t{'0.900' if key in ('C0', 'S2') else '0.000'}\t{'0.800' if key in ('C0', 'S2') else '0.000'}\t"
        f"{'tandem' if key in ('C0', 'S2') else 'keep'}" for key, nm in names.items()]
    # the boundary refinement moves D0 100 bp outward after the check; only the final table carries it
    d0_new = name_of(30 + 2, "LTR/unknown/unknown", shift=-100)
    assert names["D0"] == name_of(32, "LTR/unknown/unknown")
    rebound = ["#old_seq_id\tnew_seq_id\tfamily\tmethod\ttemplates\tdecision\treason",
               f"{names['D0']}\t{d0_new}\tfam\ttemplates\t.\tmoved\t.",
               f"{names['D1']}\t.\tfam\ttemplates\t.\trejected\tno_support"]
    kept = [key for key in names if key[0] not in "AB" and key not in ("C0", "S2")]
    clean = ["\t".join(HDR)] + [row(d0_new if key == "D0" else names[key],
                                    fam[key[0]][2] if key[0] in fam else ".") for key in kept]
    rd = tmp_path / "run"
    rd.mkdir()
    (rd / f"{P}_depth0_clean_ltr.tsv").write_text("\n".join(clean) + "\n")
    with tarfile.open(rd / "intermediates.tar.gz", "w:gz") as t:
        for nm, lines in ((f"{P}_depth0_ltr.tsv", pre), (f"{P}_all_ltr.consensus_id0.75_cluster.tsv", cons),
                          (f"{P}_all_ltr.internal_id0.75_cluster.tsv", internal),
                          (f"{P}_fpcheck.family_scores.tsv", scores), (f"{P}_fpcheck.tandem.tsv", tandem),
                          (f"work/{P}_reboundary.tsv", rebound)):
            data = ("\n".join(lines) + "\n").encode()
            ti = tarfile.TarInfo(nm)
            ti.size = len(data)
            t.addfile(ti, io.BytesIO(data))

    def span(key, ds=0, de=0):
        m = pe.ID_RE.match(names[key])
        return int(m.group(2)) + ds, int(m.group(3)) + de

    edta = [span(f"A{i}") + ("LTR", "LTR/ERV1") for i in range(6)]
    edta += [span("C1", 30, 30) + ("LTR", "LTR/Gypsy"), span("C0") + ("LTR", "LTR/Gypsy"),
             span("D1", 0, 800) + ("nonLTR", "."), span("D2") + ("Unknown", "."),
             span("S1", 2000, 2000) + ("partial", "."), (5, 3000, "none", ".")]
    gff = ["##gff-version 3"]
    lab = ["acc\tseq\tstart\tend\tcov_LTR\tcov_nonLTR\tcov_Unknown\tbest_label\tbest_label_cov\tbest_ltr_label"]
    cov = {"LTR": "0.9\t0\t0", "nonLTR": "0\t0.8\t0", "Unknown": "0\t0\t0.7", "partial": "0.2\t0\t0.1",
           "none": "0\t0\t0"}
    for i, (s, e, call, ltr_label) in enumerate(edta):
        gff.append(f"chr1\tEDTA\tGypsy_LTR_retrotransposon\t{s}\t{e}\t.\t+\t.\tID=LTRRT_{i};"
                   f"Parent=repeat_region_{i};Name=TE_{i};classification=LTR/Gypsy;ltr_identity=0.99")
        gff.append(f"chr1\tEDTA\tlong_terminal_repeat\t{s}\t{s + 300}\t.\t+\t.\tID=lLTR_{i};"
                   f"Parent=repeat_region_{i};classification=LTR/Gypsy")
        lab.append(f"T\tchr1\t{s}\t{e}\t{cov[call]}\t{ltr_label}\t0.9\t{ltr_label}")
    lab.append("OTHER\tchr1\t1\t2\t0.9\t0\t0\tLTR/Gypsy\t0.9\tLTR/Gypsy")
    (tmp_path / "edta.gff3").write_text("\n".join(gff) + "\n")
    with gzip.open(tmp_path / "labels.tsv.gz", "wt") as fh:
        fh.write("\n".join(lab) + "\n")
    # TRF arrays (unit 100 bp) under B0..B4; one short-unit array under D5 that must be ignored
    trf = []
    for i in range(5):
        s, e = span(f"B{i}")
        trf.append("\t".join(["T", "id", f"chr1_{s}_{e}", "None", "None", "0.0", str(s), str(e), "100", "50"]))
    s, e = span("D5")
    trf.append("\t".join(["T", "id", f"chr1_{s}_{e}", "None", "None", "0.0", str(s), str(e), "7", "700"]))
    (tmp_path / "t.trf").write_text("\n".join(trf) + "\n")
    a0, c1 = span("A0"), span("C1")
    batch = ["##gff-version 3",
             f"chr1\tLTR_peel\tLTR_retrotransposon\t{a0[0]}\t{a0[1]}\t.\t+\t.\tID=x1;classification=LTR/Retrovirus/unknown",
             f"chr1\tLTR_peel\tprotein_match\t{a0[0] + 900}\t{a0[0] + 1200}\t.\t+\t.\tID=x1.RT.1;Parent=x1;Name=RT",
             f"chr1\tLTR_peel\tLTR_retrotransposon\t{c1[0]}\t{c1[1]}\t.\t+\t.\tID=x2;classification=LTR/unknown/unknown",
             "chr1\tLTR_peel\tLTR_retrotransposon\t900000\t905000\t.\t.\t.\tID=x3;classification=LTR/unknown/unknown"]
    (tmp_path / "batch.gff3").write_text("\n".join(batch) + "\n")
    argv = ["--run-dir", str(rd), "--prefix", P, "--edta-intact", str(tmp_path / "edta.gff3"),
            "--rm2-labels", str(tmp_path / "labels.tsv.gz"), "--acc", "T",
            "--trf", str(tmp_path / "t.trf"), "--batch-gff", str(tmp_path / "batch.gff3")]

    def evaluate(out="out", extra=()):
        fam_rows, scen, fp_rows = pe.evaluate(pe.parse_args(argv + ["--out-prefix", str(tmp_path / out / "ev")]
                                                            + list(extra)))
        return {"fam": {pe.coord_of(r[0]): dict(zip(pe.FAM_HEADER, r)) for r in fam_rows},
                "scen": {r[0]: dict(zip(pe.SCEN_HEADER, r)) for r in scen}, "fp": fp_rows}

    return dict(evaluate(), names=names, tmp=tmp_path, rerun=evaluate)


def test_family_metrics_and_verdicts():
    ids = [f"c:{i}-{i + 9}#LTR/Gypsy/Tekay" for i in range(6)] + [f"c:{i}-{i + 9}#LTR/unknown/unknown"
                                                                  for i in range(100, 104)]
    internal = dict.fromkeys(ids[:5], "x")
    dom, recon = pe.family_metrics(ids, internal)
    assert dom == pytest.approx(0.6) and recon == pytest.approx(0.5)
    assert pe.verdict_current(0.6, 0.5, 0.51, 0.51) == "safe"
    assert pe.verdict_current(0.0, 0.52, 0.51, 0.51) == "recovered"
    assert pe.verdict_current(0.0, 0.51, 0.51, 0.51) == "false_positive"
    assert pe.verdict_domain_gate(0.51, 0.0, 0.51, 0.51) == "safe"
    assert pe.verdict_domain_gate(0.5, 0.0, 0.51, 0.51) == "false_positive"


def test_domains_and_labels():
    assert pe.has_ltr_domain("RT|Retrovirus@5-9;RH|LINE@1-3")
    assert not pe.has_ltr_domain("RH|LINE@1-3;ENDO|LINE@4-8;TPase|Ginger@1-2")
    assert not pe.has_ltr_domain(".")
    assert pe.member_supports_ltr("c:1-9#LTR/Bel-Pao/unknown", None)
    assert not pe.member_supports_ltr("c:1-9#LTR/mixture/unknown", None)
    assert not pe.member_supports_ltr("c:1-9#DNA/hAT/unknown", None)
    assert pe.rm2_call_from_cov(0.6, 0.1, 0.0) == "LTR"
    assert pe.rm2_call_from_cov(0.6, 0.7, 0.0) == "nonLTR"
    assert pe.rm2_call_from_cov(0.0, 0.0, 0.05) == "none"


def test_match_levels():
    q = {"s": 1000, "e": 1999}
    assert pe.match_levels(q, {"s": 1040, "e": 2040}) == (True, True, True)
    assert pe.match_levels(q, {"s": 1000, "e": 2200}) == (False, True, True)
    assert pe.match_levels(q, {"s": 1400, "e": 5000}) == (False, False, True)
    assert pe.match_levels(q, {"s": 1900, "e": 5000}) == (False, False, False)


def test_family_table(run):
    a, b = run["fam"][pe.coord_of(run["names"]["A0"])], run["fam"][pe.coord_of(run["names"]["B0"])]
    c, d = run["fam"][pe.coord_of(run["names"]["C0"])], run["fam"][pe.coord_of(run["names"]["D0"])]
    assert (a["verdict"], a["verdict_domain_gate"], a["assessment"]) == ("false_positive", "safe", "looks_real")
    assert a["share_own_domain"] == "1.000" and a["share_edta_recip80"] == "0.500"
    assert a["share_edta_rm2_ltr"] == "0.500" and a["rm2_label_of_matched"] == "LTR/ERV1:6"
    assert a["share_tsd"] == "1.000" and a["share_tgca"] == "1.000"
    assert (b["verdict"], b["verdict_domain_gate"], b["assessment"]) == ("false_positive", "false_positive",
                                                                         "looks_false")
    assert b["share_in_trf_arrays"] == "0.500"
    assert (c["verdict"], c["verdict_domain_gate"]) == ("safe", "safe") and c["share_tandem_flagged"] == "0.100"
    assert (d["verdict"], d["verdict_domain_gate"]) == ("recovered", "recovered")
    assert d["share_in_trf_arrays"] == "0.000"      # the 7 bp array is ignored


def test_scenarios(run):
    s = run["scen"]
    n = {k: (v["n_calls"], v["n_calls_domain"]) for k, v in s.items()}
    assert n == {"a": (3, 1), "b": (20, 9), "c": (44, 22), "d": (32, 21), "e": (42, 21), "f": (32, 21)}

    def rec(k, suffix=""):
        return tuple(round(float(s[k][f"recall_{lv}{suffix}"]) * 12 / 100 if not suffix else
                           float(s[k][f"recall_{lv}{suffix}"]) * 8 / 100) for lv in ("exact", "recip80", "cov50"))

    assert rec("a") == (2, 2, 2)
    assert rec("c") == (9, 10, 11)
    assert rec("b") == (2, 3, 4)
    assert rec("d") == (8, 9, 10)
    assert rec("e") == (8, 9, 10)
    assert s["c"]["n_edta_rm2_ltr"] == 8
    assert rec("c", "_rm2ltr") == (8, 8, 8) and rec("b", "_rm2ltr") == (1, 1, 1)
    assert rec("d", "_rm2ltr") == (7, 7, 7)
    # 22 calls without a domain before the check, 5 of them (B0..B4) in tandem arrays
    assert s["c"]["pct_nodomain_calls_in_tandem_arrays"] == "22.7"
    assert s["b"]["pct_nodomain_calls_in_tandem_arrays"] == "0.0"


def test_fp_fraction_and_outputs(run):
    cur, dom = run["fp"][:2]
    assert cur[:5] == ["current", 2, 22, 44, "0.5000"] and cur[5] == "yes"
    assert dom[:5] == ["domain_gate(d)", 1, 10, 44, "0.2273"] and dom[5] == "yes"
    out = run["tmp"] / "out"
    assert sorted(os.listdir(out)) == ["ev.edta_elements.tsv.gz", "ev.families.tsv", "ev.fp_fraction.tsv",
                                       "ev.scenarios.tsv"]
    with gzip.open(out / "ev.edta_elements.tsv.gz", "rt") as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh]
    lost = [r[-1] for r in rows[1:]]
    assert lost.count("family_purge") == 6 and lost.count("tandem_flag") == 1


def test_rule_f(run):
    """Scenario f: a family is false only when both its TSD share and its own-domain share are low."""
    assert pe.verdict_rule_f(0.29, 0.29, 0.3, 0.3) == "false_positive"
    assert pe.verdict_rule_f(0.30, 0.00, 0.3, 0.3) == "kept"
    assert pe.verdict_rule_f(0.00, 0.30, 0.3, 0.3) == "kept"
    fam = {k: run["fam"][pe.coord_of(run["names"][k + "0"])] for k in "ABCD"}
    assert [fam[k]["share_tsd"] for k in "ABCD"] == ["1.000", "0.400", "0.000", "0.000"]
    # A: TSDs and domains; B: flagged today, kept for its TSDs; C: domains only; D: rescued today, false here
    assert [fam[k]["verdict_rule_f"] for k in "ABCD"] == ["kept", "kept", "kept", "false_positive"]
    assert [fam[k]["verdict"] for k in "ABCD"] == ["false_positive", "false_positive", "safe", "recovered"]
    s = run["scen"]["f"]
    # D (10 calls) and the tandem-flagged C0, S2 are removed; the EDTA elements under D1, D2 and C0 go with them
    assert (s["n_calls"], s["n_calls_domain"], s["n_calls_nodomain"]) == (32, 21, 11)
    assert [round(float(s[f"recall_{lv}"]) * 12 / 100) for lv in ("exact", "recip80", "cov50")] == [7, 7, 8]
    assert [round(float(s[f"recall_{lv}_rm2ltr"]) * 8 / 100) for lv in ("exact", "recip80", "cov50")] == [7, 7, 7]
    assert s["pct_nodomain_calls_in_tandem_arrays"] == "45.5"       # B0..B4 of B's 10 calls plus S1
    assert run["fp"][2] == ["structural_rule(f)", 1, 10, 44, "0.2273", "yes"]
    with open(run["tmp"] / "out" / "ev.fp_fraction.tsv") as fh:
        assert [ln.split("\t")[0] for ln in fh] == ["gate", "current", "domain_gate(d)", "structural_rule(f)"]
    with open(run["tmp"] / "out" / "ev.families.tsv") as fh:
        assert "verdict_rule_f" in fh.readline().split("\t")
    # a stricter TSD threshold also drops B; with a domain threshold of 0 nothing can be false, so f equals e
    strict = run["rerun"]("strict", ["--f-min-tsd", "0.5"])
    assert strict["fp"][2][:5] == ["structural_rule(f)", 2, 20, 44, "0.4545"]
    assert (strict["scen"]["f"]["n_calls"], strict["scen"]["f"]["n_calls_nodomain"]) == (22, 1)
    off = run["rerun"]("off", ["--f-min-domain", "0"])
    assert off["fp"][2][:5] == ["structural_rule(f)", 0, 0, 44, "0.0000"] and off["fp"][2][5] == "no"
    def numbers(row):
        return {k: v for k, v in row.items() if k not in ("scenario", "description")}
    assert numbers(off["scen"]["f"]) == numbers(off["scen"]["e"])
    # the other scenarios do not depend on the rule
    def others(res):
        return {k: v for k, v in res["scen"].items() if k != "f"}
    assert others(strict) == others(run)


def test_missing_precheck_tables_fail_clearly(tmp_path):
    (tmp_path / "edta.gff3").write_text("chr1\tEDTA\tLTR_retrotransposon\t1\t9\t.\t+\t.\tID=a;classification=LTR/unknown\n")
    args = pe.parse_args(["--run-dir", str(tmp_path), "--prefix", P, "--edta-intact", str(tmp_path / "edta.gff3"),
                          "--out-prefix", str(tmp_path / "o")])
    with pytest.raises(SystemExit) as e:
        pe.evaluate(args)
    assert "calls before the family check" in str(e.value)
