"""Tests for bench.py on tiny synthetic sequences. Run: pytest benchmarks/false_calls"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench  # noqa: E402

RNG = random.Random(7)
TRNA = "GCATTGGTGGTTCAGTGGTAGAATTCTCGCCTGCCACGCGGGAGGCCCGGGTTCGATTCCCGGCCAATGCA"


def rand(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


def seeds(tmp_path):
    fa = tmp_path / "trna.fa"
    fa.write_text(f">Test_tRNA-Gly-GCC-1-1 x\n{TRNA}\n>Test_tRNA-Und-NNN-1-1 x\n{rand(72)}\n")
    return bench.load_pbs([str(fa)])


def test_revcomp_union_and_classes():
    assert bench.revcomp("AACGT") == "ACGTT"
    assert bench.union_bp([(1, 10), (5, 20), (30, 30)]) == 21
    assert bench.union_bp([]) == 0
    assert bench.edta_class("LTR/Gypsy") == "LTR"
    assert bench.edta_class("SINE?") == "LINE/SINE"
    assert bench.edta_class("MITE/DTM") == "TIR/MITE"
    assert bench.edta_class("DNA/Helitron") == "Helitron"
    assert bench.edta_class("Simple_repeat") == "other"


def test_index_hits():
    ix = bench.Index()
    ix.add("c", 10, 20, "a")
    ix.add("c", 100, 400, "b")
    ix.add("c", 150, 160, "d")
    ix.freeze()
    assert sorted(p for _, _, p in ix.hits("c", 155, 156)) == ["b", "d"]
    assert [p for _, _, p in ix.hits("c", 21, 99)] == []
    assert list(ix.hits("other", 1, 5)) == []


def test_tandem_scores_separate_an_array_from_an_element():
    ltr, internal = rand(400), rand(3000)
    f_int, f_ltr = bench.tandem_scores(ltr, ltr, internal, 15)
    assert f_int < 0.05 and f_ltr < 0.05
    unit = rand(230)                      # a satellite: every part is the same unit
    f_int, f_ltr = bench.tandem_scores(unit * 3, unit * 3, unit * 2, 15)
    assert f_int > 0.9 and f_ltr > 0.9
    assert bench.tandem_scores(ltr, ltr, "ACGT", 15)[0] == -1.0     # internal too short to judge


def test_pbs_found_on_either_strand_and_not_at_the_decoy(tmp_path):
    sd = seeds(tmp_path)
    assert all("Und" not in v[0] for v in sd.values())
    pbs = bench.revcomp(TRNA[-15:] + "CCA")
    ltr5, ltr3 = rand(300), rand(300)
    plus = ltr5 + "TT" + pbs + rand(2000) + ltr3
    e5, s3 = 300, len(plus) - 300
    n, who, decoy, wrong = bench.pbs_call(plus, e5, s3, "+", sd)
    assert n == 18 and who == "Gly-GCC" and decoy == 0 and wrong == 0
    minus = bench.revcomp(plus)           # the same element on the other strand
    n, who, decoy, wrong = bench.pbs_call(minus, 300, len(minus) - 300, "-", sd)
    assert n == 18 and decoy == 0 and wrong == 0
    assert bench.pbs_call(minus, 300, len(minus) - 300, "+", sd)[3] == 18   # wrong-strand control
    assert bench.pbs_call(minus, 300, len(minus) - 300, ".", sd)[0] == 18   # no strand: both ends
    masked = ltr5 + "NN" + pbs + rand(2000) + ltr3
    assert bench.pbs_call(masked, e5, s3, "+", sd)[0] == -1


def test_annotate_genome_end_to_end(tmp_path):
    sd = seeds(tmp_path)
    pbs = bench.revcomp(TRNA[-15:] + "CCA")
    ltr, unit = rand(300), rand(200)
    real = ltr + pbs + rand(1500) + ltr                    # a real-looking element at chr1:1001-
    array = unit * 6                                       # a 6-unit array called as an element
    run = tmp_path / "runs" / "G1"
    ref = tmp_path / "ref" / "G1"
    (ref / "satellome").mkdir(parents=True)
    run.mkdir(parents=True)
    head = ("#seq_id seq_len status ltr5_start ltr5_end ltr3_start ltr3_end ltr5_len ltr3_len identity"
            " k2p motif orientation tsd tsd_offset strand family confidence domains").split()
    r1 = [f"chr1:1001-{1000 + len(real)}#LTR/Gypsy/unknown", len(real), "pass", 1, 300, len(real) - 299,
          len(real), 300, 300, 1, 0, "tg...ca", "+", "ACGTA", "0,0", "+", "fam1", "high", "RT|x@1-2;INT|x@3-4"]
    r2 = [f"chr1:9001-{9000 + len(array)}#LTR/unknown/unknown", len(array), "pass", 1, 400, 801, 1200,
          400, 400, 0.98, 0.02, "ga...tt", "+", ".", "NA", ".", "fam2", "low", "."]
    (run / "G1_LTRs_depth0_clean_ltr.tsv").write_text(
        "\t".join(head) + "\n" + "\n".join("\t".join(str(x) for x in r) for r in (r1, r2)) + "\n")
    (run / "LTR_PEEL_DONE").write_text("")
    (run / "G1_LTRs_depth0_clean_ltr.fa").write_text(f">{r1[0]}\n{real}\n>{r2[0]}\n{array}\n")
    (ref / "G1.fa.mod.EDTA.TEanno.gff3").write_text(
        "##gff-version 3\n"
        f"chr1\tEDTA\tGypsy_LTR_retrotransposon\t1001\t{1000 + len(real)}\t1\t+\t.\tID=a;classification=LTR/Gypsy;x=1\n"
        f"chr1\tEDTA\tCR1_LINE_retrotransposon\t9001\t{9000 + len(array)}\t1\t+\t.\tID=b;classification=LINE/CR1;x=1\n")
    trf = ["G1", "id", f"chr1_9001_{9000 + len(array)}", "None", "None", "0.0", "9001", str(9000 + len(array)),
           "200", "6.0", "99"]
    (ref / "satellome" / "G1.trf").write_text("\t".join(trf) + "\n")
    rows = {r["name"]: r for r in bench.annotate_genome("G1", str(run), str(tmp_path / "ref"), sd)}
    a, b = rows[r1[0].split("#")[0]], rows[r2[0].split("#")[0]]
    assert (a["tier"], a["edta"], a["tr_frac"], a["pbs_len"]) == ("S1", "LTR", 0.0, 18)
    assert a["fint15"] < 0.05 and a["internal_len"] == len(real) - 600
    assert (b["tier"], b["edta"], b["tr_frac"]) == ("S3", "LINE/SINE", 1.0)
    assert b["fint15"] > 0.9 and b["fltr15"] > 0.9 and b["pbs_len"] == 0

    # both stages through the command line functions
    import argparse
    genomes = tmp_path / "genomes.tsv"
    genomes.write_text("#accession\tspecies\tgroup\nG1\tTest species\ttest\n")
    out, res = tmp_path / "out", tmp_path / "results"
    fa = tmp_path / "trna.fa"
    bench.cmd_annotate(argparse.Namespace(genomes=str(genomes), runs=str(tmp_path / "runs"),
                                          ref=str(tmp_path / "ref"), trna=[str(fa)], out=str(out),
                                          verbose=False))
    bench.cmd_score(argparse.Namespace(genomes=str(genomes), out=str(out), results=str(res), k=15, t=0.3))
    rows = bench.load_rows(str(out), bench.read_genomes(str(genomes)))
    by = {r["name"]: r for r in rows}
    assert by[a["name"]]["POSD"] and not bench.is_tandem(by[a["name"]], 15, 0.3)
    assert by[b["name"]]["NEG"] and bench.is_tandem(by[b["name"]], 15, 0.3)
    combined = (res / "combined.tsv").read_text().splitlines()
    assert combined[0].startswith("keep_when") and combined[1].split("\t")[1] == "2"
    kept_b = [x for x in combined if x.startswith("B not tandem")][0].split("\t")
    assert kept_b[1] == "1"
