"""The evidence column, and the family test that uses the same evidence."""
import pytest

from ltr_peel import annotate, ends, flag_fp


@pytest.mark.parametrize("domains,tsd,offset,similar,expected", [
    ("RT|Ale@1-9", "ACGTA", "0,0", "", "domain,tsd"),
    (".", "ACGTA", "0,0", "tsd", "tsd,similar_to_tsd"),
    (".", "ACGTA", "1,0", "", "near_tsd"),
    (".", ".", "NA", "domain", "similar_to_domain"),
    (".", "NA", "NA", "", "weak_hit"),
    ("RT|LINE@1-9", ".", "NA", "", "weak_hit"),            # a LINE's RT is not LTR evidence
])
def test_what_supports_a_call(domains, tsd, offset, similar, expected):
    assert ends.evidence(domains, tsd, offset, similar) == expected


def test_a_moved_call_gets_its_tsd_judged_again():
    assert ends.moved_evidence("near_tsd,similar_to_domain", ".", "ACGTA", "0,0") == (
        "tsd,similar_to_domain")


def test_annotate_tells_a_domain_donor_from_a_tsd_donor(tmp_path):
    work = tmp_path / "p_r1.work"
    (work / "minimap2_pass2").mkdir(parents=True)
    (work / "a.cls.tsv").write_text(
        "#TE\tOrder\tSuperfamily\tClade\tComplete\tStrand\tDomains\n"
        "c:1-9\tLTR\tTy3\tTekay\tno\t+\tRT|Tekay\n"
        "c:20-29\tLTR\tunknown\tunknown\tnone\t?\tnone\n")
    rows = [(q, "pass", "x", "x", "x", t) for q, t in
            (("c:40-49", "c:1-9"), ("c:60-69", "c:20-29"))]
    (work / "minimap2_pass2" / "pass2.tsv").write_text("".join("\t".join(r) + "\n" for r in rows))
    table = tmp_path / "p_depth0_ltr.tsv"
    head = ["seq_id", "motif", "tsd", "tsd_offset", "domains", "nest_status"]
    body = [["c:1-9#LTR/Ty3/Tekay", "tg...ca", ".", "NA", "RT|Tekay@2-3", "."],
            ["c:40-49#LTR/Ty3/Tekay", "tg...ca", ".", "NA", ".", "."],
            ["c:60-69#LTR/unknown/unknown", "tg...ca", ".", "NA", ".", "."]]
    table.write_text("#" + "\n".join("\t".join(r) for r in [head, *body]) + "\n")
    for _ in range(2):                                   # a second run replaces, not adds
        assert annotate.annotate("p", str(tmp_path)) == 0
    lines = [x.split("\t") for x in table.read_text().splitlines()]
    i = lines[0].index("evidence")
    assert lines[0][i + 1:] == ["domains", "nest_status"] and lines[0].count("evidence") == 1
    assert [r[i] for r in lines[1:]] == ["domain", "similar_to_domain", "similar_to_tsd"]


def _families(tmp_path, n_tsd, n_domain, label="LTR/Retrovirus/unknown"):
    """One family of 10 that no internal cluster and no clade holds together."""
    ids = [f"c:{i}00-{i}50#{label}" for i in range(1, 11)]
    (tmp_path / "cons.tsv").write_text("".join(f"{ids[0]}\t{x}\n" for x in ids))
    (tmp_path / "int.tsv").write_text("".join(f"{x}\t{x}\n" for x in ids))
    (tmp_path / "ltr.fa").write_text("".join(f">{x}\nACGT\n" for x in ids))
    (tmp_path / "p_depth0_ltr.tsv").write_text(
        "#seq_id\ttsd\ttsd_offset\tltr5_len\tk2p\tdomains\tnest_status\n" + "".join(
            f"{x}\t{'ACGTA' if i < n_tsd else '.'}\t0,0\t5\t0.1\t"
            f"{'RT|Retrovirus@1-2' if i < n_domain else '.'}\t.\n" for i, x in enumerate(ids)))
    args = ["--consensus-cluster", str(tmp_path / "cons.tsv"), "--internal-cluster",
            str(tmp_path / "int.tsv"), "--ltr-fasta", str(tmp_path / "ltr.fa"), "--domains-tsv",
            str(tmp_path / "p_depth0_ltr.tsv"), "-o", str(tmp_path / "fp"), "--no-plot",
            "--fp-mask-threshold", "1"]
    return args, tmp_path / "p_depth0_clean_ltr.tsv"


@pytest.mark.parametrize("n_tsd,n_domain,kept", [(3, 0, 10), (0, 3, 10), (2, 2, 0)])
def test_a_retrovirus_family_is_kept_on_tsds_or_domains(tmp_path, n_tsd, n_domain, kept):
    args, clean = _families(tmp_path, n_tsd, n_domain)
    flag_fp.main(args + ["--support-tsv", args[args.index("--domains-tsv") + 1]])
    assert len(clean.read_text().splitlines()) - 1 == kept


def test_the_support_gate_is_off_by_default(tmp_path):
    args, clean = _families(tmp_path, 10, 10)
    flag_fp.main(args)
    assert len(clean.read_text().splitlines()) == 1
