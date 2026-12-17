"""TEsorter2's second pass on the targets LTR_peel chooses."""

from ltr_peel import second_pass

HEADER = "#TE\tOrder\tSuperfamily\tClade\tComplete\tStrand\tDomains\n"


def fasta(path, **seqs):
    path.write_text("".join(f">{n.replace('__', '#').replace('_', '/')}\n{s}\n" for n, s in seqs.items()))
    return str(path)


def names(path):
    return [line[1:].strip() for line in open(path) if line.startswith(">")]


def test_targets_are_ltr_candidates_and_the_library(tmp_path):
    cands = fasta(tmp_path / "c.fa", ltr="ACGT", line="CCCC", unknown="GGGG", anchor="TTTT")
    lib = tmp_path / "l.fa"
    lib.write_text(">old#LTR/Gypsy/CRM\nAAAA\n>anchor#LTR/unknown/unknown\nTTTT\n"
                   ">line#LTR/unknown/unknown\nCCCC\n>ltr#LTR/unknown/unknown\nACGT\n>noclass\nAC\n")
    classes = {"ltr": ("LTR", "Copia", "Ale"), "line": ("LINE", "unknown", "unknown")}
    out = tmp_path / "in.fa"
    targets = second_pass.write_input(cands, str(lib), classes, out)
    assert targets == {"ltr": ("LTR", "Copia", "Ale"), "old": ("LTR", "Gypsy", "CRM"),
                       "anchor": ("LTR", "unknown", "unknown")}
    assert names(out) == ["ltr", "unknown", "anchor", "old"]       # the LINE is in neither role


def test_a_round_without_protein_hits_still_uses_the_library(tmp_path):
    """The case TEsorter2 2.0.0 skips."""
    cands = fasta(tmp_path / "c.fa", x="ACGT")
    lib = fasta(tmp_path / "l.fa", old__LTR_Gypsy_CRM="ACGT")
    table = tmp_path / "t.cls.tsv"
    table.write_text(HEADER)

    def search(path, conn, hmm_classifications, min_identity, min_coverage, **kw):
        assert (min_identity, min_coverage) == (70, 75) and set(hmm_classifications) == {"old"}
        return [{**hmm_classifications["old"], "id": "x"}]

    assert second_pass.run(cands, lib, table, tmp_path / "w", search, "70-75-80", 1) == 1
    assert second_pass.read_classes(table) == {"x": ("LTR", "Gypsy", "CRM")}
    assert second_pass.run(cands, None, fasta(tmp_path / "none"), tmp_path / "w",
                           search, "70-75-80", 1) == 0            # nothing to compare with


def test_a_call_that_may_not_vouch_for_others_is_searched_itself(tmp_path):
    cands = fasta(tmp_path / "c.fa", seed="ACGT", other="TTTT")
    lib = tmp_path / "l.fa"
    lib.write_text(">seed#LTR/unknown/unknown\nACGT\n>other#LTR/unknown/unknown\nTTTT\n")
    out = tmp_path / "in.fa"
    assert set(second_pass.write_input(cands, str(lib), {}, out, {"other"})) == {"seed"}
    assert names(out) == ["seed", "other"]


def test_only_exact_duplications_count_and_only_canonical_ends_seed(tmp_path):
    from ltr_peel import detect
    t = tmp_path / "k.tsv"
    t.write_text("seq_id\tmotif\ttsd\ttsd_offset\n"
                 "c:1-9#LTR/unknown/unknown\ttg...ca\tACGTA\t0,0\n"
                 "c:2-9#LTR/unknown/unknown\taa...ca\tACGTA\t0,0\n"
                 "c:3-9#LTR/unknown/unknown\ttg...ca\tACGTA\t1,0\n"
                 "c:4-9#LTR/unknown/unknown\ttg...ca\t.\tNA\n")
    assert detect.exact_tsd_names_from_kmer2ltr(str(t)) == ({"c:1-9"}, {"c:2-9"})
