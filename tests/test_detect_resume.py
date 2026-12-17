"""Detection: finished chunks are reused, failed ones reported, empty rounds end cleanly."""
import pytest

from ltr_peel import detect as d


@pytest.fixture
def chunk(tmp_path):
    d.write_fasta([("c:1-40", "ACGT" * 10)], str(tmp_path / "x.fa"))
    return d.make_chunks(str(tmp_path / "x.fa"), str(tmp_path / "chunks"), 1000, 0)[0]


def _search(chunk, tmp_path, finder, resume=True):
    return d.process_one_chunk("gt", str(finder), chunk, str(tmp_path / "runs"), [], ["-w", "2"],
                               "ltr_finder", 0, None, None, 0, 1, resume=resume)


def test_a_finished_chunk_is_not_searched_again(tmp_path, chunk):
    finder = tmp_path / "finder"
    finder.write_text(f"#!/bin/sh\necho run >> {tmp_path}/calls\n")
    finder.chmod(0o755)
    first = _search(chunk, tmp_path, finder)
    assert _search(chunk, tmp_path, finder) == first
    assert len((tmp_path / "calls").read_text().split()) == 1
    folder = tmp_path / "runs" / chunk.chunk_id
    assert len(list(folder.iterdir())) == 2          # its one result, and the marker
    _search(chunk, tmp_path, finder, resume=False)
    assert len((tmp_path / "calls").read_text().split()) == 2


def test_failed_chunks_are_named_and_the_rest_returned(tmp_path, chunk):
    def search(c):
        if c == 1:
            raise RuntimeError("killed")
        return c

    class C(int):
        chunk_id = property(lambda self: f"chunk{int(self)}")

    found, errors = d.search_chunks(search, [C(0), C(1), C(2)], 2, "t")
    assert sorted(found) == [0, 2] and errors == {"chunk1": "killed"}


def test_an_empty_round_writes_empty_outputs_and_has_its_own_status(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(d, "run_round", lambda: d.stop_empty("p_r1", "nothing"))
    with pytest.raises(SystemExit) as stop:
        d.main()
    assert stop.value.code == d.EXIT_NO_CANDIDATES == 10
    assert (tmp_path / "p_r1_ltr.fa").read_text() == ""
    assert (tmp_path / "p_r1_ltr.tsv").read_text() == d.DETECT_HEADER


def test_resuming_clears_what_would_be_added_to(tmp_path):
    for name in ("a.db", "a.fa.fxi", "a.fa.gz", "a.genic.gff", "x.gff.part"):
        (tmp_path / name).write_text("")
    (tmp_path / "chunks.deleting.5").mkdir()
    (tmp_path / "ltr_runs").mkdir()
    d.clear_for_resume(tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["a.genic.gff", "ltr_runs"]


def test_tesorter2_without_a_table_still_gets_its_second_pass(tmp_path, monkeypatch):
    """2.0.0 writes no table and skips the pass when protein hits classified nothing."""
    import subprocess
    fa = tmp_path / "in.fa"
    fa.write_text(">a\nACGT\n>b\nACGT\n")
    lib = tmp_path / "p2.fa"
    lib.write_text(">a#LTR/unknown/unknown\nACGT\n>old#LTR/Gypsy/CRM\nACGT\n")
    monkeypatch.setattr(d.subprocess, "run",
                        lambda cmd, **k: subprocess.CompletedProcess(cmd, 0, "", ""))
    monkeypatch.setattr(d, "import_tebinsorter_classifier", lambda *a: type("M", (), {
        "blast_pass2": staticmethod(lambda fasta, conn, hmm_classifications, **k: [
            {**hmm_classifications["old"], "id": "b"}])}))
    (tmp_path / "bin").mkdir()
    cls, _ = d.run_tebinsorter(str(fa), str(tmp_path / "bin" / "pipeline.py"), tmp_path / "w",
                               "rexdb", "70-75-80", 1, pass2_classified_fasta=str(lib))
    assert d.ltr_names_from_cls_tsv(cls) == {"a": "a#LTR/unknown/unknown", "b": "b#LTR/Gypsy/CRM"}


def test_masking_by_intervals(tmp_path):
    d.write_fasta([("a", "ACGTACGT"), ("b", "ACGT")], str(tmp_path / "in.fa"))
    d.hardmask_fasta_by_intervals(str(tmp_path / "in.fa"),
                                  {"a": [d.Interval(1, 3), d.Interval(6, 99)]},
                                  str(tmp_path / "out.fa"), str(tmp_path / "out.bed"))
    assert dict(d.iter_fasta(str(tmp_path / "out.fa"))) == {"a": "ANNTACNN", "b": "ACGT"}
