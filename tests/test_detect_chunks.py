"""Step 4 chunking: what reaches `gt suffixerator`, and what a failed chunk costs."""

from __future__ import annotations

from ltr_peel import detect


def _chunks(tmp_path, seq, size, overlap, name="chr1"):
    fa = tmp_path / "g.fa"
    fa.write_text(f">{name}\n{seq}\n")
    return detect.make_chunks(str(fa), str(tmp_path / "chunks"), size, overlap)


def _bases(chunk):
    return "".join(s for _, s in detect.iter_fasta(chunk.fasta_path))


def test_letters_gt_cannot_index_become_n_one_for_one(tmp_path, capsys):
    """An assembly hard-masked with X made gt refuse every chunk holding one.
    Soft-masking and the IUPAC letters the rounds mask with must survive."""
    seq = "ACGTRYacgXnNx-VDHBKMSWtt"
    chunks = _chunks(tmp_path, seq, size=10, overlap=2)

    want = seq.replace("X", "N").replace("x", "N").replace("-", "N")
    for c in chunks:
        assert _bases(c) == want[c.start0:c.end0]
    # X sits at 9, inside the first two chunks' overlap: counted once
    assert "[Step4] 3 letter(s) that are not ACGT or an IUPAC code" in capsys.readouterr().out


def test_a_clean_genome_is_written_as_is_and_not_reported(tmp_path, capsys):
    seq = "ACGTacgtNNRRYY" * 3
    chunks = _chunks(tmp_path, seq, size=10, overlap=2)
    assert all(_bases(c) == seq[c.start0:c.end0] for c in chunks)
    assert capsys.readouterr().out == ""


def test_unsearched_bp_counts_only_what_no_successful_chunk_covers(tmp_path):
    # 30 bp, size 10, overlap 2: [0,10) [8,18) [16,26) [24,30)
    chunks = _chunks(tmp_path, "A" * 30, size=10, overlap=2)
    ids = [c.chunk_id for c in chunks]
    assert [(c.start0, c.end0) for c in chunks] == [(0, 10), (8, 18), (16, 26), (24, 30)]

    assert detect.unsearched_bp(chunks, set()) == (0, 30)
    assert detect.unsearched_bp(chunks, {ids[1]}) == (6, 30)            # 10..16
    assert detect.unsearched_bp(chunks, {ids[1], ids[2]}) == (14, 30)   # 10..24
    assert detect.unsearched_bp(chunks, {ids[3]}) == (4, 30)            # 26..30
    assert detect.unsearched_bp(chunks, set(ids)) == (30, 30)
