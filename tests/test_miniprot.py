"""Batched protein alignment: which sequences go together, and which alignments stay."""
import io
import re
from collections import defaultdict

import pytest

from ltr_peel import miniprot
from ltr_peel.detect import iter_fasta, write_fasta


def mrna(seq, aid, score, protein, rank=1):
    return (f"{seq}\tminiprot\tmRNA\t1\t9\t{score}\t+\t.\tID={aid};Rank={rank};Target={protein} 1 3\n"
            f"{seq}\tminiprot\tCDS\t1\t9\t{score}\t+\t0\tParent={aid};Rank={rank};Target={protein} 1 3\n")


def test_batches_keep_the_order_and_the_limit():
    lengths = [("a", 4), ("b", 3), ("c", 9), ("d", 1), ("e", 2)]
    assert miniprot.plan_batches(lengths, 7) == [["a", "b"], ["c"], ["d", "e"]]


def test_the_best_alignments_over_all_batches_are_kept(tmp_path):
    keep = defaultdict(list)
    for i, text in enumerate([mrna("c1", "MP000001", 100, "p") + mrna("c1", "MP000002", 90, "p", 2),
                              mrna("c2", "MP000001", 200, "p") + mrna("c2", "MP000002", 5, "q")]):
        gff = tmp_path / f"{i}.gff"
        gff.write_text("##gff-version 3\n##PAF\tx\n" + text)
        miniprot.read_alignments(str(gff), keep)
    out = io.StringIO()
    assert miniprot.write_best(keep, out, "X", outn=10, outs=0.5) == 3
    rows = [line.split("\t") for line in out.getvalue().splitlines()[1:]]
    assert [(r[0], r[5]) for r in rows if r[2] == "mRNA"] == [("c2", "200"), ("c1", "100"), ("c2", "5")]
    assert [re.search(r"Rank=\d", r[8]).group() for r in rows if r[2] == "mRNA"] == [
        "Rank=1", "Rank=2", "Rank=1"]
    ids = [re.search(r"ID=(\w+)", r[8]).group(1) for r in rows if r[2] == "mRNA"]
    assert len(set(ids)) == 3
    assert ids == [re.search(r"Parent=(\w+)", r[8]).group(1) for r in rows if r[2] == "CDS"]


@pytest.mark.parametrize("batch_gb,calls", [(0, 1), (1, 1), (25e-9, 2)])
def test_only_a_large_genome_is_split(tmp_path, batch_gb, calls):
    genome = tmp_path / "g.fa"
    write_fasta([("c1", "A" * 20), ("c2", "C" * 20)], str(genome))
    fake = tmp_path / "miniprot"
    fake.write_text(f"""#!/bin/sh
echo call >> {tmp_path}/calls
for f; do last2=$last; last=$f; done
n=0
grep '>' "$last2" | tr -d '>' | while read -r c; do
  printf '%s\\tm\\tmRNA\\t1\\t9\\t50\\t+\\t.\\tID=MP1;Rank=1;Target=p 1 3\\n' "$c"
done
""")
    fake.chmod(0o755)
    out = tmp_path / "out.gff"
    miniprot.run(str(fake), str(genome), "prot.fa", str(out), prefix="X", threads=1, outn=10,
                 outs=0.5, outc=0.1, batch_gb=batch_gb, iter_fasta=iter_fasta,
                 write_fasta=write_fasta)
    assert len((tmp_path / "calls").read_text().split()) == calls
    assert {x.split("\t")[0] for x in out.read_text().splitlines() if x[0] != "#"} == {"c1", "c2"}


def test_a_failed_alignment_leaves_no_output_behind(tmp_path):
    (tmp_path / "g.fa").write_text(">c\nACGT\n")
    fake = tmp_path / "miniprot"
    fake.write_text("#!/bin/sh\necho partial; kill -9 $$\n")
    fake.chmod(0o755)
    with pytest.raises(RuntimeError, match="killed"):
        miniprot.run(str(fake), str(tmp_path / "g.fa"), "p", str(tmp_path / "o.gff"), prefix="X",
                     threads=1, outn=1, outs=0.5, outc=0.1, batch_gb=4, iter_fasta=iter_fasta,
                     write_fasta=write_fasta)
    assert not (tmp_path / "o.gff").exists()
