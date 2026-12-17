"""The options behind --preset animal, and that they are off without it."""
import os
import sqlite3
import subprocess

import numpy as np
import pytest

from ltr_peel import detect as d
from ltr_peel import harvest_pairs as hp
from ltr_peel import long_tandem as lt


def scn(start, end, l5, r5, l3, r3, sim, seq=0):
    return (f"{start}  {end}  {end - start + 1}  {l5}  {r5}  {r5 - l5 + 1}  {l3}  {r3}  "
            f"{r3 - l3 + 1}  {sim}  {seq}\n")


def test_a_real_pair_survives_a_more_similar_neighbour():
    element = scn(1000, 9000, 1000, 1400, 8600, 9000, 90.0)
    neighbour = scn(8000, 12000, 8000, 8200, 11800, 12000, 99.0)
    text, counts = hp.thin("# head\n" + element + neighbour, 2)
    assert text == "# head\n" + element + neighbour
    assert counts == {"pairs_all": 2, "pairs_best": 1, "pairs_added": 1}


def test_a_repeat_with_many_partners_adds_nothing():
    at = [1000 * i for i in range(1, 7)]
    rows = "".join(scn(a, b + 200, a, a + 200, b, b + 200, 80 + i + j)
                   for i, a in enumerate(at) for j, b in enumerate(at) if a < b)
    text, counts = hp.thin(rows, 2)
    assert counts["pairs_best"] == 1 and counts["pairs_added"] == 0
    assert len(text.splitlines()) == 1


def test_no_pairs_leaves_the_table_alone():
    assert hp.thin("# only a head\n", 2) == ("# only a head\n", {})


@pytest.fixture
def array_with_insert():
    rng = np.random.default_rng(3)
    base = np.frombuffer(b"ACGT", dtype=np.uint8)
    unit, insert = base[rng.integers(0, 4, 170)], base[rng.integers(0, 4, 5000)]
    return np.concatenate([np.tile(unit, 20), insert, np.tile(unit, 20)])


def test_an_element_inside_an_array_is_not_masked(array_with_insert):
    parts = lt.periodic_segments(array_with_insert, 0, array_with_insert.size, 170)
    assert len(parts) == 2
    assert parts[0][1] <= 3400 and parts[1][0] >= 8400      # the insert is 3400..8400
    assert sum(b - a for a, b in parts) > 6000


def test_arrays_are_added_to_the_mask(tmp_path, array_with_insert):
    fa, bed, trf = tmp_path / "c.fa", tmp_path / "c.bed", tmp_path / "trf"
    fa.write_bytes(b">c\n" + array_with_insert.tobytes().lower() + b"\n")
    bed.write_text("c\t5\t9\tshort\n")
    n = array_with_insert.size
    trf.write_text(f"#!/bin/sh\nprintf 'c\\t1\\t{n}\\t170\\t49.0\\nc\\t1\\t900\\t170\\t5.3\\n'\n")
    trf.chmod(0o755)
    stats = {}
    lt.add_arrays(str(trf), str(fa), str(bed), 10, stats)
    rows = [x.split("\t") for x in bed.read_text().splitlines()]
    assert rows[0][3] == "short" and len(rows) == 3 and int(rows[1][1]) == lt.EDGE_TRIM
    assert stats["long_rows"] == 2 and 6000 < stats["long_bp"] < 6800


def test_a_search_that_takes_too_long_is_skipped(tmp_path):
    trf = tmp_path / "trf"
    trf.write_text("#!/bin/sh\nexec sleep 20\n")
    trf.chmod(0o755)
    stats = {}
    lt.add_arrays(str(trf), "x.fa", str(tmp_path / "bed"), 1, stats)
    assert stats == {"long_skipped": 1} and not (tmp_path / "bed").exists()


@pytest.mark.parametrize("weak_hits,kept", [("any", {"a", "b"}), ("ltr", {"a"})])
def test_weak_hits(tmp_path, weak_hits, kept):
    (tmp_path / "in.fa").write_text(">a\nA\n>b\nA\n>c\nA\n")
    cls = tmp_path / "cls.tsv"
    cls.write_text("#TE\tOrder\tSuperfamily\tClade\tComplete\tStrand\tDomains\n")
    con = sqlite3.connect(tmp_path / "x.db")
    con.execute("CREATE TABLE legacy_hits (base_seq, query_name, score)")
    con.executemany("INSERT INTO legacy_hits VALUES (?,?,?)", [
        ("a", "Class_I/LINE:Ty1-RT", 5), ("a", "Class_I/LTR/Ty3_gypsy/x:Ty3-RT", 9),
        ("b", "Class_I/LTR/Ty3_gypsy/x:Ty3-RT", 5), ("b", "Class_I/LINE:Ty1-RT", 9)])
    con.commit()
    con.close()
    d._augment_cls_tsv_with_unknowns(str(cls), str(tmp_path / "in.fa"), str(tmp_path / "x.db"),
                                     weak_hits=weak_hits)
    assert set(d.ltr_names_from_cls_tsv(str(cls))) == kept


ANIMAL = ("--ltrharvest-partners", "--pass2-targets", "--weak-hits", "--trf-long",
          "--support-tsv")


@pytest.mark.parametrize("args,present,fastltr", [
    ([], (), "rescue"),
    (["--preset", "animal"], ANIMAL, "all"),
    (["--preset", "animal", "--no-trf", "--fastltr", "off", "--family-test", "clades"],
     ANIMAL[:3], "off"),
])
def test_the_preset_reaches_detection(driver, tmp_path, args, present, fastltr):
    from test_driver_resume import Run
    run = Run(driver, tmp_path)
    run.unset("hits.r2")
    _, _, res = run(*args)
    for flag in ANIMAL:
        assert (flag in res.stderr) == (flag in present), flag
    assert f"--fastltr {fastltr} " in res.stderr


def test_an_unknown_preset_is_refused(driver, toy_genome, tmp_path):
    res = subprocess.run(["bash", str(driver), "--genome", str(toy_genome), "--preset", "plants"],
                         cwd=tmp_path, capture_output=True, text=True, env=dict(os.environ))
    assert res.returncode == 1 and "--preset must be" in res.stderr


def test_family_support_counts_exact_duplications_only(tmp_path):
    from ltr_peel import flag_fp
    t = tmp_path / "d.tsv"
    t.write_text("#seq_id\ttsd\ttsd_offset\tdomains\n"
                 "c:1-9#LTR/a/b\tACGTA\t0,0\t.\n"
                 "c:2-9#LTR/a/b\tAAAAA\t1,-2\t.\n"          # pairs of Alus have these
                 "c:3-9#LTR/a/b\t.\t.\tRT|Retrovirus@1-2\n")
    assert flag_fp.load_support([str(t)]) == ({"c:1-9"}, {"c:3-9"})
