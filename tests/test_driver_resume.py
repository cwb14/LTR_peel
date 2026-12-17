"""The driver's exit statuses, and continuing a run that was stopped.

A stand-in interpreter plays every stage, writes the files the next one needs, logs the
call, and fails or is killed where a test asks for it. What is tested is the driver: which
stages run, in what order, and what it reports."""

from __future__ import annotations

import os
import subprocess
import sys

import pytest

STUB = r'''#!{python}
import os, re, signal, sys
from pathlib import Path
args = sys.argv[1:]
root = Path(os.environ["STUB_DIR"])
def real():
    os.execv("{python}", ["{python}", *args])
def opt(name, n=1):
    i = args.index(name) + 1
    out = []
    while i < len(args) and not args[i].startswith("-"):
        out.append(args[i]); i += 1
    return out if n != 1 else out[0]
def hit(name):
    with open(root / "log", "a") as fh:
        fh.write(name + "\n")
    f = root / ("fail." + name)                       # what to do: an exit status, or "stop"
    if f.exists():
        how = f.read_text().strip()
        if how == "stop":                             # the whole job is killed
            os.killpg(os.getpgrp(), signal.SIGKILL)
        sys.exit(int(how))
def rows(name, n):
    Path(name + ".tsv").write_text("#seq_id\n" + "".join(f"c:{{i}}-9#LTR/a/b\tx\n" for i in range(n)))
    Path(name + ".fa").write_text("".join(f">c:{{i}}-9#LTR/a/b\nACGT\n" for i in range(n)))
if args[0] == "-c":
    if "run(resolve" in args[1]:
        hit("cluster")
        b = args[4][:-4]
        Path(b + ".consensus_id75_cluster.tsv").write_text("a\ta\n")
        Path(b + ".internal_id75_cluster.tsv").write_text("a\ta\n")
        Path(b + ".consensus.fa").write_text(">a\nACGT\n")
        sys.exit(0)
    if "kmer2ltr" in args[1]:
        sys.exit(0)
    real()
mod = args[1].split(".")[1]
if mod in ("record", "cleanup"):
    real()
attempt = re.search(r"round(\d+)$", os.getcwd())
tag = "a" + attempt.group(1) if attempt else ""
if mod == "detect":
    p = opt("--out-prefix"); r = int(p.rsplit("_r", 1)[1])
    assert Path(opt("--genome")).exists(), "round input is missing"
    Path(p + ".work").mkdir(exist_ok=True)
    chunks = root / f"chunks.{{tag}}.r{{r}}"
    if chunks.exists():
        Path(opt("--failed-steps-file")).write_text("1 of 9 genome chunks not searched\n")
    n = int((root / f"hits.r{{r}}").read_text()) if (root / f"hits.r{{r}}").exists() else 0
    rows(p + "_ltr", n)
    hit(f"detect.{{tag}}.r{{r}}")
    sys.exit(0 if n else 10)
if mod == "mask":
    hit("mask"); print(">c\nACGT")
elif mod == "reconcile":
    hit("reconcile"); rows(opt("--out-prefix") + "_depth0_ltr", 3)
elif mod == "flag_fp":
    for t in opt("--domains-tsv", 9):
        Path(t.replace("_ltr.tsv", "_clean_ltr.tsv")).write_text(Path(t).read_text())
    if (root / f"mask.{{tag}}").exists():
        Path(opt("--masked-out")).write_text(">c\nNNNN\n")
        print("[INFO] FP fraction: 5/10 = 0.5", file=sys.stderr)
        print("[INFO] masked 4 bp", file=sys.stderr)
    hit(f"flag_fp.{{tag}}")
elif mod == "annotate":
    for f in Path(".").glob("*_depth0_*ltr.tsv"):     # in place, as the real one
        # a reused genome's tables were annotated by the run that made them
        assert "annotated" not in f.read_text() or (root / "reuse").exists(), "annotated twice"
        f.write_text(f.read_text() + "annotated\n")
    hit("annotate")
elif mod == "reboundary":
    hit("reboundary")
    for q in opt("--prefix", 9):
        Path(q + "_reboundary.tsv").write_text("x\n")
elif mod.startswith("recover"):
    if opt("--phase") == "align":
        Path(opt("--prefix") + "_strand_recovery.tsv").write_text("x\n")
        hit("recover")
elif mod == "gff3":
    Path(opt("--prefix") + "_all_depth_LTR_cleaned.gff3").write_text("##gff-version 3\n")
    hit("gff3")
'''


class Run:
    def __init__(self, driver, tmp_path):
        self.driver, self.dir = driver, tmp_path / "run"
        self.stub = tmp_path / "stub"
        self.dir.mkdir()
        self.stub.mkdir()
        (self.dir / "g.fa").write_text(">c\nACGT\n")
        py = tmp_path / "python-stub"
        py.write_text(STUB.format(python=sys.executable))
        py.chmod(0o755)
        bin_ = tmp_path / "bin"
        bin_.mkdir()
        for tool in ("blastn", "makeblastdb", "minimap2"):
            (bin_ / tool).write_text("#!/bin/sh\n")
            (bin_ / tool).chmod(0o755)
        self.env = {**os.environ, "PATH": f"{bin_}:{os.environ['PATH']}",
                    "LTR_PEEL_PYTHON": str(py), "STUB_DIR": str(self.stub),
                    "LTR_PEEL_TOOLS_DIR": str(tmp_path / "tools")}
        self.set("hits.r1", 200)
        self.set("hits.r2", 150)
        self.set("hits.r3", 5)

    def set(self, name, value=""):
        (self.stub / name).write_text(str(value))

    def unset(self, name):
        (self.stub / name).unlink()

    def __call__(self, *args):
        """(exit status, the stages that ran, the result)"""
        (self.stub / "log").write_text("")
        res = subprocess.run(["bash", str(self.driver), "--genome", "g.fa", "--no-plots", *args],
                             cwd=self.dir, env=self.env, capture_output=True, text=True,
                             start_new_session=True)
        return res.returncode, (self.stub / "log").read_text().split(), res

    @property
    def gff3(self):
        return self.dir / "g_LTRs_all_depth_LTR_cleaned.gff3"

    @property
    def staging(self):
        return self.dir / "g_LTRs_FPstaging"


@pytest.fixture
def run(driver, tmp_path):
    return Run(driver, tmp_path)


FULL = ["detect.a1.r1", "mask", "detect.a1.r2", "mask", "detect.a1.r3", "reconcile", "cluster",
        "flag_fp.a1", "annotate", "reboundary", "gff3"]


def test_a_complete_run(run):
    status, stages, res = run()
    assert (status, stages) == (0, FULL), res.stderr
    assert run.gff3.exists() and not run.staging.exists()


def test_a_round_that_finds_nothing_ends_the_search_without_complaint(run):
    run.unset("hits.r2")
    status, stages, res = run()
    assert status == 0 and "detect.a1.r3" not in stages
    assert "INCOMPLETE" not in res.stderr


def test_a_genome_without_elements_has_its_own_status(run):
    run.unset("hits.r1")
    status, _, res = run()
    assert status == 10 and "No LTR-RT was found" in res.stderr
    assert not run.gff3.exists()


def test_a_crash_in_the_first_round_is_an_error(run):
    run.set("fail.detect.a1.r1", 1)
    status, stages, res = run()
    assert (status, stages) == (1, ["detect.a1.r1"]) and "detection failed in round 1" in res.stderr


def test_a_crash_in_a_later_round_gives_results_but_status_4(run):
    run.set("fail.detect.a1.r2", 1)
    status, stages, res = run()
    assert status == 4 and run.gff3.exists()
    assert "detection round 2 of g_LTRs" in res.stderr and "gff3" in stages

    run.unset("fail.detect.a1.r2")                    # the same command finishes the job
    status, stages, res = run()
    assert (status, stages) == (0, FULL[1:]), res.stderr
    assert not run.staging.exists()


def test_unsearched_chunks_make_the_run_incomplete_and_are_searched_again(run):
    run.set("chunks.a1.r2")
    status, stages, res = run()
    assert status == 4 and "chunks not searched" in res.stderr and "detect.a1.r3" in stages
    run.unset("chunks.a1.r2")
    status, stages, _ = run()
    assert status == 0 and stages[:4] == ["mask", "detect.a1.r2", "mask", "detect.a1.r3"]


def test_a_failed_finishing_step_is_reported(run):
    run.set("fail.reboundary", 1)
    status, _, res = run()
    assert status == 4 and "re-boundarying" in res.stderr and run.gff3.exists()


@pytest.mark.parametrize("stage", list(dict.fromkeys(FULL)))
def test_a_killed_run_continues_at_the_step_that_was_cut_off(run, stage):
    run.set(f"fail.{stage}", "stop")
    status, stages, _ = run()
    assert status == -9 and stages[-1] == stage
    run.unset(f"fail.{stage}")
    status, again, res = run()
    assert status == 0, res.stderr
    assert "Continuing the unfinished run" in res.stdout
    first = FULL.index(stage)
    if stage in ("reconcile", "cluster", "flag_fp.a1"):
        first = min(first, FULL.index("cluster")) if stage != "reconcile" else first
    elif stage in ("reboundary", "gff3"):
        first = FULL.index("annotate")                # annotation starts from its snapshot
    assert again == FULL[first:]
    assert run.gff3.exists() and not run.staging.exists()


@pytest.mark.parametrize("stage,first", [("detect.a2.r1", "detect.a2.r1"),
                                         ("detect.a2.r2", "detect.a2.r2"),
                                         ("flag_fp.a2", "cluster")])
def test_a_run_killed_after_masking_keeps_the_first_attempt(run, stage, first):
    run.set("mask.a1")
    run.set(f"fail.{stage}", "stop")
    assert run()[0] == -9
    run.unset(f"fail.{stage}")
    status, again, res = run()
    assert status == 0, res.stderr
    assert again[0] == first and not any(s.startswith("detect.a1") for s in again)


def test_other_settings_or_redetect_start_over(run):
    for args in (["--no-trf"], ["--redetect"]):
        run.set("fail.cluster", "stop")
        run()
        run.unset("fail.cluster")
        status, stages, _ = run(*args)
        assert (status, stages) == (0, FULL)


def test_masked_genomes_are_deleted_once_used(run):
    run.set("fail.cluster", "stop")
    run()
    left = sorted(p.name for p in (run.staging / "round1").glob("*input_genome.fa_r*"))
    assert left == []


def test_a_half_deleted_snapshot_is_never_restored(run):
    run.set("fail.gff3", "stop")
    run()
    run.unset("fail.gff3")
    kept = run.staging / "round1" / ".pre_annotation"
    used = kept.with_name(".pre_annotation.used")     # a delete that was cut off
    used.mkdir()
    (used / "g_LTRs_depth0_ltr.tsv").write_text("old")
    assert kept.is_dir()
    status, _, res = run()
    assert status == 0 and run.gff3.exists(), res.stderr


def test_a_failed_finishing_step_is_repeated_and_nothing_else(run):
    run.set("fail.recover", 1)
    keep = ("--keep-intermediates", "--strand-recovery", "sensitive")
    status, _, res = run(*keep)
    assert status == 4 and "strand recovery (g_LTRs)" in res.stderr and run.gff3.exists()
    assert not (run.dir / "g_LTRs.detect.json").exists()      # nothing to reuse as complete
    run.unset("fail.recover")
    status, stages, res = run(*keep)
    assert status == 0 and stages[0] == "recover", res.stderr
    assert (run.dir / "g_LTRs_strand_recovery.tsv").exists()
    assert (run.dir / "g_LTRs.detect.json").exists() and not run.staging.exists()


def test_a_reused_genome_keeps_its_round_folders_in_an_incomplete_run(run):
    keep = "--keep-intermediates"
    assert run(keep)[0] == 0
    run.set("reuse")
    (run.dir / "h.fa").write_text(">d\nACGT\n")
    two = ("--genome", "g.fa", "h.fa", keep, "--out_prefix", "both")
    run.set("fail.detect.a1.r2", 1)
    status, stages, res = run(*two)
    assert status == 4 and stages.count("detect.a1.r1") == 1, res.stderr       # only h
    staged = run.dir / "both_FPstaging" / "round1"
    assert (staged / "g_LTRs_r1.work").is_dir() and (run.dir / "g_LTRs_r1.work").is_dir()
    run.unset("fail.detect.a1.r2")
    status, stages, res = run(*two)
    assert status == 0 and "detect.a1.r1" not in stages, res.stderr
    assert (run.dir / "g_LTRs_r1.work").is_dir() and (run.dir / "h_LTRs_r1.work").is_dir()


def test_a_run_killed_after_its_record_was_written_does_not_start_over(run):
    """The record makes a genome look like an earlier run's, to every run but this one."""
    keep = ("--keep-intermediates", "--strand-recovery", "sensitive")
    plots = run.stub.parent / "bin" / "killed"
    run.set("fail.gff3", "stop")
    run(*keep)
    run.unset("fail.gff3")
    # stop it while the results are being moved: the first attempt to write a record
    real = run.env["LTR_PEEL_PYTHON"]
    wrap = run.stub.parent / "python-kill"
    wrap.write_text(f"""#!/bin/bash
"{real}" "$@"; rc=$?
if [[ "$*" == *"ltr_peel.record write"* && ! -e "{plots}" ]]; then : > "{plots}"; kill -9 -- -$(ps -o pgid= $$ | tr -d ' '); fi
exit $rc
""")
    wrap.chmod(0o755)
    run.env["LTR_PEEL_PYTHON"] = str(wrap)
    assert run(*keep)[0] == -9
    assert (run.dir / "g_LTRs.detect.json").exists()
    status, stages, res = run(*keep)
    assert (status, stages) == (0, []), res.stderr
    for name in ("strand_recovery.tsv", "reboundary.tsv"):
        assert (run.dir / f"g_LTRs_{name}").exists()


def test_results_removed_after_a_finished_run_are_made_again(run):
    run.set("fail.gff3", "stop")
    run()
    run.unset("fail.gff3")
    (run.staging / "promoting").write_text("1\n")
    (run.staging / "promoted").write_text("")
    status, stages, res = run()
    assert (status, stages) == (0, FULL), res.stderr
