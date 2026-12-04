"""Tests for score_refs.py on tiny synthetic inputs. Run: pytest -q test_score_refs.py"""
import csv
import gzip

import pytest

import score_refs as sr

# three calls: A matches R1 exactly, B covers 60% of R2, C (other sequence) has no LTR child features
GFF = """##gff-version 3
s1\tltr_peel\tLTR_retrotransposon\t1001\t6000\t.\t+\t.\tID=A;Name=s1:1001-6000;classification=LTR/ERV1;confidence=high;identity=98.0
s1\tltr_peel\tlong_terminal_repeat\t1001\t1500\t.\t+\t.\tID=A.lLTR;Parent=A
s1\tltr_peel\tlong_terminal_repeat\t5501\t6000\t.\t+\t.\tID=A.rLTR;Parent=A
s1\tltr_peel\tprotein_match\t2000\t3000\t.\t+\t.\tID=A.d1;Parent=A
s1\tltr_peel\tLTR_retrotransposon\t20001\t23000\t.\t-\t.\tID=B;Name=s1:20001-23000;classification=LTR/unknown;confidence=low
s1\tltr_peel\tlong_terminal_repeat\t20001\t20300\t.\t-\t.\tID=B.lLTR;Parent=B
s1\tltr_peel\tlong_terminal_repeat\t22701\t23000\t.\t-\t.\tID=B.rLTR;Parent=B
s2\tltr_peel\tLTR_retrotransposon\t501\t3500\t.\t+\t.\tID=C;Name=s2:501-3500;ltr5_len=200;ltr3_len=200
"""
REFS = """ref_id\tref_set\tseqid\tstart\tend\trm_class\tdiv_mean
R1\tstrict\ts1\t1001\t6000\tERV1\t2.0
R2\tstrict\ts1\t20001\t25000\tGypsy\t12.0
R3\tstrict\ts1\t40001\t45000\tERV1\t22.0
R4\tloose\ts3\t1\t5000\tERV1\t7.0
"""
# A: both LTRs one LTR family, LTR-class internal part. B: left LTR is a LINE (C strand), right unannotated.
RM = """   SW  perc perc perc  query      position in query           matching       repeat              position in  repeat
score  div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID

  900   2.0  0.0  0.0  s1    1001    1500 (98500) +  LTRfam1  LTR/ERV1      1  500    (0)  1
  900   3.0  0.0  0.0  s1    1501    5500 (94500) +  INTfam   LTR/ERV1      1 4000    (0)  1
  900   2.0  0.0  0.0  s1    5501    6000 (94000) +  LTRfam1  LTR/ERV1      1  500    (0)  1
  300  20.0  0.0  0.0  s1   20001   20300 (79700) C  L1x      LINE/L1    (100)  300      1  2
"""
DEPTH = """#seq_id\tlength\tdomains
s1:1001-6000#LTR/ERV1\t5000\tRT|INT
s1:20001-23000#LTR/unknown\t3000\t.
"""


@pytest.fixture
def files(tmp_path):
    p = {k: tmp_path / n for k, n in (('gff', 'x.gff3'), ('refs', 'x.ref_elements.tsv'),
                                      ('rm', 'x.out.gz'), ('depth', 'x_depth0_clean_ltr.tsv'))}
    p['gff'].write_text(GFF)
    p['refs'].write_text(REFS)
    p['depth'].write_text(DEPTH)
    with gzip.open(p['rm'], 'wt') as fh:
        fh.write(RM)
    return {k: str(v) for k, v in p.items()} | {'dir': tmp_path}


def run(files, *extra):
    out = files['dir'] / 'scores.tsv'
    assert sr.main(['--gff', files['gff'], '--refs', files['refs'], '--label', 'run1', '-o', str(out), *extra]) == 0
    with open(out) as fh:
        return {(r['ref_set'], r['rm_class'], r['div_bin']): r for r in csv.DictReader(fh, delimiter='\t')}


def table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def test_overlap_thresholds():
    idx = sr.Index([(1, 100, 'x')])
    ro, item, cov, most = sr.best_match(idx, 21, 100)
    assert ro == pytest.approx(0.8) and cov == pytest.approx(1.0) and item[2] == most[2] == 'x'
    assert sr.best_match(idx, 101, 200) == (0.0, None, 0.0, None)
    assert [sr.div_bin(v) for v in (0, 4.99, 5, 19.9, 20, 35)] == ['0-5', '0-5', '5-10', '15-20', '20+', '20+']


def test_label_takes_class_with_most_bp_or_none():
    idx = sr.Index([sr.Hit(1, 40, 'fam1', 'LTR/ERV1?'), sr.Hit(41, 60, 'L1x', 'LINE/L1')])
    assert sr.label_interval(idx, 1, 100)['broad'] == 'LTR'      # 40 bp LTR == 40 bp unannotated: class wins
    assert sr.label_interval(idx, 1, 100)['cls'] == 'LTR/ERV1'
    assert sr.label_interval(idx, 1, 200)['broad'] == 'none'     # 140 bp unannotated
    assert sr.label_interval(idx, 10, 9)['broad'] == 'NA'        # empty internal part


def test_recall_rows(files):
    rows = run(files)
    r = rows[('strict', 'ALL', 'ALL')]
    assert (r['label'], r['n_refs'], r['n_ro80'], r['ro80_pct'], r['n_cov50'], r['cov50_pct']) == \
        ('run1', '3', '1', '33.33', '2', '66.67')
    assert (rows[('strict', 'ERV1', 'ALL')]['n_refs'], rows[('strict', 'ERV1', 'ALL')]['n_ro80']) == ('2', '1')
    g = rows[('strict', 'Gypsy', '10-15')]
    assert (g['n_refs'], g['n_ro80'], g['n_cov50']) == ('1', '0', '1')
    assert rows[('loose', 'ALL', 'ALL')]['n_cov50'] == '0'       # reference on a sequence with no calls
    assert (r['n_calls'], r['both_ltr_pct'], r['n_calls_dom']) == ('3', 'NA', 'NA')
    assert list(rows)[0] == ('strict', 'ALL', 'ALL')


def test_precision_view_and_domain_split(files):
    calls = files['dir'] / 'calls.tsv'
    rows = run(files, '--rm-out', files['rm'], '--depth-tsv', str(files['dir'] / 'x_depth*_clean_ltr.tsv'),
               '--per-call-out', str(calls))
    r = rows[('loose', 'ERV1', '5-10')]                          # run-level columns repeat on every row
    assert (r['n_calls'], r['both_ltr_pct'], r['same_family_pct'], r['int_ltr_pct']) == \
        ('3', '33.33', '33.33', '33.33')
    assert (r['n_calls_dom'], r['both_ltr_pct_dom'], r['same_family_pct_dom']) == ('1', '100.00', '100.00')
    assert (r['n_calls_nodom'], r['both_ltr_pct_nodom'], r['int_ltr_pct_nodom']) == ('1', '0.00', '0.00')
    c = {x['call_id']: x for x in table(calls)}
    assert (c['A']['ltrL_rm_family'], c['A']['int_rm_family'], c['A']['has_domain']) == ('LTRfam1', 'INTfam', '1')
    assert (c['B']['ltrL_rm_broad'], c['B']['ltrR_rm_broad'], c['B']['has_domain']) == ('LINE', 'none', '0')
    # C: LTRs from the length attributes, sequence absent from RepeatMasker, no domain row
    assert (c['C']['ltrL_end'], c['C']['ltrR_start'], c['C']['ltrL_rm_broad'], c['C']['has_domain']) == \
        ('700', '3301', 'none', 'NA')


def test_per_ref_table(files):
    per_ref = files['dir'] / 'per_ref.tsv'
    run(files, '--per-ref-out', str(per_ref))
    r = {x['ref_id']: x for x in table(per_ref)}
    assert (r['R1']['peel_id'], r['R1']['peel_ro80'], r['R1']['miss_reason']) == ('A', '1', '')
    assert (r['R2']['peel_id'], r['R2']['peel_ro'], r['R2']['peel_end_off']) == ('B', '0.6', '-2000')
    assert r['R2']['miss_reason'] == 'boundary:call_inside_ref'
    assert (r['R3']['peel_id'], r['R3']['miss_reason']) == ('.', 'no_overlapping_call')


def test_bad_input_fails_fast(files, tmp_path):
    other = tmp_path / 'renamed.gff3'
    other.write_text(GFF.replace('s1\t', 'chr1\t').replace('s2\t', 'chr2\t'))
    with pytest.raises(SystemExit, match='share no sequence name'):
        sr.main(['--gff', str(other), '--refs', files['refs'], '--label', 'x', '-o', str(tmp_path / 'o.tsv')])
    bad = tmp_path / 'bad_refs.tsv'
    bad.write_text(REFS.replace('div_mean', 'divergence'))
    with pytest.raises(SystemExit, match='lacks column'):
        sr.main(['--gff', files['gff'], '--refs', str(bad), '--label', 'x', '-o', str(tmp_path / 'o.tsv')])
    with pytest.raises(SystemExit, match='no files match'):
        sr.main(['--gff', files['gff'], '--refs', files['refs'], '--label', 'x', '--depth-tsv',
                 str(tmp_path / 'nothing*.tsv')])
