"""Unit tests for the decisions the pipeline makes in Python.

The pipeline tests cover whether it runs; these cover whether it refuses when it
should. Each case here came from something real: a PharmCAT report shape, a T1K
genotype line, or a PyPGx results row.
"""
import importlib.util
import sys
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / 'bin'


def load(name):
    spec = importlib.util.spec_from_file_location(name, BIN / f'{name}.py')
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


fill = load('fill_reference_calls')
outside = load('make_outside_calls')
summarize = load('summarize_calls')


# --- filling reference calls -------------------------------------------------

def test_bed_spans_are_merged_and_sorted(tmp_path):
    bed = tmp_path / 'callable.bed'
    bed.write_text('chr1\t200\t300\nchr1\t100\t250\nchr2\t10\t20\n')
    spans = fill.load_bed(str(bed))
    assert spans['chr1'] == [(100, 300)]
    assert spans['chr2'] == [(10, 20)]


def test_covers_needs_the_whole_variant_inside_one_span():
    spans = [(100, 200), (300, 400)]
    assert fill.covers(spans, 150, 160)
    assert fill.covers(spans, 100, 200)
    # a deletion that runs off the end of a callable span is not callable
    assert not fill.covers(spans, 190, 210)
    assert not fill.covers(spans, 250, 260)
    # and neither is one that bridges two spans
    assert not fill.covers(spans, 150, 350)


def test_gene_comes_from_the_px_info_field():
    assert fill.gene_of('PX=DPYD;POI') == 'DPYD'
    assert fill.gene_of('PX=CYP2C19,CYP2C9') == 'CYP2C19'
    assert fill.gene_of('AC=1;AF=0.5') == '.'


@pytest.mark.parametrize('ref,alt,expected', [
    ('A', 'G', False),
    ('A', 'G,T', False),
    ('AT', 'A', True),
    ('A', 'ATT', True),
    ('A', '.', False),
])
def test_indel_detection(ref, alt, expected):
    assert fill.is_indel(ref, alt) is expected


# --- outside calls -----------------------------------------------------------

def t1k_line(gene, a1, q1, a2, q2):
    return f'{gene}\t2\t{a1}\t10.0\t{q1}\t{a2}\t10.0\t{q2}\t\n'


def write_t1k(tmp_path, lines):
    path = tmp_path / 't1k_genotype.tsv'
    path.write_text(''.join(lines))
    return str(path)


def test_two_confident_alleles_become_a_diplotype(tmp_path):
    path = write_t1k(tmp_path, [t1k_line('HLA-B', 'HLA-B*15:02:01', 22, 'HLA-B*46:01:01', 18)])
    notes = []
    calls = outside.t1k_hla(path, ['HLA-B'], 10.0, notes)
    assert calls['HLA-B'] == ('*15:02/*46:01', None)
    assert notes == []


def test_one_confident_risk_allele_is_reported_positive(tmp_path):
    # HG00463 off a chr6-only read set: *15:02 solid, second allele at quality 7
    path = write_t1k(tmp_path, [t1k_line('HLA-B', 'HLA-B*15:02:01', 22, 'HLA-B*15:15:01', 7)])
    notes = []
    calls = outside.t1k_hla(path, ['HLA-B'], 10.0, notes)
    assert calls['HLA-B'] == (None, '*15:02 positive')
    assert 'left open' in notes[0]


def test_one_confident_ordinary_allele_is_not_a_call(tmp_path):
    """The risk allele could be sitting on the chromosome we could not type."""
    path = write_t1k(tmp_path, [t1k_line('HLA-A', 'HLA-A*30:01:01', 35, '.', -1)])
    notes = []
    calls = outside.t1k_hla(path, ['HLA-A'], 10.0, notes)
    assert calls == {}
    assert 'cannot be ruled out' in notes[0]


def test_candidates_that_disagree_at_two_fields_are_not_a_call(tmp_path):
    # real T1K output: the first allele's candidate list spans *15:01 and *46:01
    ambiguous = 'HLA-B*15:01:01,HLA-B*15:08:01,HLA-B*46:01:01'
    path = write_t1k(tmp_path, [t1k_line('HLA-B', ambiguous, 19, '.', -1)])
    notes = []
    assert outside.t1k_hla(path, ['HLA-B'], 10.0, notes) == {}
    assert 'no allele passed quality' in notes[0]


def test_candidates_that_agree_at_two_fields_are_one_allele(tmp_path):
    agreeing = 'HLA-B*57:01:01,HLA-B*57:01:02,HLA-B*57:01:15'
    path = write_t1k(tmp_path, [t1k_line('HLA-B', agreeing, 30, '.', -1)])
    notes = []
    calls = outside.t1k_hla(path, ['HLA-B'], 10.0, notes)
    assert calls['HLA-B'] == (None, '*57:01 positive')


def pypgx_table(tmp_path, genotype):
    path = tmp_path / 'data.tsv'
    path.write_text('\tGenotype\tPhenotype\nSAMPLE\t'
                    f'{genotype}\tNormal Metabolizer\n')
    return str(path)


def test_pypgx_tandem_genotype_is_spaced_for_pharmcat(tmp_path):
    notes = []
    assert outside.pypgx_cyp2d6(pypgx_table(tmp_path, '*2/*36+*10'), notes) == '*2/*36 + *10'
    assert notes == []


def test_pypgx_unknown_copy_number_is_refused(tmp_path):
    notes = []
    assert outside.pypgx_cyp2d6(pypgx_table(tmp_path, '*1/*2xN'), notes) is None
    assert 'cannot score' in notes[0]


# --- summarising -------------------------------------------------------------

def test_lookup_key_handles_both_shapes():
    # diplotype level: a plain map
    assert summarize.genes_in_lookup({'CYP2C19': 'Poor Metabolizer'}) == {'CYP2C19'}
    # annotation level: a list of maps, one annotation covering two genes
    assert summarize.genes_in_lookup(
        [{'CYP2D6': '1.0'}, {'CYP2C19': 'Normal Metabolizer'}]) == {'CYP2D6', 'CYP2C19'}
    assert summarize.genes_in_lookup(None) == set()


def test_flat_squeezes_cpic_text_into_one_cell():
    assert summarize.flat('line one\nline two\ttabbed') == 'line one line two tabbed'
    assert summarize.flat(None) == ''


def test_phenotype_and_activity_score_are_deduplicated():
    block = {'recommendationDiplotypes': [
        {'phenotypes': ['Normal Metabolizer'], 'activityScore': 2.0},
        {'phenotypes': ['Normal Metabolizer'], 'activityScore': 2.0},
    ]}
    assert summarize.phenotype_of(block) == (['Normal Metabolizer'], ['2.0'])
