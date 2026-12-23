"""Unit tests for the parts of the logic that are easy to get subtly wrong.

Run from the project folder:  pytest tests/python
"""
import importlib.util
import os
import sys

import pytest

HERE = os.path.dirname(__file__)
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def load(name):
    path = os.path.join(ROOT, "bin", f"{name}.py")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


verdict = load("clinvar_condition_verdict")
classify = load("classify_findings")

GENES = {r.split("\t")[0] for r in open(os.path.join(ROOT, "assets", "acmg_sf_v3.3.tsv")).read().splitlines()[1:]}
TERMS = verdict.load_terms(os.path.join(ROOT, "assets", "sf_condition_terms.tsv"), GENES)


def cls(name, gene):
    return verdict.classify_condition(name.lower(), gene, TERMS)


def test_every_gene_has_condition_terms():
    assert len(GENES) == 84
    assert set(TERMS) == GENES


@pytest.mark.parametrize("name,gene,expected", [
    # the classic trap: same gene, different disease
    ("Malignant hyperthermia, susceptibility to, 1", "RYR1", "SF"),
    ("Central core myopathy", "RYR1", "EXCLUDE"),
    ("Congenital myopathy 1A, autosomal dominant, with susceptibility to malignant hyperthermia", "RYR1", "SF"),
    ("Dilated cardiomyopathy 1G", "TTN", "SF"),
    ("Autosomal recessive limb girdle muscular dystrophy type 2J", "TTN", "EXCLUDE"),
    ("Familial hypobetalipoproteinemia 1", "APOB", "EXCLUDE"),
    ("Familial defective apolipoprotein B-100", "APOB", "SF"),
    ("Hirschsprung disease, susceptibility to, 1", "RET", "EXCLUDE"),
    ("Jervell and Lange-Nielsen syndrome 1", "KCNQ1", "EXCLUDE"),
    ("Long QT syndrome 1", "KCNQ1", "SF"),
    # naming quirks found while auditing real ClinVar labels
    ("Fredrickson type IIa hyperlipoproteinemia", "LDLR", "SF"),
    ("Telangiectasia, hereditary hemorrhagic, type 2", "ACVRL1", "SF"),
    ("muir-torre syndrome", "MSH2", "SF"),
    ("Cholestanol storage disease", "CYP27A1", "SF"),
    ("Marfan lipodystrophy syndrome", "FBN1", "EXCLUDE"),
    ("SMARCB1-related schwannomatosis", "NF2", "EXCLUDE"),
    # labels that name no disease
    ("MEN1-related disorder", "MEN1", "GENERIC"),
    ("not provided", "BRCA1", "GENERIC"),
    ("Hereditary cancer-predisposing syndrome", "BRCA2", "UMBRELLA"),
    ("Cardiovascular phenotype", "MYBPC3", "UMBRELLA"),
])
def test_condition_classes(name, gene, expected):
    assert cls(name, gene) == expected


def test_accents_are_stripped():
    assert verdict.condition_names("C1:Muir-Torré syndrome") == ["muir-torre syndrome"]


def test_condition_names_split_on_semicolon():
    got = verdict.condition_names("C0027672:Hereditary cancer-predisposing syndrome;na:Breast cancer")
    assert got == ["hereditary cancer-predisposing syndrome", "breast cancer"]


def het(hap, ps=None, phased="yes"):
    return {"zygosity": "heterozygous", "phased": phased, "phase_set": ps or "", "haplotype": hap}


def test_biallelic_trans_is_reportable():
    call, note = classify.biallelic_phase([het(0), het(1)])
    assert call == "REPORTABLE" and "trans" in note


def test_biallelic_cis_is_not():
    call, note = classify.biallelic_phase([het(0), het(0)])
    assert call == "NOT_REPORTED" and "cis" in note


def test_biallelic_unphased_is_reportable_with_caveat():
    call, note = classify.biallelic_phase([het("", phased="no"), het("", phased="no")])
    assert call == "REPORTABLE" and "phase unknown" in note


def test_different_phase_sets_count_as_unknown():
    call, note = classify.biallelic_phase([het(0, ps=100), het(1, ps=900)])
    assert "phase unknown" in note


def test_par_regions():
    assert classify.in_par("chrX", 1_000_000)
    assert not classify.in_par("chrX", 153_724_856)   # ABCD1
