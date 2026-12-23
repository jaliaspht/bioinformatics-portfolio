#!/usr/bin/env python3
"""Render the per-sample PDF report from <sample>.summary.json.

HTML through Jinja2, then WeasyPrint for the PDF. Writing the HTML too, because
it is easier to check layout changes in a browser than in a PDF viewer.
"""
import argparse
import json
import os
from collections import Counter

import jinja2
from weasyprint import HTML

STAR_LABEL = {0: "0 stars", 1: "1 star", 2: "2 stars", 3: "3 stars (expert panel)", 4: "4 stars (practice guideline)"}


def pretty_sig(s):
    return s.replace("_", " ").replace("|", ", ").replace("/", " / ") if s else ""


def stars_str(v):
    if v in ("", None):
        return ""
    n = int(v)
    return "\u2605" * n + "\u2606" * (4 - n) + f" ({STAR_LABEL.get(n, n)})"


def fmt_af(x):
    if x in ("", None):
        return "n/a"
    x = float(x)
    return "0" if x == 0 else f"{x:.2e}" if x < 0.001 else f"{x:.4f}"


def decorate(v):
    v = dict(v)
    v["clnsig_pretty"] = pretty_sig(v.get("clnsig", ""))
    v["stars_str"] = stars_str(v.get("stars"))
    if v.get("gnomad_found") == "yes":
        v["gnomad_str"] = (f"AF {fmt_af(v['gnomad_af'])}, max FAF95 {fmt_af(v['gnomad_faf95_max'])}, "
                           f"EAS {fmt_af(v['gnomad_af_eas'])}, SAS {fmt_af(v['gnomad_af_sas'])}, "
                           f"homozygotes {v['gnomad_nhomalt'] or 0}")
    else:
        v["gnomad_str"] = "not seen in gnomAD v4.1 (or no gnomAD data supplied)"
    qc = []
    for key, label in (("dp", "DP"), ("gq", "GQ"), ("allele_balance", "allele balance")):
        if v.get(key) not in ("", None):
            qc.append(f"{label} {v[key]}")
    v["qc_str"] = ", ".join(qc) if qc else "no depth or quality fields in the input VCF"
    return v


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--template-dir", required=True)
    ap.add_argument("--out-pdf", required=True)
    ap.add_argument("--out-html")
    args = ap.parse_args()

    s = json.load(open(args.summary))
    gene_info = {g["gene"]: g for g in s["gene_table"]}
    variants = [decorate(v) for v in s["variants"]]
    by_gene = {}
    for v in variants:
        by_gene.setdefault(v["gene"], []).append(v)

    reportable, review = [], []
    for g in s["genes"]:
        g = dict(g, info=gene_info[g["gene"]])
        if g["call"] == "REPORTABLE":
            g["vars"] = [v for v in by_gene[g["gene"]] if v["status"] == "ELIGIBLE"]
            reportable.append(g)
        elif g["call"] == "REVIEW":
            review.append(g)

    review_vars = [v for v in variants if v["status"] == "REVIEW"]
    # carriers and rule-based exclusions live at the gene level, so pull their variants in
    not_reported = []
    for g in s["genes"]:
        if g["call"] in ("CARRIER", "NOT_REPORTED"):
            for v in by_gene[g["gene"]]:
                if v["status"] in ("ELIGIBLE", "NOT_REPORTED"):
                    not_reported.append(dict(v, reason_full=g["note"] if v["status"] == "ELIGIBLE" else v["reason"]))
    for g in reportable:
        for v in by_gene[g["gene"]]:
            if v["status"] == "NOT_REPORTED":
                not_reported.append(dict(v, reason_full=v["reason"]))

    excluded = [v for v in variants if v["status"] == "EXCLUDED"]
    reasons = Counter(v["reason"].split(":")[0] for v in excluded)
    excluded_summary = "; ".join(f"{n} {r}" for r, n in reasons.most_common()) or "none"

    calls = {g["gene"]: g["call"] for g in s["genes"]}
    cls = {"REPORTABLE": "reportable", "REVIEW": "review", "CARRIER": "carrier", "NOT_REPORTED": "carrier"}
    all_genes = sorted(gene_info)
    cells = [{"gene": g, "cls": cls.get(calls.get(g), "")} for g in all_genes]
    gene_grid = [cells[i:i + 12] for i in range(0, len(cells), 12)]

    env = jinja2.Environment(loader=jinja2.FileSystemLoader(args.template_dir),
                             autoescape=jinja2.select_autoescape(["html", "j2"]))
    env.filters["trunc"] = lambda x, n=12: x if len(x) <= n else x[:n] + "\u2026"
    css = open(os.path.join(args.template_dir, "report.css")).read()
    html = env.get_template("report.html.j2").render(
        s=s, m=s.get("meta", {}), css=css, reportable=reportable, review=review,
        review_vars=review_vars, not_reported_vars=not_reported,
        excluded_count=len(excluded), excluded_summary=excluded_summary, gene_grid=gene_grid)

    if args.out_html:
        with open(args.out_html, "w") as fh:
            fh.write(html)
    HTML(string=html, base_url=args.template_dir).write_pdf(args.out_pdf)


if __name__ == "__main__":
    main()
