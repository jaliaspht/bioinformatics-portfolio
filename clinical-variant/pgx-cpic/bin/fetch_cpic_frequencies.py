#!/usr/bin/env python3
"""Pull CPIC's phenotype frequencies per biogeographic group into one JSON file.

CPIC publishes, for each gene, how common each phenotype is in nine biogeographic
groups (the grouping of Huddart et al. 2019). The report uses it to answer the
question a diplotype alone does not: is this result common where the patient's
ancestry lies, or unusual?

The groups are broad and none of them is Indonesia. "East Asian" and
"Central/South Asian" are the closest for Southeast Asian ancestry and the report
says so rather than pretending otherwise.
"""
import argparse
import json
import sys
import urllib.error
import urllib.request

PHENOTYPE_ENDPOINT = '/gene_result?select=genesymbol,result,frequency'


def fetch(url, retries=4):
    # the CPIC API answers 403 to a request without a User-Agent
    headers = {'Accept': 'application/json', 'User-Agent': 'pgx-cpic-pipeline/0.1'}
    last = None
    for attempt in range(retries):
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=90) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as err:
            last = err
            print(f'attempt {attempt + 1} for {url} failed: {err}', file=sys.stderr)
    sys.exit(f'could not reach the CPIC API at {url}: {last}')


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--api', default='https://api.cpicpgx.org/v1')
    p.add_argument('--out', required=True)
    args = p.parse_args()

    rows = fetch(args.api.rstrip('/') + PHENOTYPE_ENDPOINT)
    table = {}
    for row in rows:
        gene, result, freq = row.get('genesymbol'), row.get('result'), row.get('frequency')
        if not gene or not result or not isinstance(freq, dict):
            continue
        table.setdefault(gene, {})[result] = {k: v for k, v in freq.items() if v is not None}

    if not table:
        sys.exit('the CPIC API returned no phenotype frequencies')

    groups = sorted({g for gene in table.values() for pheno in gene.values() for g in pheno})
    with open(args.out, 'w') as fh:
        json.dump(table, fh, indent=1, sort_keys=True)
    print(f'{len(table)} genes, {sum(len(v) for v in table.values())} phenotypes, '
          f'{len(groups)} groups -> {args.out}', file=sys.stderr)


if __name__ == '__main__':
    main()
