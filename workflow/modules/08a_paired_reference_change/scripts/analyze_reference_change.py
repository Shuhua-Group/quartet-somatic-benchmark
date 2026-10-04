"""Audit paired LCL5 VAF changes for GRCh38 versus CPC1+HPRC1.

This is a read-level VAF comparison, not a FILTER=PASS VCF set comparison.
"""
import argparse
import csv
import gzip
from collections import Counter
from decimal import Decimal
from pathlib import Path

def read_tsv(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))

def write_tsv(path, rows, fields):
    with path.open('w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def band(delta):
    ad = abs(delta)
    if delta == 0:
        return 'exact_same'
    if ad < 1:
        return 'changed_below_1pp'
    if delta >= 1:
        return 'graph_higher_by_1pp_or_more'
    return 'linear_higher_by_1pp_or_more'

def presence(linear, graph):
    if linear == 0 and graph == 0: return 'neither_has_ALT_fraction'
    if linear > 0 and graph > 0: return 'ALT_fraction_in_both'
    if linear > 0: return 'ALT_fraction_linear_only'
    return 'ALT_fraction_graph_only'

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--family-recount', required=True)
    parser.add_argument('--analytical-cohort', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=False)

    family = read_tsv(Path(args.family_recount))
    analytical = read_tsv(Path(args.analytical_cohort))
    assert len(family) == len({x['variant_id'] for x in family}) == 54712
    assert len(analytical) == len({x['variant_id'] for x in analytical}) == 2115
    analysis_index = {x['variant_id']: x for x in analytical}
    all_out = []
    for row in family:
        vid = row['variant_id']
        analytical_row = analysis_index.get(vid)
        out = {'variant_id': vid, 'analytical_2115': int(analytical_row is not None),
               'eligibility': analytical_row['category'] if analytical_row else 'not_in_analytical_2115'}
        for platform, column_prefix in [('NGS', 'ngs'), ('HiFi', 'tgs')]:
            linear = Decimal(row[f'linear_target_{column_prefix}_vaf']) * 100
            graph = Decimal(row[f'graph_target_{column_prefix}_vaf']) * 100
            delta = graph - linear
            out.update({f'{platform}_linear_VAF_pct': f'{linear:.8f}',
                        f'{platform}_graph_VAF_pct': f'{graph:.8f}',
                        f'{platform}_graph_minus_linear_pp': f'{delta:.8f}',
                        f'{platform}_change_class': band(delta),
                        f'{platform}_ALT_fraction_presence': presence(linear, graph)})
        all_out.append(out)

    fields = ['variant_id', 'analytical_2115', 'eligibility']
    for platform in ('NGS', 'HiFi'):
        fields += [f'{platform}_linear_VAF_pct', f'{platform}_graph_VAF_pct',
                   f'{platform}_graph_minus_linear_pp', f'{platform}_change_class',
                   f'{platform}_ALT_fraction_presence']
    write_tsv(output / 'all_54712_paired_VAF_reference_changes.tsv', all_out, fields)
    subset = [x for x in all_out if x['analytical_2115']]
    assert len(subset) == 2115
    write_tsv(output / 'analytical_2115_paired_VAF_and_eligibility.tsv', subset, fields)
    eligibility_changed = [x for x in subset if x['eligibility'] not in ('Both', 'Neither')]
    assert len(eligibility_changed) == 35
    eligibility_counts = Counter(x['eligibility'] for x in eligibility_changed)
    assert eligibility_counts == Counter({'GRCh38-eligible only': 27,
                                          'CPC1+HPRC1-eligible only': 8})
    write_tsv(output / 'eligibility_changed_35_loci.tsv', eligibility_changed, fields)
    summary = []
    for scope, rows in [('family_recount_54712', all_out), ('paired_reference_analytical_2115', subset)]:
        for platform in ('NGS', 'HiFi'):
            counts = Counter(x[f'{platform}_change_class'] for x in rows)
            presence_counts = Counter(x[f'{platform}_ALT_fraction_presence'] for x in rows)
            summary.append({'scope': scope, 'platform': platform, 'n_loci': len(rows),
                            'exact_same': counts['exact_same'],
                            'changed_below_1pp': counts['changed_below_1pp'],
                            'graph_higher_by_1pp_or_more': counts['graph_higher_by_1pp_or_more'],
                            'linear_higher_by_1pp_or_more': counts['linear_higher_by_1pp_or_more'],
                            'changed_at_least_1pp': counts['graph_higher_by_1pp_or_more'] + counts['linear_higher_by_1pp_or_more'],
                            'ALT_fraction_in_both': presence_counts['ALT_fraction_in_both'],
                            'ALT_fraction_linear_only': presence_counts['ALT_fraction_linear_only'],
                            'ALT_fraction_graph_only': presence_counts['ALT_fraction_graph_only'],
                            'neither_has_ALT_fraction': presence_counts['neither_has_ALT_fraction']})
    write_tsv(output / 'reference_change_summary.tsv', summary, list(summary[0]))
    analytical_changes = {
        row['platform']: row['changed_at_least_1pp']
        for row in summary if row['scope'] == 'paired_reference_analytical_2115'
    }
    assert analytical_changes == {'NGS': 216, 'HiFi': 123}
    print('PAIRED_REFERENCE_CHANGE=PASS analytical=2115 eligibility_changed=35')


if __name__ == '__main__':
    main()
