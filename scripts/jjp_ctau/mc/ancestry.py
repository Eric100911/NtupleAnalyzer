#!/usr/bin/env python3
"""Selected-Phi stored-ancestry and signed-ctau diagnostic, without new cuts.

Source LCG109a before running. All counts preserve the manifest's selected rows.
A stored mother code is evidence even when that mother's index was not retained;
absence of an open-heavy code is not a prompt label. No fit is performed.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
from collections import Counter
import json
from pathlib import Path
import sys
import numpy as np
from scripts.jjp_ctau.mc.truth import open_heavy_hadron_code
from scripts.jjp_ctau.studies.raw import valid

CLASSES = ('TPS', 'DPS_1', 'DPS_2_CS', 'DPS_2_G', 'SPS_CS', 'SPS_G')
CATEGORIES = ('open_beauty_marker', 'open_charm_marker_beauty_unresolved',
              'no_open_heavy_marker_not_prompt', 'unavailable_or_unmatched')
LABELS = ('Stored open beauty', 'Stored open charm; beauty unresolved',
          'No open-heavy marker (not prompt-certified)', 'Unavailable / unmatched')
MATCH = [f'Phi_K_{k}_genMatch{field}' for k in (1, 2) for field in ('Idx', 'Source')]
GEN = ['MC_GenPart_' + f for f in ('pdgId', 'motherPdgId', 'motherGenIdx')]
IDS = ['runNum', 'lumiNum', 'evtNum', 'source_entry', 'source_file_index', 'bestCandIdx']
QUANTILES = [0, .025, .16, .5, .84, .975, 1]


def classify(row):
    """Validate selected K+K- common Phi then trace only its retained ancestors."""
    result = dict(category='unavailable_or_unmatched', match_reason='missing_truth_fields',
                  phi_gen_index=-1, phi_mother_pdg=None, phi_mother_index=None,
                  chain_indices=[], chain_pdgs=[], stored_mother_pdgs=[],
                  chain_stop='unavailable', phi_copy_links=0, heavy_marker_retained=False,
                  heavy_marker_unretained=False)
    if any(k not in row for k in MATCH + GEN + ['bestCandIdx']):
        return result
    candidate = int(row['bestCandIdx'])
    if candidate < 0 or any(candidate >= len(row[b]) for b in MATCH):
        result['match_reason'] = 'invalid_candidate_index'; return result
    sources = [int(row[f'Phi_K_{k}_genMatchSource'][candidate]) for k in (1, 2)]
    if sources != [1, 1]:
        result['match_reason'] = 'not_both_source1'; return result
    children = [int(row[f'Phi_K_{k}_genMatchIdx'][candidate]) for k in (1, 2)]
    pdg, mother, index = [row[k] for k in GEN]
    size = min(map(len, (pdg, mother, index)))
    if any(k < 0 or k >= size for k in children):
        result['match_reason'] = 'invalid_child_index'; return result
    if children[0] == children[1] or pdg[children[0]] != -pdg[children[1]] or abs(pdg[children[0]]) != 321:
        result['match_reason'] = 'not_distinct_opposite_kaons'; return result
    parents = [int(index[k]) for k in children]
    if parents[0] < 0 or parents[0] != parents[1] or any(abs(mother[k]) != 333 for k in children):
        result['match_reason'] = 'no_common_stored_phi'; return result
    current = parents[0]
    if current >= size or abs(pdg[current]) != 333:
        result['match_reason'] = 'invalid_resolved_phi'; return result
    result.update(match_reason='common_phi_resolved', phi_gen_index=current,
                  phi_mother_pdg=int(mother[current]), phi_mother_index=int(index[current]))
    seen = set(); codes = []; retained_heavy = []; unretained_heavy = []
    while True:
        if current in seen:
            result['chain_stop'] = 'cycle'; break
        if not 0 <= current < size:
            result['chain_stop'] = 'index_out_of_range'; break
        seen.add(current)
        code, mcode, next_index = int(pdg[current]), int(mother[current]), int(index[current])
        result['chain_indices'].append(current); result['chain_pdgs'].append(code)
        result['stored_mother_pdgs'].append(mcode); codes.extend([code, mcode])
        if any(open_heavy_hadron_code(code, h) for h in (4, 5)):
            retained_heavy.append(code)
        if next_index < 0:
            result['chain_stop'] = 'mother_not_retained' if mcode else 'no_stored_mother'
            if any(open_heavy_hadron_code(mcode, h) for h in (4, 5)):
                unretained_heavy.append(mcode)
            break
        if next_index >= size:
            result['chain_stop'] = 'index_out_of_range'; break
        if mcode != int(pdg[next_index]):
            result['chain_stop'] = 'mother_pdg_index_disagreement'; break
        if abs(code) == 333 and abs(pdg[next_index]) == 333:
            result['phi_copy_links'] += 1
        current = next_index
    beauty = any(open_heavy_hadron_code(c, 5) for c in codes)
    charm = any(open_heavy_hadron_code(c, 4) for c in codes)
    result['category'] = CATEGORIES[0] if beauty else CATEGORIES[1] if charm else CATEGORIES[2]
    result['heavy_marker_retained'] = bool(retained_heavy)
    result['heavy_marker_unretained'] = bool(unretained_heavy)
    return result


def describe(values, errors):
    values = np.asarray(values, float); errors = np.asarray(errors, float)
    good = valid(values); x = values[good]; e = errors[valid(errors) & (errors > 0)]
    result = dict(rows=len(values), valid_ctau=int(good.sum()),
                  ctau_nonfinite=int((~np.isfinite(values)).sum()),
                  ctau_sentinel=int((np.isfinite(values) & ~good).sum()),
                  negative=int((x < 0).sum()),
                  negative_fraction=float(np.mean(x < 0)) if len(x) else None,
                  quantile_probabilities=QUANTILES,
                  ctau_quantiles_cm=np.quantile(x, QUANTILES).tolist() if len(x) else [],
                  width68_cm=float(np.diff(np.quantile(x, [.16, .84]))[0]) if len(x) else None,
                  error_valid_positive=len(e), error_nonfinite=int((~np.isfinite(errors)).sum()),
                  error_finite_nonpositive=int((valid(errors) & (errors <= 0)).sum()),
                  error_sentinel=int((np.isfinite(errors) & ~valid(errors)).sum()),
                  error_quantiles_cm=np.quantile(e, QUANTILES).tolist() if len(e) else [], tails={})
    for threshold in (.05, .1):
        negative = int((x < -threshold).sum()); positive = int((x > threshold).sum())
        result['tails'][str(threshold)] = dict(negative=negative, positive=positive,
            absolute=negative + positive, within_inclusive=int((abs(x) <= threshold).sum()),
            negative_fraction=negative / len(x) if len(x) else None,
            positive_fraction=positive / len(x) if len(x) else None,
            absolute_fraction=(negative + positive) / len(x) if len(x) else None)
    return result


def read_sample(name, path, tree_name):
    import awkward as ak
    import uproot
    from uproot.source.futures import TrivialExecutor
    with uproot.open(path, decompression_executor=TrivialExecutor(), interpretation_executor=TrivialExecutor()) as f:
        t = f[tree_name]; available = set(t.keys())
        ctau = 'sel_Phi_ctau' if 'sel_Phi_ctau' in available else 'Phi_ctau'
        err = ctau + 'Err'
        wanted = [ctau, err] + IDS + MATCH + GEN + ['MC_GenPart_status'] + [f'Phi_K_{k}_RecoKaonTrackIdx' for k in (1, 2)]
        present = [k for k in wanted if k in available]
        arrays = t.arrays(present, library='ak')
        schema = dict(path=str(Path(path).resolve()), tree=tree_name, entries=int(t.num_entries),
                      loaded_branches=present, missing_branches=[k for k in wanted if k not in available],
                      status_or_prompt_branches=[k for k in available if 'statusflag' in k.lower() or 'prompt' in k.lower()],
                      ctau_branch=ctau, error_branch=err)
    records = []
    for i, row in enumerate(ak.to_list(arrays)):
        value, error = row[ctau], row.get(err, float('nan'))
        if isinstance(value, list):
            raise ValueError('Need selected scalar ctau; raw candidate vectors cannot change population')
        record = dict(sample=name, selected_row=i, ctau_cm=value, ctauErr_cm=error,
                      **{key: row.get(key) for key in IDS}, **classify(row))
        phi_index = record['phi_gen_index']; statuses = row.get('MC_GenPart_status', [])
        record['phi_gen_status'] = int(statuses[phi_index]) if 0 <= phi_index < len(statuses) else None
        best = row.get('bestCandIdx', -1)
        for k in (1, 2):
            branch=f'Phi_K_{k}_RecoKaonTrackIdx'; vector=row.get(branch, [])
            record[f'k{k}_reco_track_index'] = int(vector[best]) if 0 <= best < len(vector) else None
        records.append(record)
    categories = {}
    for label in ('all',) + CATEGORIES:
        selected = records if label == 'all' else [r for r in records if r['category'] == label]
        categories[label] = describe([r['ctau_cm'] for r in selected], [r['ctauErr_cm'] for r in selected])
    diagnostics = {key: dict(Counter(str(r[key]) for r in records)) for key in
                   ('match_reason', 'chain_stop', 'phi_mother_pdg', 'phi_mother_index', 'phi_copy_links',
                    'heavy_marker_retained', 'heavy_marker_unretained', 'phi_gen_status')}
    diagnostics['chain_depth'] = dict(Counter(str(len(r['chain_indices'])) for r in records))
    return records, dict(schema=schema, categories=categories, diagnostics=diagnostics)


def pick_examples(records):
    """Pick at most two rows per sample/category, preferring opposite signed tails."""
    result = []
    for sample in CLASSES:
        for category in CATEGORIES:
            rows = [r for r in records if r['sample'] == sample and r['category'] == category]
            used = set()
            for sign in (1, -1):
                choices = [r for r in rows if valid(np.array([r['ctau_cm']]))[0] and sign*r['ctau_cm'] > .05]
                if choices:
                    row = max(choices, key=lambda r: sign*r['ctau_cm']); result.append(dict(row)); used.add(row['selected_row'])
            for row in rows:
                if len(used) >= 2: break
                if row["selected_row"] not in used:
                    result.append(dict(row)); used.add(row["selected_row"])
    return result


def verify_examples(examples, manifest_path):
    import awkward as ak
    import uproot
    from uproot.source.futures import TrivialExecutor
    base = manifest_path.parent
    for row in examples:
        manifest = json.loads((base / f"{row['sample']}_input_manifest.json").read_text())
        index = int(row['source_file_index']); local = int(row['source_entry']) - manifest['chain_entry_offsets'][index]
        path = manifest['files'][index]
        fields = ['runNum', 'lumiNum', 'evtNum', 'Phi_ctau', 'Phi_ctauErr'] + MATCH + GEN
        with uproot.open(path, decompression_executor=TrivialExecutor(), interpretation_executor=TrivialExecutor()) as f:
            raw = ak.to_list(f[manifest['tree']].arrays(fields, entry_start=local, entry_stop=local+1, library='ak'))[0]
        best = int(row['bestCandIdx']); raw['bestCandIdx'] = best
        for key in ('runNum', 'lumiNum', 'evtNum'):
            if int(raw[key]) != int(row[key]): raise AssertionError(f'Identity mismatch {path}:{local} {key}')
        for key, source in [('ctau_cm', 'Phi_ctau'), ('ctauErr_cm', 'Phi_ctauErr')]:
            a, b = float(row[key]), float(raw[source][best])
            if not (a == b or np.isnan(a) and np.isnan(b)): raise AssertionError(f'ctau mismatch {path}:{local}')
        truth = classify(raw)
        for key in truth:
            if truth[key] != row[key]: raise AssertionError(f'Truth mismatch {path}:{local} {key}')
        row.update(raw_source_file=path, raw_local_entry=local, externally_verified=True)
    return dict(examples_checked=len(examples), raw_event_ids_ctau_and_genealogy_match=True)


def plot(records, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    plt.rcParams.update({'font.size': 13, 'axes.labelsize': 14, 'xtick.labelsize': 12, 'ytick.labelsize': 12})
    edges = np.linspace(-.25, .5, 151); widths = np.diff(edges)
    fig, axes = plt.subplots(2, 3, figsize=(17, 11))
    legend_handles = {}
    for ax, sample in zip(axes.flat, CLASSES):
        for i, (category, label) in enumerate(zip(CATEGORIES, LABELS)):
            rows = [r for r in records if r['sample'] == sample and r['category'] == category]
            values = np.array([r['ctau_cm'] for r in rows]); values = values[valid(values)]
            if not len(rows): continue
            counts, _ = np.histogram(values, edges)
            artist = ax.stairs(counts / widths, edges, color=f'C{i}', linewidth=1.7,
                              label=label)
            legend_handles[label] = artist
        ax.set_yscale('log'); ax.set_ylim(bottom=60); ax.set_xlim(edges[0], edges[-1])
        ax.set_xlabel(r'Stored $\phi\ c\tau$ [cm]'); ax.set_ylabel(r'Candidates / cm')
        hep.cms.label('Work In Progress', data=False, ax=ax, loc=0, fontsize=13, com=13.6)
        size = sum(r['sample'] == sample for r in records)
        ax.text(1, 1.08, f'{sample} (N={size:,})', transform=ax.transAxes, ha='right', fontsize=13)
    fig.legend(legend_handles.values(), legend_handles.keys(), loc='lower center',
               bbox_to_anchor=(.5, .01), ncol=1, fontsize=12, frameon=False)
    fig.subplots_adjust(left=.065, right=.98, bottom=.18, top=.92, wspace=.3, hspace=.43)
    for suffix in ('png', 'pdf'): fig.savefig(output / f'phi_ctau_by_stored_origin.{suffix}', dpi=170)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', type=Path, required=True); p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--tree', default='selected'); p.add_argument('--verify-examples', action='store_true')
    args = parse_options(p, argv)
    if args.output_dir.exists(): raise FileExistsError('Use a fresh output directory')
    paths = json.loads(args.manifest.read_text())
    if set(paths) != set(CLASSES): raise ValueError('Manifest must contain exactly all six classes')
    args.output_dir.mkdir(parents=True)
    all_records = []; samples = {}
    for name in CLASSES:
        print(f'Reading {name}', flush=True)
        records, sample = read_sample(name, paths[name], args.tree); all_records.extend(records); samples[name] = sample
        print(name, {k:v['rows'] for k,v in sample['categories'].items()}, flush=True)
    examples = pick_examples(all_records)
    verification = verify_examples(examples, args.manifest) if args.verify_examples else {'not_requested': True}
    import pandas as pd
    pd.DataFrame(all_records).to_parquet(args.output_dir / 'selected_phi_ancestry_rows.parquet', index=False)
    pd.DataFrame([dict(sample=s, category=c, **v) for s,d in samples.items() for c,v in d['categories'].items()]).to_json(args.output_dir / 'category_statistics.json', orient='records', indent=2)
    result = dict(schema_version=1, manifest=str(args.manifest.resolve()), samples=samples, total_rows=len(all_records),
                  verification=verification, examples=examples, argv=sys.argv,
                  population='All fresh selected rows, no new mass, ctau, error, vertex or kinematic cuts; no weights or fits.',
                  semantics=dict(mother='First mother in the already-pruned input; not necessarily original physical direct mother.',
                  ancestry='Only selected source1 distinct opposite-sign kaons sharing a validated retained 333 parent. Follow Phi copies and retained mothers, retaining mother-PDG markers at missing links.',
                  categories='Affirmative stored open-beauty marker; else open-charm marker with upstream beauty unresolved; else no open-heavy marker, not prompt-certified; unavailable/unmatched.',
                  tails='Strict ctau < -threshold or > threshold, thresholds 0.05 and 0.1 cm; diagnostic categories, never a selection.',
                  plotting='Original signed ctau; counts divided by actual bin width, without area normalization; display range is not a cut.',
                  causal='Stored ancestry can associate heavy-flavour markers with tails; it does not identify repeated showering as their cause. Need linked generator history/status flags and controlled shower comparison.'))
    def clean(value):
        if isinstance(value, dict): return {k: clean(v) for k,v in value.items()}
        if isinstance(value, list): return [clean(v) for v in value]
        if isinstance(value, float) and not np.isfinite(value): return None
        return value
    (args.output_dir / 'summary.json').write_text(json.dumps(clean(result), indent=2, allow_nan=False)+'\n')
    plot(all_records, args.output_dir)
    print(json.dumps(dict(output=str(args.output_dir), rows=len(all_records), verification=verification)), flush=True)
    return 0

if __name__ == '__main__': raise SystemExit(main())
