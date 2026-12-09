"""Scalar selected-ntuple access and shared observable definitions."""
import numpy as np

OBJECTS = ('Jpsi_1', 'Jpsi_2', 'Phi')
FIELDS = ('mass', 'pt', 'px', 'py', 'pz', 'ctau', 'ctauErr')
LABELS = (r'Leading $J/\psi$', r'Subleading $J/\psi$', r'$\phi$')
SENTINELS = (-999999., -99999., -9999., -999., 999., 9999., 99999., 999999.)
WINDOWS = {
    'Jpsi_1': {'domain': [2.9, 3.3], 'signal': [3.05, 3.15], 'sidebands': [[2.9, 3.0], [3.2, 3.3]]},
    'Jpsi_2': {'domain': [2.9, 3.3], 'signal': [3.05, 3.15], 'sidebands': [[2.9, 3.0], [3.2, 3.3]]},
    'Phi': {'domain': [.99, 1.07], 'signal': [1.01, 1.03], 'sidebands': [[.99, 1.00], [1.04, 1.07]]},
}
VIEWS = {'main': (-.05, .10, .001), 'positive_extended': (-.05, .5, .005)}


def order_jpsi(data, fields=FIELDS):
    """Apply one stable pT permutation to every loaded object quantity."""
    if not (np.isfinite(data['Jpsi_1_pt']).all() and np.isfinite(data['Jpsi_2_pt']).all()):
        raise ValueError('Cannot pT-order nonfinite Jpsi pt; use stored order explicitly for diagnosis.')
    swap = data['Jpsi_2_pt'] > data['Jpsi_1_pt']
    ordered = {k: v.copy() for k, v in data.items()}
    for field in fields:
        a, b = f'Jpsi_1_{field}', f'Jpsi_2_{field}'
        ordered[a] = np.where(swap, data[b], data[a])
        ordered[b] = np.where(swap, data[a], data[b])
    return ordered, int(swap.sum())


def valid(values):
    return np.isfinite(values) & ~np.isin(values, SENTINELS)



def load_selected(path, tree_name='selected', max_entries=None, jpsi_order='pt'):
    import uproot
    from uproot.source.futures import TrivialExecutor

    with uproot.open(path, decompression_executor=TrivialExecutor(),
                     interpretation_executor=TrivialExecutor()) as root:
        tree = root[tree_name]
        prefix = 'sel_' if 'sel_Jpsi_1_ctau' in tree.keys() else ''
        names = {f'{obj}_{field}': f'{prefix}{obj}_{field}' for obj in OBJECTS for field in FIELDS}
        missing = set(names.values()) - set(tree.keys())
        if missing:
            raise ValueError(f'Missing selected columns: {sorted(missing)}')
        data = {key: tree[name].array(entry_stop=max_entries, library='np') for key, name in names.items()}
        if any(v.ndim != 1 or v.dtype.kind not in 'fiu' for v in data.values()):
            raise ValueError('Expected scalar selected rows; raw vector candidates require upstream selection.')
        count = tree.num_entries
    if jpsi_order not in ('pt', 'stored'):
        raise ValueError('jpsi_order must be pt or stored')
    ordered, swaps = order_jpsi(data) if jpsi_order == 'pt' else (data, 0)
    return ordered, {'tree_entries': count, 'rows_read': len(next(iter(data.values()))),
                     'branches': names, 'jpsi_swaps': swaps, 'jpsi_order': jpsi_order,
                     'nonfinite_jpsi_pt_rows': int((~np.isfinite(data['Jpsi_1_pt']) | ~np.isfinite(data['Jpsi_2_pt'])).sum())}



def load_mass_ctau_selected(path, tree_name, max_entries=None):
    # Synchronous executors avoid the documented threaded-read stall here.
    import uproot
    from uproot.source.futures import TrivialExecutor
    fields = ('mass', 'pt', 'ctau', 'ctauErr')
    with uproot.open(path, decompression_executor=TrivialExecutor(), interpretation_executor=TrivialExecutor()) as root:
        tree=root[tree_name]
        prefix='sel_' if 'sel_Jpsi_1_ctau' in tree.keys() else ''
        names={f'{obj}_{field}':f'{prefix}{obj}_{field}' for obj in OBJECTS for field in fields}
        arrays={name:tree[name].array(entry_stop=max_entries,library='np') for name in names.values()}
        data={key:arrays[name] for key,name in names.items()}
        entries=tree.num_entries
    if any(x.ndim!=1 or x.dtype.kind not in 'fiu' for x in data.values()):
        raise ValueError('Scalar selected rows required')
    data, swaps = order_jpsi(data, fields)
    return data,{'tree_entries':entries,'rows_read':len(data['Jpsi_1_pt']),'branches':names,'jpsi_swaps':swaps,'jpsi_order':'pt','loaded_fields':list(fields),'permutation':'One pT permutation applied to mass, pt, ctau and ctauErr; unused momentum fields are not loaded'}
