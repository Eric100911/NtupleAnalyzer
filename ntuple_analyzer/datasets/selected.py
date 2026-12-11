"""Read scalar JJP selected-event columns without changing the event population."""

import numpy as np

from ntuple_analyzer.physics.jjp import FIELDS, OBJECTS, order_jpsi

_OBSERVABLES = tuple(f'{obj}_{field}' for obj in OBJECTS for field in FIELDS)
_JPSI_PT = ('Jpsi_1_pt', 'Jpsi_2_pt')


def _column_names(available, observables, extras, prefix):
    """Match the selected schema using all observable branches actually needed."""
    prefixes = ('sel_', '') if prefix is None else (prefix,)
    candidates = [{name: source + name for name in observables} for source in prefixes]
    names = max(candidates, key=lambda candidate: sum(name in available for name in candidate.values()))
    names.update({name: name for name in extras})
    missing = set(names.values()) - available
    if missing:
        raise ValueError(f'Missing selected columns: {sorted(missing)}')
    return names


def open_selected(path):
    """Use the synchronous local source and decoding for selected ROOT files."""
    import uproot
    from uproot.source.file import MemmapSource
    from uproot.source.futures import TrivialExecutor

    options = {"handler": MemmapSource} if "://" not in str(path) else {}
    return uproot.open(path, decompression_executor=TrivialExecutor(),
                       interpretation_executor=TrivialExecutor(), **options)


def load_selected(path, tree_name='selected', max_entries=None, jpsi_order='pt',
                  *, fields=None, columns=None, extra_columns=(), prefix=None):
    """Return selected arrays and read metadata.

    Use fields for one set of observables across all three objects, or columns
    for specific object/field pairs. Extra columns use their literal branch
    names. Ordering can read counterpart fields and pT internally. Only
    requested columns are returned.
    """
    if jpsi_order not in ('pt', 'stored'):
        raise ValueError('jpsi_order must be pt or stored')
    if fields is not None and columns is not None:
        raise ValueError('Specify either fields or columns')
    if columns is None:
        fields = FIELDS if fields is None else tuple(fields)
        columns = (f'{obj}_{field}' for obj in OBJECTS for field in fields)
    requested = tuple(dict.fromkeys(columns))
    unknown = set(requested) - set(_OBSERVABLES)
    if unknown:
        raise ValueError(f'Unknown JJP selected columns: {sorted(unknown)}')
    extras = tuple(dict.fromkeys(extra_columns))
    if set(extras).intersection(_OBSERVABLES):
        raise ValueError('Use columns or fields for JJP observables')
    if not requested and not extras:
        raise ValueError('Request at least one selected column')

    observables = list(requested)
    paired_fields = ()
    if jpsi_order == 'pt':
        paired_fields = tuple(dict.fromkeys(
            ('pt', *(name.split('_', 2)[2] for name in requested if name.startswith('Jpsi_')))
        ))
        observables = list(dict.fromkeys(
            (*requested, *(f'{obj}_{field}' for obj in OBJECTS[:2] for field in paired_fields))
        ))

    with open_selected(path) as root:
        tree = root[tree_name]
        names = _column_names(set(tree.keys()), observables, extras, prefix)
        if hasattr(tree, 'arrays'):
            read = tree.arrays(list(names.values()), entry_stop=max_entries, library='np')
            read = {branch: read[branch] for branch in names.values()}
        else:
            read = {
                branch: tree[branch].array(entry_stop=max_entries, library='np')
                for branch in names.values()
            }
        count = tree.num_entries

    data = {name: read[branch] for name, branch in names.items()}
    for name, values in data.items():
        kind = values.dtype.kind
        scalar_extra = name in extras and (
            kind in 'bSU' or (kind == 'O' and all(isinstance(x, (str, bytes)) for x in values))
        )
        if values.ndim != 1 or (kind not in 'fiu' and not scalar_extra):
            raise ValueError(
                f'Expected scalar selected column {names[name]}; raw vector candidates require upstream selection.'
            )

    nonfinite_pt = None
    if all(name in data for name in _JPSI_PT):
        nonfinite_pt = int((~np.isfinite(data[_JPSI_PT[0]]) | ~np.isfinite(data[_JPSI_PT[1]])).sum())
    ordered, swaps = order_jpsi(data, paired_fields) if jpsi_order == 'pt' else (data, 0)
    output = {name: ordered[name] for name in (*requested, *extras)}
    return output, {
        'tree_entries': count,
        'rows_read': len(next(iter(output.values()))),
        'branches': names,
        'jpsi_swaps': swaps,
        'jpsi_order': jpsi_order,
        'nonfinite_jpsi_pt_rows': nonfinite_pt,
    }


def load_mass_ctau_selected(path, tree_name, max_entries=None):
    """Read the legacy binned-mass input columns and provenance."""
    fields = ('mass', 'pt', 'ctau', 'ctauErr')
    data, metadata = load_selected(path, tree_name, max_entries, fields=fields)
    metadata.update(
        loaded_fields=list(fields),
        permutation='One pT permutation applied to mass, pt, ctau and ctauErr; unused momentum fields are not loaded',
    )
    return data, metadata
