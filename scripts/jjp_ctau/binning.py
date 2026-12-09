"""Signed cτ binning with an inclusive final endpoint."""
import numpy as np

def bin_indices(ctau, edges):
    edges = np.asarray(edges, float)
    if edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0):
        raise ValueError('Finite strictly increasing cτ edges required')
    values = np.asarray(ctau, float)
    indices = np.searchsorted(edges, values, side='right') - 1
    indices[values == edges[-1]] = len(edges)-2
    indices[~np.isfinite(values) | (values < edges[0]) | (values > edges[-1])] = -1
    return indices



def resolve_object_edges(objects, default_edges, overrides=()):
    """Validate independent object binning while preserving the shared default."""
    default_edges = np.asarray(default_edges, float)
    bin_indices(np.array([0.]), default_edges)
    result = {obj: default_edges.copy() for obj in objects}
    seen = set()
    for specification in overrides:
        obj, separator, values = specification.partition('=')
        if not separator or obj not in result or obj in seen:
            raise ValueError('Object edges require one OBJECT=comma-separated-edges override per requested object')
        edges = np.array([float(value) for value in values.split(',')], float)
        bin_indices(np.array([0.]), edges)
        result[obj] = edges
        seen.add(obj)
    return result
