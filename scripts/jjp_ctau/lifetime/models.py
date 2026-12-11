"""Compatibility import for the shared mass-lifetime numerical module."""

from ntuple_analyzer.mass_lifetime import lifetime as _implementation

# Keep public and private historical imports available to existing analyses.
globals().update({name: value for name, value in vars(_implementation).items()
                  if not name.startswith('__')})
