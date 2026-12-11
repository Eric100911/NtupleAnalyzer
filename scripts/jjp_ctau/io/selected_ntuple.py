"""Compatibility imports for scalar selected events and JJP definitions."""

from ntuple_analyzer.datasets.selected import load_mass_ctau_selected, load_selected
from ntuple_analyzer.physics.jjp import FIELDS, OBJECTS, SENTINELS, WINDOWS, order_jpsi, valid

LABELS = (r'Leading $J/\psi$', r'Subleading $J/\psi$', r'$\phi$')
VIEWS = {'main': (-.05, .10, .001), 'positive_extended': (-.05, .5, .005)}
