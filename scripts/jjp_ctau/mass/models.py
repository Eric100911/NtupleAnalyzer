"""Mass PDFs built from the established RooFit implementations."""
from scripts.jjp_ctau.io.selected_ntuple import WINDOWS


def mass_shapes(obj):
    import ROOT
    from scripts.kinematics import fit_splot
    lo, hi = WINDOWS[obj]['domain']
    mass = ROOT.RooRealVar('mass', 'mass [GeV]', lo, hi)
    keep = [mass]
    if obj == 'Phi':
        signal, sp = fit_splot.build_phi_signal(mass)
        background, bp = fit_splot.build_phi_background(mass)
        keep.extend(list(sp.values()) + list(bp.values()))
        model_name = 'Voigtian (natural width fixed 0.004249 GeV) + threshold power law times exponential'
    else:
        specs = {'mean': (3.096,3.05,3.15), 'sigma': (.025,.003,.08),
                 'alpha_l': (1.5,.1,10.), 'n_l': (5.,), 'alpha_r': (1.5,.1,10.), 'n_r': (5.,)}
        params = {key: (ROOT.RooRealVar('jpsi_'+key, 'jpsi_'+key, *spec) if len(spec)>1 else
                         ROOT.RooConstVar('jpsi_'+key, 'jpsi_'+key, *spec)) for key,spec in specs.items()}
        keep.extend(params.values())
        signal = fit_splot.build_jpsi_signal(mass, obj, params, keep)
        background = fit_splot.build_jpsi_background_model(mass, obj, 'exponential', keep)
        model_name = 'Double-sided Crystal Ball (nL=nR fixed 5) + exponential'
    keep.extend([signal, background])
    return mass, signal, background, keep, model_name
