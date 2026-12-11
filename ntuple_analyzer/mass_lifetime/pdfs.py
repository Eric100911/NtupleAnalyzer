"""Reusable JJP mass and lifetime PDF builders."""

from collections import OrderedDict
import math

from ntuple_analyzer.physics.jjp import WINDOWS


def build_jjp_mass_components(observables, prefix="", shape_config=None, shared_parameters=None):
    """Build the normalized eight-category JJP mass model on caller observables."""
    import ROOT

    cfg = dict(shape_config or {})
    allowed = {"values", "fixed", "jpsi_background"}
    if set(cfg) - allowed:
        raise ValueError(f"Unknown mass-shape options: {sorted(set(cfg) - allowed)}")
    masses = list(observables.values()) if hasattr(observables, "values") else list(observables)
    if len(masses) != 3:
        raise ValueError("Three shared mass observables are required")
    parameters = {} if shared_parameters is None else shared_parameters
    keep = list(masses)
    specs = {
        "jpsi_alpha_l": (1.5, .1, 10.), "jpsi_n_l": (5.,),
        "jpsi_alpha_r": (1.5, .1, 10.), "jpsi_n_r": (5.,),
        "jpsi1_mean": (3.096, 3.05, 3.15), "jpsi2_mean": (3.096, 3.05, 3.15),
        "jpsi1_sigma": (.025, .003, .08), "jpsi2_sigma": (.025, .003, .08),
        "phi_mean": (1.019, 1.010, 1.028), "phi_width": (.004249,),
        "phi_sigma": (.002, .0002, .005), "phi_bkg_thr": (.987354,),
        "phi_bkg_p": (.8, -8., 8.), "phi_bkg_a1": (10., -200., 200.),
    }
    background = cfg.get("jpsi_background", "exponential")
    if background == "exponential":
        specs.update({f"jpsi{i}_bkg_slope": (-2., -50., 50.) for i in (1, 2)})
    elif background in ("chebychev1", "chebychev2"):
        specs.update({f"jpsi{i}_bkg_c{j}": (0., -1., 1.)
                      for i in (1, 2) for j in range(1 if background == "chebychev1" else 2)})
    else:
        raise ValueError(f"Unsupported J/psi background: {background}")
    values, fixed = cfg.get("values", {}), set(cfg.get("fixed", []))
    if (set(values) | fixed) - set(specs):
        raise ValueError("Unknown mass-shape parameter")
    for key, spec in specs.items():
        if key not in parameters:
            name = prefix + key
            initial = float(values.get(key, spec[0]))
            if len(spec) == 1:
                parameters[key] = ROOT.RooConstVar(name, name, initial)
            else:
                if not spec[1] <= initial <= spec[2]:
                    raise ValueError(f"Initial {key} outside bounds")
                parameters[key] = ROOT.RooRealVar(name, name, initial, spec[1], spec[2])
                parameters[key].setConstant(key in fixed)
        keep.append(parameters[key])
    signals, backgrounds = [], []
    for index, mass in enumerate(masses[:2], 1):
        params = parameters
        name = prefix + f"jpsi{index}_signal"
        signals.append(ROOT.RooCrystalBall(name, name, mass, params[f"jpsi{index}_mean"],
            params[f"jpsi{index}_sigma"], params["jpsi_alpha_l"], params["jpsi_n_l"],
            params["jpsi_alpha_r"], params["jpsi_n_r"]))
        name = prefix + f"jpsi{index}_background"
        if background == "exponential":
            backgrounds.append(ROOT.RooExponential(name, name, mass, params[f"jpsi{index}_bkg_slope"]))
        else:
            order = 1 if background == "chebychev1" else 2
            args = ROOT.RooArgList(*[params[f"jpsi{index}_bkg_c{j}"] for j in range(order)])
            backgrounds.append(ROOT.RooChebychev(name, name, mass, args))
    name = prefix + "phi_signal"
    signals.append(ROOT.RooVoigtian(name, name, masses[2], parameters["phi_mean"],
                                    parameters["phi_width"], parameters["phi_sigma"]))
    name = prefix + "phi_background"
    backgrounds.append(ROOT.RooGenericPdf(name, name, "pow(@0-@1,@2)*exp(@3*(@0-@1))",
        ROOT.RooArgList(masses[2], parameters["phi_bkg_thr"], parameters["phi_bkg_p"],
                        parameters["phi_bkg_a1"])))
    keep.extend(signals + backgrounds)
    components = OrderedDict()
    for category in ("sss", "ssb", "sbs", "bss", "sbb", "bsb", "bbs", "bbb"):
        name = prefix + "pdf_" + category
        components[category] = ROOT.RooProdPdf(name, name, ROOT.RooArgSet(*[
            signals[index] if letter == "s" else backgrounds[index]
            for index, letter in enumerate(category)]))
    keep.extend(components.values())
    return {"components": components, "parameters": parameters, "keep": keep}


ROLE_FIELDS = ("mean", "sigma", "tau", "comb_mean", "comb_sigma", "comb_tau",
               "comb_prompt_fraction", "fake_mean", "fake_sigma", "fake_tau", "fake_positive_fraction")
POSITIVE_FIELDS = ("sigma", "sigma2", "tau", "comb_sigma", "comb_tau", "fake_sigma", "fake_tau")
FRACTION_FIELDS = ("fraction", "comb_prompt_fraction", "fake_positive_fraction")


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


def _parameter(name, value, calibration, keep, constraints, constraint_specs):
    import ROOT

    spec = calibration.get("parameters", {}).get(name, {})
    value = float(spec.get("value", value))
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite {name}")
    field = name.split("_", 1)[1]
    if field in POSITIVE_FIELDS and value <= 0:
        raise ValueError(f"Invalid positive parameter {name}")
    if field in FRACTION_FIELDS and not 0 <= value <= 1:
        raise ValueError(f"Invalid fraction parameter {name}")
    free = spec.get("fixed") is False or "constraint_sigma" in spec
    if free:
        if "min" not in spec or "max" not in spec:
            raise ValueError(f"Floating/constrained {name} requires explicit min/max")
        low, high = float(spec["min"]), float(spec["max"])
        if not low < value < high:
            raise ValueError(f"Initial {name} must be strictly within bounds")
        if field in POSITIVE_FIELDS and low <= 0:
            raise ValueError(f"Floating positive {name} requires strictly positive lower bound")
        if field in FRACTION_FIELDS and (low < 0 or high > 1):
            raise ValueError(f"Floating fraction {name} bounds must be within [0,1]")
        var = ROOT.RooRealVar(name, name, value, low, high)
    else:
        var = ROOT.RooRealVar(name, name, value)
        var.setConstant(True)
    keep.append(var)
    if "constraint_sigma" in spec:
        sigma = float(spec["constraint_sigma"])
        if not math.isfinite(sigma) or sigma <= 0:
            raise ValueError(f"Constraint uncertainty for {name} must be positive")
        center = ROOT.RooConstVar(name + "_constraint_center", "", value)
        width = ROOT.RooConstVar(name + "_constraint_width", "", sigma)
        pdf = ROOT.RooGaussian(name + "_constraint", "", var, center, width)
        constraints.append(pdf)
        constraint_specs.append({"parameter": name, "center": value, "sigma": sigma,
                                 "provenance": spec.get("provenance", calibration["provenance"])})
        keep.extend([center, width, pdf])
    return var


def build_lifetime_pdfs(obs, obj, calibration, parameters, keep, constraints, constraint_specs):
    import ROOT

    fields = calibration["lifetime"][obj]
    p = {}
    for key, value in fields.items():
        if key not in set(ROLE_FIELDS) | {"sigma2", "fraction"}:
            continue
        name = obj + "_" + key
        p[key] = _parameter(name, value, calibration, keep, constraints, constraint_specs)
        parameters[name] = p[key]
    def gaussian(name, mean, sigma):
        pdf = ROOT.RooGaussian(obj + "_" + name, "", obs, mean, sigma)
        keep.append(pdf)
        return pdf
    prompt = gaussian("prompt_core", p["mean"], p["sigma"])
    if calibration["prompt_model"] == "double_gaussian":
        tail = gaussian("prompt_tail", p["mean"], p["sigma2"])
        prompt = ROOT.RooAddPdf(obj + "_prompt", "", ROOT.RooArgList(prompt, tail), ROOT.RooArgList(p["fraction"]))
        keep.append(prompt)
    def decay(name, mean, sigma, tau, side=ROOT.RooDecay.SingleSided):
        resolution = ROOT.RooGaussModel(obj + "_" + name + "_resolution", "", obs, mean, sigma)
        pdf = ROOT.RooDecay(obj + "_" + name, "", obs, tau, resolution, side)
        keep.extend([resolution, pdf])
        return pdf
    nonprompt = decay("nonprompt_core", p["mean"], p["sigma"], p["tau"])
    if calibration["prompt_model"] == "double_gaussian":
        tail = decay("nonprompt_tail", p["mean"], p["sigma2"], p["tau"])
        nonprompt = ROOT.RooAddPdf(obj + "_nonprompt", "", ROOT.RooArgList(nonprompt, tail), ROOT.RooArgList(p["fraction"]))
        keep.append(nonprompt)
    comb_prompt = gaussian("comb_prompt", p["comb_mean"], p["comb_sigma"])
    comb_nonprompt = decay("comb_nonprompt", p["comb_mean"], p["comb_sigma"], p["comb_tau"])
    genuine = ROOT.RooAddPdf(obj + "_genuine_comb", "", ROOT.RooArgList(comb_prompt, comb_nonprompt),
                            ROOT.RooArgList(p["comb_prompt_fraction"]))
    fake_pos = decay("fake_positive", p["fake_mean"], p["fake_sigma"], p["fake_tau"])
    fake_neg = decay("fake_negative", p["fake_mean"], p["fake_sigma"], p["fake_tau"], ROOT.RooDecay.Flipped)
    fake = ROOT.RooAddPdf(obj + "_fake", "", ROOT.RooArgList(fake_pos, fake_neg), ROOT.RooArgList(p["fake_positive_fraction"]))
    keep.extend([genuine, fake])
    return {"P": prompt, "N": nonprompt, "genuine_comb": genuine, "fake": fake}
