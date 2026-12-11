#!/usr/bin/env python3
"""Plot saved shared-shape Phi mass fits in selected signed-lifetime categories.

No fit is performed. Component predictions are exact saved-PDF bin integrals.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import json
from pathlib import Path
import sys
import numpy as np
REPO=Path(__file__).resolve().parents[3]
from ntuple_analyzer.mass_lifetime.gof import conditional_mass_gof, poisson_deviance_residual


def select_central_bins(edges, lower=-.01, upper=.01):
    edges=np.asarray(edges,float)
    return np.flatnonzero((edges[:-1]>=lower-1e-12)&(edges[1:]<=upper+1e-12)).tolist()


def _workspace_probabilities(input_dir, mass_edges, first_bin):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    root=ROOT.TFile.Open(str(input_dir/'mass_fit.root'))
    if not root or root.IsZombie():raise ValueError('Saved mass workspace unavailable')
    workspace=root.Get('workspace');mass=workspace.var('mass')
    model=workspace.pdf(f'mass_bin{first_bin:03d}')
    signal,background=model.pdfList().at(0),model.pdfList().at(1)
    norm=ROOT.RooArgSet(mass)
    probabilities=[]
    for pdf in (signal,background):
        probs=[]
        for j,(lo,hi) in enumerate(zip(mass_edges[:-1],mass_edges[1:])):
            label=f'projection_cell_{j}';mass.setRange(label,float(lo),float(hi))
            integral=pdf.createIntegral(norm,ROOT.RooFit.NormSet(norm),ROOT.RooFit.Range(label))
            probs.append(float(integral.getVal()))
        probabilities.append(np.array(probs))
    root.Close()
    return probabilities


def load_projections(input_dir, *, bin_indices=None):
    """Read saved mass probabilities, with workspace support for older products."""
    input_dir=Path(input_dir)
    summary=json.loads((input_dir/'yields.json').read_text())
    mass_edges=np.asarray(summary['gof']['mass_edges_GeV'],float)
    selected=select_central_bins(summary['edges_cm']) if bin_indices is None else bin_indices
    gof = summary['gof']
    selected = [i for i in selected if not summary['bins'][i].get('empty_bin', False)]
    if not selected:
        raise ValueError('No fitted categories in the requested projection range')
    if 'signal_mass_probabilities' in gof:
        probabilities = [np.asarray(gof[key]) for key in
                         ('signal_mass_probabilities', 'background_mass_probabilities')]
    else:
        probabilities = _workspace_probabilities(input_dir, mass_edges, selected[0])
    parameters={record['name']:record for record in summary['fit']['parameters']}
    full_order=summary['fit']['full_parameter_order'];full_cov=np.asarray(summary['fit']['full_covariance'])
    rows=[]
    for i in selected:
        label=f'bin{i:03d}';record=summary['bins'][i]
        observed=np.asarray(gof['observed'][i])
        assert observed.sum()==record['count']
        signal_expected=summary['signal_yields'][i]*probabilities[0]
        background_expected=summary['background_yields'][i]*probabilities[1]
        expected=signal_expected+background_expected
        np.testing.assert_allclose(expected,gof['expected'][i],rtol=1e-9,atol=1e-8)
        isig,ibkg=(full_order.index(prefix+label) for prefix in ('Nsig_','Nbkg_'))
        corr=float(full_cov[isig,ibkg]/np.sqrt(full_cov[isig,isig]*full_cov[ibkg,ibkg]))
        rows.append({'bin_index':i,'label':label,'ctau_range_cm':[record['low_cm'],record['high_cm']],
            'observed':observed.tolist(),'expected':expected.tolist(),
            'signal_expected':signal_expected.tolist(),'background_expected':background_expected.tolist(),
            'signal_yield':record['signal_yield'],'signal_error':record['signal_error'],
            'background_yield':record['background_yield'],'background_error':parameters['Nbkg_'+label]['error'],
            'signal_background_correlation':corr,'candidates':record['count'],
            'gof':conditional_mass_gof(observed,expected)})
    return {'input_dir':str(input_dir.resolve()),'mass_edges_GeV':mass_edges.tolist(),
            'signal_mass_probability_sum':float(probabilities[0].sum()),
            'background_mass_probability_sum':float(probabilities[1].sum()),
            'shared_mass_shape_parameters':[record for record in summary['fit']['parameters'] if not record['name'].startswith(('Nsig_','Nbkg_'))],
            'global_mass_gof':{key:value for key,value in summary['gof'].items() if key not in ('observed','expected','mass_edges_GeV',
                    'signal_mass_probabilities','background_mass_probabilities')},
            'fit_status':summary['fit']['status'],'covQual':summary['fit']['covQual'],
            'shape_at_boundary':summary['fit']['shape_at_boundary'],'projections':rows}


def render_projections(payload, output_dir, caption='Work In Progress'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    output_dir=Path(output_dir);output_dir.mkdir(parents=True,exist_ok=False)
    edges=np.asarray(payload['mass_edges_GeV']);centers=(edges[:-1]+edges[1:])/2
    gallery=[]
    def panel(ax,res,row,*,compact=False):
        observed=np.asarray(row['observed']);expected=np.asarray(row['expected'])
        ax.errorbar(centers,observed,yerr=np.sqrt(observed),fmt='o',ms=2.7 if compact else 3.5,color='black',label='Data')
        ax.stairs(expected,edges,color='#0072B2',lw=1.6,label='Total shared mass model')
        ax.stairs(row['background_expected'],edges,color='#D55E00',ls='--',lw=1.5,label=rf'Background: $N_b={row["background_yield"]:.1f}\pm{row["background_error"]:.1f}$')
        ax.stairs(row['signal_expected'],edges,color='#009E73',ls=':',lw=1.7,label=rf'Signal: $N_s={row["signal_yield"]:.1f}\pm{row["signal_error"]:.1f}$')
        ax.set_ylim(0,max(observed.max(),expected.max())*(1.7 if compact else 1.45))
        ax.set_xlim(edges[0],edges[-1]);ax.set_yscale('linear')
        ax.set_ylabel(f'Candidates / {(edges[1]-edges[0])*1000:g} MeV',fontsize=10 if compact else 15)
        gof=row['gof'];lo,hi=row['ctau_range_cm']
        ax.set_title(rf'$c\tau\in[{lo:g},{hi:g})$ cm',fontsize=12 if compact else 16,pad=27 if not compact else 11)
        ax.text(.98,.96,rf'$\chi^2$/ndof = {gof["pearson_chi2_expected_ge_5"]:.1f}/{gof["conditional_ndof"]}',transform=ax.transAxes,ha='right',va='top',fontsize=10 if compact else 13)
        ax.legend(loc='upper right',bbox_to_anchor=(1,.88),fontsize=7.5 if compact else 10)
        if not compact:hep.cms.label(caption,data=True,ax=ax,loc=0,fontsize=13,rlabel='')
        residual=poisson_deviance_residual(observed,expected)
        res.plot(centers,np.where(np.isfinite(residual),residual,np.nan),'o',ms=2.5,color='black')
        res.axhline(0,color='.5',lw=.8);res.set_yscale('linear')
        res.set_ylabel('Deviance\nresidual',fontsize=9 if compact else 12)
        res.set_xlabel(r'$m(K^+K^-)$ [GeV]',fontsize=11 if compact else 15)
        ax.tick_params(labelsize=9 if compact else 12);res.tick_params(labelsize=9 if compact else 11)
    # Render the most striking central bin first so it can be reviewed promptly.
    rows=sorted(payload['projections'],key=lambda row:(row['ctau_range_cm'][0]!=0,row['bin_index']))
    for row in rows:
        fig,(ax,res)=plt.subplots(2,1,figsize=(9,8),sharex=True,gridspec_kw={'height_ratios':[3,1]})
        panel(ax,res,row)
        fig.subplots_adjust(left=.14,right=.97,bottom=.12,top=.82,hspace=.08)
        fig.text(.14,.955,'φ mass projection; globally shared mass shapes',fontsize=14)
        fig.text(.14,.025,'Conditional mass GOF; shared shape fixed. Errors: marginal Hessian yield errors.',fontsize=9)
        name=f'Phi_mass_{row["label"]}'
        for ext in ('png','pdf'):fig.savefig(output_dir/f'{name}.{ext}',dpi=155)
        plt.close(fig);gallery.append(name)
        print('Saved '+str(output_dir/f'{name}.png'),flush=True)
    n=len(payload['projections']);cols=4 if n>=4 else n;rows_count=int(np.ceil(n/cols))
    fig=plt.figure(figsize=(6*cols,5.5*rows_count));outer=fig.add_gridspec(rows_count,cols,left=.055,right=.99,bottom=.07,top=.89,hspace=.42,wspace=.28)
    for row,cell in zip(payload['projections'],outer):
        inner=cell.subgridspec(2,1,height_ratios=[3,1],hspace=.07)
        ax=fig.add_subplot(inner[0]);res=fig.add_subplot(inner[1],sharex=ax)
        panel(ax,res,row,compact=True);plt.setp(ax.get_xticklabels(),visible=False)
    fig.text(.06,.975,'φ central lifetime bins: data and saved shared mass fit',fontsize=21)
    fig.text(.06,.935,'Conditional per-category diagnostics; shared shape values fixed; all yields and components from the simultaneous fit.',fontsize=15)
    name='Phi_central_mass_overview'
    for ext in ('png','pdf'):fig.savefig(output_dir/f'{name}.{ext}',dpi=145)
    plt.close(fig);gallery.append(name)
    payload['figures']=gallery
    (output_dir/'mass_projections.json').write_text(json.dumps(payload,indent=2,allow_nan=False)+'\n')
    lines=['# Phi mass spectra in central lifetime bins','','The saved simultaneous mass fit shares its signal/background shape parameters across all lifetime categories. Each projection uses its own fitted signal/background yields, with exact PDF integrals over the mass cells. Poisson errors describe observed candidate counts. The displayed component yields have marginal Hessian errors from the complete shared-shape fit.','','The per-category Pearson diagnostic uses expected mass-cell counts at least five and conditional ndof = number of retained cells minus two category yields, treating the shared shape values as fixed. It is not an independent category refit or a decomposition of global ndof. The residuals are signed Poisson-deviance residuals on linear axes.','','| cτ range [cm] | Candidates | Nsig ± error | Nbkg ± error | corr(Nsig,Nbkg) | Conditional mass χ²/ndof |','|---|---:|---:|---:|---:|---:|']
    for row in payload['projections']:
        a,b=row['ctau_range_cm'];gof=row['gof']
        lines.append(f'| [{a:g},{b:g}) | {row["candidates"]} | {row["signal_yield"]:.2f} ± {row["signal_error"]:.2f} | {row["background_yield"]:.2f} ± {row["background_error"]:.2f} | {row["signal_background_correlation"]:.3f} | {gof["pearson_chi2_expected_ge_5"]:.2f}/{gof["conditional_ndof"]} |')
    lines+=['','[Numerical projections and diagnostics](mass_projections.json)','','## Figure gallery','']
    for name in [gallery[-1],*gallery[:-1]]:lines.extend([f'![{name}]({name}.png)',f'[PDF]({name}.pdf)',''])
    (output_dir/'README.md').write_text('\n'.join(lines))
    return gallery


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,required=True,help='Object directory containing yields.json and, for older products, mass_fit.root')
    parser.add_argument('--output-dir',type=Path,required=True)
    args=parse_options(parser, argv)
    payload=load_projections(args.input_dir)
    render_projections(payload,args.output_dir)
    return 0

if __name__=='__main__':raise SystemExit(main())
