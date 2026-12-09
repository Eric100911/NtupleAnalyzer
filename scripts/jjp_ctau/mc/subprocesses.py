#!/usr/bin/env python3
"""Raw six-subprocess selected-MC ctau fits and common-kinematics comparisons.

Run with LCG 109a. Selected MC is a nominal reference, not prompt truth.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import datetime
import json
from pathlib import Path
import sys
import numpy as np

REPO = Path(__file__).resolve().parents[3]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
from scripts.jjp_ctau.studies.raw import order_jpsi, valid
from scripts.jjp_ctau.mc.phi import rapidity
from scripts.jjp_ctau.lifetime.models import fit_binned_gaussian, integrate_model
from scripts.jjp_ctau.plotting.density import (
    count_density, poisson_deviance_residual, render_phi_density_maps,
)

CLASSES = ('TPS','DPS_1','DPS_2_CS','DPS_2_G','SPS_CS','SPS_G')
OBJECTS = ('Jpsi_1','Jpsi_2','Phi')
LABELS = {'Jpsi_1':r'Leading $J/\psi$', 'Jpsi_2':r'Subleading $J/\psi$', 'Phi':r'$\phi$'}
CTAU_EDGES = np.array([-.05,-.03,-.02,-.015,-.01,-.0075,-.005,-.003,-.002,-.001,-.0005,0,.0005,.001,.002,.003,.005,.0075,.01,.015,.02,.03,.05,.075,.10,.15,.20,.30,.50])
PHI_DISPLAY_EDGES = np.array([-.05,-.03,-.02,-.015,-.01,-.0075,-.005,-.0025,0,.0025,.005,.0075,.01,.015,.02,.03,.05,.075,.10,.15,.20,.30,.50])
PT_EDGES = np.array([0.,10.,20.,40.,np.inf])
Y_EDGES = np.array([0.,.8,1.6,2.4,np.inf])
COLORS = dict(zip(CLASSES, ('#0072B2','#E69F00','#009E73','#CC79A7','#D55E00','#56B4E9')))


def clean_json(value):
    if isinstance(value, dict):
        return {str(k):clean_json(v) for k,v in value.items()}
    if isinstance(value, (list,tuple,np.ndarray)):
        return [clean_json(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float,np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def load_selected(path, jpsi_order='pt'):
    """Read all 21 selected scalars once with synchronous uproot executors."""
    import uproot
    from uproot.source.futures import TrivialExecutor
    keys=[f'{obj}_{field}' for obj in OBJECTS for field in ('mass','pt','px','py','pz','ctau','ctauErr')]
    with uproot.open(path,decompression_executor=TrivialExecutor(),interpretation_executor=TrivialExecutor()) as root:
        tree=root['selected']
        branches={key:'sel_'+key for key in keys}
        raw=tree.arrays(list(branches.values()),library='np')
        arrays={key:raw[branch] for key,branch in branches.items()}
        entries=tree.num_entries
    if any(value.ndim!=1 for value in arrays.values()):raise ValueError('Scalar selected rows required')
    if jpsi_order!='pt':raise ValueError('MC comparison requires joint pT ordering')
    ordered,swaps=order_jpsi(arrays)
    return ordered,{'tree_entries':entries,'rows_read':entries,'branches':branches,'jpsi_swaps':swaps,'jpsi_order':'pt','read_executor':'synchronous uproot TrivialExecutor, all 21 branches in one arrays call'}


def object_arrays(arrays, obj):
    out = {field:np.asarray(arrays[f'{obj}_{field}'],float) for field in ('mass','pt','px','py','pz','ctau','ctauErr')}
    out['y'] = rapidity(out['px'],out['py'],out['pz'],out['mass'])
    return out


def common_masks(data):
    """Partition finite physical kinematics with final infinite bins included."""
    pt,y = data['pt'],np.abs(data['y'])
    return {(i,j): np.isfinite(pt)&np.isfinite(y)&(pt>=a)&(pt<b)&(y>=c)&(y<d)
            for i,(a,b) in enumerate(zip(PT_EDGES[:-1],PT_EDGES[1:]))
            for j,(c,d) in enumerate(zip(Y_EDGES[:-1],Y_EDGES[1:]))}


def population(data, mask=None):
    if mask is None: mask=np.ones(len(data['ctau']),bool)
    values=data['ctau'][mask];good=valid(values);errors=data['ctauErr'][mask]
    in_fit=good&(values>=CTAU_EDGES[0])&(values<=CTAU_EDGES[-1])
    finite_values=values[good]
    return {'selected_rows':int(mask.sum()),'valid_ctau':int(good.sum()),
            'invalid_ctau':int((~good).sum()),'negative_ctau':int((good&(values<0)).sum()),
            'fit_domain_rows':int(in_fit.sum()),'below_fit_domain':int((good&(values<CTAU_EDGES[0])).sum()),
            'above_fit_domain':int((good&(values>CTAU_EDGES[-1])).sum()),
            'main_display_rows':int((good&(values>=-.05)&(values<=.10)).sum()),
            'main_display_below':int((good&(values<-.05)).sum()),'main_display_above':int((good&(values>.10)).sum()),
            'ctau_error_invalid_nonpositive_audit_only':int((~valid(errors)|(errors<=0)).sum()),
            'ctau_quantiles_16_50_84_cm':np.quantile(finite_values,[.16,.5,.84]).tolist() if len(finite_values) else [],
            'fit_counts':np.histogram(values[good],CTAU_EDGES)[0].tolist()}



def configure_plotting():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    return plt,hep


def save(fig,path,plt):
    for ext in ('png','pdf'):fig.savefig(path.with_suffix('.'+ext),dpi=145)
    plt.close(fig)


def cms(ax,hep):
    hep.cms.label('Work In Progress',data=False,ax=ax,loc=0,rlabel='',fontsize=12)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--reuse-results',type=Path,help='Reuse saved numerical fits for display-only regeneration')
    args=parse_options(parser, argv)
    manifest=json.loads(args.manifest.read_text())
    reused=json.loads(args.reuse_results.read_text()) if args.reuse_results else None
    if set(manifest)!=set(CLASSES):raise ValueError('Require all six classes from one selected campaign')
    if args.output_dir.exists():raise FileExistsError('Use a fresh output directory')
    args.output_dir.mkdir(parents=True)
    plt,hep=configure_plotting()
    samples={};sources={};fits={};summaries={}
    for sample in CLASSES:
        path=Path(manifest[sample]);arrays,meta=load_selected(path,jpsi_order='pt')
        sources[sample]={'path':str(path.resolve()),'bytes':path.stat().st_size,'mtime_ns':path.stat().st_mtime_ns,**meta}
        if reused and any(sources[sample][key]!=reused['sources'][sample][key] for key in ('path','bytes','mtime_ns')):raise ValueError('Reused fit input provenance changed')
        samples[sample]={obj:object_arrays(arrays,obj) for obj in OBJECTS}
        fits[sample]={};summaries[sample]={}
        for obj,data in samples[sample].items():
            summary=population(data);summary['common_bins']={}
            summary['raw_histograms']={}
            for name,edges in [('main',np.linspace(-.05,.10,61 if obj=='Phi' else 151)),('extended',np.linspace(-.05,.50,111)),('pt',np.linspace(0,80,81)),('y',np.linspace(-4,4,81)),('abs_y',np.linspace(0,4,41))]:
                values=data['ctau'] if name in ('main','extended') else np.abs(data['y']) if name=='abs_y' else data[name]
                good=valid(values) if name in ('main','extended') else np.isfinite(values)
                summary['raw_histograms'][name]={'edges':edges.tolist(),'counts':np.histogram(values[good],edges)[0].tolist(),'below':int((good&(values<edges[0])).sum()),'above':int((good&(values>edges[-1])).sum()),'invalid':int((~good).sum())}
            display_edges=PHI_DISPLAY_EDGES if obj=='Phi' else CTAU_EDGES
            summary['gaussian_display_histogram']={'edges_cm':display_edges.tolist(),'counts':np.histogram(data['ctau'][valid(data['ctau'])],display_edges)[0].tolist(),'fit_bins_unchanged':True}
            for (i,j),mask in common_masks(data).items():summary['common_bins'][f'pt{i}_absy{j}']=population(data,mask)
            occupied=sum(row['selected_rows'] for row in summary['common_bins'].values())
            summary['kinematics_outside_common_bins']=len(data['ctau'])-occupied
            summaries[sample][obj]=summary
            counts=np.asarray(summary['fit_counts'],float)
            fits[sample][obj]=reused['fits'][sample][obj] if reused else {str(n):fit_binned_gaussian(counts,CTAU_EDGES,n_gauss=n,domain=(float(CTAU_EDGES[0]),float(CTAU_EDGES[-1]))) for n in (1,2)}
            for fit in fits[sample][obj].values():
                fit['n_pooled_bins']=len(fit['pooled_bin_ranges'])
                fit['n_float_parameters']=3 if fit['model']=='gaussian' else 5
                fit['pooled_edges_cm']=[[float(CTAU_EDGES[a]),float(CTAU_EDGES[b])] for a,b in fit['pooled_bin_ranges']]
                fit['poor_gof_p_lt_0_01']=fit.get('pvalue') is not None and fit['pvalue']<.01
            print(f'[fit] {sample} {obj}: {summary["selected_rows"]} selected, {summary["fit_domain_rows"]} in fit domain',flush=True)
    gallery=[]
    # All 1D displays divide counts and Poisson errors by actual bin width.
    # Fit bins are unchanged; Phi display bins are coarsened independently.
    for obj in OBJECTS:
        fig,axs=plt.subplots(1,2,figsize=(16,6))
        for ax,(lo,hi,width) in zip(axs,((-.05,.10,.0025 if obj=='Phi' else .001),(-.05,.50,.005))):
            edges=np.linspace(lo,hi,int(round((hi-lo)/width))+1)
            for sample in CLASSES:
                values=samples[sample][obj]['ctau'];values=values[valid(values)]
                density,error=count_density(np.histogram(values,edges)[0],edges)
                ax.stairs(density,edges,color=COLORS[sample],label=f'{sample}: N={len(values)}')
                ax.errorbar((edges[:-1]+edges[1:])/2,density,yerr=error,fmt='none',color=COLORS[sample],lw=.6,alpha=.5)
            ax.set_yscale('log');ax.set_ylim(bottom=.6/width);ax.set_xlabel(r'Stored signed $c\tau$ [cm]');ax.set_ylabel(r'Raw MC density [cm$^{-1}$]');cms(ax,hep)
        axs[0].legend(fontsize=10);fig.text(.09,.96,LABELS[obj]+'; nominal selected MC',fontsize=15)
        fig.subplots_adjust(left=.08,right=.98,bottom=.15,top=.84,wspace=.23)
        name=f'{obj}_raw_ctau';save(fig,args.output_dir/name,plt);gallery.append((name,f'{LABELS[obj]} raw MC signed ctau, inclusive and extended views'))
        # One figure per class/object shows counts, both fitted predictions, and residuals.
        for sample in CLASSES:
            fig,(ax,res)=plt.subplots(2,1,figsize=(10,8),sharex=True,gridspec_kw={'height_ratios':[3,1]})
            fit_counts=np.asarray(summaries[sample][obj]['fit_counts']);center=(CTAU_EDGES[:-1]+CTAU_EDGES[1:])/2
            display_edges=PHI_DISPLAY_EDGES if obj=='Phi' else CTAU_EDGES
            values=samples[sample][obj]['ctau'];counts=np.histogram(values[valid(values)],display_edges)[0]
            density,error=count_density(counts,display_edges);display_center=(display_edges[:-1]+display_edges[1:])/2
            ax.errorbar(display_center,density,yerr=error,fmt='o',color='black',ms=3,label='Unweighted selected MC')
            for n,color in ((1,'#0072B2'),(2,'#D55E00')):
                fit=fits[sample][obj][str(n)];prediction=np.asarray(fit['predictions'],float)
                label=f'{n} Gaussian: '+rf'$\chi^2$/ndof={fit["chi2"]:.1f}/{fit["ndof"]}' if fit.get('chi2') is not None else f'{n} Gaussian: unavailable GOF'
                label += " [numerical "+fit["status"]+"]"
                if fit["poor_gof_p_lt_0_01"]:label += "; poor GOF"
                display_prediction=fit['params']['norm']*integrate_model(display_edges,fit['model'],fit['params'],fit['domain_cm']) if obj=='Phi' else prediction
                ax.stairs(display_prediction/np.diff(display_edges),display_edges,color=color,label=label)
                residual=poisson_deviance_residual(fit_counts,prediction)
                infinite=~np.isfinite(residual)
                fit['unpooled_poisson_deviance_residuals']=clean_json(residual)
                fit['zero_expected_positive_observed_bins']=np.flatnonzero(infinite).tolist()
                res.plot(center,np.where(infinite,np.nan,residual),'o',ms=3,color=color,label=f'{n} Gaussian')
                if infinite.any():res.text(1.,1.04,f'{n}G: {int(infinite.sum())} infinite residuals (positive N, zero expectation)',transform=res.transAxes,ha='right',fontsize=9,color=color)
            ax.set_ylim(.75,max(2,float(density.max())*3));ax.set_yscale('log');ax.set_ylabel(r'Raw MC density [cm$^{-1}$]',fontsize=16);ax.tick_params(labelsize=13);cms(ax,hep);ax.legend(fontsize=11)
            res.axhline(0,color='gray',lw=.8);res.set_yscale('linear');res.set_ylabel('Poisson deviance\nresidual',fontsize=11);res.set_xlabel(r'Stored signed $c\tau$ [cm]',fontsize=16);res.tick_params(labelsize=12)
            fig.text(.14,.95,sample+'; '+LABELS[obj]+'; nominal selected MC',fontsize=13)
            fig.subplots_adjust(left=.14,right=.97,bottom=.12,top=.85,hspace=.08)
            name=f'{sample}_{obj}_gaussian';save(fig,args.output_dir/name,plt);gallery.append((name,sample+' '+obj+' Gaussian and double Gaussian fits'))
        fig,axs=plt.subplots(2,3,figsize=(19,11),sharex=True)
        center=(CTAU_EDGES[:-1]+CTAU_EDGES[1:])/2
        for sample,ax in zip(CLASSES,axs.flat):
            display_edges=PHI_DISPLAY_EDGES if obj=='Phi' else CTAU_EDGES
            values=samples[sample][obj]['ctau'];counts=np.histogram(values[valid(values)],display_edges)[0]
            density,error=count_density(counts,display_edges)
            ax.errorbar((display_edges[:-1]+display_edges[1:])/2,density,yerr=error,fmt='o',color='black',ms=3)
            for n,color in ((1,'#0072B2'),(2,'#D55E00')):
                fit=fits[sample][obj][str(n)]
                label=f'{n}G: '+rf'$\chi^2$/ndof={fit["chi2"]:.1f}/{fit["ndof"]}'
                if fit['poor_gof_p_lt_0_01']:label+='; poor GOF'
                prediction=fit['params']['norm']*integrate_model(display_edges,fit['model'],fit['params'],fit['domain_cm']) if obj=='Phi' else np.asarray(fit['predictions'])
                ax.stairs(prediction/np.diff(display_edges),display_edges,color=color,label=label)
            ax.set_ylim(.75,max(2,density.max()*3));ax.set_yscale('log');ax.set_xlim(-.05,.10)
            ax.set_title(sample,fontsize=13,pad=8);ax.legend(fontsize=10,loc='upper right')
            ax.set_xlabel(r'Signed $c\tau$ [cm]',fontsize=12);ax.set_ylabel(r'Raw MC density [cm$^{-1}$]',fontsize=12);ax.tick_params(labelsize=12)
        header=fig.add_axes([.07,.96,.26,.01]);header.set_axis_off();cms(header,hep)
        fig.text(.37,.97,LABELS[obj]+'; core view; fits use [-.05,.50] cm',fontsize=17)
        fig.subplots_adjust(left=.07,right=.99,bottom=.08,top=.90,hspace=.27,wspace=.24)
        name=f'{obj}_gaussian_overview';save(fig,args.output_dir/name,plt);gallery.append((name,obj+' six-class Gaussian comparison; core view of full-domain fits'))
        # Shared-kinematic panels show count densities with explicit populations.
        fig,axs=plt.subplots(4,4,figsize=(22,19),sharex=True,sharey=True)
        common_edges=np.linspace(-.05,.10,61 if obj=='Phi' else 76)
        common_max=max(count_density(np.histogram(samples[sample][obj]['ctau'][valid(samples[sample][obj]['ctau'])],common_edges)[0],common_edges)[0].max() for sample in CLASSES)
        for (i,j),ax in np.ndenumerate(axs):
            for sample in CLASSES:
                data=samples[sample][obj];mask=common_masks(data)[i,j];values=data['ctau'][mask];values=values[valid(values)]
                density,error=count_density(np.histogram(values,common_edges)[0],common_edges)
                ax.stairs(density,common_edges,color=COLORS[sample],lw=1.1,label=f'{sample} ({len(values)})')
                ax.errorbar((common_edges[:-1]+common_edges[1:])/2,density,yerr=error,fmt='none',color=COLORS[sample],lw=.5,alpha=.4)
            ax.set_ylim(.6/np.diff(common_edges).max(),max(2,common_max*2));ax.set_yscale('log')
            p0,p1=PT_EDGES[i:i+2];y0,y1=Y_EDGES[j:j+2]
            ax.set_title(f'pT [{p0:g},{p1:g}) GeV, |y| [{y0:g},{y1:g})',fontsize=11,pad=6)
            ax.legend(fontsize=8,loc='upper right',framealpha=.8)
            if i==3:ax.set_xlabel(r'$c\tau$ [cm]',fontsize=12)
            if j==0:ax.set_ylabel(r'Raw MC density [cm$^{-1}$]',fontsize=12)
            ax.tick_params(labelsize=10)
        header=fig.add_axes([.06,.963,.30,.01]);header.set_axis_off();cms(header,hep);fig.text(.40,.98,LABELS[obj]+'; common kinematic bins; raw count density',fontsize=18)
        fig.subplots_adjust(left=.06,right=.99,bottom=.05,top=.94,hspace=.28,wspace=.12)
        name=f'{obj}_common_kinematics_ctau';save(fig,args.output_dir/name,plt);gallery.append((name,obj+' ctau in shared pt and absolute rapidity bins; legend gives valid ctau counts'))
        # One-dimensional densities preserve in-range counts; occupancy stays counts.
        fig,axs=plt.subplots(3,3,figsize=(20,16))
        for ax,key,edges in ((axs[0,0],'pt',np.linspace(0,80,81)),(axs[0,1],'y',np.linspace(-4,4,81)),(axs[0,2],'abs_y',np.linspace(0,4,41))):
            for sample in CLASSES:
                values=np.abs(samples[sample][obj]['y']) if key=='abs_y' else samples[sample][obj][key]
                values=values[np.isfinite(values)]
                density,_=count_density(np.histogram(values,edges)[0],edges)
                ax.stairs(density,edges,color=COLORS[sample],label=sample)
            ax.set_yscale('log');ax.set_ylim(bottom=.6/np.diff(edges).max())
            ax.set_xlabel({'pt':r'$p_T$ [GeV]','y':r'Rapidity $y$','abs_y':r'Absolute rapidity $|y|$'}[key],fontsize=14)
            ax.set_ylabel('MC candidates / GeV' if key=='pt' else 'MC candidates / unit rapidity',fontsize=13)
            ax.tick_params(labelsize=12);cms(ax,hep)
        axs[0,0].legend(fontsize=9)
        for sample,ax in zip(CLASSES,axs[1:,:].flat):
            matrix=np.array([[summaries[sample][obj]['common_bins'][f'pt{i}_absy{j}']['selected_rows'] for j in range(4)] for i in range(4)])
            ax.imshow(matrix,origin='lower',aspect='auto',cmap='Blues')
            for i,j in np.ndindex(4,4):ax.text(j,i,str(matrix[i,j]),ha='center',va='center',fontsize=10,color='white' if matrix[i,j]>.55*matrix.max() else 'black')
            ax.set_xticks(range(4),['0–.8','.8–1.6','1.6–2.4','≥2.4']);ax.set_yticks(range(4),['0–10','10–20','20–40','≥40']);ax.set_xlabel('|y| bin');ax.set_ylabel('pT bin [GeV]');ax.set_title(sample+' raw occupancy',fontsize=12)
        fig.text(.06,.98,LABELS[obj]+'; selected MC: kinematic densities and raw occupancy',fontsize=18)
        fig.subplots_adjust(left=.07,right=.98,bottom=.06,top=.91,hspace=.48,wspace=.40)
        name=f'{obj}_kinematics_occupancy';save(fig,args.output_dir/name,plt);gallery.append((name,obj+' pt, signed and absolute rapidity as counts per unit; raw common-bin occupancy'))
    phi_density_name,phi_density_audit=render_phi_density_maps(samples,args.output_dir,plt,hep,classes=CLASSES,pt_base_edges=PT_EDGES,abs_y_base_edges=Y_EDGES)
    gallery.append((phi_density_name,'Phi pt–absolute rapidity probability densities, each normalized by its selected in-map population and finite bin area; shared logarithmic colors, empty cells masked'))
    payload={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':sys.argv,'numerical_reuse_source':str(args.reuse_results.resolve()) if args.reuse_results else None,'manifest':str(args.manifest.resolve()),'sources':sources,
             'ctau_edges_cm':CTAU_EDGES,'pt_edges_GeV':PT_EDGES,'abs_y_edges':Y_EDGES,'pt_last_bin_upper':'infinity','abs_y_last_bin_upper':'infinity',
             'selection':'Existing assocPV winner then GEN match; no additional mass, lifetime, error, vertex or trigger cuts before explicit fit-domain accounting. All Jpsi fields pT reordered together.',
             'normalization':'1D displays are raw unweighted count densities N/bin_width; integrated area is in-range count, not one. Gaussian components are individually normalized on the finite fit domain. Phi 2D kinematic maps separately use unit-area probability density.',
             'origin':'Nominal selected MC; GEN matching does not certify prompt origin. No lifetime-based truth labels.',
             'phi_ctau_display_edges_cm':PHI_DISPLAY_EDGES,'phi_raw_ctau_display_main_width_cm':.0025,'phi_raw_ctau_display_extended_width_cm':.005,'display_fit_binning':'Fit counts, parameters, chi2/ndof and residuals retain the original 28 bins; Phi display models are reintegrated at 22 coarsened display edges without refitting.','display_errors':'sqrt(N)/bin_width on raw MC density bins; Signed Poisson-deviance residuals use a linear display; positive counts at zero expectation are annotated as infinite and retain null plus flagged-bin indices in JSON. GOF pools adjacent low-expected bins, as recorded by shared fitter.',
             'populations':summaries,'fits':fits,'phi_pt_abs_y_density':phi_density_audit,'figures':[name for name,_ in gallery]}
    (args.output_dir/'summary.json').write_text(json.dumps(clean_json(payload),indent=2,allow_nan=False)+'\n')
    lines=['# Selected-MC lifetime and kinematic comparisons','','Six subprocesses from one serially rebuilt campaign. Raw unweighted count densities N/bin-width, with sqrt(N)/bin-width errors; their integrals are counts. Phi main overlays and common-kinematic panels use 0.0025 cm bins (extended overlays: 0.005 cm). Phi Gaussian display panels use 22 variable bins with a 0.0025 cm central width; original fits and GOF retain their original 28 bins. Saved models are reintegrated over display bins without refitting. J/psi slots ordered jointly by pT. Rapidity is recomputed from fitted momentum and mass. No extra MC mass or ctauErr selection is applied. Invalid errors remain in the absolute-ctau analysis.','','Gaussian and double-Gaussian curves are conditional shape descriptions of nominal selected MC. The reference is not certified prompt truth. Fit domains, flow accounting, optimizer status, boundaries, covariance and pooled-bin Pearson statistics are recorded in [summary.json](summary.json). Pooling depends on each fitted model; the number of pooled bins and ndof may therefore differ between G and DG. Their chi2 difference is not a likelihood-ratio significance. Numerical status and shape adequacy are separate; poor GOF means p<.01.','','## Gaussian comparison','','| Class | Object | G chi2/ndof | DG chi2/ndof | G / DG GOF |','|---|---|---:|---:|---|']
    for sample in CLASSES:
        for obj in OBJECTS:
            a,b=(fits[sample][obj][str(n)] for n in (1,2))
            lines.append(f'|{sample}|{obj}|{a.get("chi2")}/{a.get("ndof")}|{b.get("chi2")}/{b.get("ndof")}|{"poor" if a["poor_gof_p_lt_0_01"] else "p>=.01"} / {"poor" if b["poor_gof_p_lt_0_01"] else "p>=.01"}|')
    lines+=['','## Figure gallery','']
    for name,caption in gallery:lines.extend([caption,'',f'![{caption}]({name}.png)',f'[PDF]({name}.pdf)',''])
    (args.output_dir/'README.md').write_text('\n'.join(lines))
    print(json.dumps({'output':str(args.output_dir),'classes':len(samples),'figures':len(gallery),'png_pdf_files':len(gallery)*2}),flush=True)
    return 0

if __name__=='__main__':raise SystemExit(main())
