"""Fit separate HPS/LED amounts to measured-green proxy PRC curves; retain 2B/C."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from plot_paper1_fig02e import load_site,SITES,COLORS
from compare_spider_mixed_prc import integrated_prc,curve
from paper1_figure_archive import archive_figure,digest


def fit_curve(natural,lamp_overlap,mask,target,angles,parallel=.4,perpendicular=.04):
    baseline=integrated_prc(*natural,mask,parallel,perpendicular)
    if not np.isfinite(lamp_overlap) or lamp_overlap<=0:raise ValueError('Invalid lamp overlap')
    target_curve=abs(curve(target,angles,True))
    if target['maximum_absolute_prc']<=0:raise ValueError('Zero target PRC: no finite positive dilution amount is identifiable')
    b=1-(10**(-parallel)+10**(-perpendicular))/2
    g=(10**(-perpendicular)-10**(-parallel))/2
    ni=baseline['sum_I'];pol=np.hypot(baseline['sum_Q'],baseline['sum_U']);count=baseline['pixel_count']
    cosine=np.cos(2*np.deg2rad(angles))
    def prediction(amount):
        modulation=g*pol/(b*(ni+float(amount)*lamp_overlap*count))
        return abs(2*np.arctanh(modulation*cosine))
    def residual(amount):return prediction(amount[0])-target_curve
    scale=ni/(lamp_overlap*count)
    result=least_squares(residual,[scale],bounds=(0.,np.inf),x_scale=scale,ftol=1e-12,xtol=1e-12,gtol=1e-12,max_nfev=1000)
    if not result.success:raise ValueError('PRC optimization failed: '+result.message)
    amount=float(result.x[0]);zero_cost=float(np.mean(residual([0.])**2))
    if zero_cost<=float(np.mean(residual([amount])**2)):amount=0.
    stokes=(natural[0]+amount*lamp_overlap,natural[1],natural[2])
    achieved=integrated_prc(*stokes,mask,parallel,perpendicular)
    prediction_curve=abs(curve(achieved,angles,True));error=prediction_curve-target_curve
    attainable=target['maximum_absolute_prc']<=baseline['maximum_absolute_prc']+1e-10
    report=dict(amount=amount,status='fitted' if attainable else 'target_above_natural_unreachable_by_unpolarized_addition',
        boundary_zero=bool(amount==0),natural_maximum_absolute_prc=baseline['maximum_absolute_prc'],target_maximum_absolute_prc=target['maximum_absolute_prc'],
        achieved=achieved,curve_rms_residual=float(np.sqrt(np.mean(error**2))),curve_max_absolute_residual=float(np.max(abs(error))),
        zero_ALAN_curve_rms_residual=float(np.sqrt(zero_cost)),optimizer='scipy.optimize.least_squares; separate nonnegative call per lamp',
        optimizer_success=bool(result.success),optimizer_message=result.message,optimizer_nfev=int(result.nfev),
        heading_samples=int(len(angles)),added_receptor_I_per_pixel=float(amount*lamp_overlap))
    return report,stokes,prediction_curve


def run(a):
    if a.output.exists() or a.figure_copy.exists():raise ValueError('Use fresh output and figure-copy directories')
    prepared={site:load_site(a.lamp_fit_root,site,a.parallel,a.perpendicular) for site in SITES}
    reports={};outputs={};rows=[]
    for site,(old,arr) in prepared.items():
        natural=tuple(arr['natural_spider_'+k] for k in ('I','Q','U'));mask=arr['common_central_field'];angles=arr['angle_deg']
        fits={};saved=dict(angle_deg=angles,common_central_field=mask,measured_green_proxy_prc=arr['measured_absolute_prc_peak_relative'],natural_spider_prc=arr['natural_absolute_prc_peak_relative'])
        for lamp in ('HPS','LED'):
            fit,stokes,prediction=fit_curve(natural,old['spectral_overlaps']['spider_510'][lamp],mask,old['measured_camera_green_proxy'],angles,a.parallel,a.perpendicular)
            fit['previous_DoLP_fitted_amount']=old['lamp_amounts'][lamp];fits[lamp]=fit;saved[lamp+'_fitted_prc']=prediction
            for k,v in zip(('I','Q','U'),stokes):saved[lamp+'_spider_'+k]=v
            rows.append(dict(site=site,lamp=lamp,PRC_fitted_amount=fit['amount'],previous_DoLP_fitted_amount=fit['previous_DoLP_fitted_amount'],
                measured_green_proxy_maximum_prc=fit['target_maximum_absolute_prc'],natural_spider_maximum_prc=fit['natural_maximum_absolute_prc'],
                fitted_spider_maximum_prc=fit['achieved']['maximum_absolute_prc'],curve_rms_residual=fit['curve_rms_residual'],status=fit['status'],boundary_zero=fit['boundary_zero']))
        reports[site]=dict(source_comparison=old,fits=fits)
        outputs[site]=saved
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(11,5.2),sharey=True);fig.subplots_adjust(left=.08,right=.985,bottom=.32,top=.82,wspace=.14)
    ylim=max(float(v['natural_spider_prc'].max()) for v in outputs.values())
    ylim=max(ylim,*[float(v['measured_green_proxy_prc'].max()) for v in outputs.values()])*1.12
    for ax,site in zip(axes,SITES):
        arr=outputs[site];angle=arr['angle_deg']
        for key,label,color,style,lw in [('natural_spider_prc','Natural pattern; no ALAN',COLORS['natural'],':',1.4),
            ('measured_green_proxy_prc','Measured green (spider proxy)',COLORS['measured'],'-',2.4),
            ('HPS_fitted_prc','HPS: PRC-fitted amount',COLORS['HPS'],'--',2.),
            ('LED_fitted_prc','LED: PRC-fitted amount',COLORS['LED'],(0,(2,4)),1.8)]:
            ax.plot(angle,arr[key],label=label,color=color,ls=style,lw=lw)
        ax.set(title='Museum' if site=='museum' else site,xlabel='Receptor axis relative to each curve’s peak (°)',xlim=(0,180),ylim=(0,ylim))
        ax.set_xticks([0,45,90,135,180]);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.15)
    axes[0].set_ylabel('Absolute integrated receptor contrast |PRC|')
    fig.legend(*axes[1].get_legend_handles_labels(),frameon=False,fontsize=9,loc='lower center',bbox_to_anchor=(.5,.015),ncol=2)
    fig.suptitle('Spider receptor contrast: HPS and LED amounts fitted to PRC',fontsize=12)
    fig.text(.5,.18,'Zenith-centred 60° field; fixed natural patterns; 510 nm pigment model.',ha='center',fontsize=9)
    fig.text(.008,.995,'E',ha='left',va='top',fontsize=18,fontweight='bold')
    a.output.mkdir(parents=True);panel=a.output/'panel';panel.mkdir()
    for ext in ('png','pdf','svg'):fig.savefig(panel/('fig02e_spider_prc_fitted.'+ext),dpi=300)
    plt.close(fig)
    for site,arr in outputs.items():
        np.savez_compressed(a.output/(site+'_prc_fitted_arrays.npz'),**arr)
        with (panel/(site+'_prc_fitted_curves.csv')).open('w',newline='') as stream:
            w=csv.writer(stream);w.writerow(['angle_relative_to_own_peak_deg','measured_green_proxy','natural_spider','HPS_fitted','LED_fitted'])
            w.writerows(zip(arr['angle_deg'],arr['measured_green_proxy_prc'],arr['natural_spider_prc'],arr['HPS_fitted_prc'],arr['LED_fitted_prc']))
    with (panel/'prc_fitted_amounts.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(subfigure='2E',version='PRC_objective_refit',sites=reports,absorbance_parallel=a.parallel,absorbance_perpendicular=a.perpendicular,
        objective='Equal-angle mean squared residual over0–180deg of absolute integrated PRC relative to each curve own peak; one nonnegative amount independently per lamp',
        lamp_amount_definition='Same relative400–700nm added band energy divided by total natural band energy per direction as2B/C',
        source_2BC_fits_changed=False,natural_pattern_refitted=False,extra_atmospheric_depolarization=False,script_sha256=digest(__file__),
        output_arrays_sha256={site:digest(a.output/(site+'_prc_fitted_arrays.npz')) for site in SITES},
        limitations=['Fits the measured camera-green proxy to assumed spider pigment response, not independently measured retinal spectral data.',
        'Peak-relative curves are a strength comparison; no compass-heading or analyzer-zero fit.',
        'Under this integrated uniform-addition model all curves have a one-parameter modulation shape; fitting the full curve is equivalent to fitting its modulation amplitude. Angle samples are not independent observations.',
        'HPS/LED curves coincide at matched proxy PRC when reachable; required band-energy amounts differ through spectral weighting. This is model-conditioned equivalence, not independent evidence for actual lamp type.',
        'These PRC-fitted amounts replace only Figure2E scenarios;2B/C retained their original DoLP-fitted amounts. Distinguish objectives in the caption.',
        'Source Jones spectral assumptions and instrument/optical approximations retained; no additional natural or atmospheric fitting.'])
    for dest in (a.output,panel):(dest/'prc_curve_fit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    archive_figure(panel,a.figure_copy);print(json.dumps(rows,indent=2));print('Saved',a.figure_copy)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lamp-fit-root',type=Path,default=Path('data/processed/paper1_fig02_jones_01'))
    p.add_argument('--parallel',type=float,default=.4);p.add_argument('--perpendicular',type=float,default=.04)
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_fig02e_prc_fit_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/fig02e/v02'))
    a=p.parse_args()
    if not 0<=a.perpendicular<a.parallel:p.error('Require0 <= perpendicular < parallel')
    try:run(a)
    except (OSError,ValueError,KeyError,TypeError) as exc:p.error(str(exc))
if __name__=='__main__':main()
