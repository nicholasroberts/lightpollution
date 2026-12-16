"""Model-assisted camera-to-spider Stokes correction at fixed 2B/C light amounts."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from plot_paper1_fig02e import load_site,response_stokes,SITES,COLORS
from compare_spider_mixed_prc import integrated_prc,curve
from spider_spectral_lunar import pigment_proxy
from paper1_figure_archive import archive_figure,digest


def correct_stokes(measured,camera_model,spider_model,relative_floor=1e-8):
    """Transport measured Stokes using the scenario's intensity and complex-polarization ratios.

    Assumes multiplicative model-relative residuals are achromatic. Not a unique
    spectral reconstruction from camera-green data. No residual minimization.
    """
    mi,mq,mu=measured;ci,cq,cu=camera_model;si,sq,su=spider_model
    cz=cq+1j*cu;sz=sq+1j*su
    finite=np.isfinite(ci)&np.isfinite(si)&np.isfinite(cz)&np.isfinite(sz)
    valid=finite&(ci>0)&(si>0)&(abs(cz)>relative_floor*ci)
    ir=np.divide(si,ci,out=np.full_like(si,np.nan),where=valid)
    zr=np.divide(sz,cz,out=np.full_like(sz,np.nan+1j*np.nan),where=valid)
    intensity=mi*ir;polarization=(mq+1j*mu)*zr
    valid &= np.isfinite(intensity)&np.isfinite(polarization)&(intensity>0)
    physical=valid&(abs(polarization)<=intensity*(1+1e-10))
    return (intensity,polarization.real,polarization.imag),ir,zr,valid,physical


def prepare_site(root,site,parallel,perpendicular):
    # Existing loader validates complete Jones source lineage and reproduces 2B/C camera predictions.
    old,_=load_site(root,site,parallel,perpendicular)
    rp=root/site/'fit/lamp_DoLP_fit.json';report=json.loads(rp.read_text())
    with np.load(rp.parent/'lamp_fit_arrays.npz',allow_pickle=False) as z:arr={k:np.array(z[k]) for k in z.files}
    with np.load(Path(report['source_fit_arrays_path']),allow_pickle=False) as z:measured=tuple(np.array(z['measured_'+k]) for k in ('I','Q','U'))
    camera,_=response_stokes(arr,report,arr['green_photon_response'])
    spider,_=response_stokes(arr,report,pigment_proxy(arr['wavelength_nm'],peak_nm=510.,uv_amplitude=0.))
    original=arr['common_central_field'];common=original.copy();estimates={};ratios={};diagnostics={}
    for lamp in ('HPS','LED'):
        values,ir,zr,valid,physical=correct_stokes(measured,camera[lamp],spider[lamp])
        estimates[lamp]=values;ratios[lamp]=(ir,zr);common &= physical
        diagnostics[lamp]=dict(original_support_pixels=int(original.sum()),undefined_transfer_pixels=int((original&~valid).sum()),
            corrected_nonphysical_pixels=int((original&valid&~physical).sum()))
    if common.sum()<20:raise ValueError('Insufficient common physical support after spectral correction: '+site)
    angle=np.linspace(0,180,721);camera_raw=integrated_prc(*measured,common,parallel,perpendicular)
    camera_raw_original=integrated_prc(*measured,original,parallel,perpendicular)
    results={};rows=[];saved=dict(angle_deg=angle,original_2BC_support=original,common_corrected_support=common,uncorrected_camera_green_curve=abs(curve(camera_raw,angle,True)))
    for lamp in ('HPS','LED'):
        estimate=integrated_prc(*estimates[lamp],common,parallel,perpendicular)
        prediction=integrated_prc(*spider[lamp],common,parallel,perpendicular)
        estimate_curve=abs(curve(estimate,angle,True));prediction_curve=abs(curve(prediction,angle,True))
        saved[lamp+'_corrected_measured_curve']=estimate_curve;saved[lamp+'_predicted_spider_curve']=prediction_curve
        saved[lamp+'_intensity_transfer']=ratios[lamp][0];saved[lamp+'_complex_polarization_transfer']=ratios[lamp][1]
        for kind,values in [('corrected_measured',estimates[lamp]),('predicted_spider',spider[lamp])]:
            for k,v in zip(('I','Q','U'),values):saved[lamp+'_'+kind+'_'+k]=v
        delta=prediction['maximum_absolute_prc']-estimate['maximum_absolute_prc']
        row=dict(site=site,lamp=lamp,fixed_2BC_lamp_amount=old['lamp_amounts'][lamp],
            uncorrected_camera_green_maximum_prc=camera_raw['maximum_absolute_prc'],
            corrected_measured_spider_estimate_maximum_prc=estimate['maximum_absolute_prc'],
            predicted_spider_maximum_prc=prediction['maximum_absolute_prc'],
            spectral_correction_shift=estimate['maximum_absolute_prc']-camera_raw['maximum_absolute_prc'],
            predicted_minus_corrected_measured=delta,peak_relative_curve_rms=float(np.sqrt(np.mean((prediction_curve-estimate_curve)**2))),
            original_2BC_support_pixels=int(original.sum()),common_corrected_support_pixels=int(common.sum()))
        rows.append(row);results[lamp]=dict(fixed_lamp_amount=old['lamp_amounts'][lamp],corrected_measured_estimate=estimate,predicted_spider=prediction,diagnostics=diagnostics[lamp],comparison=row)
    result=dict(site=site,source_fixed_amount_comparison=old,results=results,
        original_camera_green_proxy=camera_raw_original,common_support_camera_green_proxy=camera_raw,
        original_support_pixels=int(original.sum()),common_support_pixels=int(common.sum()),excluded_from_original_support=int((original&~common).sum()),
        correction_formula='I_est=I_meas*(I_model_spider/I_model_camera); (Q+iU)_est=(Q+iU)_meas*((Q+iU)_model_spider/(Q+iU)_model_camera)',
        correction_assumption='Measured/model multiplicative residuals are spectrally achromatic for I and complex Q+iU. Fitted lunar/solar/ALAN spectral decomposition supplies transfer ratios.',
        singularity_floor='Exclude where abs(model_camera_Q+iU)<=1e-8*model_camera_I; no interpolation across undefined ratios',
        support_policy='Common intersection of original2B/C field and finite physical corrected Stokes in BOTH lamp scenarios; same mask for all displayed curves; exclusions counted, no clipping',
        source_lamp_report_sha256=digest(rp))
    return result,saved,rows


def run(a):
    if a.output.exists() or a.figure_copy.exists():raise ValueError('Use fresh output and figure-copy directories')
    prepared={s:prepare_site(a.lamp_fit_root,s,a.parallel,a.perpendicular) for s in SITES}
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(11,5.5),sharey=True);fig.subplots_adjust(left=.08,right=.985,bottom=.33,top=.82,wspace=.14)
    ymax=max(float(v.max()) for _,arr,_ in prepared.values() for k,v in arr.items() if k.endswith('_curve'))*1.12
    for ax,site in zip(axes,SITES):
        report,arr,_=prepared[site]
        ax.plot(arr['angle_deg'],arr['uncorrected_camera_green_curve'],color='#999999',ls=':',lw=1.2,label='Uncorrected camera-green proxy')
        for lamp in ('HPS','LED'):
            ax.plot(arr['angle_deg'],arr[lamp+'_predicted_spider_curve'],color=COLORS[lamp],lw=2,label=lamp+': model prediction')
            ax.plot(arr['angle_deg'],arr[lamp+'_corrected_measured_curve'],color=COLORS[lamp],ls='--',lw=1.7,label=lamp+': corrected experimental estimate')
        ax.set(title='Museum' if site=='museum' else site,xlabel='Receptor axis relative to each curve’s peak (°)',xlim=(0,180),ylim=(0,ymax))
        ax.set_xticks([0,45,90,135,180]);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.15)
    axes[0].set_ylabel('Absolute integrated receptor contrast |PRC|')
    fig.legend(*axes[1].get_legend_handles_labels(),frameon=False,fontsize=8.5,loc='lower center',bbox_to_anchor=(.5,.005),ncol=2)
    fig.suptitle('Spider PRC with model-assisted experimental spectral correction',fontsize=12)
    fig.text(.5,.18,'Same fitted 2B/C light amounts; fixed natural patterns; common 60° field. No PRC refitting.',ha='center',fontsize=9)
    fig.text(.008,.995,'E',ha='left',va='top',fontsize=18,fontweight='bold')
    a.output.mkdir(parents=True);panel=a.output/'panel';panel.mkdir()
    for ext in ('png','pdf','svg'):fig.savefig(panel/('fig02e_spider_prc_corrected.'+ext),dpi=300)
    plt.close(fig);rows=[]
    for site,(report,arr,site_rows) in prepared.items():
        rows.extend(site_rows);np.savez_compressed(a.output/(site+'_corrected_prc_arrays.npz'),**arr)
        with (panel/(site+'_corrected_prc_curves.csv')).open('w',newline='') as stream:
            w=csv.writer(stream);keys=['uncorrected_camera_green_curve','HPS_predicted_spider_curve','HPS_corrected_measured_curve','LED_predicted_spider_curve','LED_corrected_measured_curve'];w.writerow(['relative_angle_deg']+keys);w.writerows(zip(arr['angle_deg'],*[arr[k] for k in keys]))
    with (panel/'prc_spectral_correction_comparison.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(subfigure='2E',method='Scenario-dependent model-assisted spectral correction of experimental Stokes',sites={s:r for s,(r,_,_) in prepared.items()},
        absorbance_parallel=a.parallel,absorbance_perpendicular=a.perpendicular,lamp_amounts_refitted=False,natural_pattern_refitted=False,
        script_sha256=digest(__file__),output_arrays_sha256={s:digest(a.output/(s+'_corrected_prc_arrays.npz')) for s in SITES},
        limitations=['Single camera-green band does not determine a unique spider-weighted signal; corrected estimates depend on assumed fitted spectral decomposition.',
        'Correction is model-assisted and shares assumptions with predictions; agreement is not independent validation of spectra or spatial model.',
        'Ratios transfer measured residuals; measured Stokes are not replaced by predicted Stokes. No optimization of agreement or empirical normalization applied.',
        'When assumed model camera Stokes equal measured Stokes up to one achromatic factor, correction recovers spider model by construction.',
        'All curves relative to own peak; amplitude comparison only. Global analyzer zero cancels; ideal optical transport assumption retained.',
        'Physical/common-support screening is explicit; compare excluded counts before interpreting any changed agreement.'])
    for dest in (a.output,panel):(dest/'prc_spectral_correction.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    archive_figure(panel,a.figure_copy);print(json.dumps(rows,indent=2));print('Saved',a.figure_copy)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lamp-fit-root',type=Path,default=Path('data/processed/paper1_fig02_jones_01'))
    p.add_argument('--parallel',type=float,default=.4);p.add_argument('--perpendicular',type=float,default=.04)
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_fig02e_spectral_correction_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/fig02e/v03'))
    a=p.parse_args()
    if not 0<=a.perpendicular<a.parallel:p.error('Require 0 <= perpendicular < parallel')
    try:run(a)
    except (OSError,ValueError,KeyError,TypeError) as exc:p.error(str(exc))
if __name__=='__main__':main()
