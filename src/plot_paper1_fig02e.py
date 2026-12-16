"""Figure 2E: spider PRC at the existing Figure 2B/C DoLP-fitted lamp amounts."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
from compare_spider_mixed_prc import integrated_prc,curve
from spider_spectral_lunar import pigment_proxy
from paper1_figure_archive import archive_figure,digest

SITES=('Cottage','museum')
COLORS={'measured':'#222222','natural':'#999999','HPS':'#E69F00','LED':'#0072B2'}

def spectral_overlap(wave,spectrum,response):
    values=np.asarray(spectrum,float);response=np.asarray(response,float)
    if values.shape!=wave.shape or response.shape!=wave.shape or not np.isfinite(values).all() or not np.isfinite(response).all() or np.any(values<0) or np.any(response<0):raise ValueError('Invalid spectrum/response')
    if not np.isclose(trapezoid(values,wave),1.,rtol=1e-6,atol=1e-9):raise ValueError('Saved spectrum is not unit band energy')
    value=float(trapezoid(values*wave*response,wave))
    if value<=0:raise ValueError('Zero spectral overlap')
    return value

def response_stokes(arr,report,response):
    wave=arr['wavelength_nm'];overlaps={name:spectral_overlap(wave,arr[key],response) for name,key in
        [('Moon','moon_spectrum'),('Solar','solar_spectrum'),('HPS','HPS_spectrum'),('LED','LED_spectrum')]}
    weights=report['natural_band_weights'];natural=[]
    for k in ('I','Q','U'):
        natural.append(weights['lunar']*overlaps['Moon']*arr['lunar_component_'+k]+
                       weights['solar']*overlaps['Solar']*arr['solar_component_'+k])
    scenarios={'natural':tuple(natural)}
    for lamp in ('HPS','LED'):
        amount=float(report['fits'][lamp]['amount'])
        if not np.isfinite(amount) or amount<0:raise ValueError('Invalid saved lamp amount')
        scenarios[lamp]=(natural[0]+amount*overlaps[lamp],natural[1],natural[2])
    return scenarios,overlaps

def summarize_scenarios(stokes,mask,parallel,perpendicular):
    return {key:integrated_prc(*values,mask,parallel,perpendicular) for key,values in stokes.items()}

def load_site(root,site,parallel,perpendicular):
    rp=root/site/'fit/lamp_DoLP_fit.json';report=json.loads(rp.read_text())
    if report['site']!=site or report.get('jones_lunar_input') is None:raise ValueError('Require saved Jones Figure2 lamp fit: '+site)
    ap=rp.parent/'lamp_fit_arrays.npz'
    if digest(ap)!=report['source_output_arrays_sha256']:raise ValueError('Lamp fit arrays changed: '+site)
    sourcefit=Path(report['source_fit_report_path']);sourcearrays=Path(report['source_fit_arrays_path']);lp=Path(report['source_reference_lock_path'])
    for path,key in [(sourcefit,'source_fit_report_sha256'),(sourcearrays,'source_fit_arrays_sha256'),(lp,'source_lock_sha256')]:
        if digest(path)!=report[key]:raise ValueError('Figure1 source changed: '+str(path))
    fit=json.loads(sourcefit.read_text());lock=json.loads(lp.read_text())['sites'][site]
    if lock.get('camera_channel')!='green':raise ValueError('Require camera-green reconstruction')
    if fit['solar_fraction']!=report['solar_fraction'] or fit['neutral_separation_deg']!=report['neutral_separation_deg']:raise ValueError('Locked natural parameters differ')
    with np.load(ap,allow_pickle=False) as z:arr={k:np.array(z[k]) for k in z.files}
    with np.load(sourcearrays,allow_pickle=False) as z:original={k:np.array(z[k]) for k in z.files}
    wave=arr['wavelength_nm'];mask=arr['common_central_field']
    if wave.ndim!=1 or np.any(np.diff(wave)<=0) or not np.isfinite(wave).all() or not np.isclose(wave[0],400) or not np.isclose(wave[-1],700):raise ValueError('Require 400–700nm saved integration grid')
    if mask.dtype!=np.bool_ or mask.ndim!=2 or int(mask.sum())!=report['common_pixels']:raise ValueError('Common support changed')
    c=np.array(lock['reference_center_xy_px']);circle=np.hypot(arr['x_px']-c[0],arr['y_px']-c[1])<lock['eye_radius_px']
    if np.any(mask&~circle):raise ValueError('Support extends beyond agreed 60degree field')
    measured=tuple(original['measured_'+k] for k in ('I','Q','U'))
    with np.errstate(divide='ignore',invalid='ignore'):dolp=np.hypot(measured[1],measured[2])/measured[0]
    if not np.allclose(dolp[mask],arr['measured_DoLP'][mask],equal_nan=True):raise ValueError('Measured Figure1/2 arrays differ')
    for component in ('lunar','solar'):
        for k in ('I','Q','U'):
            if not np.allclose(arr[component+'_component_'+k],original[component+'_'+k],equal_nan=True):raise ValueError('Saved natural components differ')
    for comp in ('lunar','solar'):
        if not np.isclose(float(arr[comp+'_band_weight']),report['natural_band_weights'][comp]):raise ValueError('Saved band weight differs')
    camera,ck=response_stokes(arr,report,arr['green_photon_response'])
    for k,v in zip(('I','Q','U'),camera['natural']):
        if not np.allclose(v,arr['camera_natural_'+k],equal_nan=True):raise ValueError('Camera natural reconstruction differs')
    for lamp in ('HPS','LED'):
        if not np.isclose(ck[lamp],report['spectral_overlaps'][lamp],rtol=1e-8):raise ValueError('Camera overlap differs')
        for k,v in zip(('I','Q','U'),camera[lamp]):
            if not np.allclose(v,arr[lamp+'_camera_'+k],equal_nan=True):raise ValueError('Saved camera lamp prediction differs')
    spider,sk=response_stokes(arr,report,pigment_proxy(wave,peak_nm=510.,uv_amplitude=0.))
    measured_result=integrated_prc(*measured,mask,parallel,perpendicular)
    camera_results=summarize_scenarios(camera,mask,parallel,perpendicular)
    spider_results=summarize_scenarios(spider,mask,parallel,perpendicular)
    angle=np.linspace(0,180,721)
    curves={'measured':abs(curve(measured_result,angle,True))}
    curves.update({key:abs(curve(result,angle,True)) for key,result in spider_results.items()})
    result=dict(site=site,common_pixels=int(mask.sum()),central_circle_pixels=int(circle.sum()),coverage_fraction=float(mask.sum()/circle.sum()),
        target_type='Measured camera-green Stokes with spider absorbance model; experimental spectral proxy only',
        measured_camera_green_proxy=measured_result,predicted_spider=spider_results,predicted_camera_green=camera_results,
        lamp_amounts={lamp:report['fits'][lamp]['amount'] for lamp in ('HPS','LED')},
        lamp_amount_definition=report['band_radiance_definition'],natural_band_weights=report['natural_band_weights'],
        solar_fraction_camera_green=report['solar_fraction'],neutral_separation_deg=report['neutral_separation_deg'],
        spectral_overlaps=dict(spider_510=sk,camera_green=ck),spectral_band_nm=[400,700],
        source_lamp_report_path=str(rp),source_lamp_report_sha256=digest(rp),source_lamp_arrays_sha256=digest(ap),
        source_natural_fit_sha256=digest(sourcefit),source_natural_arrays_sha256=digest(sourcearrays),source_lock_sha256=digest(lp))
    arrays=dict(angle_deg=angle,common_central_field=mask)
    for key,values in curves.items():arrays[key+'_absolute_prc_peak_relative']=values
    for key,values in spider.items():
        for k,v in zip(('I','Q','U'),values):arrays[key+'_spider_'+k]=v
    return result,arrays

def run(a):
    if a.output.exists() or a.figure_copy.exists():raise ValueError('Use fresh output and figure-copy directories')
    prepared={site:load_site(a.lamp_fit_root,site,a.parallel,a.perpendicular) for site in SITES}
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(11,5.2),sharey=True)
    fig.subplots_adjust(left=.08,right=.985,bottom=.32,top=.82,wspace=.14)
    maxprc=max(max(r['measured_camera_green_proxy']['maximum_absolute_prc'],*[v['maximum_absolute_prc'] for v in r['predicted_spider'].values()]) for r,_ in prepared.values())
    for ax,site in zip(axes,SITES):
        report,arrays=prepared[site]
        for key,label,style in [('measured','Measured green (spider proxy)','--'),('natural','Natural pattern; no ALAN',':'),('HPS','HPS: fitted amount','-'),('LED','LED: fitted amount','-')]:
            ax.plot(arrays['angle_deg'],arrays[key+'_absolute_prc_peak_relative'],color=COLORS[key],ls=style,lw=1.8 if key!='natural' else 1.3,label=label)
        ax.set(xlabel='Receptor axis relative to each curve’s peak (°)',xlim=(0,180),ylim=(0,maxprc*1.12),title='Museum' if site=='museum' else site)
        ax.set_xticks([0,45,90,135,180]);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.15)
    axes[0].set_ylabel('Absolute integrated receptor contrast |PRC|')
    fig.legend(*axes[1].get_legend_handles_labels(),frameon=False,fontsize=9,loc='lower center',bbox_to_anchor=(.5,.015),ncol=2)
    fig.suptitle('Spider receptor contrast at the DoLP-fitted light amounts',fontsize=12)
    fig.text(.5,.18,'Zenith-centred 60° field; 510 nm pigment model; existing HPS/LED amounts retained.',ha='center',fontsize=9)
    fig.text(.008,.995,'E',ha='left',va='top',fontsize=18,fontweight='bold')
    a.output.mkdir(parents=True);panel=a.output/'panel';panel.mkdir()
    for ext in ('png','pdf','svg'):fig.savefig(panel/('fig02e_spider_prc.'+ext),dpi=300)
    plt.close(fig)
    rows=[]
    for site,(report,arrays) in prepared.items():
        np.savez_compressed(a.output/(site+'_prc_arrays.npz'),**arrays)
        for response,values in [('camera_green',report['predicted_camera_green']),('spider_510',report['predicted_spider'])]:
            for model,value in values.items():rows.append(dict(site=site,response=response,model=model,retained_lamp_amount=report['lamp_amounts'].get(model,0.),maximum_absolute_prc=value['maximum_absolute_prc'],heading_median_absolute_prc=value['continuous_heading_median_absolute_prc'],integrated_dolp=value['integrated_dolp'],measured_green_proxy_maximum=report['measured_camera_green_proxy']['maximum_absolute_prc'],common_pixels=report['common_pixels']))
        with (panel/(site+'_prc_curves.csv')).open('w',newline='') as stream:
            w=csv.writer(stream);w.writerow(['angle_relative_to_own_peak_deg','measured_green_proxy','natural_spider','HPS_spider','LED_spider'])
            w.writerows(zip(arrays['angle_deg'],*[arrays[k+'_absolute_prc_peak_relative'] for k in ('measured','natural','HPS','LED')]))
    with (panel/'prc_values.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(subfigure='2E',sites={s:r for s,(r,_) in prepared.items()},absorbance_parallel=a.parallel,absorbance_perpendicular=a.perpendicular,
        definition='PRC=ln(R1/R2), orthogonal receptor pair; sum response-weighted I/Q/U over common field before log contrast',
        spatial_weighting='Equal included binned equisolid pixels; same physical common support as 2B/C',
        curve_alignment='Each curve relative to its own peak; amplitude comparison only, no compass-heading agreement or analyzer-zero calibration claimed',
        lamp_amounts_refitted=False,natural_pattern_refitted=False,atmospheric_depolarization_multiplier=1.,
        script_sha256=digest(__file__),pigment_module_sha256=digest(Path(__file__).with_name('spider_spectral_lunar.py')),
        prc_module_sha256=digest(Path(__file__).with_name('compare_spider_mixed_prc.py')),
        output_arrays_sha256={s:digest(a.output/(s+'_prc_arrays.npz')) for s in SITES},
        limitations=['Measured camera-green PRC is a spider-response proxy, not a spectrally reconstructed measured retinal signal.',
        'Maximum/heading-median magnitudes remove one unknown constant analyzer zero; off-axis optical transport remains idealized.',
        'Jones zenith lunar spectrum applied uniformly; retained solar proxy and generic HPS/LED templates; no additional atmospheric transfer.',
        'Fitted lamp amounts remain relative model band energy, not measured site radiance, lux or electrical power.',
        'Agreement is a derived comparison using the DoLP-fitted data; PRC is not independently fitted here.'])
    for dest in (a.output,panel):(dest/'prc_comparison.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    archive_figure(panel,a.figure_copy)
    print(json.dumps(rows,indent=2));print('Saved',a.figure_copy)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lamp-fit-root',type=Path,default=Path('data/processed/paper1_fig02_jones_01'))
    p.add_argument('--parallel',type=float,default=.4);p.add_argument('--perpendicular',type=float,default=.04)
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_fig02e_prc_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/fig02e/v01'))
    a=p.parse_args()
    if not 0<=a.perpendicular<a.parallel:p.error('Require 0 <= perpendicular < parallel absorbance')
    try:run(a)
    except (OSError,ValueError,KeyError,TypeError) as exc:p.error(str(exc))
if __name__=='__main__':main()
