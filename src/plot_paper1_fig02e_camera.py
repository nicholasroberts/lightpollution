"""Matched camera-green PRC comparison using fixed Figure 2B/C amounts."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from plot_paper1_fig02e import load_site,SITES,COLORS
from compare_spider_mixed_prc import curve
from paper1_figure_archive import archive_figure,digest


def camera_comparison(report,angle):
    measured=report['measured_camera_green_proxy']
    values={'measured':measured,**report['predicted_camera_green']}
    curves={k:abs(curve(v,angle,True)) for k,v in values.items()}
    rows=[]
    for lamp in ('HPS','LED'):
        model=values[lamp]
        rows.append(dict(site=report['site'],lamp=lamp,fixed_2BC_amount=report['lamp_amounts'][lamp],
            measured_maximum_prc=measured['maximum_absolute_prc'],predicted_maximum_prc=model['maximum_absolute_prc'],
            predicted_minus_measured=model['maximum_absolute_prc']-measured['maximum_absolute_prc'],
            peak_relative_curve_rms=float(np.sqrt(np.mean((curves[lamp]-curves['measured'])**2))),
            measured_integrated_dolp=measured['integrated_dolp'],predicted_integrated_dolp=model['integrated_dolp'],
            common_pixels=report['common_pixels']))
    return curves,rows


def run(a):
    if a.output.exists() or a.figure_copy.exists():raise ValueError('Use fresh output and figure-copy directories')
    prepared={s:load_site(a.lamp_fit_root,s,a.parallel,a.perpendicular)[0] for s in SITES}
    angle=np.linspace(0,180,721)
    results={s:camera_comparison(r,angle) for s,r in prepared.items()}
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,5.2),sharey=True)
    fig.subplots_adjust(left=.08,right=.985,bottom=.32,top=.82,wspace=.14)
    ymax=max(float(v.max()) for curves,_ in results.values() for v in curves.values())*1.12
    labels={'measured':'Measured camera-green','natural':'Natural pattern; no ALAN','HPS':'HPS: fixed spatial-fit amount','LED':'LED: fixed spatial-fit amount'}
    for ax,site in zip(axes,SITES):
        curves,_=results[site]
        for k,style,width in [('natural',':',1.3),('HPS','-',2.6),('LED','--',1.8),('measured','-.',1.6)]:
            ax.plot(angle,curves[k],color=COLORS[k],ls=style,lw=width,label=labels[k])
        ax.set(title='Museum' if site=='museum' else site,xlabel='Receptor axis relative to each curve’s peak (°)',xlim=(0,180),ylim=(0,ymax))
        ax.set_xticks([0,45,90,135,180]);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.15)
    axes[0].set_ylabel('Absolute integrated receptor contrast |PRC|')
    fig.suptitle('Camera-band PRC with spider receptor properties',fontsize=13)
    fig.text(.008,.995,'E',fontsize=18,fontweight='bold',va='top')
    fig.text(.5,.18,'Same camera band and 60° field; original 2B/C amounts. HPS/LED curves overlap.',ha='center',fontsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.015),ncol=2,frameon=False,fontsize=9)
    a.output.mkdir(parents=True);panel=a.output/'panel';panel.mkdir()
    for ext in ('png','pdf','svg'):fig.savefig(panel/('fig02e_camera_prc.'+ext),dpi=300)
    plt.close(fig)
    rows=[]
    for site,(curves,site_rows) in results.items():
        rows.extend(site_rows)
        with (panel/(site+'_camera_prc_curves.csv')).open('w',newline='') as f:
            w=csv.writer(f);keys=['measured','natural','HPS','LED'];w.writerow(['angle_relative_to_own_peak_deg']+keys);w.writerows(zip(angle,*[curves[k] for k in keys]))
    with (panel/'camera_prc_comparison.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(method='Identical camera-green response and receptor absorbances for measured/model Stokes',
        lamp_amounts_refitted=False,spectral_conversion_applied=False,absorbance_parallel=a.parallel,absorbance_perpendicular=a.perpendicular,
        sites=prepared,comparison=rows,script_sha256=digest(__file__),
        interpretation=['Camera-band receptor contrast, not independently measured spider-spectral PRC.',
        'Stokes summed over unchanged 2B/C support before PRC; each curve aligned to its own maximum, so amplitude comparison only.',
        'Fixed lamp spectra enter original camera predictions only. HPS/LED camera predictions are equivalent under the fitted uniform unpolarized additive model.',
        'Spatial DoLP optimization need not minimize integrated PRC residual because intensity weighting and AoP cancellation also matter.'])
    for d in (a.output,panel):(d/'camera_prc_comparison.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    archive_figure(panel,a.figure_copy);print(json.dumps(rows,indent=2));print('Saved',a.figure_copy)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lamp-fit-root',type=Path,default=Path('data/processed/paper1_fig02_jones_01'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_fig02e_camera_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/fig02e/v04'))
    p.add_argument('--parallel',type=float,default=.4);p.add_argument('--perpendicular',type=float,default=.04)
    a=p.parse_args()
    if not 0<=a.perpendicular<a.parallel:p.error('Require 0 <= perpendicular < parallel')
    try:run(a)
    except (OSError,ValueError,KeyError,TypeError) as exc:p.error(str(exc))
if __name__=='__main__':main()
