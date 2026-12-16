"""Figure 2D: existing spider pigment proxy and D850 green photon sensitivities."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from spider_spectral_lunar import pigment_proxy
from paper1_figure_archive import archive_figure,digest

ROOT=Path(__file__).resolve().parents[1]
def run(a):
    if a.output.exists() or a.figure_copy.exists():raise ValueError('Use fresh output and figure-copy directories')
    data=np.genfromtxt(a.camera_response,delimiter=',',names=True)
    if not {'wavelength_nm','green_photon_response'}<=set(data.dtype.names or []):raise ValueError('Invalid D850 response columns')
    wave=np.asarray(data['wavelength_nm']);green=np.asarray(data['green_photon_response'])
    if wave.ndim!=1 or len(wave)<2 or not np.isfinite(wave).all() or np.any(np.diff(wave)<=0):raise ValueError('Invalid wavelength axis')
    if not np.isfinite(green).all() or np.any(green<0) or green.max()<=0 or wave[0]>400 or wave[-1]<700:raise ValueError('Invalid response or insufficient 400–700nm coverage')
    fit_checks={}
    if a.lamp_fit_root:
        for site in ('Cottage','museum'):
            path=a.lamp_fit_root/site/'fit/lamp_DoLP_fit.json';report=json.loads(path.read_text())
            if report['site']!=site or report['camera_response']['sha256']!=digest(a.camera_response):raise ValueError('Response differs from saved Figure2 fit: '+site)
            fit_checks[site]=dict(path=str(path),sha256=digest(path),camera_response_matches=True)
    w=np.unique(np.r_[np.arange(400.,701.),wave[(wave>=400)&(wave<=700)]])
    # Match 2B/C normalization exactly, using maximum of the full stored response.
    camera=np.interp(w,wave,green)/green.max()
    spider=pigment_proxy(w,peak_nm=510.,uv_amplitude=0.)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(7.4,4.5),layout='constrained')
    ax.plot(w,spider,color='#009E73',lw=2.3,label='Spider pigment model (λmax = 510 nm)')
    ax.plot(w,camera,color='#555555',lw=2.1,ls='--',label='Nikon D850 green channel')
    ax.set(xlabel='Wavelength (nm)',ylabel='Relative photon sensitivity',xlim=(400,700),ylim=(0,1.07),title='Spider and camera spectral sensitivity')
    ax.set_xticks(np.arange(400,701,50));ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False,fontsize=10,loc='upper right')
    fig.text(.015,.99,'D',ha='left',va='top',fontsize=18,fontweight='bold')
    a.output.mkdir(parents=True);panel=a.output/'panel';panel.mkdir()
    for ext in ('png','pdf','svg'):fig.savefig(panel/('fig02d_spectral_sensitivity.'+ext),dpi=300)
    plt.close(fig)
    np.savetxt(panel/'spectral_sensitivities.csv',np.column_stack([w,spider,camera,w*spider,w*camera]),delimiter=',',comments='',
        header='wavelength_nm,spider_relative_photon_sensitivity,D850_green_relative_photon_sensitivity,spider_energy_weight_proportional,D850_green_energy_weight_proportional')
    report=dict(subfigure='2D',band_nm=[400,700],curves='Relative photon sensitivities; no spectra or lamp amounts fitted',
        camera_response=dict(path=str(a.camera_response),sha256=digest(a.camera_response),column='green_photon_response',normalization='Maximum of full stored response; same as 2B/C',
            sampled_peak_wavelength_nm=float(w[np.argmax(camera)]),description='Existing published ELF D850 green response; added polarizer not included in response calibration'),
        spider=dict(model='Existing Stavenga alpha-band pigment proxy',peak_wavelength_nm=510.,uv_amplitude=0.,module_sha256=digest(Path(__file__).with_name('spider_spectral_lunar.py')),
            description='Assumed spider green-sensitive pigment shape; not a directly measured Drassodes receptor spectrum or molecular identification'),
        energy_weighting='For spectral radiant-energy integration multiply photon sensitivity by wavelength once, proportional to photon number; wavelength-weighted columns saved but not plotted',
        saved_2BC_fit_checks=fit_checks,script_sha256=digest(__file__),registration_or_fit_changed=False)
    (panel/'spectral_sensitivity_provenance.json').write_text(json.dumps(report,indent=2)+'\n')
    archive_figure(panel,a.figure_copy)
    print('D850 sampled photon-response peak:',report['camera_response']['sampled_peak_wavelength_nm'],'nm');print('Saved',a.figure_copy)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--camera-response',type=Path,default=ROOT/'data/reference/d850_elf_response.csv')
    p.add_argument('--lamp-fit-root',type=Path,help='Completed Jones Figure2 root; verify same camera response hashes at both sites')
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_fig02d_sensitivity_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/fig02d/v01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))
if __name__=='__main__':main()
