"""Archive Supplementary Figure 7 from the completed Ounsdale fit, without refitting."""
import argparse,csv,json,shutil
from pathlib import Path
from types import SimpleNamespace
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plot_paper1_two_site_solar_lunar import render_saved_site
from run_paper1_oxford_natural_fits import digest

def run(a):
    if a.figure_copy.exists():raise ValueError('Use a fresh figure-copy directory')
    root=a.reuse_root;lp=Path((root/'source_lock_path.txt').read_text().strip())
    fit=json.loads((root/'fit/solar_lunar_fit.json').read_text())
    if fit['site']!='Ounsdale':raise ValueError('Expected Ounsdale fit')
    lock=json.loads(lp.read_text())['sites']['Ounsdale']
    if lock.get('visual_alignment_status')!='investigator_accepted_2026-12-14':raise ValueError('Reviewed alignment missing')
    plt.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axes=plt.subplots(2,4,figsize=(14,7.8),layout='constrained')
    try:
        report=render_saved_site(SimpleNamespace(fit=root/'fit',north=root/'north',reference_lock=lp),fig,axes)
        for row,quantity in enumerate(('DoLP','AoP')):
            axes[row,0].text(-.04,.5,'Ounsdale — '+quantity,transform=axes[row,0].transAxes,rotation=90,ha='right',va='center',fontsize=11)
        fig.suptitle('Supplementary Figure 7 — Ounsdale\nStar-anchored; shared mixture/separation; no ALAN or fitted dilution',fontsize=13)
        a.figure_copy.mkdir(parents=True)
        for ext in ('png','pdf','svg'):fig.savefig(a.figure_copy/('supp_fig07.'+ext),dpi=300)
    finally:plt.close(fig)
    report['spatial_fit_metrics']=fit['metrics']
    (a.figure_copy/'figure_values.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    row=dict(site='Ounsdale',utc=fit['solar']['utc'],sun_elevation_deg=fit['solar']['sun_elevation_deg'],
        moon_elevation_deg=fit['astronomical_anchor']['moon_elevation_deg'],solar_fraction=fit['solar_fraction'],lunar_fraction=fit['lunar_fraction'],
        neutral_separation_deg=fit['neutral_separation_deg'],fraction_on_boundary=fit['fraction_on_boundary'],separation_on_boundary=fit['separation_on_boundary'])
    for model in ('lunar_only','solar_only','combined'):row[model+'_withheld_rms_deg']=fit['metrics'][model]['pooled_withheld']['rms_deg']
    (a.figure_copy/'site_fit_summary.json').write_text(json.dumps([row],indent=2)+'\n')
    with (a.figure_copy/'site_fit_summary.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(row));writer.writeheader();writer.writerow(row)
    dest=a.figure_copy/'results/Ounsdale';shutil.copytree(root/'fit',dest/'fit')
    shutil.copy2(lp,dest/'locked_site_references.json')
    for name in ('stellar_orientation.json',):shutil.copy2(root/name,dest/name)
    shutil.copy2(root/'north/north_rotation.json',dest/'north_rotation.json')
    shutil.copy2(root/'north/DoLP_AoP_north.png',dest/'DoLP_AoP_north.png')
    provenance=dict(source_root=str(root),source_lock_sha256=digest(lp),source_north_arrays_sha256=digest(root/'north/north_stokes.npz'),
        source_fit_sha256=digest(root/'fit/solar_lunar_fit.json'),script_sha256=digest(__file__),fit_repeated=False,registration_repeated=False,
        numerical_warnings_retained=lock.get('numerically_failed_exposures'),moon_status=lock.get('moon_position_status'),
        note='Existing renderer aligns theoretical AoP to the measured analyzer basis for display; this is not independent absolute analyzer calibration. Zero solar weight is a boundary optimum, not a measured absence of solar photons.')
    (a.figure_copy/'archive_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    (a.figure_copy/'archive_sha256.json').write_text(json.dumps({str(p.relative_to(a.figure_copy)):digest(p) for p in a.figure_copy.rglob('*') if p.is_file()},indent=2)+'\n')
    print(json.dumps(row,indent=2));print('Saved',a.figure_copy)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reuse-root',type=Path,default=Path('data/processed/paper1_ounsdale_natural_fit_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/supplemental/supp_fig07/v01'))
    a=p.parse_args()
    try:run(a)
    except (ValueError,KeyError,OSError) as exc:p.error(str(exc))
if __name__=='__main__':main()
