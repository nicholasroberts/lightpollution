"""Fit accepted MINI/slabhouse north products; Supplementary Figure 6."""
import argparse,csv,json,shutil,subprocess,sys
from pathlib import Path
from run_paper1_oxford_natural_fits import digest,render
SITES=('minifactory','slabhouse')

def run(a):
    if a.output.exists() or a.figure_copy.exists():raise ValueError('Use fresh output and figure-copy directories')
    prepared=[]
    for site in SITES:
        old=a.reuse_root/site
        lp=Path((old/'source_lock_path.txt').read_text().strip())
        nr=json.loads((old/'north/north_rotation.json').read_text())
        if nr['site']!=site or nr['source_lock_sha256']!=digest(lp):
            raise ValueError('North/lock mismatch: '+site)
        lock=json.loads(lp.read_text())['sites'][site]
        if lock.get('status')!='visually_accepted_with_numerical_registration_warnings':
            raise ValueError('Expected reviewed reconstruction: '+site)
        if lock.get('analyzer_stokes_convention',{}).get('applied_U_multiplier')!=1:
            raise ValueError('Reviewed signed sequence differs: '+site)
        prepared.append((site,old,lp))
    a.output.mkdir(parents=True);reports={};rows=[]
    for site,old,lp in prepared:
        base=a.output/site;base.mkdir()
        (base/'source_lock_path.txt').write_text(str(lp.resolve())+'\n')
        (base/'north').symlink_to((old/'north').resolve(),target_is_directory=True)
        subprocess.run([sys.executable,str(Path(__file__).with_name('fit_paper1_solar_lunar_angle.py')),
            '--reference-lock',str(lp),'--north',str(base/'north'),'--site',site,
            '--neutral-separation-deg','70','--fit-neutral-separation','--output',str(base/'fit')],check=True)
        fit=json.loads((base/'fit/solar_lunar_fit.json').read_text());reports[site]=fit
        row=dict(site=site,utc=fit['solar']['utc'],sun_elevation_deg=fit['solar']['sun_elevation_deg'],
            sun_compass_azimuth_deg=fit['solar']['sun_compass_azimuth_deg'],
            moon_elevation_deg=fit['astronomical_anchor']['moon_elevation_deg'],
            solar_fraction=fit['solar_fraction'],neutral_separation_deg=fit['neutral_separation_deg'],
            fraction_on_boundary=fit['fraction_on_boundary'],separation_on_boundary=fit['separation_on_boundary'])
        for model in ('lunar_only','solar_only','combined'):
            row[model+'_withheld_rms_deg']=fit['metrics'][model]['pooled_withheld']['rms_deg']
        rows.append(row)
    render(a.output,a.figure_copy,sites=SITES,title='Supplementary Figure 6 — MINI and Slabhouse\nAccepted registration; shared mixture/separation per site; no ALAN or fitted dilution',stem='supp_fig06')
    (a.figure_copy/'site_fit_summary.json').write_text(json.dumps(rows,indent=2)+'\n')
    with (a.figure_copy/'site_fit_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for site in SITES:shutil.copytree(a.output/site/'fit',a.figure_copy/'results'/site)
    provenance=dict(source_root=str(a.reuse_root),source_north_sha256={site:digest(old/'north/north_stokes.npz') for site,old,_ in prepared},
        manual_cloud_tree_mask_applied=False,field='Existing central fit field and physical/DoLP screening',
        investigator_acceptance='2026-12-14; reconstructions accepted; cloud movement acknowledged at slabhouse',
        numerical_registration_warnings_retained=True,reconstruction_repeated=False,
        limitations=['Moving-cloud artifacts retained; not a clear-sky validation','No claim cloud/tree pixels automatically excluded'])
    (a.figure_copy/'acceptance_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    (a.figure_copy/'archive_sha256.json').write_text(json.dumps({str(p.relative_to(a.figure_copy)):digest(p) for p in a.figure_copy.rglob('*') if p.is_file()},indent=2)+'\n')
    print(json.dumps(rows,indent=2));print('Saved',a.figure_copy)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reuse-root',type=Path,default=Path('data/processed/paper1_mini_slab_accepted_01'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_natural_fit_supp06_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/supplemental/supp_fig06/v01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))
if __name__=='__main__':main()
