"""Star-anchored Waitrose/South Horrington fits and Supplementary Figure 5."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace
import numpy as np
from correct_spider_analyzer_sign import apply as sign_correct, digest, evidence
from run_paper1_oxford_natural_fits import export_reused_stokes, render
from prepare_paper1_stellar_registration import stellar_solution

SITES=('Waitrose','southhorrington')
SETTINGS={
 'Waitrose':dict(latitude=52.575667,longitude=-2.134707,sign=1,
  stokes_sha256='c0c81b544998fc258c26324e1663ac72dd372d98395a567286cd13fd977bf6c7'),
 'southhorrington':dict(latitude=51.214399,longitude=-2.619168,sign=-1,
  stokes_sha256='417c353ca963a9780bb5c0141c74cf178a62da3dbd563c2c055c6af690c2c232')}

def calculate_orientation(points,candidate,anchor,site):
    import ephem
    cfg=SETTINGS[site]
    if anchor['utc'].replace('T',' ').replace('-','/')!=candidate['capture_utc']:
        raise ValueError('Capture UTC differs from star identification: '+site)
    p=dict(points,star_identities=candidate['solutions'][0]['identities'])
    o=ephem.Observer();o.lat=str(cfg['latitude']);o.lon=str(cfg['longitude'])
    o.date=anchor['utc'].replace('T',' ');o.pressure=0;o.elevation=0
    center=np.array(points['reference_center_xy_px']);radius=points['rim_radius_px']
    solution,alternatives,stars=stellar_solution(p,o,center,radius)
    expected=candidate['solutions'][0]
    if solution['handedness']!='reversed' or abs(solution['rms_position_deg']-expected['rms'])>.05:
        raise ValueError('Stellar solution differs from reviewed result: '+site)
    moon=ephem.Moon(o);alt=float(moon.alt);az=float(moon.az)
    beta=(az-np.deg2rad(solution['azimuth_offset_deg']))/solution['azimuth_vs_pixel_angle_sign']
    xy=center+radius*np.sqrt(1-np.sin(alt))*np.array([np.cos(beta),np.sin(beta)])
    return dict(solution=solution,alternatives=alternatives,stars=stars,
        predicted_moon_pixel_xy=xy.tolist(),moon_elevation_deg=float(np.rad2deg(alt)),
        moon_compass_azimuth_deg=float(np.rad2deg(az)),moon_illuminated_percent=float(moon.phase),
        method='Fixed-centre/radius four-plus-star orientation; circular-mean bearing; both parities',
        polarization_used=False,investigator_accepted='2026-12-14',
        limitation='No independent holdout star; RMS is not a confidence interval; original UTC assumptions retained')

def preflight(a):
    candidates=json.loads(a.candidates.read_text());prepared={}
    for site in SITES:
        pointpath=a.points_root/(site+'_reference_star_points.json')
        points=json.loads(pointpath.read_text())
        lockpath=a.registration_root/'runs'/site/'locked_site_references.json'
        if digest(lockpath)!=points['source_lock_sha256']:
            raise ValueError('Picked source lock differs: '+site)
        lock=json.loads(lockpath.read_text())['sites'][site]
        if lock.get('radiometry_status')!='black_subtracted_linear_camera_green':
            raise ValueError('Require linear green: '+site)
        if evidence(lock)[0]!=SETTINGS[site]['sign']:
            raise ValueError('Analyzer sign evidence changed: '+site)
        checks=json.loads((lockpath.parent/'reference_sha256.json').read_text())
        for rel,sha in checks.items():
            path=lockpath.parent/rel
            if lockpath.parent.resolve() not in path.resolve().parents or digest(path)!=sha:
                raise ValueError('Source checksum differs: '+str(path))
        stokes=lockpath.parent/site/'registration/linear_stokes.npz'
        if digest(stokes)!=SETTINGS[site]['stokes_sha256']:
            raise ValueError('Reviewed Stokes differs: '+site)
        ref=next(r for r in lock['raw_inputs'] if Path(r['path']).stem=='1')
        if digest(ref['path'])!=points['reference_sha256'] or ref['sha256']!=points['reference_sha256']:
            raise ValueError('Picked reference image differs: '+site)
        if not np.allclose(lock['reference_center_xy_px'],points['reference_center_xy_px']) or lock['rim_radius_px']!=points['rim_radius_px']:
            raise ValueError('Picked projection differs: '+site)
        orientation=calculate_orientation(points,candidates[site],lock['astronomical_anchor'],site)
        orientation['source_points_sha256']=digest(pointpath)
        prepared[site]=orientation
    return prepared

def run(a):
    if a.output.exists() or a.figure_copy.exists():
        raise ValueError('Use fresh output and figure-copy directories')
    orientations=preflight(a);reports={}
    def call(name,*args):
        subprocess.run([sys.executable,str(Path(__file__).with_name(name)),*map(str,args)],check=True)
    for site in SITES:
        base=a.output/site;original=a.registration_root/'runs'/site/'locked_site_references.json'
        sign_correct(SimpleNamespace(reference_lock=original,sites=[site],output=base/'registration'))
        lockpath=base/'registration/locked_site_references.json'
        payload=json.loads(lockpath.read_text());lock=payload['sites'][site]
        orientation=orientations[site]
        lock['moon_pixel_xy']=orientation['predicted_moon_pixel_xy']
        lock['moon_position_status']='predicted_from_reviewed_stars_and_ephemeris_not_observed'
        lock['north_orientation_status']='investigator_accepted_star_orientation'
        lock['celestial_orientation']=dict(handedness=orientation['solution']['handedness'],
                                           stellar_registration=orientation)
        lock['moon_localization']=dict(status='predicted_from_stars_not_observed',
                                      pixel_xy=lock['moon_pixel_xy'])
        anchor=lock['astronomical_anchor']
        for key in ('moon_elevation_deg','moon_compass_azimuth_deg','moon_illuminated_percent'):
            anchor[key]=orientation[key]
        anchor['flags']=[f for f in anchor.get('flags',[]) if not f.startswith('Ephemeris-only forward anchor:')]
        anchor['flags'].append('Moon predicted from accepted stellar orientation, not observed')
        lockpath.write_text(json.dumps(payload,indent=2)+'\n')
        (lockpath.parent/site/'reference_coords.json').write_text(json.dumps(lock,indent=2)+'\n')
        checks={str(p.relative_to(lockpath.parent)):digest(p) for p in lockpath.parent.rglob('*')
                if p.is_file() and p.name!='reference_sha256.json'}
        (lockpath.parent/'reference_sha256.json').write_text(json.dumps(checks,indent=2)+'\n')
        stokes=lockpath.parent/site/'registration/linear_stokes.npz'
        with np.load(stokes,allow_pickle=False) as z:arrays={k:np.array(z[k]) for k in ('I','Q','U')}
        export_reused_stokes(base/'camera_export',site,stokes,lockpath,arrays)
        (base/'source_lock_path.txt').write_text(str(lockpath.resolve())+'\n')
        call('rotate_spider_measured_north.py','--reference-lock',lockpath,
             '--audit',base/'camera_export','--site',site,'--handedness','reversed','--output',base/'north')
        call('fit_paper1_solar_lunar_angle.py','--reference-lock',lockpath,
             '--north',base/'north','--site',site,'--neutral-separation-deg',70,
             '--fit-neutral-separation','--output',base/'fit')
        reports[site]=json.loads((base/'fit/solar_lunar_fit.json').read_text())
    summary=[]
    for site,fit in reports.items():
        row=dict(site=site,utc=fit['solar']['utc'],
            moon_elevation_deg=fit['astronomical_anchor']['moon_elevation_deg'],
            moon_compass_azimuth_deg=fit['astronomical_anchor']['moon_compass_azimuth_deg'],
            stellar_rms_deg=orientations[site]['solution']['rms_position_deg'],
            sun_elevation_deg=fit['solar']['sun_elevation_deg'],
            sun_compass_azimuth_deg=fit['solar']['sun_compass_azimuth_deg'],
            solar_fraction=fit['solar_fraction'],lunar_fraction=fit['lunar_fraction'],
            neutral_separation_deg=fit['neutral_separation_deg'],
            fraction_on_boundary=fit['fraction_on_boundary'],separation_on_boundary=fit['separation_on_boundary'])
        for model in ('lunar_only','solar_only','combined'):
            row[model+'_withheld_rms_deg']=fit['metrics'][model]['pooled_withheld']['rms_deg']
        summary.append(row)
    (a.output/'site_fit_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (a.output/'site_fit_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
    render(a.output,a.figure_copy,sites=SITES,
           title="Supplementary Figure 5 — Waitrose and South Horrington\nShared mixture/separation per site; no ALAN or fitted dilution",
           stem='supp_fig03')
    for site in SITES:
        dest=a.figure_copy/'results'/site
        shutil.copytree(a.output/site/'fit',dest)
    for name in ('site_fit_summary.json','site_fit_summary.csv'):
        shutil.copy2(a.output/name,a.figure_copy/name)
    manifest={str(p.relative_to(a.figure_copy)):digest(p) for p in a.figure_copy.rglob('*') if p.is_file()}
    (a.figure_copy/'archive_sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(summary,indent=2));print('Saved',a.figure_copy)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--registration-root',type=Path,default=Path('data/processed/spider_registration_green_all_sites_01'))
    p.add_argument('--points-root',type=Path,default=Path('config/paper1/remaining_picks_20261214'))
    p.add_argument('--candidates',type=Path,default=Path('config/paper1/remaining_celestial_candidates_20261214.json'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_natural_fit_supp05_01'))
    p.add_argument('--figure-copy',type=Path,default=Path('figures/paper1/supplemental/supp_fig03/v01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))

if __name__=='__main__':main()
