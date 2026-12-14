"""Rebuild visually accepted Ounsdale and fit natural components after stellar anchoring."""
import argparse,copy,json,subprocess,sys
from pathlib import Path
import numpy as np
from correct_spider_analyzer_sign import digest
from lock_spider_site_registration import warp
from reconstruct_spider_eye_contrast import tiff_channel,combine_replicates
from rebuild_paper1_mini_slab_accepted import nominal_sign
from run_paper1_oxford_natural_fits import export_reused_stokes
from prepare_paper1_stellar_registration import stellar_solution

ROOT=Path(__file__).resolve().parents[1]
def run(a):
    import ephem
    if a.output.exists():raise ValueError('Use a fresh output directory')
    points=json.loads(a.points.read_text());source=a.registration_root/'locked_site_references.json'
    if digest(source)!=points['source_lock_sha256']:raise ValueError('Picked source lock changed')
    lock=copy.deepcopy(json.loads(source.read_text())['sites']['Ounsdale'])
    review=json.loads((ROOT/'config/paper1/Ounsdale_visual_alignment_review_20261214.json').read_text())
    if review['visual_alignment_status']!='investigator_accepted':raise ValueError('Visual acceptance missing')
    if lock.get('radiometry_status')!='black_subtracted_linear_camera_green':raise ValueError('Require linear green')
    anchor=lock['astronomical_anchor']
    if anchor['utc'].replace('Z','').replace('T',' ')!='2019-04-20 22:10:39':raise ValueError('Capture UTC differs from stellar matching')
    center=np.array(lock['reference_center_xy_px']);radius=lock['rim_radius_px']
    if not np.allclose(center,points['reference_center_xy_px']) or radius!=points['rim_radius_px']:raise ValueError('Picked geometry changed')
    o=ephem.Observer();o.lat='52.536202';o.lon='-2.194967';o.date='2019/04/20 22:10:39';o.pressure=0;o.elevation=0
    solution,alternatives,stars=stellar_solution(points,o,center,radius)
    if solution['handedness']!='reversed' or abs(solution['rms_position_deg']-2.3009668502172635)>.01:raise ValueError('Stellar solution changed')
    moon=ephem.Moon(o);alt=float(moon.alt);az=float(moon.az)
    beta=(az-np.deg2rad(solution['azimuth_offset_deg']))/solution['azimuth_vs_pixel_angle_sign']
    moonxy=center+radius*np.sqrt(1-np.sin(alt))*np.array([np.cos(beta),np.sin(beta)])
    images={}
    for rec in lock['raw_inputs']:
        path=Path(rec['path'])
        if digest(path)!=rec['sha256']:raise ValueError('Source TIFF changed: '+str(path))
        images[path.name]=tiff_channel(path,None)[0]
    ref=next(r for r in lock['raw_inputs'] if Path(r['path']).stem=='1')
    if ref['sha256']!=points['reference_sha256']:raise ValueError('Picked reference differs')
    aligned={}
    for t in lock['transforms']:
        name=t['filename'];mapping=t.get('fisheye_mapping')
        if mapping is None:
            if t.get('source_to_reference_xy') is None:raise ValueError('Missing transform: '+name)
            mapping=np.asarray(t['source_to_reference_xy'])
        aligned[name]=images[name] if name=='1.tif' else warp(images[name],mapping)
    sign=nominal_sign(lock)
    i,q,u,_=combine_replicates(([aligned[str(n)+'.tif'] for n in g] for g in lock['analyzer_groups']),'linear_stokes');u=sign*u
    lock.update(status='visually_accepted_with_numerical_registration_warnings',visual_alignment_status='investigator_accepted_2026-12-14',
        numerically_failed_exposures=[t['filename'] for t in lock['transforms'] if not t['quality'].get('numerical_pass')],
        visual_acceptance_note=review['investigator_statement'],moon_pixel_xy=moonxy.tolist(),
        moon_position_status='predicted_from_identified_stars_and_ephemeris_not_observed',north_orientation_status='seven_star_orientation',
        analyzer_stokes_convention=dict(nominal_sequence_sign=sign,applied_U_multiplier=sign,decision_source='Landmark roll; independent of sky polarization'))
    orientation=dict(solution=solution,parity_alternatives=alternatives,stars=stars,source_points_sha256=digest(a.points),source_lock_sha256=digest(source),
        polarization_used=False,centre_radius_or_tilt_fitted=False,predicted_moon_pixel_xy=moonxy.tolist(),
        limitation='All seven stars used; no independent holdout; RMS is not a confidence interval; existing capture-time assumption retained')
    lock['celestial_orientation']=dict(handedness=solution['handedness'],stellar_registration=orientation)
    anchor.update(moon_elevation_deg=float(np.rad2deg(alt)),moon_compass_azimuth_deg=float(np.rad2deg(az)),moon_illuminated_percent=float(moon.phase))
    anchor['flags']=[s for s in anchor.get('flags',[]) if not s.startswith('Ephemeris-only forward anchor:')]+['Moon pixel predicted from identified stars; Moon not observed']
    reg=a.output/'registration';reg.mkdir(parents=True)
    lp=a.output/'locked_site_references.json';lp.write_text(json.dumps(dict(sites={'Ounsdale':lock}),indent=2)+'\n')
    sp=reg/'linear_stokes.npz';np.savez_compressed(sp,I=i,Q=q,U=u)
    export_reused_stokes(a.output/'camera_export','Ounsdale',sp,lp,dict(I=i,Q=q,U=u))
    ap=a.output/'camera_export/stokes_audit.json';audit=json.loads(ap.read_text());audit.update(status='one_pass_rebuild_from_visually_accepted_transforms',registration_refitted=False,raw_recomputed=True,applied_U_multiplier=sign);ap.write_text(json.dumps(audit,indent=2)+'\n')
    (a.output/'stellar_orientation.json').write_text(json.dumps(orientation,indent=2)+'\n')
    (a.output/'source_lock_path.txt').write_text(str(lp.resolve())+'\n')
    def call(script,*args):subprocess.run([sys.executable,str(Path(__file__).with_name(script)),*map(str,args)],check=True)
    call('rotate_spider_measured_north.py','--reference-lock',lp,'--audit',a.output/'camera_export','--site','Ounsdale','--handedness','reversed','--output',a.output/'north')
    call('fit_paper1_solar_lunar_angle.py','--reference-lock',lp,'--north',a.output/'north','--site','Ounsdale','--neutral-separation-deg',70,'--fit-neutral-separation','--output',a.output/'fit')
    print('Saved Ounsdale north-up preview and natural fit:',a.output)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--registration-root',type=Path,default=Path('data/processed/paper1_ounsdale_static_regions_01'))
    p.add_argument('--points',type=Path,default=ROOT/'config/paper1/Ounsdale_reference_star_points.json')
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_ounsdale_natural_fit_01'))
    a=p.parse_args()
    try:run(a)
    except (ValueError,KeyError,OSError) as exc:p.error(str(exc))
if __name__=='__main__':main()
