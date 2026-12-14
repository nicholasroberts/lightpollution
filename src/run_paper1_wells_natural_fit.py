"""Reconstruct reviewed Wells registration and fit the natural solar/lunar pattern."""
import argparse,copy,csv,json,subprocess,sys
from pathlib import Path
import numpy as np
from correct_spider_analyzer_sign import digest
from lock_spider_site_registration import warp
from reconstruct_spider_eye_contrast import tiff_channel,combine_replicates
from rebuild_paper1_mini_slab_accepted import nominal_sign
from run_paper1_oxford_natural_fits import export_reused_stokes

def run(a):
    if a.output.exists():raise ValueError('Use a fresh output directory')
    source=a.registration_root/'locked_site_references.json'
    checks=json.loads((a.registration_root/'reference_sha256.json').read_text())
    for rel,sha in checks.items():
        path=a.registration_root/rel
        if a.registration_root.resolve() not in path.resolve().parents or digest(path)!=sha:raise ValueError('Registration source changed: '+str(path))
    if checks.get('locked_site_references.json')!=digest(source):raise ValueError('Source lock not covered by checksums')
    lock=copy.deepcopy(json.loads(source.read_text())['sites']['Wells'])
    if lock.get('radiometry_status')!='black_subtracted_linear_camera_green':raise ValueError('Require linear green')
    if len(lock['transforms'])!=12 or not all(t['quality'].get('numerical_pass') for t in lock['transforms']):raise ValueError('Expected twelve passing reviewed transforms')
    if lock.get('analyzer_groups')!=[[1,4,7,10],[2,5,8,11],[3,6,9,12]]:raise ValueError('Analyzer grouping differs')
    if lock['celestial_orientation']['handedness']!='reversed':raise ValueError('Stellar parity differs')
    anchor=lock['astronomical_anchor']
    if anchor['utc']!='2019-05-20T23:31:23':raise ValueError('Capture UTC changed')
    images={}
    for rec in lock['raw_inputs']:
        path=Path(rec['path'])
        if digest(path)!=rec['sha256']:raise ValueError('RAW TIFF changed: '+str(path))
        images[path.name]=tiff_channel(path,None)[0]
    aligned={}
    for t in lock['transforms']:
        name=t['filename'];mapping=t.get('fisheye_mapping')
        if mapping is None:
            if t.get('source_to_reference_xy') is None:raise ValueError('Missing transform')
            mapping=np.asarray(t['source_to_reference_xy'])
        aligned[name]=images[name] if name=='1.tif' else warp(images[name],mapping)
    sign=nominal_sign(lock)
    i,q,u,_=combine_replicates(([aligned[str(n)+'.tif'] for n in g] for g in lock['analyzer_groups']),'linear_stokes');u=sign*u
    lock.update(status='numerical_pass_and_assistant_overlay_review_complete',visual_alignment_status='assistant_reviewed_uploaded_overlay_2026-12-14',
        visual_acceptance_note='Uploaded cathedral/skyline edges overlap consistently; all original numerical checks pass. No investigator acceptance statement inferred.',
        north_orientation_status='seven_star_orientation',numerically_failed_exposures=[],
        analyzer_stokes_convention=dict(nominal_sequence_sign=sign,applied_U_multiplier=sign,decision_source='Landmark roll; independent of celestial parity and polarization'))
    reg=a.output/'registration';reg.mkdir(parents=True)
    lp=a.output/'locked_site_references.json';lp.write_text(json.dumps(dict(sites={'Wells':lock}),indent=2)+'\n')
    sp=reg/'linear_stokes.npz';np.savez_compressed(sp,I=i,Q=q,U=u)
    export_reused_stokes(a.output/'camera_export','Wells',sp,lp,dict(I=i,Q=q,U=u))
    ap=a.output/'camera_export/stokes_audit.json';audit=json.loads(ap.read_text());audit.update(status='one_pass_reconstruction_from_reviewed_transforms',raw_recomputed=True,registration_refitted=False,additional_analyzer_sign_correction=True,applied_U_multiplier=sign,note='Original linear TIFFs warped once; nominal U sign applied once; sky parity handled separately by north rotation.');ap.write_text(json.dumps(audit,indent=2)+'\n')
    (a.output/'source_lock_path.txt').write_text(str(lp.resolve())+'\n')
    # Separate explicit reference for this newly added site; do not alter the verified 18-site table.
    reference=a.output/'Wells_observer_reference.csv'
    with reference.open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=['source_filename','site_id','latitude','longitude','coordinate_status']);w.writeheader();w.writerow(dict(source_filename='Wells.csv',site_id=anchor['site_id'],latitude=anchor['latitude_deg'],longitude=anchor['longitude_deg'],coordinate_status=anchor['observer_status']))
    def call(script,*args):subprocess.run([sys.executable,str(Path(__file__).with_name(script)),*map(str,args)],check=True)
    call('rotate_spider_measured_north.py','--reference-lock',lp,'--audit',a.output/'camera_export','--site','Wells','--handedness','reversed','--output',a.output/'north')
    call('fit_paper1_solar_lunar_angle.py','--reference-lock',lp,'--north',a.output/'north','--site','Wells','--reference',reference,'--neutral-separation-deg',70,'--fit-neutral-separation','--output',a.output/'fit')
    fit=json.loads((a.output/'fit/solar_lunar_fit.json').read_text())
    summary=dict(site='Wells',utc=anchor['utc'],sun_elevation_deg=fit['solar']['sun_elevation_deg'],moon_elevation_deg=anchor['moon_elevation_deg'],solar_fraction=fit['solar_fraction'],lunar_fraction=fit['lunar_fraction'],neutral_separation_deg=fit['neutral_separation_deg'],fraction_on_boundary=fit['fraction_on_boundary'],observer_status=anchor['observer_status'])
    for model in ('lunar_only','solar_only','combined'):summary[model+'_withheld_rms_deg']=fit['metrics'][model]['pooled_withheld']['rms_deg']
    (a.output/'site_fit_summary.json').write_text(json.dumps([summary],indent=2)+'\n')
    (a.output/'reconstruction_provenance.json').write_text(json.dumps(dict(source_lock_sha256=digest(source),source_reference_checks_sha256=digest(a.registration_root/'reference_sha256.json'),script_sha256=digest(__file__),source_transforms_reused=True,source_observer_reference_sha256=digest(reference),new_angular_calibration=False,registration_refitted=False),indent=2)+'\n')
    print(json.dumps(summary,indent=2));print('Saved',a.output)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--registration-root',type=Path,default=Path('data/processed/paper1_wells_registration_01'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_wells_natural_fit_01'))
    a=p.parse_args()
    try:run(a)
    except (ValueError,KeyError,OSError) as exc:p.error(str(exc))
if __name__=='__main__':main()
