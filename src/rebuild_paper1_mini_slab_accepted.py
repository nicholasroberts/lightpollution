"""Rebuild visually accepted MINI/slabhouse Stokes without changing numerical flags."""
import argparse,copy,json
from pathlib import Path
import subprocess,sys
import numpy as np
from correct_spider_analyzer_sign import digest,roll
from lock_spider_site_registration import warp
from reconstruct_spider_eye_contrast import tiff_channel,combine_replicates
from run_paper1_oxford_natural_fits import export_reused_stokes

SITES=('minifactory','slabhouse')
def nominal_sign(lock):
    transforms={int(Path(t['filename']).stem):t for t in lock['transforms']}
    signs=[]
    for group in lock['analyzer_groups']:
        angles=np.array([roll(transforms[n]) for n in group]);angles-=angles[0]
        nominal=np.array([0,45,90,135])
        good=[s for s in (-1,1) if np.max(abs((angles-s*nominal+90)%180-90))<10]
        if len(good)!=1:raise ValueError('Ambiguous nominal analyzer sequence')
        signs+=good
    if not signs or len(set(signs))!=1:raise ValueError('Inconsistent nominal sequences')
    return signs[0]

def run(a):
    if a.output.exists():raise ValueError('Use a fresh output directory')
    source=a.repair_root/'locked_site_references.json'
    original=json.loads(source.read_text());checks=json.loads((a.repair_root/'reference_sha256.json').read_text())
    for rel,sha in checks.items():
        p=a.repair_root/rel
        if a.repair_root.resolve() not in p.resolve().parents or digest(p)!=sha:
            raise ValueError('Repair source changed: '+str(p))
    prepared=[]
    for site in SITES:
        lock=copy.deepcopy(original['sites'][site]);points=json.loads((a.points_root/(site+'_reference_star_points.json')).read_text())
        if lock['repair']['points_sha256']!=digest(a.points_root/(site+'_reference_star_points.json')):
            raise ValueError('Celestial picks changed')
        images={}
        for rec in lock['raw_inputs']:
            path=Path(rec['path'])
            if digest(path)!=rec['sha256']:raise ValueError('Source TIFF changed')
            images[path.name]=tiff_channel(path,None)[0]
        aligned={}
        for t in lock['transforms']:
            name=t['filename'];mapping=t.get('fisheye_mapping')
            if mapping is None:
                if t.get('source_to_reference_xy') is None:raise ValueError('No usable transform: '+site+'/'+name)
                mapping=np.asarray(t['source_to_reference_xy'])
            aligned[name]=images[name] if name=='1.tif' else warp(images[name],mapping)
        sign=nominal_sign(lock)
        i,q,u,_=combine_replicates(([aligned[str(n)+'.tif'] for n in g] for g in lock['analyzer_groups']),'linear_stokes')
        u=sign*u
        prepared.append((site,lock,i,q,u,sign))
    a.output.mkdir(parents=True);summary=[]
    for site,lock,i,q,u,sign in prepared:
        base=a.output/site;reg=base/'registration';reg.mkdir(parents=True)
        lock['status']='visually_accepted_with_numerical_registration_warnings'
        lock['visual_alignment_status']='investigator_accepted_2026-12-14'
        lock['visual_acceptance_note']='Investigator judged firm skyline adequate; moving cloud and large tree are not registration targets. Original numerical flags retained, not relabelled PASS.'
        lock['numerically_failed_exposures']=[t['filename'] for t in lock['transforms'] if not t['quality'].get('numerical_pass')]
        lock['analyzer_stokes_convention']=dict(nominal_sequence_sign=sign,applied_U_multiplier=sign,
            decision_source='Source-to-reference landmark roll; sequence inference independent of numerical acceptance and polarization',
            numerical_warnings_retained=True)
        lock['moon_position_status']='observed_moon_selected_by_investigator_2026-12-14'
        lock['celestial_orientation']=dict(handedness='reversed',
            decision_source='Previously matched uploaded stars, independent of polarization')
        lp=base/'locked_site_references.json';lp.write_text(json.dumps(dict(sites={site:lock}),indent=2)+'\n')
        sp=reg/'linear_stokes.npz';np.savez_compressed(sp,I=i,Q=q,U=u)
        export_reused_stokes(base/'camera_export',site,sp,lp,dict(I=i,Q=q,U=u))
        # Correct the export's generic reuse label: arrays were rebuilt from original TIFFs.
        ap=base/'camera_export/stokes_audit.json';audit=json.loads(ap.read_text())
        audit.update(status='one_pass_rebuild_from_visually_accepted_transforms',
                     registration_refitted=False,raw_recomputed=True,
                     additional_analyzer_sign_correction=True,applied_U_multiplier=sign,
                     note='I/Q/U rebuilt from linear green TIFFs with existing transforms; nominal sign applied once.')
        ap.write_text(json.dumps(audit,indent=2)+'\n')
        (base/'source_lock_path.txt').write_text(str(lp.resolve())+'\n')
        subprocess.run([sys.executable,str(Path(__file__).with_name('rotate_spider_measured_north.py')),
            '--reference-lock',str(lp),'--audit',str(base/'camera_export'),'--site',site,
            '--handedness','reversed','--output',str(base/'north')],check=True)
        summary.append(dict(site=site,status=lock['status'],numerical_warnings=lock['numerically_failed_exposures'],
            analyzer_sign=sign,north_preview=str(base/'north/DoLP_AoP_north.png'),
            sky_mask_status='clear-sky mask must be reviewed before model fitting'))
    (a.output/'accepted_rebuild_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repair-root',type=Path,default=Path('data/processed/paper1_mini_slab_repair_01'))
    p.add_argument('--points-root',type=Path,default=Path('config/paper1/remaining_picks_20261214'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_mini_slab_accepted_01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))
if __name__=='__main__':main()
