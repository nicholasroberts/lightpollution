"""Retry only failed MINI/slabhouse exposures; preserve passing transforms and holdouts."""
import argparse
import copy
import json
from pathlib import Path
import numpy as np
from correct_spider_analyzer_sign import digest
from spider_fisheye_registration import fit_correspondences
from lock_spider_site_registration import warp,edge_display
from reconstruct_spider_eye_contrast import tiff_channel,combine_replicates

SITES=('minifactory','slabhouse')
def run(a):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if a.output.exists():raise ValueError('Use a fresh output directory')
    prepared=[]
    for site in a.sites:
        pointpath=a.points_root/(site+'_reference_star_points.json')
        points=json.loads(pointpath.read_text());lp=Path(points['source_lock_path'])
        if digest(lp)!=points['source_lock_sha256']:raise ValueError('Picked lock changed: '+site)
        lock=json.loads(lp.read_text())['sites'][site]
        checks=json.loads((lp.parent/'reference_sha256.json').read_text())
        if checks.get(lp.name)!=digest(lp):raise ValueError('Source lock checksum mismatch')
        if lock.get('radiometry_status')!='black_subtracted_linear_camera_green':
            raise ValueError('Require saved linear-green registration: '+site)
        images={}
        for rec in lock['raw_inputs']:
            path=Path(rec['path'])
            if digest(path)!=rec['sha256']:raise ValueError('Source TIFF changed: '+str(path))
            image,_=tiff_channel(path,None)
            images[path.name]=image
        if digest(points['reference_path'])!=points['reference_sha256']:
            raise ValueError('Picked reference changed: '+site)
        if not lock.get('analyzer_groups'):raise ValueError('Explicit analyzer groups required')
        prepared.append((site,lp,lock,points,images))
    a.output.mkdir(parents=True)
    summaries=[];locks={}
    for site,lp,old,points,images in prepared:
        lock=copy.deepcopy(old);dest=a.output/site;reg=dest/'registration';reg.mkdir(parents=True)
        center=np.asarray(lock['reference_center_xy_px']);radius=lock['rim_radius_px']
        changes=[];aligned={};originals={t['filename']:t for t in old['transforms']}
        fig,axes=plt.subplots(3,4,figsize=(16,12),layout='constrained')
        reference=edge_display(images['1.tif'])
        for ax,t in zip(axes.flat,lock['transforms']):
            name=t['filename'];before=copy.deepcopy(t)
            if not t['quality'].get('numerical_pass'):
                try:
                    pairs=t['landmark_correspondences']
                    sp=np.asarray(pairs['source_xy_px']);tp=np.asarray(pairs['reference_xy_px'])
                    held=np.asarray(pairs['heldout'],dtype=bool)
                    # Preserve the source holdout partition; do not promote validation landmarks to training.
                    mapping,q,errors=fit_correspondences(sp,tp,center,radius,heldout_mask=held)
                    rotation=np.asarray(mapping['ray_rotation_source_to_reference'])
                    t.update(fisheye_mapping=mapping,source_to_reference_xy=None,quality=q,
                        image_rotation_clockwise_deg=float(np.rad2deg(np.arctan2(rotation[1,0],rotation[0,0]))))
                    t['landmark_correspondences']=dict(pairs,residual_px=errors.tolist())
                    t['repair_provenance']=dict(method='per-exposure constrained fisheye refit from saved landmarks',
                        source_lock_sha256=digest(lp),original_heldout_partition_preserved=True,
                        default_validation_cutoff_px=3.,default_median_limit_px=2.)
                except (KeyError,ValueError) as exc:
                    t['repair_error']=str(exc)
                changes.append(dict(filename=name,before=before['quality'],after=t['quality'],
                                    error=t.get('repair_error')))
            elif t!=originals[name]:
                raise ValueError('Passing transform changed: '+site+'/'+name)
            mapping=t.get('fisheye_mapping')
            if mapping is None and t.get('source_to_reference_xy') is not None:
                mapping=np.asarray(t['source_to_reference_xy'])
            if mapping is not None:
                aligned[name]=images[name] if name=='1.tif' else warp(images[name],mapping)
                edge=edge_display(aligned[name]);ax.imshow(np.stack([reference,edge,edge],axis=-1))
            else:ax.text(.1,.5,t.get('repair_error','No saved transform'),transform=ax.transAxes)
            ax.set_title(name+': '+('PASS' if t['quality'].get('numerical_pass') else 'PENDING'),fontsize=10)
            ax.axis('off')
        for ax in axes.flat[len(lock['transforms']):]:ax.axis('off')
        fig.suptitle(site+' — saved passing transforms retained; only failures retried\nRed reference / cyan aligned; white overlap. Original held-out partition; no relaxed thresholds.')
        fig.savefig(dest/'registration_edges.png',dpi=150);plt.close(fig)
        passed=all(t['quality'].get('numerical_pass') for t in lock['transforms'])
        lock['status']='numerically_locked_awaiting_visual_review' if passed else 'pending_registration_not_for_comparison'
        moon=next(p['pixel_xy'] for p in points['points'] if p['label']=='Moon')
        lock.update(moon_pixel_xy=moon,moon_position_status='investigator_selected_observed_moon_2026-12-14',
            north_orientation_status='pending_derived_celestial_transform',
            north_up_dop_path=None,
            repair=dict(source_lock_sha256=digest(lp),passing_transforms_preserved=True,
                exposure_changes=changes,points_sha256=digest(a.points_root/(site+'_reference_star_points.json')),
                model_code_sha256=digest(Path(__file__).with_name('spider_fisheye_registration.py'))))
        for key in ('camera_to_north_xy','north_rotation_clockwise_deg'):lock.pop(key,None)
        if passed:
            i,q,u,_=combine_replicates(([aligned[str(n)+'.tif'] for n in g] for g in lock['analyzer_groups']),'linear_stokes')
            np.savez_compressed(reg/'linear_stokes.npz',I=i,Q=q,U=u)
            lock['analyzer_sign_status']='nominal_original_equations; signed sequence must be checked before AoP sky fit'
        (dest/'reference_coords.json').write_text(json.dumps(lock,indent=2)+'\n')
        locks[site]=lock
        rootlock=a.output/'locked_site_references.json'
        summaries.append(dict(site=site,status=lock['status'],changes=changes,
                              reference_lock=str(rootlock),overlay=str(dest/'registration_edges.png')))
    (a.output/'locked_site_references.json').write_text(json.dumps(dict(sites=locks),indent=2)+'\n')
    checks={str(p.relative_to(a.output)):digest(p) for p in a.output.rglob('*') if p.is_file()}
    (a.output/'reference_sha256.json').write_text(json.dumps(checks,indent=2)+'\n')
    (a.output/'repair_summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    print(json.dumps(summaries,indent=2))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--points-root',type=Path,default=Path('config/paper1/remaining_picks_20261214'))
    p.add_argument('--sites',nargs='+',choices=SITES,default=list(SITES))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_mini_slab_repair_01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))
if __name__=='__main__':main()
