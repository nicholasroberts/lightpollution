"""Register Wells original linear RAW frames using its own rim and stellar reference."""
import argparse,copy,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from lock_spider_site_registration import landmark_features,match_landmarks,warp,edge_display
from spider_fisheye_registration import fit_correspondences
from reconstruct_spider_eye_contrast import tiff_channel
from prepare_paper1_stellar_registration import stellar_solution,digest

ROOT=Path(__file__).resolve().parents[1]
def run(a):
    import ephem
    if a.output.exists():raise ValueError('Use a fresh output directory')
    points=json.loads(a.points.read_text());candidate=json.loads(a.candidate.read_text())
    picker=Path(points['source_lock_path'])
    if digest(picker)!=points['source_lock_sha256']:raise ValueError('Picked reference lock changed')
    seed=json.loads(picker.read_text())['sites']['Wells'];manifest=json.loads(a.manifest.read_text())
    if digest(a.manifest)!=seed['source_manifest_sha256']:raise ValueError('RAW manifest changed')
    if manifest.get('status')!='linear_raw_green_prepared_not_registered_complete':raise ValueError('Require complete linear green')
    if manifest['analyzer_groups']!=[[1,4,7,10],[2,5,8,11],[3,6,9,12]]:raise ValueError('Unexpected analyzer grouping')
    frames={int(f['exposure']):f for f in manifest['frames']}
    if sorted(frames)!=list(range(1,13)):raise ValueError('Require twelve frames')
    c=np.array(points['reference_center_xy_px']);r=points['rim_radius_px']
    if not np.allclose(c,seed['reference_center_xy_px']) or r!=seed['rim_radius_px']:raise ValueError('Picked geometry changed')
    o=ephem.Observer();o.lat=str(candidate['observer']['latitude_deg']);o.lon=str(candidate['observer']['longitude_deg'])
    o.date=candidate['capture_utc'].replace('T',' ');o.pressure=0;o.elevation=0
    solution,alternatives,stars=stellar_solution(points,o,c,r)
    if solution['handedness']!='reversed' or abs(solution['rms_position_deg']-candidate['solutions'][0]['rms'])>.01:raise ValueError('Stellar solution changed')
    moon=ephem.Moon(o);sun=ephem.Sun(o);alt=float(moon.alt);az=float(moon.az)
    beta=(az-np.deg2rad(solution['azimuth_offset_deg']))/solution['azimuth_vs_pixel_angle_sign']
    moonxy=c+r*np.sqrt(1-np.sin(alt))*np.array([np.cos(beta),np.sin(beta)])
    images={};inputs=[]
    for n,f in sorted(frames.items()):
        path=a.manifest.parent/(str(n)+'.tif')
        if digest(path)!=f['output_sha256']:raise ValueError('RAW TIFF changed: '+str(path))
        image,meta=tiff_channel(path,None)
        if image.shape!=tuple(points['image_shape_yx']) or not np.isfinite(image).all():raise ValueError('Invalid frame geometry/pixels')
        meta.update(radiometry='black_subtracted_linear_camera_green',source_raw_sha256=f['source_sha256'],datetime_original=f['datetime_original']);inputs.append(meta);images[n]=image
    if inputs[0]['sha256']!=points['reference_sha256']:raise ValueError('Picked image differs')
    ref=landmark_features(images[1],c,r);transforms=[]
    a.output.mkdir(parents=True);dest=a.output/'Wells';dest.mkdir()
    fig,axes=plt.subplots(3,4,figsize=(16,12),layout='constrained');reference_edge=edge_display(images[1])
    for n,ax in zip(sorted(images),axes.flat):
        print('Registering Wells '+str(n)+'/12',flush=True)
        try:
            if n==1:
                matrix=np.array([[1.,0.,0.],[0.,1.,0.]]);quality=dict(numerical_pass=True,reference_identity=True);entry=dict(filename='1.tif',source_to_reference_xy=matrix.tolist(),image_rotation_clockwise_deg=0.,quality=quality);aligned=images[1];angle=0.
            else:
                sp,tp=match_landmarks(ref,landmark_features(images[n],c,r))
                matrix,quality,error=fit_correspondences(sp,tp,c,r)
                rot=np.array(matrix['ray_rotation_source_to_reference']);angle=float(np.rad2deg(np.arctan2(rot[1,0],rot[0,0])))
                entry=dict(filename=str(n)+'.tif',fisheye_mapping=matrix,source_to_reference_xy=None,image_rotation_clockwise_deg=angle,quality=quality,
                    landmark_correspondences=dict(source_xy_px=sp.tolist(),reference_xy_px=tp.tolist(),residual_px=error.tolist(),heldout=(np.arange(len(sp))%4==0).tolist()))
                aligned=warp(images[n],matrix)
            edge=edge_display(aligned);ax.imshow(np.stack([reference_edge,edge,edge],axis=-1));ax.set_title(str(n)+'.tif: '+('PASS numerical' if quality['numerical_pass'] else 'PENDING')+f'; rotation {angle:.2f}°',fontsize=9)
        except (ValueError,KeyError) as exc:
            entry=dict(filename=str(n)+'.tif',quality=dict(numerical_pass=False,error=str(exc)));ax.text(.5,.5,str(exc),transform=ax.transAxes,ha='center',wrap=True);ax.set_title(str(n)+'.tif: PENDING')
        transforms.append(entry);ax.add_patch(Circle(c,r,fill=False,color='yellow',lw=.5));ax.axis('off')
    fig.suptitle('Wells: red reference / cyan aligned; white overlap\nIndependent Wells geometry; static outer-field landmarks; visual review required')
    fig.savefig(dest/'registration_edges.png',dpi=150);plt.close(fig)
    lock=copy.deepcopy(seed);all_pass=all(t['quality']['numerical_pass'] for t in transforms)
    lock.update(status='numerically_locked_awaiting_visual_review' if all_pass else 'pending_registration_not_for_comparison',raw_inputs=inputs,transforms=transforms,
        excluded_exposures=manifest['excluded_exposures'],camera_channel='green',linear_raw_manifest_sha256=digest(a.manifest),moon_pixel_xy=moonxy.tolist(),
        moon_position_status='predicted_from_identified_stars_and_ephemeris_not_observed',north_orientation_status='stellar_orientation_derived_exposure_review_pending',
        celestial_orientation=dict(handedness=solution['handedness'],stellar_registration=dict(solution=solution,parity_alternatives=alternatives,stars=stars,source_points_sha256=digest(a.points),polarization_used=False,centre_radius_or_tilt_fitted=False)),
        astronomical_anchor=dict(site_id='wells_cathedral',utc=candidate['capture_utc'],local_time=frames[1]['datetime_original'],timezone='Europe/London',utc_offset_hours=1.,
            timestamp_source='NEF DateTimeOriginal; explicit +01:00 offset in original inventory',moon_elevation_deg=float(np.rad2deg(alt)),moon_compass_azimuth_deg=float(np.rad2deg(az)),moon_illuminated_percent=float(moon.phase),
            latitude_deg=candidate['observer']['latitude_deg'],longitude_deg=candidate['observer']['longitude_deg'],observer_status=candidate['observer']['status'],
            flags=['Approximate cathedral landmark coordinates; exact camera position not surveyed','Moon predicted from identified stars, not independently selected']),
        registration_method='Per-exposure equisolid fisheye from static outer-field SIFT; original 3px inlier / 2px median thresholds; no polarization objective')
    (a.output/'locked_site_references.json').write_text(json.dumps(dict(sites={'Wells':lock}),indent=2,allow_nan=False)+'\n')
    (dest/'reference_coords.json').write_text(json.dumps(lock,indent=2,allow_nan=False)+'\n')
    summary=dict(Wells=dict(status=lock['status'],north_orientation_status=lock['north_orientation_status'],stellar_rms_deg=solution['rms_position_deg'],predicted_moon_pixel_xy=moonxy.tolist(),sun_elevation_deg=float(np.rad2deg(float(sun.alt))),moon_elevation_deg=float(np.rad2deg(alt)),exposures=[dict(filename=t['filename'],quality=t['quality']) for t in transforms]))
    (a.output/'registration_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (a.output/'reference_sha256.json').write_text(json.dumps({str(p.relative_to(a.output)):digest(p) for p in a.output.rglob('*') if p.is_file()},indent=2)+'\n')
    print('Saved',dest/'registration_edges.png');print('Visual review required; no Stokes reconstructed yet.')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,default=Path('data/processed/paper1_wells_linear_green_01/linear_raw_manifest.json'))
    p.add_argument('--points',type=Path,default=ROOT/'config/paper1/Wells_reference_star_points.json')
    p.add_argument('--candidate',type=Path,default=ROOT/'config/paper1/Wells_stellar_match.json')
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_wells_registration_01'))
    a=p.parse_args()
    try:run(a)
    except (ValueError,KeyError,OSError) as exc:p.error(str(exc))
if __name__=='__main__':main()
