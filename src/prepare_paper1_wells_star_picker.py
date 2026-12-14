"""Prepare Wells original-reference star picker with independent provisional rim geometry."""
import argparse,json,subprocess,sys
from pathlib import Path
import numpy as np
import tifffile
from pick_spider_reference_stars import digest

REFERENCE_SHA='278e70fe844eb725e87d314418b9b19fd49de42e4600a4b2e01b339dc68eabe3'
def run(a):
    if a.output.exists():raise ValueError('Use a fresh output directory')
    manifest=json.loads(a.manifest.read_text())
    if manifest.get('status')!='linear_raw_green_prepared_not_registered_complete':raise ValueError('Require complete linear green preparation')
    if manifest['analyzer_groups']!=[[1,4,7,10],[2,5,8,11],[3,6,9,12]]:raise ValueError('Unexpected analyzer groups')
    frames={int(f['exposure']):f for f in manifest['frames']}
    if sorted(frames)!=list(range(1,13)):raise ValueError('Expected twelve exposures')
    reference=a.manifest.parent/'1.tif'
    if digest(reference)!=REFERENCE_SHA or frames[1]['output_sha256']!=REFERENCE_SHA:raise ValueError('Reference differs from inspected Wells image')
    if frames[1]['datetime_original']!='2019:05:21 00:31:23':raise ValueError('Capture time changed')
    image=tifffile.imread(reference)
    if image.shape!=(1332,2000):raise ValueError('Reference geometry changed')
    center=[996.08762735,665.56938539];radius=632.41953644
    lock=dict(site='Wells',status='reference_picker_only_not_registered',reference_center_xy_px=center,rim_radius_px=radius,
        eye_radius_px=radius*np.sin(np.deg2rad(15))/np.sin(np.pi/4),eye_full_field_deg=60,
        geometry_status='Provisional independent rim initializer from this Wells reference; not angular calibration',
        geometry_method='Robust circle fit to radial negative log-intensity gradients, 720 bearings; no borrowed site geometry',
        geometry_caution='Rim gradients affected by buildings/glare; approximately 4.94px median absolute fit residual. Verify using stellar elevations before finalizing.',
        raw_inputs=[dict(path=str(reference),sha256=REFERENCE_SHA,source_raw_sha256=frames[1]['source_sha256'])],
        moon_pixel_xy=None,north_orientation_status='unresolved',radiometry_status='black_subtracted_linear_camera_green',
        analyzer_groups=manifest['analyzer_groups'],source_manifest_sha256=digest(a.manifest),
        capture_local='2019:05:21 00:31:23',capture_utc='2019-05-20T23:31:23',
        utc_basis='Original inventory EXIF OffsetTimeOriginal +01:00; not copied from another site')
    a.output.mkdir(parents=True);lp=a.output/'reference_picker_lock.json';lp.write_text(json.dumps(dict(sites={'Wells':lock}),indent=2)+'\n')
    subprocess.run([sys.executable,str(Path(__file__).with_name('pick_spider_reference_stars.py')),
        '--reference-lock',str(lp),'--site','Wells','--output',str(a.output/'stars')],check=True)
    print('Picker only: no exposures registered and no Stokes reconstructed.')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,default=Path('data/processed/paper1_wells_linear_green_01/linear_raw_manifest.json'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_wells_reference_picker_01'))
    a=p.parse_args()
    try:run(a)
    except (ValueError,KeyError,OSError) as exc:p.error(str(exc))
if __name__=='__main__':main()
