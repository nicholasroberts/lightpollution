"""Display-only star picker from checksum-verified legacy East Horrington RGB TIFF."""
import argparse,base64,io,json
from pathlib import Path
import numpy as np
import tifffile
import matplotlib
matplotlib.use('Agg')
from matplotlib.image import imsave
from pick_spider_reference_stars import HTML,digest

def run(a):
    if a.output.exists():raise ValueError('Use a fresh output directory')
    expected='cca52d36e2d09b6285a0c5405254cf8a87ba709db08d08cbfc372c40fcd29165'
    if digest(a.reference_lock)!=expected:raise ValueError('Legacy lock differs from inspected version')
    lock=json.loads(a.reference_lock.read_text())['sites']['EastHorrington']
    rec=next(r for r in lock['raw_inputs'] if Path(r['path']).stem=='1');path=Path(rec['path'])
    if digest(path)!=rec['sha256']:raise ValueError('Reference TIFF changed')
    im=tifffile.imread(path)
    if im.shape!=(800,1200,3):raise ValueError('Expected inspected 1200x800 legacy RGB TIFF')
    green=im[...,1].astype(float);finite=green[np.isfinite(green)];lo,hi=np.percentile(finite,[5,99.9])
    if hi<=lo:raise ValueError('No display contrast')
    display=np.log1p(100*np.clip(np.nan_to_num((green-lo)/(hi-lo)),0,1))/np.log(101)
    buf=io.BytesIO();imsave(buf,display,cmap='gray',vmin=0,vmax=1,format='png',origin='upper')
    meta=dict(site='EastHorrington',minimum_points=2,initial_point_label=None,reference_path=str(path),reference_sha256=rec['sha256'],
        source_lock_path=str(a.reference_lock),source_lock_sha256=digest(a.reference_lock),image_shape_yx=[800,1200],
        reference_center_xy_px=lock['reference_center_xy_px'],rim_radius_px=lock['rim_radius_px'],
        coordinate_convention='Original reference pixels; x right, y down; no rotation or resampling',
        status='Picked candidates only; capture date and celestial identities pending',
        display_source='Legacy rendered RGB TIFF green component; normalized log stretch for picking only',
        radiometry_status='legacy_RGB_processing_unverified_not_linear_RAW',
        timestamp_candidate='2018:06:26 23:59:35',timestamp_status='TIFF EXIF differs from site table; no UTC assigned',
        picker_script_sha256=digest(__file__))
    serialized=json.dumps(meta).replace('<','\\u003c').replace('>','\\u003e').replace('&','\\u0026')
    a.output.mkdir(parents=True)
    (a.output/'pick_stars.html').write_text(HTML.replace('__METADATA__',serialized).replace('__IMAGE__',base64.b64encode(buf.getvalue()).decode()))
    (a.output/'reference_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('Open',a.output/'pick_stars.html');print('Display-only picker. No registration, Stokes or radiometric assumptions changed.')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference-lock',type=Path,default=Path('data/processed/spider_registration_locked_02/locked_site_references.json'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_easthorrington_legacy_picker_01'))
    a=p.parse_args()
    try:run(a)
    except (ValueError,KeyError,OSError,StopIteration) as exc:p.error(str(exc))
if __name__=='__main__':main()
