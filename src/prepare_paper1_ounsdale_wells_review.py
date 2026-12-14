"""Inventory Wells Cathedral NEFs and prepare Ounsdale static-landmark picking."""
import argparse,csv,json,subprocess,sys
from pathlib import Path
from correct_spider_analyzer_sign import digest

def run(a):
    import exifread
    if a.output.exists():raise ValueError('Use a fresh output directory')
    candidates=[]
    for p in a.raw_root.rglob('*'):
        if p.is_file() and p.suffix.lower()=='.nef' and any(x.casefold()=='wells' for x in p.relative_to(a.raw_root).parts[:-1]):
            candidates.append(p)
    records=[]
    keys=['EXIF DateTimeOriginal','EXIF OffsetTimeOriginal','EXIF ExposureTime',
          'EXIF ISOSpeedRatings','EXIF FNumber','Image Model','Image Orientation']
    for p in sorted(candidates):
        with p.open('rb') as f:tags=exifread.process_file(f,details=False)
        meta={k:str(tags[k]) if k in tags else None for k in keys}
        records.append(dict(path=str(p),sha256=digest(p),metadata=meta))
    records.sort(key=lambda r:(r['metadata']['EXIF DateTimeOriginal'] or '',r['path']))
    for n,r in enumerate(records,1):r['chronological_order']=n
    a.output.mkdir(parents=True)
    (a.output/'Wells_raw_inventory.json').write_text(json.dumps(dict(site='Wells',
        nef_count=len(records),frames=records,analyzer_mapping_assigned=False,
        geometry_borrowed=False),indent=2)+'\n')
    with (a.output/'Wells_raw_inventory.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['order','file','local_time','UTC_offset','exposure_seconds','ISO','f_number'])
        for r in records:
            m=r['metadata'];w.writerow([r['chronological_order'],Path(r['path']).name]+[m[k] for k in keys[:6]])
    if records:
        # Embedded preview is for identity/geometry planning only, never polarimetry.
        import rawpy
        from PIL import Image
        import io
        reference=Path(records[0]['path'])
        with rawpy.imread(str(reference)) as raw:
            thumb=raw.extract_thumb()
            im=Image.open(io.BytesIO(thumb.data)) if thumb.format==rawpy.ThumbFormat.JPEG else Image.fromarray(thumb.data)
            im.save(a.output/'Wells_reference_preview.png')
        (a.output/'Wells_preview_provenance.json').write_text(json.dumps(dict(
            source_nef=str(reference),source_sha256=records[0]['sha256'],
            preview_shape=list(im.size),display_only=True,
            note='Embedded camera preview; not linear green; no inherited centre/radius or analyzer mapping'),indent=2)+'\n')
    lp=a.registration_root/'runs/Ounsdale/locked_site_references.json'
    if lp.is_file():
        lock=json.loads(lp.read_text()).get('sites',{}).get('Ounsdale',{})
        refs=[r for r in lock.get('raw_inputs',[]) if Path(r['path']).stem=='1']
        if len(refs)==1:
            subprocess.run([sys.executable,str(Path(__file__).with_name('pick_spider_static_regions.py')),
                '--reference-lock',str(lp),'--site','Ounsdale','--output',str(a.output/'Ounsdale_static_picker')],check=True)
        else:
            (a.output/'Ounsdale_pending.txt').write_text('Retry lock lacks reference image; inspect original green manifest and registration log.\n')
    print('Wells NEFs:',len(records))
    print('Review inventory/preview in',a.output)
    print('Open',a.output/'Ounsdale_static_picker/pick_static_regions.html')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raw-root',type=Path,default=Path('data/raw/skyimages'))
    p.add_argument('--registration-root',type=Path,default=Path('data/processed/spider_registration_green_retry_02'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_ounsdale_wells_review_01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))
if __name__=='__main__':main()
