"""Read-only source/metadata reconciliation for a legacy polarization site."""
import argparse,hashlib,json,re
from pathlib import Path

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def metadata(path):
    from PIL import Image,ExifTags
    with Image.open(path) as im:
        ex=im.getexif();sub=ex.get_ifd(34665)
        keys=(256,257,271,272,274,306,33434,33437,34855,36867,36868,36880,36881,36882)
        result={ExifTags.TAGS.get(k,str(k)):str((sub if k in sub else ex).get(k)) for k in keys if k in sub or k in ex}
        embedded=[]
        for k in (270,700):
            value=ex.get(k,'')
            if isinstance(value,bytes):value=value.decode('utf8','replace')
            embedded.append(str(value))
        result['embedded_RAW_filenames']=sorted(set(re.findall(r'\b[A-Za-z]{2,8}_\d{3,8}\.(?:NEF|DNG|nef|dng)\b',' '.join(embedded))))
        result['embedded_camera_stems']=sorted(set(re.findall(r'\bDSC_\d{3,8}\b',' '.join(embedded),re.I)))
        result['image_size_xy']=list(im.size);result['image_mode']=im.mode
    return result

def run(a):
    if a.output.exists():raise ValueError('Use a fresh output directory')
    candidates=[];references={};stems=set();errors=[]
    for lp in sorted(a.processed.rglob('locked_site_references.json')):
        try:
            payload=json.loads(lp.read_text());lock=payload.get('sites',{}).get(a.site)
            if lock is None:continue
            checks_path=lp.parent/'reference_sha256.json';checks=json.loads(checks_path.read_text()) if checks_path.exists() else {}
            stokes=lp.parent/a.site/'registration/linear_stokes.npz'
            cs=dict(lock_path=str(lp),lock_sha256=digest(lp),status=lock.get('status'),radiometry_status=lock.get('radiometry_status'),
                analyzer_groups=lock.get('analyzer_groups'),analyzer_stokes_convention=lock.get('analyzer_stokes_convention'),
                astronomical_anchor=lock.get('astronomical_anchor'),moon_pixel_xy=lock.get('moon_pixel_xy'),
                reference_center_xy_px=lock.get('reference_center_xy_px'),rim_radius_px=lock.get('rim_radius_px'),
                transforms=lock.get('transforms',[]),stokes_path=str(stokes),stokes_exists=stokes.exists(),
                lock_checksum_ok=checks.get('locked_site_references.json')==digest(lp),inputs=[])
            if stokes.exists():cs['stokes_checksum_ok']=checks.get(str(stokes.relative_to(lp.parent)))==digest(stokes)
            for record in lock.get('raw_inputs',[]):
                path=Path(record['path']);rec=dict(record,exists=path.exists())
                if path.exists():
                    rec['current_sha256']=digest(path);rec['checksum_ok']=rec['current_sha256']==record.get('sha256')
                    try:rec['image_metadata']=metadata(path)
                    except (OSError,ValueError,KeyError) as exc:rec['metadata_error']=str(exc)
                    md=rec.get('image_metadata',{})
                    stems.update(x.casefold() for x in md.get('embedded_camera_stems',[]))
                    stems.update(Path(x).stem.casefold() for x in md.get('embedded_RAW_filenames',[]))
                    if path.stem=='1':references.setdefault(rec['current_sha256'],path)
                cs['inputs'].append(rec)
            candidates.append(cs)
        except (OSError,ValueError,KeyError,TypeError) as exc:errors.append(dict(path=str(lp),error=str(exc)))
    raw_matches=[];raw_dir_inventory={}
    if a.raw_root.exists():
        for p in sorted(a.raw_root.rglob('*')):
            if not p.is_file() or p.suffix.casefold() not in ('.nef','.dng'):continue
            folder=str(p.parent);raw_dir_inventory[folder]=raw_dir_inventory.get(folder,0)+1
            site_match=a.site.casefold() in re.sub(r'[^a-z0-9]','',str(p.parent).casefold())
            if site_match or p.stem.casefold() in stems:
                raw_matches.append(dict(path=str(p),match_reason='site_folder' if site_match else 'embedded_TIFF_filename',sha256=digest(p)))
    a.output.mkdir(parents=True)
    previews=[]
    if references:
        import numpy as np,tifffile
        from PIL import Image
        for index,(sha,path) in enumerate(references.items(),1):
            try:
                im=tifffile.imread(path).astype(float)
                if im.ndim==3 and im.shape[-1] in (3,4):im=im[...,:3]
                elif im.ndim!=2:raise ValueError('Unsupported preview shape')
                valid=im[np.isfinite(im)];lo,hi=np.percentile(valid,[5,99.9]);d=np.log1p(100*np.clip((im-lo)/max(hi-lo,1e-12),0,1))/np.log(101)
                d=np.nan_to_num(d);dest=a.output/(a.site+'_reference_'+str(index)+'.png');Image.fromarray((255*d).astype('uint8')).save(dest)
                previews.append(dict(path=str(dest),source_path=str(path),source_sha256=sha,display_only=True))
            except (OSError,ValueError) as exc:errors.append(dict(path=str(path),error=str(exc)))
    report=dict(site=a.site,candidates=candidates,embedded_camera_stems=sorted(stems),matching_raw_files=raw_matches,
        raw_directory_counts=raw_dir_inventory,reference_previews=previews,errors=errors,read_only_source_audit=True,
        registration_refitted=False,stokes_changed=False,analyzer_mapping_assigned=False,
        note='A filename match is a candidate only: dates and acquisition order must be reconciled before RAW preparation. Display previews are not radiometric inputs.')
    dest=a.output/(a.site+'_legacy_source_review.json');dest.write_text(json.dumps(report,indent=2)+'\n')
    print('Saved',dest);print('Legacy versions:',len(candidates),'candidate RAWs:',len(raw_matches))
    for p in previews:print('Reference preview:',p['path'])
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--site',default='EastHorrington')
    p.add_argument('--processed',type=Path,default=Path('data/processed'))
    p.add_argument('--raw-root',type=Path,default=Path('data/raw/skyimages'))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_easthorrington_source_review_01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))
if __name__=='__main__':main()
