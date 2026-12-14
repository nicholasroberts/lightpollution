"""Read-only audit of remaining sites; reuse saved registration/Stokes products."""
import argparse
import csv
import html
import json
from pathlib import Path
import numpy as np
from correct_spider_analyzer_sign import digest, evidence

SITES=('minifactory','Ounsdale','Waitrose','slabhouse','southhorrington',
       'EastHorrington','Gavarnie','Skillinge','Wells')

def candidate(path,site,lock):
    result=dict(lock_path=str(path),lock_sha256=digest(path),
        registration_status=lock.get('status'),radiometry_status=lock.get('radiometry_status'),
        moon_pixel_xy=lock.get('moon_pixel_xy'),astronomical_anchor=lock.get('astronomical_anchor'),
        moon_position_status=lock.get('moon_position_status'),
        moon_localization=lock.get('moon_localization'),
        celestial_orientation=lock.get('celestial_orientation'),
        visual_alignment_status=lock.get('visual_alignment_status'),
        north_orientation_status=lock.get('north_orientation_status'),issues=[])
    stokes=path.parent/site/'registration/linear_stokes.npz'
    result['stokes_path']=str(stokes)
    try:
        checks=json.loads((path.parent/'reference_sha256.json').read_text())
        for source in (path,stokes):
            if checks.get(str(source.relative_to(path.parent)))!=digest(source):
                raise ValueError('Lock/Stokes checksum mismatch: '+str(source))
        with np.load(stokes,allow_pickle=False) as z:
            shape=z['I'].shape
            if len(shape)!=2 or any(z[k].shape!=shape for k in ('Q','U')):
                raise ValueError('I/Q/U shapes differ')
        result.update(checksums_ok=True,stokes_sha256=digest(stokes),shape=list(shape))
    except (OSError,ValueError,KeyError) as exc:
        result.update(checksums_ok=False);result['issues'].append(str(exc))
    transforms=lock.get('transforms',[])
    result['failed_exposures']=[t.get('filename') for t in transforms if not t.get('quality',{}).get('numerical_pass')]
    result['numerical_pass']=bool(transforms) and not result['failed_exposures'] and lock.get('status')=='numerically_locked_awaiting_visual_review'
    try:
        convention=lock.get('analyzer_stokes_convention')
        if convention:
            sign=convention['nominal_sequence_sign']
            if sign not in (-1,1):raise ValueError('Invalid analyzer sign')
            result.update(analyzer_sign=sign,analyzer_status='recorded_already_applied_do_not_repeat')
        else:
            sign,trace=evidence(lock)
            result.update(analyzer_sign=sign,analyzer_status='landmark_inferred_not_yet_applied',
                          analyzer_evidence=trace)
    except (ValueError,KeyError,TypeError) as exc:
        result['analyzer_status']='pending';result['issues'].append(str(exc))
    result['reference_image']=next((r for r in lock.get('raw_inputs',[]) if Path(r['path']).stem=='1'),None)
    edges=path.parent/site/'registration_edges.png'
    result['registration_edges']=str(edges) if edges.exists() else None
    result['reusable']=bool(result['checksums_ok'] and result['numerical_pass']
        and result['radiometry_status']=='black_subtracted_linear_camera_green'
        and result['analyzer_status']!='pending')
    return result

def disposition(candidates):
    good=[c for c in candidates if c.get('reusable')]
    unique={(c['stokes_sha256'],json.dumps(c.get('moon_pixel_xy')),
             json.dumps(c.get('astronomical_anchor'),sort_keys=True),
             json.dumps(c.get('celestial_orientation'),sort_keys=True),
             c.get('analyzer_sign'),c.get('analyzer_status')) for c in good}
    if len(unique)>1:return 'choose_between_registered_versions'
    if good:
        c=good[0]
        if not c.get('astronomical_anchor'):return 'reuse_registration_check_capture_ephemeris'
        if c.get('moon_pixel_xy') is None:return 'reuse_registration_needs_moon_or_stars'
        return 'reuse_registration_review_moon_and_alignment'
    return 'registration_or_input_repair' if candidates else 'no_saved_registration'

def run(a):
    if a.output.exists():raise ValueError('Use a fresh output directory')
    indexed={site:[] for site in a.sites};errors=[]
    for path in sorted(a.processed.rglob('locked_site_references.json')):
        try:payload=json.loads(path.read_text())
        except (OSError,ValueError) as exc:
            errors.append(dict(path=str(path),error=str(exc)));continue
        for site in a.sites:
            if site in payload.get('sites',{}):
                try:indexed[site].append(candidate(path,site,payload['sites'][site]))
                except (OSError,ValueError,KeyError,TypeError) as exc:
                    indexed[site].append(dict(lock_path=str(path),reusable=False,issues=[str(exc)]))
    rows=[]
    rawfiles=list(a.raw_root.rglob('*')) if a.raw_root.exists() else []
    for site in a.sites:
        # Case-insensitive folder matching; report original paths, no inferred filename mapping.
        nefs=[str(p) for p in rawfiles if p.is_file() and p.suffix.lower()=='.nef'
              and site.casefold() in [part.casefold() for part in p.relative_to(a.raw_root).parts[:-1]]]
        cs=indexed[site]
        rows.append(dict(site=site,NEFs='yes' if nefs else 'no',nef_count=len(nefs),
            nef_paths=sorted(nefs),candidate_count=len(cs),
            reusable_candidate_count=sum(bool(c.get('reusable')) for c in cs),
            next_step=disposition(cs),candidates=cs))
    a.output.mkdir(parents=True)
    report=dict(sites=rows,scan_errors=errors,read_only=True,registration_refitted=False,
                stokes_changed=False,sky_model_fitted=False,
                note='Reuse means saved numerical products are available, not new visual or celestial acceptance.')
    (a.output/'remaining_sites_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    fields=['site','NEFs','nef_count','candidate_count','reusable_candidate_count','next_step']
    with (a.output/'remaining_sites_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for row in rows:w.writerow({k:row[k] for k in fields})
    make_review(a.output,rows)
    for row in rows:print(row['site']+': NEFs '+row['NEFs']+'; '+row['next_step'])
    print('Open',a.output/'review.html')

def make_review(output,rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import tifffile
    cards=[];sheets=[]
    for row in rows:
        images=[];seen=set()
        for index,c in enumerate(row['candidates']):
            ref=c.get('reference_image')
            if not ref:continue
            # Keep distinct Moon candidates even if their reference image is identical.
            key=(ref.get('sha256'),json.dumps(c.get('moon_pixel_xy')))
            if key in seen:continue
            seen.add(key)
            fig,ax=plt.subplots(figsize=(10,7),layout='constrained')
            try:
                path=Path(ref['path'])
                if digest(path)!=ref['sha256']:raise ValueError('Reference TIFF checksum changed')
                image=tifffile.imread(path);finite=image[np.isfinite(image)]
                lo,hi=np.percentile(finite,[5,99.9])
                display=np.log1p(100*np.clip((image-lo)/max(hi-lo,1e-12),0,1))/np.log(101)
                ax.imshow(display,cmap='gray')
                moon=c.get('moon_pixel_xy')
                if moon is not None:ax.plot(*moon,'r+',ms=12)
                ax.set_title(row['site']+' — saved Moon candidate, not newly confirmed')
            except (OSError,ValueError,KeyError) as exc:ax.text(.05,.5,str(exc),transform=ax.transAxes)
            ax.set_xlabel('Original pixel x');ax.set_ylabel('Original pixel y')
            name=row['site']+'_reference_'+str(index)+'.png'
            fig.savefig(output/name,dpi=140);plt.close(fig)
            images.append('<p>'+html.escape(c['lock_path'])+'</p><a href="'+name+'"><img src="'+name+'"></a>')
            sheets.append(name)
        edges=sorted({c['registration_edges'] for c in row['candidates'] if c.get('registration_edges')})
        links=''.join('<p><a href="'+html.escape(Path(e).resolve().as_uri(),quote=True)+'">Saved alignment overlay</a> '+html.escape(e)+'</p>' for e in edges)
        cards.append('<section><h2>'+html.escape(row['site'])+'</h2><p>NEFs: '+row['NEFs']+
            '; '+html.escape(row['next_step'])+'</p>'+links+''.join(images)+'</section>')
    (output/'review.html').write_text('<!doctype html><meta charset="utf-8"><title>Remaining site review</title>'
        '<style>body{font:17px system-ui;max-width:1400px;margin:24px auto}img{max-width:100%}section{border-top:1px solid #aaa}</style>'
        '<h1>Remaining sites — saved registrations</h1><p>Read-only audit. Red cross is a saved candidate, requiring identity review. '
        'Inspect linked alignment overlays. No original arrays or transformations are changed.</p>'+''.join(cards))
    (output/'review_images.json').write_text(json.dumps(sheets,indent=2)+'\n')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--processed',type=Path,default=Path('data/processed'))
    p.add_argument('--raw-root',type=Path,default=Path('data/raw/skyimages'))
    p.add_argument('--sites',nargs='+',default=list(SITES))
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_remaining_audit_01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError) as exc:p.error(str(exc))
if __name__=='__main__':main()
