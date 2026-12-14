"""Find original East Horrington NEFs by EXIF capture time; never copy or alter RAWs."""
import argparse,csv,hashlib,json,os
from pathlib import Path

TIMES=['2018:06:26 23:59:35','2018:06:27 00:01:22','2018:06:27 00:02:55','2018:06:27 00:05:28','2018:06:27 00:06:59','2018:06:27 00:08:31','2018:06:27 00:10:21','2018:06:27 00:11:59','2018:06:27 00:15:00','2018:06:27 00:16:49','2018:06:27 00:18:22','2018:06:27 00:19:55']
FIELDS={'datetime_original':'EXIF DateTimeOriginal','utc_offset':'EXIF OffsetTimeOriginal','model':'Image Model','exposure_seconds':'EXIF ExposureTime','iso':'EXIF ISOSpeedRatings','f_number':'EXIF FNumber'}
def classify(timestamp):
    if timestamp in TIMES:return 'exact_TIFF_capture_time',TIMES.index(timestamp)+1
    if '2018:06:26 23:50:00'<=timestamp<='2018:06:27 00:30:00':return 'near_sequence_time',None
    return None,None

def run(a):
    import exifread
    if a.output.exists():raise ValueError('Use a fresh output directory')
    for root in a.roots:
        if not root.is_dir():raise ValueError('Search folder unavailable: '+str(root))
    a.output.mkdir(parents=True);matches=[];errors=[];count=0;seen=set()
    def save():
        exact={n:[m for m in matches if m['matched_exposure']==n] for n in range(1,13)}
        report=dict(site='EastHorrington',roots=[str(r) for r in a.roots],scanned_RAW_count=count,matches=matches,
            missing_exposures=[n for n,rows in exact.items() if not rows],multiple_matches={str(n):len(rows) for n,rows in exact.items() if len(rows)>1},
            target_local_capture_times=TIMES,scan_errors=errors,read_only_RAW_search=True,analyzer_mapping_assigned=False,
            note='Exact capture times identify candidates; compare exposure80s,ISO4000,f8,D850 and image content before selecting originals. Nearby times are leads only. No originals copied or changed.')
        (a.output/'EastHorrington_NEF_search.json').write_text(json.dumps(report,indent=2)+'\n')
    def walk_error(exc):errors.append(dict(path=exc.filename,error=str(exc)))
    for root in a.roots:
        for folder,dirs,files in os.walk(root,onerror=walk_error,followlinks=False):
            dirs.sort()
            for name in sorted(files):
                path=Path(folder)/name
                if path.suffix.casefold() not in ('.nef','.dng'):continue
                real=str(path.resolve())
                if real in seen:continue
                seen.add(real);count+=1
                try:
                    with path.open('rb') as stream:tags=exifread.process_file(stream,details=False)
                    md={k:str(tags[v]) if v in tags else '' for k,v in FIELDS.items()}
                    reason,n=classify(md['datetime_original'])
                    if reason:
                        sha=hashlib.sha256()
                        with path.open('rb') as stream:
                            for block in iter(lambda:stream.read(1024*1024),b''):sha.update(block)
                        record=dict(path=str(path),sha256=sha.hexdigest(),match_reason=reason,matched_exposure=n,**md);matches.append(record)
                        print('FOUND '+str(path)+' | '+md['datetime_original']+' | '+reason,flush=True);save()
                except (OSError,ValueError,KeyError,TypeError) as exc:errors.append(dict(path=str(path),error=str(exc)))
                if count%100==0:print('Inspected '+str(count)+' RAW headers; matches '+str(len(matches)),flush=True);save()
    save()
    with (a.output/'EastHorrington_NEF_matches.csv').open('w',newline='') as stream:
        keys=['matched_exposure','path','datetime_original','utc_offset','model','exposure_seconds','iso','f_number','match_reason','sha256'];w=csv.DictWriter(stream,fieldnames=keys);w.writeheader();w.writerows(matches)
    print('Search complete: inspected',count,'RAW headers; matched',len(matches));print('Report:',a.output/'EastHorrington_NEF_search.json')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--roots',type=Path,nargs='+',required=True,help='Mounted filesystem folders, not afp:// URLs; search recursively')
    p.add_argument('--output',type=Path,default=Path('data/processed/paper1_easthorrington_nef_search_01'))
    a=p.parse_args()
    try:run(a)
    except ImportError:p.error('Install exifread in the active Python environment: python -m pip install exifread')
    except (ValueError,OSError) as exc:p.error(str(exc))
if __name__=='__main__':main()
