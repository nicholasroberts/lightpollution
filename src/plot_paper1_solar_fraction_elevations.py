"""Compare completed natural-pattern solar weights against Sun and Moon elevation."""
import argparse,csv,hashlib,json,re
from pathlib import Path
import numpy as np

GROUPS={'Cottage':'fig01c','museum':'fig01c','PennCC':'fig01d','WCpitch':'fig01d',
 'WClawn':'supp_fig02','oxfordbussinesspark':'supp_fig02','ChurchHill':'supp_fig03','zoology':'supp_fig03',
 'stannes':'supp_fig04','opensquare':'supp_fig04','Waitrose':'supp_fig05','southhorrington':'supp_fig05',
 'minifactory':'supp_fig06','slabhouse':'supp_fig06','Ounsdale':'supp_fig07','Wells':'supp_fig08'}
LABELS={'oxfordbussinesspark':'Oxford Business Park','WClawn':'WC lawn','WCpitch':'WC pitch','PennCC':'Penn CC','ChurchHill':'Church Hill','stannes':"St Anne’s",'opensquare':'Open Square','southhorrington':'South Horrington','minifactory':'MINI','slabhouse':'Slabhouse','museum':'Museum','zoology':'Zoology'}
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def fits_in(payload):
    if isinstance(payload,dict):
        if payload.get('status')=='angle_structure_fit_no_ALAN' and 'metrics' in payload and 'solar_fraction' in payload:
            yield payload
        else:
            for value in payload.values():yield from fits_in(value)
    elif isinstance(payload,list):
        for value in payload:yield from fits_in(value)
def signature(fit):
    return json.dumps({k:fit.get(k) for k in ('site','solar_fraction','neutral_separation_deg','source_lock_sha256','source_north_arrays_sha256','kernel_sha256','component_module_sha256')},sort_keys=True)
def read_candidates(root):
    result={s:[] for s in GROUPS};errors=[]
    if not root.exists():return result,errors
    for path in sorted(root.rglob('*.json')):
        if path.name not in ('solar_lunar_fit.json','joint_fit_results.json'):continue
        if any('previous' in part.lower() or 'backup' in part.lower() for part in path.parts):continue
        try:
            payload=json.loads(path.read_text())
            for fit in fits_in(payload):
                site=fit.get('site')
                if site in result and fit.get('neutral_separation_fitted') is True:
                    result[site].append((path,fit))
        except (OSError,ValueError) as exc:errors.append(dict(path=str(path),error=str(exc)))
    return result,errors
def select(site,candidates,archived):
    if archived:
        candidates=[c for c in candidates if GROUPS[site] in c[0].parts]
        versions=[]
        for path,fit in candidates:
            vs=[int(m.group(1)) for part in path.parts if (m:=re.fullmatch(r'v(\d+)',part))]
            if vs:versions.append((max(vs),path,fit))
        if versions:
            latest=max(v[0] for v in versions);candidates=[(p,f) for v,p,f in versions if v==latest]
        else:candidates=[]
    distinct={}
    for path,fit in candidates:distinct.setdefault(signature(fit),(path,fit))
    if len(distinct)>1:raise ValueError('Conflicting completed fits for '+site+'; select one with --selection JSON mapping site to report path. Candidates: '+', '.join(str(p) for p,_ in distinct.values()))
    return next(iter(distinct.values())) if distinct else None
def row_for(path,fit):
    moon=fit['astronomical_anchor'];sun=fit['solar'];f=float(fit['solar_fraction'])
    if not 0<=f<=1:raise ValueError('Invalid fraction')
    lunar=fit['metrics']['lunar_only']['pooled_withheld']['rms_deg'];combined=fit['metrics']['combined']['pooled_withheld']['rms_deg']
    blocks=[r['solar_fraction'] for r in fit.get('leave_one_training_block_out',[])]
    return dict(site=fit['site'],utc=sun['utc'],sun_elevation_deg=float(sun['sun_elevation_deg']),moon_elevation_deg=float(moon['moon_elevation_deg']),
        solar_percent=100*f,lunar_percent=100*(1-f),neutral_separation_deg=fit['neutral_separation_deg'],
        fraction_on_boundary=fit['fraction_on_boundary'],separation_on_boundary=fit['separation_on_boundary'],
        lunar_only_withheld_rms_deg=lunar,solar_only_withheld_rms_deg=fit['metrics']['solar_only']['pooled_withheld']['rms_deg'],
        combined_withheld_rms_deg=combined,withheld_rms_improvement_deg=lunar-combined,
        withheld_pair_count=fit['metrics']['combined']['pooled_withheld']['pair_count'],
        conditional_block_solar_min_percent=100*min(blocks) if blocks else None,conditional_block_solar_max_percent=100*max(blocks) if blocks else None,
        observer_status=moon.get('observer_status','See source anchor flags'),source_report=str(path),source_report_sha256=digest(path))
def place_labels(fig,ax,rows,xkey):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();placed=[]
    for i,row in enumerate(rows):
        x,y=row[xkey],row['solar_percent'];label=LABELS.get(row['site'],row['site'])
        best=None
        for dx,dy in [(6,7),(6,-13),(-6,7),(-6,-13),(6,20),(-6,20),(6,-26),(-6,-26),(6,33),(-6,33)]:
            ann=ax.annotate(label,(x,y),xytext=(dx,dy),textcoords='offset points',ha='left' if dx>0 else 'right',fontsize=7.5,
                arrowprops=dict(arrowstyle='-',color='.55',lw=.45),annotation_clip=False)
            box=ann.get_window_extent(renderer).expanded(1.04,1.1);score=sum(box.overlaps(old) for old in placed)
            if best is None or score<best[0]:best=(score,dx,dy)
            ann.remove()
            if score==0:break
        _,dx,dy=best
        ann=ax.annotate(label,(x,y),xytext=(dx,dy),textcoords='offset points',ha='left' if dx>0 else 'right',fontsize=7.5,
            arrowprops=dict(arrowstyle='-',color='.55',lw=.45),annotation_clip=False)
        placed.append(ann.get_window_extent(renderer).expanded(1.04,1.1))
def run(a):
    if a.output.exists():raise ValueError('Use a fresh output directory')
    archived,errors=read_candidates(a.figures_root);processed,more_errors=read_candidates(a.processed);errors+=more_errors
    explicit=json.loads(a.selection.read_text()) if a.selection else {};selected=[];missing=[]
    for site in GROUPS:
        if site in explicit:
            path=Path(explicit[site]);fits=[f for f in fits_in(json.loads(path.read_text())) if f.get('site')==site]
            if len(fits)!=1 or fits[0].get('neutral_separation_fitted') is not True:raise ValueError('Selection must contain one joint fit for '+site)
            chosen=(path,fits[0]);origin='explicit'
        else:
            chosen=select(site,archived[site],True);origin='versioned_figure_archive'
            if chosen is None:chosen=select(site,processed[site],False);origin='unique_processed_fit'
        if chosen is None:missing.append(site);continue
        row=row_for(*chosen);row['selection_basis']=origin;selected.append((row,chosen[1]))
    if not selected:raise ValueError('No completed joint solar/lunar fits found')
    rows=sorted([r for r,_ in selected],key=lambda r:r['sun_elevation_deg'])
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(14,6),layout='constrained')
    for ax,xkey,ckey,xlabel,clabel in [(axes[0],'sun_elevation_deg','moon_elevation_deg','Sun elevation (°)','Moon elevation (°)'),(axes[1],'moon_elevation_deg','sun_elevation_deg','Moon elevation (°)','Sun elevation (°)')]:
        sc=ax.scatter([r[xkey] for r in rows],[r['solar_percent'] for r in rows],c=[r[ckey] for r in rows],cmap='viridis',s=65,edgecolor='black',linewidth=.6,zorder=3)
        boundary=[r for r in rows if r['fraction_on_boundary']]
        if boundary:ax.scatter([r[xkey] for r in boundary],[r['solar_percent'] for r in boundary],marker='s',s=115,facecolor='none',edgecolor='black',lw=.8,zorder=4)
        ax.set(xlabel=xlabel,ylabel='Fitted solar contribution (%)',ylim=(-8,108));ax.margins(x=.2);ax.grid(alpha=.18);fig.colorbar(sc,ax=ax,label=clabel,shrink=.8)
    fig.suptitle('Natural-pattern fits across completed sites',fontsize=14)
    for ax,key in zip(axes,['sun_elevation_deg','moon_elevation_deg']):place_labels(fig,ax,rows,key)
    fig.supxlabel('Effective camera-green mixture weights; outlined squares: boundary optima. No trend fitted.',fontsize=9)
    a.output.mkdir(parents=True)
    for ext in ('png','pdf','svg'):fig.savefig(a.output/('solar_fraction_elevations.'+ext),dpi=300)
    plt.close(fig)
    (a.output/'site_fit_table.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    with (a.output/'site_fit_table.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    result=a.output/'source_fit_reports';result.mkdir()
    for row,fit in selected:(result/(row['site']+'.json')).write_text(json.dumps(fit,indent=2)+'\n')
    provenance=dict(expected_sites=list(GROUPS),included_sites=[r['site'] for r in rows],missing_sites=missing,scan_errors=errors,script_sha256=digest(Path(__file__)),
        selection_rule='Latest numeric version within each designated figure archive; fallback only to unique completed processed fit; conflicting fits require explicit selection.',
        fit_repeated=False,limitations=['Effective uniform-intensity camera-green weights, not calibrated solar/lunar radiance fractions.',
        'One capture per site; elevation, date, geography and sky conditions are confounded; no causal or universal elevation relation fitted.',
        'Boundary optima retained. Conditional block ranges are not confidence intervals and are provided in table only.',
        'Withheld spatial pairs are correlated, not independent nights. Small lunar-to-combined improvement should temper interpretation.',
        'Parked EastHorrington/Gavarnie/Skillinge excluded pending original RAW recovery.'])
    (a.output/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    (a.output/'archive_sha256.json').write_text(json.dumps({str(p.relative_to(a.output)):digest(p) for p in a.output.rglob('*') if p.is_file()},indent=2)+'\n')
    for r in rows:print(f"{r['site']:22s} Sun {r['sun_elevation_deg']:7.2f}° Moon {r['moon_elevation_deg']:6.2f}° Solar {r['solar_percent']:6.1f}%")
    print('Missing:',', '.join(missing) or 'none');print('Saved',a.output)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--figures-root',type=Path,default=Path('figures/paper1'))
    p.add_argument('--processed',type=Path,default=Path('data/processed'))
    p.add_argument('--selection',type=Path,help='Optional JSON {site: exact report path} for an explicitly selected fit')
    p.add_argument('--output',type=Path,default=Path('figures/paper1/supplemental/solar_fraction_elevations/v01'))
    a=p.parse_args()
    try:run(a)
    except (OSError,ValueError,KeyError,TypeError) as exc:p.error(str(exc))
if __name__=='__main__':main()
