"""Guided pixel tracing, preserving the CheckMate notebook algorithm."""
from __future__ import annotations
import numpy as np
import hashlib, json
from pathlib import Path
import pandas as pd
from PIL import Image
from scipy.ndimage import distance_transform_edt
from .data import data_path
SOURCE_SHA256 = '0d50619b68cb90dedfdfa49a7e308169fd18d0905f6bcdaf5218858e36bc4cfe'
def calibration(panel):
 tx,px=np.asarray(panel['x_ticks']).T; sy,py=np.asarray(panel['y_ticks']).T
 return np.polyfit(tx,px,1),np.polyfit(sy,py,1)

def trace_curve(gray,guide,panel,flat=(),radius=5,ink_threshold=205,guide_weight=.24):
 g=np.asarray(guide,float); xs=np.arange(int(g[0,0]),int(g[-1,0])+1)
 prior=np.interp(xs,g[:,0],g[:,1]); ys=np.arange(int(np.floor(g[:,1].min()))-radius,int(np.ceil(g[:,1].max()))+radius+1)
 ink=gray<ink_threshold; distance=distance_transform_edt(~ink)
 cost=np.minimum(distance[np.ix_(ys,xs)],2)**2+.15*gray[np.ix_(ys,xs)]/255
 cost+=guide_weight*(ys[:,None]-prior)**2
 cost[np.abs(ys[:,None]-prior)>radius]=np.inf
 for left,right,y in flat:
  cost[(np.abs(ys[:,None]-y)>.6)&((xs>=left)&(xs<=right))]=np.inf
 dp=cost[:,0].copy(); back=np.zeros((len(xs),len(ys)),np.int32)
 for j in range(1,len(xs)):
  idx=np.arange(len(ys)); best=np.minimum.accumulate(dp); is_new=dp<=np.r_[np.inf,best[:-1]]
  parent=np.maximum.accumulate(np.where(is_new,idx,0)); back[j]=parent; dp=cost[:,j]+best
 assert np.isfinite(dp).any(),'Guide corridor has no monotone path'
 path=np.empty(len(xs),int); path[-1]=np.argmin(dp)
 for j in range(len(xs)-1,0,-1): path[j-1]=back[j,path[j]]
 yp=ys[path].astype(float); (ax,bx),(ay,by)=calibration(panel)
 t=(xs-bx)/ax; s=np.clip((yp-by)/ay,0,1)
 data=pd.DataFrame(dict(time_months=np.r_[0,t],survival=np.r_[1,s],x_pixel=np.r_[np.nan,xs],y_pixel=np.r_[np.nan,yp],ink_distance_px=np.r_[np.nan,distance[yp.astype(int),xs]]))
 return data

def median_time(d):
 hit=d.loc[d.survival<=.5,'time_months']; return float(hit.iloc[0]) if len(hit) else np.nan

def rmst(d, tau=24):
    t = d.time_months.to_numpy(); s = d.survival.to_numpy()
    if not 0 < tau <= t[-1]: raise ValueError('RMST horizon exceeds the visible trace, or is nonpositive.')
    edges = np.r_[t[t < tau], tau]
    values = s[np.searchsorted(t, edges[:-1], side='right') - 1]
    return float(np.dot(np.diff(edges), values))


def digitize(image_path=None, config=None, settings=None):
    """Return four approximate survival DataFrames; packaged guides fit one exact image.

    For another image supply its matching panel calibration and guides via config.
    """
    config = json.loads(data_path('checkmate057_config.json').read_text()) if config is None else config
    raw = data_path('checkmate057.png').read_bytes() if image_path is None else Path(image_path).read_bytes()
    if image_path is not None and hashlib.sha256(raw).hexdigest() != SOURCE_SHA256 and config == json.loads(data_path('checkmate057_config.json').read_text()):
        raise ValueError('The packaged guides require the original embedded source image. Supply matching guides for another image.')
    from io import BytesIO
    gray = np.asarray(Image.open(BytesIO(raw)).convert('RGB')).mean(axis=2)
    settings = dict(radius=5, ink_threshold=205, guide_weight=0.24) if settings is None else settings
    curves = {key: trace_curve(gray, guide, config['panels'][key.split('_')[0]],
                              config.get('flat_segments', {}).get(key, ()), **settings)
              for key, guide in config['guides'].items()}
    for key, d in curves.items():
        if not d.time_months.is_monotonic_increasing or (np.diff(d.survival) > 1e-12).any() or not d.survival.between(0, 1).all():
            raise ValueError(f'Invalid digitized curve: {key}')
    return curves


def export_digitization(output_dir, image_path=None, config=None, settings=None, tau=24):
    """Export CSV, JSON, calibration overlay, and one plot per drug; return summaries."""
    import matplotlib.pyplot as plt
    from io import BytesIO
    out = Path(output_dir); out.mkdir(parents=True, exist_ok=True)
    config = json.loads(data_path('checkmate057_config.json').read_text()) if config is None else config
    curves = digitize(image_path, config, settings)
    frames, rows = [], []
    reference = {'positive_nivolumab':17.1, 'positive_docetaxel':9.0, 'negative_nivolumab':10.4, 'negative_docetaxel':10.1}
    for key, d in curves.items():
        group, arm = key.split('_'); f = d.copy()
        f.insert(0, 'treatment', arm); f.insert(0, 'pdl1_group', config['panels'][group]['label']); f.insert(0, 'curve', key)
        f['point_origin'] = np.where(f.x_pixel.isna(), 'boundary_anchor', 'guided_pixel_trace')
        f['ink_support_within_2px'] = f.ink_distance_px <= 2; frames.append(f)
        med = median_time(d)
        rows.append(dict(curve=key, n=config['risk'][key][0], median_months=med,
                         reference_median_months=reference.get(key, np.nan),
                         median_difference_months=med-reference.get(key, np.nan),
                         rmst_months=rmst(d,tau), tau=tau, last_visible_month=d.time_months.iloc[-1],
                         last_visible_survival=d.survival.iloc[-1],
                         fraction_trace_within_2px_of_ink=(d.ink_distance_px.dropna()<=2).mean()))
    summary = pd.DataFrame(rows); summary.to_csv(out/'summary.csv',index=False)
    pd.concat(frames,ignore_index=True).to_csv(out/'digitized_survival_curves.csv',index=False)
    risk_times = np.arange(0,28,3)
    pd.DataFrame([dict(curve=k,month=t,n_at_risk=n) for k,ns in config['risk'].items() for t,n in zip(risk_times,ns)]).to_csv(out/'numbers_at_risk.csv',index=False)
    pd.DataFrame([dict(curve=k,month=m,survival=d.survival.iloc[np.searchsorted(d.time_months,m,side='right')-1]) for k,d in curves.items() for m in range(int(tau)+1)]).to_csv(out/'monthly_survival.csv',index=False)
    calibrations=[]
    for key,panel in config['panels'].items():
        (ax,bx),(ay,by)=calibration(panel)
        calibrations.append(dict(panel=key,x_slope=ax,x_intercept=bx,y_slope=ay,y_intercept=by))
    pd.DataFrame(calibrations).to_csv(out/'axis_calibration.csv',index=False)
    fig,axes=plt.subplots(1,2,figsize=(13.2,5.2),sharey=True)
    def plot(ax,arm):
        for group,panel in config['panels'].items():
            key=f'{group}_{arm}'; d=curves[key]
            ax.step(d.time_months,d.survival,where='post',color={'positive':'#0072B2','negative':'#D55E00'}[group],
                    linestyle={'positive':'-','negative':'--'}[group],lw=2.3,label=f"{panel['label']} (n={config['risk'][key][0]})")
        ax.set(title=arm.capitalize(),xlim=(0,27),ylim=(0,1.02),xlabel='Months',ylabel='Overall survival probability')
        ax.legend(); ax.grid(axis='y',alpha=.18)
    for ax,arm in zip(axes,('nivolumab','docetaxel')):plot(ax,arm)
    fig.suptitle('CheckMate 057: approximate digitized OS'); fig.tight_layout()
    for ext in ('png','svg'):fig.savefig(out/f'survival_by_treatment.{ext}',dpi=180)
    plt.close(fig)
    for arm in ('nivolumab','docetaxel'):
        fig,ax=plt.subplots(figsize=(7,5.5)); plot(ax,arm); fig.tight_layout()
        for ext in ('png','svg'):fig.savefig(out/f'{arm}_by_pdl1.{ext}',dpi=180)
        plt.close(fig)
    raw=data_path('checkmate057.png').read_bytes() if image_path is None else Path(image_path).read_bytes()
    image=np.asarray(Image.open(BytesIO(raw)).convert('RGB'))
    fig,axes=plt.subplots(len(config['panels']),1,figsize=(8,10),squeeze=False)
    for ax,(key,panel) in zip(axes[:,0],config['panels'].items()):
        ax.imshow(image)
        for name,d in curves.items():
            if name.startswith(key+'_'):ax.plot(d.x_pixel,d.y_pixel,lw=1,label=name)
        left,top,right,bottom=panel['crop']; ax.set(xlim=(left,right),ylim=(bottom,top)); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out/'tracing_overlay.png',dpi=180); plt.close(fig)
    metadata=dict(source_sha256=hashlib.sha256(raw).hexdigest(),configuration=config,
                  settings=settings or dict(radius=5,ink_threshold=205,guide_weight=.24),tau=tau,
                  limitations=['Approximate screenshot digitization, not original patient data.',
                               'No exact event/censoring times or statistical confidence intervals.',
                               'PD-L1 groups are not gold-standard individual benefit labels.'])
    (out/'digitization_metadata.json').write_text(json.dumps(metadata,indent=2))
    return summary
