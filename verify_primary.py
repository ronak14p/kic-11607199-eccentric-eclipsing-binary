"""Direct aperture ratios, independent local baselines, and Gaussian profile fits."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import csv, io, json, math, warnings, zipfile
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy.constants import GM_sun, c
from astropy.wcs import WCS,FITSFixedWarning
warnings.simplefilter('ignore',FITSFixedWarning)
ROOT=Path(__file__).resolve().parent
RAW=ROOT/'raw'
def table(n):
    with (RAW/n).open() as f:return list(csv.DictReader(f))
ko=next(x for x in table('koi') if x['kepoi_name']=='K00983.02')
P=float(ko['koi_period'])
T=float(ko['koi_time0bk'])
stars={int(x['source_id']):x for x in table('11607193.dr4')}
B,A=[stars[i] for i in (2132642581787012864,2132642581787012352)]
sky=np.array([[float(s['ra']),float(s['dec'])] for s in [B,A]])
def series():
    for file in sorted(RAW.glob('*targ.fits.gz')):
        with fits.open(file) as h:
            q=h[0].header['QUARTER']
            pt=WCS(h[2].header).all_world2pix(sky,0)
            f=h[1].data
            cube=f['FLUX'].astype(float)
            y,x=np.indices(cube.shape[1:])
            b,a=[np.nansum(cube[:,np.hypot(x-u,y-v)<.85],axis=1) for u,v in pt]
            ok=(f['QUALITY']==0)&np.isfinite(f['TIME'])&(a>0)&(b>0)
            yield 'K',q,f['TIME'][ok],b[ok]/a[ok],cube[ok],pt,b[ok]
    for path in sorted(RAW.glob('s*.zip')):
        with zipfile.ZipFile(path) as z, fits.open(io.BytesIO(z.read(next(i for i in z.namelist() if i.endswith('.fits'))))) as h:
            f=h[1].data
            cube=f['FLUX'].astype(float)
            y=np.sum(cube[:,2:5,2:5],(1,2))-9*np.nanmedian(cube[:,[0,6],:],(1,2))
            ok=(f['QUALITY']==0)&np.isfinite(f['TIME'])&np.isfinite(y)&(y>0)
            yield 'T',h[0].header['SECTOR'],f['TIME'][ok]+2167,y[ok],None,None,None

def events(time,flux,phase,cube=None):
    for n in np.unique(np.rint((time-T)/P-phase)):
        tc=T+(n+phase)*P
        i,j=time.searchsorted([tc-.15,tc+.15])
        z=(time[i:j]-tc)*24
        y=flux[i:j]
        l=z<-1.7
        r=z>1.7
        on=abs(z)<.75
        if min(l.sum(),r.sum(),on.sum())<2:continue
        b=(np.mean(y[l])+np.mean(y[r]))/2
        dep=1-y[on].mean()/b
        dif=None
        if cube is not None:
            v=cube[i:j]
            dif=(v[l].mean(0)+v[r].mean(0))/2-v[on].mean(0)
        yield n,z,1-y/b,dep,dif

def timing(ev,width=.57,center=None):
    g=np.arange(-60,60.01,.25) if center is None else center+np.arange(-25,26)/100
    total=np.zeros_like(g)
    for n,z,d,*_ in ev:
        x=z-z.mean()
        f=np.exp(-.5*((z[:,None]-g/60)/width)**2)
        f-=f.mean(0)
        f-=np.outer(x,x@f/(x@x))
        total+=(d@f)/np.sqrt((f*f).sum(0))
    return g[total.argmax()]

def sign(d):
    k=int((np.array(d)>0).sum())
    return [k,len(d),sum(math.comb(len(d),i) for i in range(k,len(d)+1))/2**len(d)]
def bootstrap(values):
    rng=np.random.default_rng(98302)
    a=np.array(values)
    means=a[rng.integers(0,len(a),(20000,len(a)))].mean(1)
    return np.quantile(means,[.025,.975]).tolist()

def whiten(t,y):
    # Search outside both event windows. Refit all selected modes together.
    phase=((t-T)/P)%1
    use=np.minimum.reduce([phase,1-phase,abs(phase-.497)])*P>.15
    x=t-t[0]
    grid=np.arange(50,2301)/100
    design=np.ones((len(x),1))
    residual=y
    frequencies=[]
    for _ in range(5):
        power=LombScargle(x[use],residual[use]).power(grid,method='fast')
        f=grid[power.argmax()]
        frequencies.append(f)
        angle=2*np.pi*f*x
        design=np.column_stack([design,np.cos(angle),np.sin(angle)])
        beta=np.linalg.lstsq(design[use],y[use],rcond=None)[0]
        residual=y-design@beta
    return residual+beta[0],frequencies

def sem(v):
    return np.std(v,ddof=1)/np.sqrt(len(v))

def welch(k,t):
    vk,vt=sem(k)**2,sem(t)**2
    diff=t.mean()-k.mean()
    se=np.sqrt(vk+vt)
    df=(vk+vt)**2/(vk**2/(len(k)-1)+vt**2/(len(t)-1))
    stat=diff/se
    # Student t tail after t=sqrt(df)*tan(theta), Gauss-Legendre quadrature.
    nodes,weights=np.polynomial.legendre.leggauss(64)
    def integral(lo):
        scale=(np.pi/2-lo)/2
        return scale*(weights@np.cos(lo+scale*(nodes+1))**(df-1))
    return dict(diff_min=diff,se_min=se,t=stat,df=df,
                p_two=integral(np.arctan(abs(stat)/np.sqrt(df)))/integral(0))

def main():

    out={}
    dilution=1+10**(.4*(float(B['phot_g_mean_mag'])-float(A['phot_g_mean_mag'])))
    for mission in ['K','T']:
        ss=[s for s in DATA if s[0]==mission]
        if mission=='T':
            cleaned=[whiten(x,y) for _,q,x,y,*_ in ss]
        for phase in [0,.497]:
            blocks=[];ds=[];pos=[];curves=[];hold=[];centers=[];alt=[]
            raw=[];fine=[];depths=[];filtered=[]
            for idx,(_,q,x,y,cube,pt,b_flux) in enumerate(ss):
                ev=list(events(x,y,phase,cube))
                if not ev:continue
                ds.extend(row[3] for row in ev)
                if mission=='T' and q in (74,75):hold.extend(row[3] for row in ev)
                if mission=='K':
                    centers.append([timing(ev,.45),timing(ev,.70)])
                    if phase:alt.append(timing(list(events(x,y,.5))))
                    direct=list(events(x,b_flux,phase))
                    u=timing(direct)
                    raw.append([u,timing(direct,center=u)])
                    fine.append(timing(ev,center=timing(ev)))
                else:
                    filtered.append(timing(events(x,cleaned[idx][0],phase)))
                blocks.append([q,np.mean([e[0] for e in ev])+phase,timing(ev),len(ev),np.mean([e[3] for e in ev])*1e3])
                if cube is not None:
                    diff=np.median([e[4] for e in ev],axis=0)
                    yy,xx=np.indices(diff.shape)
                    inside=np.hypot(xx-pt[0,0],yy-pt[0,1])<2.5
                    loss=np.nansum(np.maximum(0,diff[inside]))
                    depths.append(loss*dilution/np.median(np.nansum(cube,axis=(1,2))))
                    wt=np.where(diff>.14*np.nanmax(diff),diff,0)
                    xy=np.array([(wt*xx).sum(),(wt*yy).sum()])/wt.sum()
                    pos.append(np.linalg.norm(pt-xy,axis=1))
                scale=np.mean([e[3] for e in ev]) if mission=='K' else .001
                if '--plot' in __import__('sys').argv:
                    for n,z,d,*_ in ev:curves.extend((hour,loss,n) for hour,loss in zip(z,d/scale))
            key=mission+str(int(phase>0))
            out[key]=dict(sign=sign(ds),median_depth_ppt=float(np.median(ds)*1000),blocks=blocks)
            if hold:out[key]['hold']=sign(hold)
            if pos:
                out[key].update(B_only_centers=raw,ratio_fine=fine,depth_proxy=np.median(depths))
                out[key]['width']=centers
                out[key]['half_start']=alt
                out[key]['median_pixels']=np.median(pos,axis=0).tolist()
                out[key]['near_B']=int(sum(b<a for b,a in pos))
            if filtered:out[key]['whitened_centers']=filtered
            if '--plot' in __import__('sys').argv:
                plot_data[key]=curves
        controls=[]
        for shift in range(1,16):
            null=[sign([e[3] for _,q,x,y,*_ in ss for e in events(x,y,phase+shift/32)]) for phase in [0,.497]]
            controls.append(null)
        out[mission+'controls']=controls
        if not all(max(p[2],s[2])>.001 for p,s in controls):raise ValueError('control detected')
        if max(out[mission+str(i)]['sign'][2] for i in (0,1))>=.001:raise ValueError('signal absent')
    blocks=np.array(out['K0']['blocks'])
    secondary=np.array(out['K1']['blocks'])
    assert np.array_equal(blocks[:,0],secondary[:,0])
    slope,off=np.polyfit(blocks[:,1],blocks[:,2],1)
    lag=secondary[:,2]-blocks[:,2]-.003*P*1440-slope*(secondary[:,1]-blocks[:,1])
    per=P+slope/1440
    epoch=T+2454833+off/1440
    out['timing']=dict(period=per,epoch=epoch,lag_min=lag.mean(),ci=bootstrap(lag),ecosomega=np.pi*lag.mean()/2880/per,
                       sign=sign(-lag),loo=[float(np.delete(lag,i).mean()) for i in range(len(lag))])
    g=out['timing']
    correction=.003*P*1440+slope*(secondary[:,1]-blocks[:,1])
    coarse,fine=(np.subtract(out['K1']['B_only_centers'],out['K0']['B_only_centers']).T-correction)
    ratio_fine=np.subtract(out['K1']['ratio_fine'],out['K0']['ratio_fine'])-correction
    if len(fine)!=18 or max(fine)>=0:raise ValueError('B-only timing')
    out['B_only']=dict(lags_min=fine.tolist(),lag_min=fine.mean(),se_min=sem(fine),
        sign=sign(-fine),ci=bootstrap(fine),coarse_mean=coarse.mean(),ratio_fine_mean=ratio_fine.mean())
    g['width_lags']=(np.mean(np.array(out['K1']['width'])-np.array(out['K0']['width']),axis=0)-.003*P*1440).tolist()
    g['half_start']=float(np.mean(out['K1']['half_start']-blocks[:,2]))
    rng=np.random.default_rng(98302)
    xx,yy=blocks[rng.integers(0,len(blocks),(20000,len(blocks)))][:,:,[1,2]].transpose(2,0,1)
    xc=xx-xx.mean(1,keepdims=True)
    slopes=(xc*(yy-yy.mean(1,keepdims=True))).sum(1)/(xc**2).sum(1)
    offs=yy.mean(1)-slopes*xx.mean(1)
    for n in [0,1300]:
        g['epoch'+str(n)+'_ci']=np.quantile(T+2454833+P*n+(offs+n*slopes)/1440,[.025,.975]).tolist()
    g['period_ci']=np.quantile(P+slopes/1440,[.025,.975]).tolist()
    g['eclipse1300']=epoch+1300*per
    g['secondary1300']=epoch+1300.5*per+lag.mean()/1440
    g['shuffle_p']=float(np.mean(np.abs(((((np.arange(2**18)[:,None]>>np.arange(18))&1)*2-1)@lag))>=abs(lag.sum())-1e-8))
    for i in range(2):
        a=np.array(out['T'+str(i)]['blocks'])
        oc=a[:,2]-off-slope*a[:,1]-i*(.003*P*1440+lag.mean())
        out['T'+str(i)]['oc']=oc.tolist()
    tl=np.subtract(np.array(out['T1']['blocks'])[:,2],np.array(out['T0']['blocks'])[:,2])-.003*P*1440
    ts=((np.arange(512)[:,None]>>np.arange(9))&1)*2-1
    out['tess_lag']=dict(lag_min=tl.mean(),ci=bootstrap(tl),shuffle_p=float(np.mean(abs(ts@tl)>=abs(tl.sum())-1e-8)))
    out['welch']=welch(lag,tl)
    oc=np.array(out['T0']['oc'])
    out['primary_oc']=dict(mean_min=oc.mean(),se_min=sem(oc))
    # Descriptive joint ephemeris, using each mission's scatter about the Kepler fit.
    tess=np.array(out['T0']['blocks'])
    sig_k=np.std(blocks[:,2]-off-slope*blocks[:,1],ddof=2)
    sig_t=np.std(oc,ddof=1)
    joint=np.vstack((blocks,tess))
    weights=np.repeat([1/sig_k,1/sig_t],[len(blocks),len(tess)])
    fit,cov=np.polyfit(joint[:,1],joint[:,2],1,w=weights,cov='unscaled')
    out['joint']=dict(period=P+fit[0]/1440,se_days=np.sqrt(cov[0,0])/1440,epoch=T+2454833+fit[1]/1440)
    clean=np.subtract(out['T1']['whitened_centers'],out['T0']['whitened_centers'])-.003*P*1440
    out['prewhitened']=dict(frequencies_per_day=[f for y,f in cleaned],lags_min=clean.tolist(),
                             lag_min=clean.mean(),se_min=sem(clean),median_min=np.median(clean))
    dp=float(B['parallax'])-float(A['parallax'])
    err=math.hypot(float(B['parallax_error']),float(A['parallax_error']))
    sep=3600*np.linalg.norm((sky[0]-sky[1])*[np.cos(np.deg2rad(sky[:,1].mean())),1])
    out['physical']=dict(sep=sep,dp=dp,err=err,sig=dp/err,MG=float(B['phot_g_mean_mag'])+5*np.log10(float(B['parallax']))-10)
    axis=(GM_sun.value*(per*86400/(2*np.pi))**2)**(1/3)
    out['physical'].update(flux_ratio_G=dilution-1,solar_a_over_c_min=axis/c.value/60,
                           solar_max_delay_min=2*axis/c.value/60)
    if out['K0']['near_B']<15 or out['K1']['near_B']<15 or out['timing']['ci'][1]>=0:raise ValueError('attribution or lag not confirmed')
    print(json.dumps(out,indent=2))
    if plot_data:
        from figure import draw
        draw(plot_data,out,off,slope,P)
if __name__=='__main__':
    from fetch_public_data import verify
    verify()
    plot_data={}
    DATA=list(series())
    main()
