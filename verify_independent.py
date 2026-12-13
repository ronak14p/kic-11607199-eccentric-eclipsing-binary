"""Independent verification using direct grouping and a triangular eclipse profile.
Only archive bytes, fixed hypotheses and the published measurement definitions
are shared with the other implementation.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import hashlib,math,json,csv,statistics as stats,warnings
from zipfile import ZipFile
from io import BytesIO
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy import constants, units
from astropy.wcs import WCS,FITSFixedWarning
warnings.filterwarnings("ignore",category=FITSFixedWarning)
root=Path(__file__).resolve().parent
raw=root/'raw'
if len((root/'EXTERNAL_DATA_SHA256SUMS.txt').read_text().splitlines())!=52 or len(list(raw.iterdir()))!=52:raise RuntimeError('file inventory')
for line in (root/'EXTERNAL_DATA_SHA256SUMS.txt').read_text().splitlines():
    sha,name=line.split()
    if hashlib.sha256((root/name).read_bytes()).hexdigest()!=sha:raise RuntimeError(name)
def rows(name):
    return list(csv.DictReader((raw/name).read_text().splitlines()))
obj=next(r for r in rows('cumulative') if r['kepoi_name']=='K00983.02')
period=float(obj['koi_period'])
start=float(obj['koi_time0bk'])
cat=sorted(rows('11607193.dr4'),key=lambda x:float(x['phot_g_mean_mag']))
a,b=cat[:2]
if b['source_id']!='2132642581787012864':raise ValueError('source')
def file_data(path):
    if path.suffix=='.zip':
        with ZipFile(path) as zipfile:
            f=BytesIO(zipfile.read([v for v in zipfile.namelist() if v.endswith('.fits')][0]))
    else:f=path
    with fits.open(f,memmap=False) as hd:
        rec=hd[1].data
        use=(rec.field('QUALITY')==0)&np.isfinite(rec.field('TIME'))
        time=np.array(rec.field('TIME')[use],float)
        flux=np.array(rec.field('FLUX')[use],float)
        if path.suffix=='.zip':
            z=flux.reshape(len(time),49)
            light=z[:,[16,17,18,23,24,25,30,31,32]].sum(axis=1)-9*np.nanmedian(np.column_stack((z[:,:7],z[:,-7:])),axis=1)
            good=(light>0)&np.isfinite(light)
            return int(path.stem[1:]),time[good]+2167,light[good],None,None,None,None
        w=WCS(hd['APERTURE'].header)
        r=[];centers=[]
        for star in (a,b):
            x,y=w.world_to_pixel_values(float(star['ra']),float(star['dec']))
            centers.append((float(x),float(y)))
            r.append(np.nansum([flux[:,i,j] for i,j in np.ndindex(flux.shape[1:]) if math.hypot(i-y,j-x)<.85],axis=0))
        good=(r[0]>0)&(r[1]>0)
        x,y=centers[1]
        nearest=flux[:,round(y),round(x)]/np.maximum(r[0],1)
        return hd[0].header['QUARTER'],time[good],r[1][good]/r[0][good],flux[good],centers,nearest[good],r[1][good]

def windows(block,phase):
    q,t,y=block[:3]
    orbit=(t-start)/period-phase
    cycle=np.floor(orbit+.5).astype(int)
    dt=(orbit-cycle)*period*24
    index=np.flatnonzero(np.abs(dt)<3.6)
    for sel in np.split(index,np.where(np.diff(cycle[index]))[0]+1):
        z=dt[sel]
        groups=[sel[z<-1.7],sel[z>1.7],sel[abs(z)<.75]]
        if min(map(len,groups))<2:continue
        lo,hi,mid=[np.average(y[g]) for g in groups]
        baseline=.5*(lo+hi)
        yield cycle[sel[0]],z,y[sel]/baseline,1-mid/baseline,groups,sel

def solve(data,shape='tri',single=None,peak=None):
    # Orthogonal residuals computed by a least-squares solve against
    # an intercept and local time. Triangular profile is a robustness fit.
    shifts=np.arange(-240,241)/240 if peak is None else np.linspace(peak-.25,peak+.25,51)/60
    score=0.
    for n,z,y,_,groups,sel in data:
        if single is not None:
            y=single[sel]/np.mean([single[g].mean() for g in groups[:2]])
        dist=abs(shifts[:,None]-z)
        if shape=='tri':template=np.maximum(1-dist/1.32,0)
        else:template=np.exp(-dist**2/(2*shape**2))
        x=np.stack([np.ones(len(z)),z],axis=1)
        residual=template-(template@np.linalg.pinv(x).T)@x.T
        score=score-(residual@y)/np.linalg.norm(residual,axis=1)
    return shifts[np.argmax(score)]*60

def locate(block,windows):
    photos,xy=block[3:5]
    stack=[]
    for *_,groups,sel in windows:
        lo,hi,on=[np.average(photos[ix],axis=0) for ix in groups]
        stack.append(.5*(lo+hi)-on)
    d=np.median(stack,axis=0)
    j,i=np.nonzero(d>.14*np.nanmax(d))
    center=(np.average(i,weights=d[j,i]),np.average(j,weights=d[j,i]))
    flux_ratio=10**((float(b['phot_g_mean_mag'])-float(a['phot_g_mean_mag']))/2.5)
    lost=sum(d[r,c] for r,c in np.ndindex(d.shape) if d[r,c]>0 and math.dist((c,r),xy[1])<2.5)
    total=stats.median(np.nansum(photos.reshape(len(photos),-1),axis=1))
    return [math.dist(center,star) for star in xy[::-1]], lost/(total/(1+flux_ratio))
def test(depth):
    n=len(depth)
    win=sum(float(y)>0 for y in depth)
    return [win,n,sum(math.comb(n,i) for i in range(n-win+1))/2**n]

def remove_modes(block):
    t,signal=block[1:3]
    cycles=(t-start)/period
    outside=np.ones(len(t),dtype=bool)
    for phase in (0,.497):
        offset=cycles-phase
        outside &= abs(offset-np.round(offset)) > .15/period
    time=t-t.min()
    freq=np.linspace(.5,23,2251)
    modes=[]
    columns=[np.ones_like(time)]
    residual=signal
    while len(modes)<5:
        spectrum=LombScargle(time[outside],residual[outside]).power(freq,method='fast')
        modes.append(float(freq[np.argmax(spectrum)]))
        wave=np.exp(2j*math.pi*modes[-1]*time)
        columns.extend((wave.imag,wave.real))
        mat=np.stack(columns,axis=1)
        fit=np.linalg.pinv(mat[outside])@signal[outside]
        residual=signal-mat@fit
    return signal-mat[:,1:]@fit[1:],modes

def error(v):
    return stats.stdev(v)/math.sqrt(len(v))

def mission_test(u,v):
    vu,vv=[stats.variance(w)/len(w) for w in (u,v)]
    df=1/((vu/(vu+vv))**2/(len(u)-1)+(vv/(vu+vv))**2/(len(v)-1))
    difference=stats.mean(v)-stats.mean(u)
    sigma=math.sqrt(vu+vv)
    t=difference/sigma
    # Integrate the normalized t density between 0 and |t| by Simpson's rule.
    h=abs(t)/4096
    density=(1+(np.arange(4097)*h)**2/df)**(-.5*(df+1))
    mass=h/3*(density[0]+density[-1]+4*sum(density[1:-1:2])+2*sum(density[2:-1:2]))
    scale=math.gamma((df+1)/2)/(math.sqrt(df*math.pi)*math.gamma(df/2))
    return dict(diff_min=difference,se_min=sigma,t=t,df=df,p_two=1-2*scale*mass)

def run():
    output={}
    for label,glob in [('T','s*.zip'),('K','*.gz')]:
        blocks=[file_data(f) for f in sorted(raw.glob(glob))]
        if label=='T':
            filtered,modes=zip(*(remove_modes(block) for block in blocks))
        for j,phi in enumerate([0,.497]):
            depth=[];pairs=[];sectors=[];check=[];trial=[];late=[]
            corrected=[];direct=[];refined=[];clean=[]
            for index,block in enumerate(blocks):
                ev=list(windows(block,phi))
                d=[v[3] for v in ev]
                depth+=d
                if block[0] in [74,75]:late+=d
                pairs.append([block[0],float(stats.mean([float(v[0]) for v in ev])+phi),solve(ev,.57),len(d),stats.mean(d)*1000])
                if label=='K':
                    position,proxy=locate(block,ev)
                    sectors.append(position)
                    corrected.append(proxy)
                    aperture=block[6]
                    first=solve(ev,.57,aperture)
                    direct.append([first,solve(ev,.57,aperture,peak=first)])
                    refined.append(solve(ev,.57,peak=pairs[-1][2]))
                    half=list(windows(block,j*.5))
                    check.append([solve(half,.57),solve(ev,.45),solve(ev,.70)])
                    trial.append(solve(half,'tri',block[5]))
                else:
                    clean.append(solve(ev,.57,filtered[index]))
            item=dict(sign=test(depth),median_depth_ppt=stats.median(depth)*1000,blocks=pairs)
            if late:item['hold']=test(late)
            if clean:item['whitened_centers']=clean
            if sectors:
                item.update(depth_proxy=stats.median(corrected),B_only_centers=direct,ratio_fine=refined)
                item.update(median_pixels=np.median(sectors,0).tolist(),near_B=sum(x<y for x,y in sectors),trial=trial,check=check)
            output[label+str(j)]=item
            if item['sign'][2]>=.001:raise ValueError('failed detection')
        control=[]
        for i in range(1,16):
            two=[test([e[3] for b1 in blocks for e in windows(b1,p0+i/32)]) for p0 in (0,.497)]
            if max(t[2] for t in two)<=.001:raise ValueError('false positive')
            control.append(two)
        output[label+'controls']=control
    k0,k1=output['K0'],output['K1']
    if min(k0['near_B'],k1['near_B'])<15:raise ValueError('ambiguous position')
    x,y=np.array(k0['blocks'])[:,1:3].T
    x1,y1=np.array(k1['blocks'])[:,1:3].T
    m,c=stats.linear_regression(x,y)
    delta=y1-y-.003*period*1440-m*(x1-x)
    avg=stats.mean(delta)
    p=period+m/1440
    e=2454833+start+c/1440
    # Enumerate signed sums by convolution, without a random test.
    sums=np.zeros(1)
    for value in delta:sums=np.concatenate((sums+value,sums-value))
    idx=np.random.default_rng(98302).choice(len(x),size=(20000,len(x)))
    slopes=[];offsets=[]
    for ix in idx:
        slope,intercept=stats.linear_regression(x[ix],y[ix])
        slopes.append(slope)
        offsets.append(intercept)
    slopes=np.array(slopes)
    offsets=np.array(offsets)
    def ci(z):return np.percentile(z,[2.5,97.5]).tolist()
    def paired(u,v):
        return [right-left-period*4.32-m*(ns-np_) for left,right,np_,ns in zip(u,v,x,x1,strict=True)]
    coarse,fine=[paired(*pair) for pair in zip(zip(*k0['B_only_centers']),zip(*k1['B_only_centers']))]
    if len(fine)!=18 or any(val>=0 for val in fine):raise ValueError('unratioed flux check failed')
    output['B_only']=dict(lags_min=fine,lag_min=stats.mean(fine),se_min=error(fine),
        sign=test([-val for val in fine]),ci=ci(np.array(fine)[idx].mean(axis=1)),
        coarse_mean=stats.mean(coarse),ratio_fine_mean=stats.mean(paired(k0['ratio_fine'],k1['ratio_fine'])))
    extra=np.average(np.subtract(k1['check'],k0['check']),axis=0)
    output['timing']=dict(period=p,epoch=e,lag_min=avg,ecosomega=avg*math.pi/(2*p*1440),ci=ci(delta[idx].mean(1)),
        epoch0_ci=ci(2454833+start+offsets/1440),period_ci=ci(period+slopes/1440),
        epoch1300_ci=ci(2454833+start+1300*period+(offsets+1300*slopes)/1440),
        eclipse1300=e+p*1300,secondary1300=e+p*1300.5+avg/1440,sign=test(-delta),shuffle_p=float((np.abs(sums)>=abs(sum(delta))-1e-8).mean()),
        half_start=extra[0],width_lags=(extra[1:]-.003*period*1440).tolist(),
        loo=[(sum(delta)-v)/(len(delta)-1) for v in delta],triangle_single_pixel=np.subtract(k1['trial'],k0['trial']).mean())
    if not -27<output['timing']['triangle_single_pixel']<-19:raise ValueError('alternate extraction failed')
    for j in range(2):
        v=output['T'+str(j)]
        v['oc']=[row[2]-m*row[1]-c-j*(avg+.003*period*1440) for row in v['blocks']]
    vals=np.array([s[2]-r[2]-.003*period*1440 for s,r in zip(output['T1']['blocks'],output['T0']['blocks'])])
    signed=[0.]
    for v in vals:signed=[x+t for x in signed for t in (v,-v)]
    output['tess_lag']=dict(lag_min=stats.mean(vals),ci=ci(np.random.default_rng(98302).choice(vals,(20000,9)).mean(1)),shuffle_p=sum(abs(s)>=abs(sum(vals))-1e-8 for s in signed).item()/len(signed))
    output['welch']=mission_test(delta,vals)
    residuals=output['T0']['oc']
    output['primary_oc']=dict(mean_min=stats.mean(residuals),se_min=error(residuals))
    var_k=sum((value-m*cycle-c)**2 for cycle,value in zip(x,y))/(len(x)-2)
    var_t=stats.variance(residuals)
    measurements=[(cycle,value,1/var_k) for cycle,value in zip(x,y)]
    measurements.extend((r[1],r[2],1/var_t) for r in output['T0']['blocks'])
    sw=sum(w for _,_,w in measurements)
    cx,cy=[sum(row[i]*row[2] for row in measurements)/sw for i in (0,1)]
    xx=sum(w*(u-cx)**2 for u,v,w in measurements)
    slope=sum(w*(u-cx)*(v-cy) for u,v,w in measurements)/xx
    output['joint']=dict(period=period+slope/1440,se_days=1/(1440*math.sqrt(xx)),
                         epoch=2454833+start+(cy-slope*cx)/1440)
    alt=[sec-pri-period*4.32 for pri,sec in zip(output['T0']['whitened_centers'],output['T1']['whitened_centers'],strict=True)]
    output['prewhitened']=dict(frequencies_per_day=modes,lags_min=alt,lag_min=stats.mean(alt),
                               se_min=error(alt),median_min=stats.median(alt))
    ra,dec=np.deg2rad([[float(r['ra']) for r in [a,b]],[float(r['dec']) for r in [a,b]]])
    sep=7200*math.degrees(math.asin(math.sqrt(math.sin((dec[1]-dec[0])/2)**2+math.prod(map(math.cos,dec))*math.sin((ra[1]-ra[0])/2)**2)))
    diff=float(b['parallax'])-float(a['parallax'])
    err=math.sqrt(sum(float(s['parallax_error'])**2 for s in (a,b)))
    output['physical']=dict(sep=sep,dp=diff,err=err,sig=diff/err,MG=float(b['phot_g_mean_mag'])-5*math.log10(100/float(b['parallax'])))
    light_time=((constants.GM_sun*(p*units.day)**2/(4*math.pi**2))**(1/3)/constants.c).to_value(units.min)
    output['physical'].update(flux_ratio_G=10**((float(b['phot_g_mean_mag'])-float(a['phot_g_mean_mag']))/2.5),
                              solar_a_over_c_min=light_time,solar_max_delay_min=light_time*2)
    print(json.dumps(output,indent=2))
if __name__=='__main__':run()
