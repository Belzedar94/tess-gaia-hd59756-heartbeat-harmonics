"""HD 59756. Local replay of the velocity, photometry, contrast and conditional mass tests."""
from pathlib import Path
import hashlib,io,zipfile,json,re
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import erfa
from scipy.optimize import least_squares,minimize_scalar,brentq
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DIR=Path(__file__).resolve().parent
I=DIR/'input'
O=DIR/'replay'
SID='5592935107537583488'
TIC=112728215
C=299792.458
J=2458000.
Sectors=(7,34,61,88)
def reject(s):raise ValueError(s)
def readjson(p):return json.loads(p.read_bytes(),parse_constant=reject)
def get(n):
 return pd.read_csv(I/n,dtype={k:'str' for k in ['source_id','transit_id','solution_id','dr3_source_id','specobjid','targetid']})
def single(n):
 a=get(n)
 assert len(a)==1 and a.source_id.iloc[0]==SID,n
 return a.iloc[0]
def write(name,obj):
 (O/name).write_bytes((json.dumps(obj,sort_keys=True,indent=2,allow_nan=False,default=lambda x:x.item())+'\n').encode())
def csv(n,rows):
 pd.DataFrame(rows).to_csv(O/n,index=False,float_format='%.11g')
def check():
 O.mkdir(exist_ok=True)
 d=readjson(I/'hashes.json')
 assert set(d)=={p.name for p in I.iterdir() if p.name!='hashes.json'}
 for n,h in d.items():
  p=I/n
  assert hashlib.sha256(p.read_bytes()).hexdigest()==h,n
  if n.endswith('.json'):readjson(p)
 for n in ('orbit','source','position','ap_xp','ap_rvs','nss_masses0','spurious_signal0','vari_summary0','dr3','xp_raw'):single(n+'.csv')
 assert set(get('g.csv').source_id)==set(get('rv.csv').source_id)==set(get('iad.csv').source_id)=={SID}
 assert readjson(I/'tic.json')['data'][0]['ID'] in [TIC,str(TIC)]
def mad(x):return np.median(abs(x-np.median(x)))*1.4826
def gaia(t):
 a,b=erfa.tcbtdb(2455197.5,np.asarray(t,dtype=float))
 return (a-J)+b
def elements():
 r=single('orbit.csv')
 return np.array([r.period*(1-1.550519768e-8),r.eccentricity,np.radians(r.arg_periastron),gaia(2457936.875-2455197.5+r.t_periastron),r.semi_amplitude_primary,r.center_of_mass_velocity])
def phase(t,p,wdot=0.):
 P,e,w,t0=p[:4]
 m=2*np.pi*(((t-t0)/P+.5)%1-.5)
 a=m+e*np.sin(m)
 for _ in range(6):a-=(a-e*np.sin(a)-m)/(1-e*np.cos(a))
 return np.arctan2(np.sqrt(1-e*e)*np.sin(a),np.cos(a)-e)+w+np.radians(wdot)*t/365.25,1-e*np.cos(a)
def vel(t,p,wdot=0.):
 th,_=phase(t,p,wdot)
 return p[5]+p[4]*(np.cos(th)+p[1]*np.cos(p[2]+np.radians(wdot)*t/365.25))
def tide(t,p,si,wdot=0.):
 th,r=phase(t,p,wdot)
 return 2/3*(1-3*si**2*np.sin(th)**2)/r**3
def fmass(p):
 return 1.036149e-7*p[0]*p[4]**3*(1-p[1]**2)**1.5
def radius_sep(p,total):
 return 215.032*total**(1/3)*(p[0]/365.25)**(2/3)
def companion(p,m,si):
 return brentq(lambda x:x**3*si**3/(x+m)**2-fmass(p),.01,100.)
def fit_vel(t,y,s,p0):
 init=p0+np.array([.00031,-.035,.10,.08,-12.,6.])
 z=least_squares(lambda p:(vel(t,p)-y)/s,init,x_scale='jac',bounds=(p0-[.013,.21,.9,1.1,70,80],p0+[.013,.21,.9,1.1,70,80]),ftol=1.e-11,xtol=1.e-11)
 p=z.x
 cov=np.linalg.inv(z.jac.T@z.jac)*max(1.,2*z.cost/(len(y)-6))
 grad=fmass(p)*np.array([1/p[0],-3*p[1]/(1-p[1]**2),0,0,3/p[4],0])
 return dict(values=p.tolist(),errors=np.sqrt(np.diag(cov)).tolist(),chi2=2*z.cost,dof=len(t)-6,f=fmass(p),sf=np.sqrt(grad@cov@grad),rms=np.std(vel(t,p)-y))
def aseries():
 text=(I/'asas.txt').read_text('ascii')
 rows=[]
 for g in text.split('\n#dataset=')[1:]:
  field=int(g.split(';')[0])
  r=float(re.search(r'#ra=\s+(\d+\.\d+)',g)[1])*15
  d=float(re.search(r'#dec=\s+([-\d.]+)',g)[1])
  sep=3600*np.hypot((r-112.531007)*np.cos(np.radians(d)),d+32.344656)
  for line in g.splitlines()[1:]:
   if line.startswith('#') or not line.strip():continue
   v=line.split()
   assert len(v)==13
   # Columns are HJD, MAG_4, MAG_0, MAG_1, MAG_2, MAG_3, errors in the same order, grade, frame.
   rows.append([field,sep,float(v[0]),float(v[3]),float(v[8]),v[11],v[12]])
 a=pd.DataFrame(rows,columns=['field','sep','hjd','v','s','grade','frame'])
 assert len(a)==sum(int(x) for x in re.findall(r'#ndata=\s*(\d+)',text))
 a=a[(a.grade=='A')&(a.sep<14)&a.s.between(.0001,.07)&(abs(a.v-8.93)<1.50)].copy()
 a['med']=a.groupby('field').v.transform('median')
 a=a[(abs(a.v-a.med)<.12)&(a.groupby('field').v.transform('size')>=25)]
 a=a.sort_values('hjd').drop_duplicates(['field','frame'])
 return a.hjd.to_numpy()-8000.,1000*(10**(-.4*(a.v-a.med).to_numpy())-1)
def samples():
 seq=[]
 for k in Sectors:
  with fits.open(I/f's{k}.fits',memmap=False) as ff:
   assert int(ff[0].header['TICID'])==TIC and int(ff[0].header['SECTOR'])==k
   x=ff[1].data
   ok=(x['QUALITY']==0)&np.isfinite(x['TIME'])&np.isfinite(x['SAP_FLUX'])&(x['SAP_FLUX']>0)
   t=x['TIME'][ok].astype(float)
   y=x['SAP_FLUX'][ok].astype(float)
   q=pd.DataFrame(dict(t=t,y=y)).groupby(np.floor(t/.027)).median()
   seq.append(('S'+str(k),q.t.to_numpy()-1000.,(q.y.to_numpy()/np.median(y)-1)*1.e3,len(y)))
 a=get('g.csv')
 a=a[(a.g_flux_error>0)&(a.g_flux>0)&a.g_obs_time.notna()]
 gt=gaia(a.g_obs_time.to_numpy());gy=1.e3*(a.g_flux.to_numpy()/a.g_flux.median()-1)
 tv,yv=aseries()
 seq=[('V',tv,yv,len(tv)),('G',gt,gy,len(gt))]+seq
 z=[]
 for name,t,y,n in seq:
  # Retain short ingress structure without treating the high cadence as independent.
  k=np.floor((t-t.min())/.45).astype(int)
  w={'V':16.9,'G':3.3}.get(name,2.85)
  s=w*np.sqrt(np.bincount(k)[k])
  z.append((name,t,y,s,n))
 return z
def project(y,X,s):
 b=np.linalg.lstsq(X/s[:,None],y/s,rcond=None)[0]
 return b,(y-X@b)/s
def base(name,t):
 return np.column_stack([np.ones(len(t))]+([(t-t.mean())/np.ptp(t)] if name.startswith('S') else []))
def joint(data,tv,v,err,p0,rate=True,free=False,si=None):
 full=np.r_[p0,2. if rate else 0.,.68 if si is None else si,0.,0.]
 lo=np.r_[p0-[.006,.17,1.,.89,40.,50.],-11.,.38,-12.,-12.]
 hi=np.r_[p0+[.006,.17,1.,.89,40.,50.],11.,1.,12.,12.]
 use=list(range(6))+([6] if rate else [])+([7] if si is None else [])+([8,9] if free else [])
 t=np.concatenate([tv]+[a[1] for a in data])
 ids=np.cumsum([len(tv)]+[len(a[1]) for a in data])
 g=np.concatenate([np.floor((u-u.min())/.7)+j*1.e5 for j,u in enumerate([tv]+[a[1] for a in data])])
 _,g=np.unique(g,return_inverse=True)
 bases=[base(n,x) for n,x,*_ in data]
 def fill(q):
  out=full.copy();out[use]=q;return out
 def fun(q,details=False):
  f=fill(q);p=f[:6];rate,si,bh,bc=f[6:]
  th,r=phase(t,p,rate)
  h=np.cos(th)+p[1]*np.cos(p[2]+np.radians(rate)*t/365.25)
  ev=2/3*(1-3*si**2*np.sin(th)**2)/r**3
  extra=(-.0055*p[4]+bc)*h+bh*np.sin(th)/r**2
  parts=[(v-(p[5]+p[4]*h[:len(v)]))/err]
  rows=[]
  for j,(name,tt,y,s,n) in enumerate(data):
   sl=slice(ids[j],ids[j+1])
   X=np.column_stack([bases[j],ev[sl]])
   b,res=project(y-extra[sl],X,s);parts.append(res)
   if details:
    rows.append(dict(band=name,nframes=n,nbins=len(tt),first=tt.min()+J,last=tt.max()+J,amp=b[-1],chi2=res@res,resid_mad=mad(res*s),full_mad=mad(y),baseline=b[:-1].tolist()))
  if details:return rows
  return np.concatenate(parts)
 fit=least_squares(fun,full[use],bounds=(lo[use],hi[use]),x_scale='jac',max_nfev=150)
 assert fit.success
 m=fill(fit.x)
 jy=fit.jac@np.linalg.pinv(fit.jac.T@fit.jac)
 h=np.array([np.bincount(g,weights=u*fit.fun) for u in jy.T])
 se=m*0;se[use]=np.linalg.norm(h,axis=1)
 return dict(params=m.tolist(),errors=se.tolist(),chi2=2*fit.cost,f=fmass(m),series=fun(fit.x,True))
def test_light(data,p):
 # Templates frozen to the published spectroscopic solution. No fit to any of the control shifts.
 rng=np.random.default_rng(59756);nt=499
 rows=[];obs=[];pred=[];noise=[];injected=[];den=[]
 for j,(name,t,y,s,n) in enumerate(data):
  X=base(name,t)
  u=np.linalg.qr(X/s[:,None])[0]
  def strip(x):
   h=x/s
   return h-(h@u)@u.T
  ys=strip(y);m=strip(tide(t,p,.68))
  amp=(m@ys)/(m@m)
  rr=ys-amp*m
  if name.startswith('S'):k=np.zeros(len(t),int)
  else:_,k=np.unique(np.floor(t),return_inverse=True)
  shift=rng.uniform(-.5,.5,(nt,k.max()+1))[:,k]*p[0]
  h=strip(tide(t[None,:]+shift,p,.68))
  c=h@ys
  d=np.linalg.norm(h,axis=1)**2
  # The entire observed series is the empirical background. Add a signal at the random test phases.
  chi=np.maximum(0,c)**2/d
  noise.append(chi)
  injected.append(c+14.*d)
  den.append(d)
  obs.append(max(0,m@ys)**2/(m@m))
  rows.append(dict(band=name,amp=amp,delta=obs[-1],control_max=chi.max(),tail=int((chi>=obs[-1]).sum()),amp_injected_median=np.median(c/d+14.)))
 summ=np.sum(noise,axis=0);obs=sum(obs)
 a=np.sum(injected,axis=0)/np.sum(den,axis=0)
 csv('light_control.csv',dict(trial=np.arange(nt),score=summ,recovery=a))
 return dict(trials=nt,score=obs,maximum=max(summ),exceed=int((summ>=obs).sum()),injected=14.,recovered=np.quantile(a,[.16,.5,.84]).tolist(),individual=rows)

def spectra(rv):
 n=len(rv)
 with zipfile.ZipFile(I/'epochs.zip') as ar:
  a={}
  for k in ar.namelist():
   z=pd.read_csv(io.BytesIO(ar.read(k)),dtype={'source_id':'str','transit_id':'str','solution_id':'str'})
   sid=z.transit_id.iloc[0]
   assert z.source_id.eq(SID).all() and z.transit_id.nunique()==1 and sid not in a
   a[sid]=z
 assert set(a)==set(rv.transit_id) and len(a)==n
 w=next(iter(a.values())).wavelength.to_numpy()
 assert all(np.max(abs(a[k].wavelength-w))<1.e-7 for k in a)
 flux=np.stack([a[t].flux for t in rv.transit_id])
 err=np.stack([a[t].flux_error for t in rv.transit_id])
 mean=get('mean.csv').dropna(subset=['flux'])
 asp=mean.wavelength.to_numpy();tpl=gaussian_filter1d(mean.flux.to_numpy(),1.7)
 rv_raw=[];sigma=[]
 for f,s in zip(flux,err):
  m=np.isfinite(f+s)&(s>0)&(w>847.7)&(w<868.45)
  assert m.sum()>400
  def cost(v):
   v=np.atleast_1d(v)[0]
   col=np.interp(w[m]/(1+v/C),asp,tpl)-1
   h=np.column_stack([np.ones(m.sum()),(w[m]-858.)/10.,col])
   return project(f[m],h,s[m])[1]
  res=least_squares(cost,[65.],bounds=(-190,340.),loss='soft_l1',f_scale=2.)
  rv_raw.append(res.x[0])
  sigma.append(max(1.,mad(res.fun))/np.linalg.norm(res.jac))
 return w,flux,err,np.array(rv_raw),np.array(sigma)
def readtemplates():
 d=get('btemplate.csv')
 d['Mg']=d.g+5*np.log10(d.parallax)-10-d.ag
 b=d[d.Mg.between(-3.9,-1.7)&(d.nrv>=12)].copy()
 b['dist']=abs(b.teff-25400)/3200+abs(b.logg-4.05)/.55+abs(b.Mg+2.9)/1.4+170/b.snr
 chosen=pd.concat([b[b.vb.between(lo,hi)].nsmallest(2,'dist') for lo,hi in [(55,114),(115,179),(180,249),(250,341)]])
 spectra=[]
 with zipfile.ZipFile(I/'templates.zip') as ar:
  assert len(chosen)==len(ar.namelist())==8
  for r in chosen.itertuples():
   k=next(k for k in ar.namelist() if r.source_id in k)
   d=pd.read_csv(io.BytesIO(ar.read(k)),dtype={'source_id':'str','solution_id':'str'}).dropna(subset=['flux'])
   assert d.source_id.eq(r.source_id).all() and len(d)>850
   spectra.append((r,d.wavelength.to_numpy(),d.flux.to_numpy()))
 return spectra
def motion(w,flux,err,primary):
 # Transform all visits from their delivered velocity frame into the predicted primary frame.
 # The per-pixel formal errors below are only weights. Epoch-level residuals also enter the reported scale.
 xx=w[None,:]*(1+primary[:,None]/C)
 y=np.stack([np.interp(x,w,f) for x,f in zip(xx,flux)])
 e=np.stack([np.interp(x,w,s) for x,s in zip(xx,err)])
 ok=np.isfinite(y+e)&(e>0)&(w>847.7)&(w<868.45)
 y=np.where(ok,y,0.)
 wt=np.zeros_like(y);wt[ok]=e[ok]**-2
 def means(y):
  d=wt.sum(axis=0)
  return np.where(d>0,(y*wt).sum(axis=0)/np.maximum(d,1.e-10),1.)
 wt[(y-means(y))**2*wt>49]=0.
 av=gaussian_filter1d(means(y),2.4)
 # Remove changes in line depth, first-order shifts and fitted continuum from each visit.
 B=np.column_stack([np.ones(len(w)),(w-858)/10.,np.gradient(av),av-1.])
 ops=np.stack([np.linalg.pinv((B.T*h)@B)@(B.T*h) for h in wt])
 def clean(z):
  a=z-np.einsum('rk,nkl,nl->nr',B,ops,z,optimize=True)
  return a-((a*wt).sum(axis=0)/np.maximum(1.e-10,wt.sum(axis=0)))
 return y,wt,xx,clean
def contrast_table(raw,t,p,dw,tag):
 w,f,e,_,_=raw
 v=vel(t,p,dw)
 y,wt,xx,clean=motion(w,f,e,v)
 residual=clean(y)
 result=[]
 for k,(r,ws,fl) in enumerate(readtemplates()):
  for q in [.4,.46,.475,.54,.625,.631,.70,.80,.90]:
   v2=p[5]-(v-p[5])/q
   # Two stages of interpolation for template and injection match those applied to a companion in the data.
   u=np.stack([np.interp(w/(1+d/C),ws,fl) for d in v2])
   z=np.stack([np.interp(x,w,a) for x,a in zip(xx,u)])
   model=clean(z)
   def score(obs):
    a=(wt*model*obs).sum(axis=1)
    b=(wt*model**2).sum(axis=1)
    x=a.sum()/b.sum()
    sv=np.linalg.norm(a-x*b)/b.sum()*np.sqrt(len(t)/(len(t)-1))
    s0=b.sum()**-.5
    return x,max(s0,sv),s0,sv
   x,s,s0,sv=score(residual)
   # A matched light-ratio injection into the same spectra with frozen weights, grid and nuisance basis.
   # It tests response, not recovery of a blind velocity solution.
   # Dilute only the stationary primary spectrum. Retain the noise of the observed series.
   mean=(y*wt).sum(axis=0)/np.maximum(1.e-10,wt.sum(axis=0))
   inj,ei,_,_=score(clean(y+.18*(z-mean)))
   result.append(dict(fit=tag,id=k,source_id=r.source_id,temperature=r.teff,logg=r.logg,vbroad=r.vb,q=q,fraction=x,formal=s0,cluster=sv,scale=s,z=x/s,upper3=max(x,0)+3*s,inj18=inj,inj_scale=ei,inj_z=inj/ei))
 return result
def astrometry(p,dw):
 def vector(s):return np.fromstring(str(s).strip('[]()').lower().replace('true','1').replace('false','0'),sep=',')
 rows=[]
 for a in get('iad.csv').itertuples():
  t,pa,x,sd,use=map(vector,[a.obs_time_tcb,a.scan_pos_angle,a.centroid_pos_al,a.centroid_pos_error_al,a.used_by_agis_al])
  m=(use==1)&(sd>0)&np.isfinite(t+pa+x+sd)
  if not m.any():continue
  weight=sd[m]**-2
  avg=lambda value:weight@value/weight.sum()
  psi=np.deg2rad(pa[m])
  rows.append([gaia((avg(t[m])+a.obs_time_bary_corr)/8.64e13),avg(np.sin(psi)),avg(np.cos(psi)),a.parallax_factor_al,avg(x[m]),1/np.sqrt(weight.sum()),m.sum()])
 t,s,c,pf,y,se,n=np.array(rows).T
 th,rr=phase(t,p,dw)
 x,z=rr*np.cos(th),rr*np.sin(th)
 A=np.column_stack([s,c,pf,s*t/365.25,c*t/365.25,s*x,c*x,s*z,c*z])
 sd=np.hypot(se,.04)
 b,r=project(y,A,sd)
 _,r0=project(y,A[:,:5],sd)
 cov=np.linalg.inv((A.T/sd**2)@A)*max(1.,r@r/(len(r)-9))
 return dict(transits=len(t),ccds=int(n.sum()),plx=b[2],orbital_mas=b[5:].tolist(),errors_mas=np.sqrt(np.diag(cov)[5:]).tolist(),delta=r0@r0-r@r,chi2=r@r,dof=len(t)-9)
def pixels(p,dw,si):
 with zipfile.ZipFile(I/'pixels.zip') as ar, fits.open(io.BytesIO(ar.read(next(k for k in ar.namelist() if k.endswith('.fits')))),memmap=False) as ff:
  d=ff[1].data;t=d['TIME'].astype(float)-1000;f=d['FLUX'].astype(float)
  valid=(d['QUALITY']==0)&np.isfinite(t)&np.all(np.isfinite(f),axis=(1,2))
  pos=single('position.csv')
  cx,cy=WCS(ff[2].header).all_world2pix([[pos.ra,pos.dec]],0)[0]
  assert int(ff[0].header['SECTOR'])==61
 t=t[valid];f=f[valid]
 y,x=np.indices(f.shape[1:]);s=np.hypot(x-cx,y-cy)
 level=f-np.median(f[:,s>3.],axis=1)[:,None,None]
 ref=np.median(level,axis=0)
 dt=(t-t.mean())/np.ptp(t)
 h=tide(t,p,si,dw)
 X=np.column_stack([np.ones(len(t)),dt,dt**2,(t>np.median(t)).astype(float),h])
 # One linear response per pixel at the ephemeris from the time series.
 diff=np.linalg.lstsq(X,level.reshape(len(t),-1),rcond=None)[0][-1].reshape(x.shape)
 def cen(arr):
  a=np.maximum(0,arr)*(s<2.1)
  return np.array([np.sum(a*x),np.sum(a*y)])/a.sum()
 u=cen(ref);v=cen(diff)
 near=get('field.csv')
 near['sep']=np.hypot((near.ra-pos.ra)*np.cos(np.radians(pos.dec)),near.dec-pos.dec)*3600
 b=near[(near.source_id!=SID)&(near.sep<42)]
 extra=10**(-.4*(b.g-single('source.csv').g))
 return dict(n=len(t),expected=[cx,cy],median=u.tolist(),locked=v.tolist(),difference=np.linalg.norm(v-u),offset=np.linalg.norm(v-[cx,cy]),stars42=len(b),brightest42=b.g.min(),flux42=extra.sum()),ref,diff

def phot_model():
 grid=np.load(I/'response.npz',allow_pickle=False)
 w,X,ext,Ts,D=(grid[k] for k in ['wave','X','ext','temperatures','dwarfs'])
 gs,ms=grid['giants'],grid['ms']
 def at(t,lib):
  assert Ts[0]<=t<=Ts[-1]
  i=np.clip(np.searchsorted(Ts,t),1,len(Ts)-1)
  return lib[i-1]+(lib[i]-lib[i-1])*(t-Ts[i-1])/(Ts[i]-Ts[i-1])
 xp=np.loadtxt(I/'xp.csv',delimiter=',',skiprows=1)
 edges=np.array([355,375,395,410,438,463,485,510,550,595,635,690,720,770,820,875,925,975,1010])
 obs=[];sigma=[];labels=[];weights=[]
 for l,h in zip(edges,edges[1:]):
  q=(xp[:,0]>=l)&(xp[:,0]<h)&np.isfinite(xp[:,1]+xp[:,2])
  if not q.any():continue
  # Convert SI per nm to erg/s/cm2/A. Proportional error floors for screening.
  val=xp[q,1].mean()*100
  obs.append(val);sigma.append(np.hypot(abs(val)*(.055 if l<410 else .03),100*xp[q,2].mean()))
  labels.append(str(l)+'-'+str(h));weights.append(((w>=10*l)&(w<10*h))*np.gradient(w))
 B=np.stack(weights);B=B/B.sum(axis=1)[:,None]
 uv=[l for l in (I/'td1.tsv').read_text('utf-8-sig').splitlines() if l.strip() and not l.startswith('#')][-1].split('\t')
 assert int(uv[2])==10323 and int(uv[4])==59756
 # cW/m2/nm is numerically equal to erg/s/cm2/A. Treat TD1 as an external shape diagnostic.
 waves=np.array([2740.,2365.,1965.,1565.])
 udata=np.array([float(v) for v in uv[11:19:2]])
 ti=readjson(I/'tic.json')['data'][0]
 ir=np.array([ti[k] for k in ('Jmag','Hmag','Kmag','w1mag','w2mag')])
 def model(m1,si,n,plx,p):
  M=companion(p,m1,si);q=M/m1;m=M/max(n,1)
  if n:
   T2=np.interp(m,D[:,0],D[:,1]);R2=np.interp(m,D[:,0],D[:,2])
   if not Ts[0]<=T2<=Ts[-1]:return None
   sec=n*at(T2,ms)*R2**2
  else:T2=R2=0.;sec=0*w
  def flux(x):
   t,r,av=x
   red=10**(-.4*av*ext)*(6.957e10*plx/3.08567758149e21)**2
   return (at(t,gs)*r*r+sec)*red,sec*red
  def cost(x):
   f,_=flux(x)
   y=-2.5*np.log10(X[10:]@f)
   return np.r_[(B@f-obs)/sigma,(y-ir)/np.array([.055,.055,.05,.07,.08])]
  z=least_squares(cost,[26800.,12.,.8],bounds=([19500.,3.,.1],[31700.,30.,2.]),x_scale='jac')
  f,f2=flux(z.x);t,r,av=z.x
  bg=(X[7]@f2)/(X[7]@f)
  br=np.interp(8580.,w,f2)/np.interp(8580.,w,f)
  a=radius_sep(p,m1+M)
  q1=1/q
  rl1=.49*q1**(2/3)/(.6*q1**(2/3)+np.log1p(q1**(1/3)))*a*(1-p[1])
  ell=1.e3*1.65*q*(r/a)**3*(1-bg)
  al=1000*plx*(fmass(p)*(p[0]/365.25)**2)**(1/3)/si*abs(1-bg*(1+1/q))
  th=np.linspace(0,2*np.pi,2048)
  projected=a*(1-p[1]**2)/(1+p[1]*np.cos(th-p[2]))*np.sqrt(1-si**2*np.sin(th)**2)
  # Only an instantaneous geometric scale for equal inner twins. No stability inference.
  contact=R2/.379 if n==2 else 0.
  cap=a*(1-p[1])/(2.8*((1+q1)*(1+p[1])/np.sqrt(1-p[1]))**.4) if n==2 else 0.
  uv_ratio=[np.average(f[abs(w-l)<90],weights=np.gradient(w)[abs(w-l)<90])/v for l,v in zip(waves,udata)]
  return dict(m1=m1,m2=M,sini=si,n=n,plx=plx,T1=t,R1=r,Av=av,T2=T2,R2=R2,q=q,beta_G=bg,beta_858=br,phot_cost=2*z.cost,Roche1=rl1,a=a,approach=min(projected),tidal_scale=ell,photocentre_uas=al,twin_contact=contact,twin_cap_prograde=cap,twin_cap_retro=cap/.7,**dict(zip(['TD274','TD236','TD196','TD156'],uv_ratio)))
 return model
def scenarios(nom,static,free):
 g=single('source.csv');ap=single('ap_xp.csv');m=single('nss_masses0.csv')
 plx=g.plx-g.tentative_parallax_bias
 fit=phot_model()
 inp=[]
 for tag,p0,ss in [('nominal',nom,None),('static',static,None),('free',free,None),('high_i',nom,.85),('edge_limit',nom,1.)]:
  p=np.array(p0['params'])
  si=p[7] if ss is None else ss
  for m1 in [m.m1,14.,ap.mass_gspphot,22.]:
   for n in [0,1,2]:
    for qplx in ([plx,g.plx] if tag=='nominal' else [plx]):
     line=fit(m1,si,n,qplx,p)
     if line:inp.append(dict(case=tag,**line))
 tab=pd.DataFrame(inp)
 csv('rivals.csv',tab)
 return tab,plx
def ancillary():
 a={}
 for s in ['erass1main','swift2sxps','xmmssc']:
  root=ET.parse(I/(s+'.xml')).getroot()
  assert any(r.get('name')=='QUERY_STATUS' and r.get('value')=='OK' for r in root.iter())
  assert not any((e.text or '').strip() for e in root.findall('.//{*}STREAM'))
  assert not root.findall('.//{*}TR')
  a[s]=0
 g=single('source.csv')
 return dict(ruwe=g.ruwe,multi=g.mp,fraction_double_lined=g.dbl,vbroad=g.vb,published_G_peak=single('spurious_signal0.csv').phot_g_freq,published_G_n=int(single('vari_summary0.csv').num_selected_g_fov),xray_catalogue_rows_120_arcsec=a,uncorrected_parallax=g.plx,formal_error=g.ep,tentative_bias=g.tentative_parallax_bias,other_m1=single('nss_masses0.csv').m1,gspphot_m1=single('ap_xp.csv').mass_gspphot)

def harmonic_matrix(t,p,f=(7.,8.)):
 x=(t-t.mean())/np.ptp(t)
 phase=2*np.pi*(t-p[3])/p[0]
 n=[1,2,3,4,5,6,*f,9,10,11,12,13,14]
 return np.column_stack([np.ones(len(t)),x,x*x]+[fn(k*phase) for k in n for fn in (np.cos,np.sin)])
def amplitude(t,y,p):
 X=harmonic_matrix(t,p)
 b=np.linalg.lstsq(X,y,rcond=None)[0]
 res=y-X@b
 k=np.floor((t-t.min())/.45).astype(int)
 def err(J,res):
  return np.stack([np.bincount(k,weights=r*res) for r in np.linalg.pinv(J)])
 influence=err(X,res)[15:19]
 mat=b[15:19].reshape(2,2)
 amp=np.linalg.norm(mat,axis=1)
 unit=mat/amp[:,None]
 groups=np.einsum('ij,ijk->ik',unit,influence.reshape(2,2,-1))
 span=np.linalg.norm(groups,axis=1)
 return amp,span,np.linalg.norm(groups[0]-groups[1]),unit
def floating(t,y,p):
 def residual(n):
  X=harmonic_matrix(t,p,n)
  return y-X@np.linalg.lstsq(X,y,rcond=None)[0]
 fit=least_squares(residual,[7.,8.],bounds=([6.7,7.7],[7.3,8.3]),ftol=1.e-9,xtol=1.e-9)
 k=np.floor((t-t.min())/.45).astype(int)
 mat=np.stack([np.bincount(k,weights=r*fit.fun) for r in np.linalg.pinv(fit.jac)])
 X=harmonic_matrix(t,p,fit.x)
 amps=np.linalg.norm(np.linalg.lstsq(X,y,rcond=None)[0][15:19].reshape(2,2),axis=1)
 return fit.x,np.linalg.norm(mat,axis=1),amps
def map_modes(sec,p):
 path=I/('pixels.zip' if sec==61 else f'pixel{sec}.zip')
 with zipfile.ZipFile(path) as ar, fits.open(io.BytesIO(ar.read(next(k for k in ar.namelist() if k.endswith('.fits')))),memmap=False) as ff:
  d=ff[1].data;t=d['TIME'].astype(float)-1000;f=d['FLUX'].astype(float)
  valid=(d['QUALITY']==0)&np.isfinite(t)&np.all(np.isfinite(f),axis=(1,2))
  pos=single('position.csv')
  cx,cy=WCS(ff[2].header).all_world2pix([[pos.ra,pos.dec]],0)[0]
  assert int(ff[0].header['SECTOR'])==sec
 t=t[valid];f=f[valid]
 yy,xx=np.indices(f.shape[1:]);s=np.hypot(xx-cx,yy-cy)
 level=f-np.median(f[:,s>3.],axis=1)[:,None,None]
 light=level[:,s<1.6].sum(axis=1)
 y=1.e3*(light/np.median(light)-1)
 amp,err,ed,angle=amplitude(t,y,p)
 X=harmonic_matrix(t,p)
 z=np.linalg.lstsq(X,level.reshape(len(t),-1),rcond=None)[0][15:19]
 maps=np.einsum('ij,ijk->ik',angle,z.reshape(2,2,-1)).reshape(2,*xx.shape)
 def posn(img):
  a=np.maximum(0.,img)*(s<2.1)
  return np.array([np.sum(a*xx),np.sum(a*yy)])/a.sum()
 origin=posn(np.median(level,axis=0))
 offsets=[np.linalg.norm(posn(img)-origin) for img in maps]
 return amp,err,ed,offsets,maps,origin,len(t)
def modes(data,p):
 rows=[];grid=[];cent=[]
 for k,(name,t,y,s,n) in zip(Sectors,data[2:]):
  amp,err,ed,angle=amplitude(t,y,p)
  f,ef,fa=floating(t,y,p)
  a,e,b,off,imgs,ori,nfi=map_modes(k,p)
  rr=dict(sector=k,n=n,n_pixel=nfi,A7=amp[0],A8=amp[1],s7=err[0],s8=err[1],diff=amp[0]-amp[1],sdiff=ed,pix7=a[0],pix8=a[1],spix7=e[0],spix8=e[1],pix_diff=a[0]-a[1],pix_sdiff=b,offset7=off[0],offset8=off[1],local_N7=f[0],local_N8=f[1],uncert_N7=ef[0],uncert_N8=ef[1],local_A7=fa[0],local_A8=fa[1])
  rows.append(rr);grid.append(imgs);cent.append(ori)
 z=pd.DataFrame(rows)
 csv('harmonics.csv',z)
 contrasts={}
 for tag,delta,se in [('SAP','diff','sdiff'),('pixels','pix_diff','pix_sdiff')]:
  values=z[delta].to_numpy()
  contrasts[tag]=dict(early=values[:2].mean(),late=values[2:].mean(),change=values[2:].mean()-values[:2].mean(),working_error=np.linalg.norm(z[se])/2)
  assert np.max(values[:2])<0<np.min(values[2:])
 write('change.json',contrasts)
 theme()
 fig=plt.figure(figsize=(12,7.8),layout='constrained')
 gs=fig.add_gridspec(3,4,height_ratios=[1.09,1,1])
 fig.suptitle('HD 59756    /    A change in the balance of two orbital harmonics',fontsize=16,fontweight='bold',color='#113958')
 a=fig.add_subplot(gs[0,:2]);b=fig.add_subplot(gs[0,2:])
 jj=np.arange(4)
 for j,(n,c) in enumerate([(7,'#ad4525'),(8,'#105987')]):
  a.errorbar(jj+(j-.5)*.09,z['A'+str(n)],yerr=z['s'+str(n)],label=f'N = {n}',fmt='o-',color=c,capsize=3)
 for j,(label,d,s,col) in enumerate([('SAP','diff','sdiff','#1c4866'),('Pixel aperture','pix_diff','pix_sdiff','#047a70')]):
  b.errorbar(jj+(j-.5)*.08,z[d],yerr=z[s],label=label,fmt='o',color=col,capsize=4)
 a.set(title='A    Harmonics of 1 / P',ylabel='Semi-amplitude  (ppt)',ylim=(0,3.8))
 b.set(title='B    The sign changes in both reductions',ylabel='A7 minus A8  (ppt)',ylim=(-3,2.1))
 b.axhline(0,color='#8796a5',ls='--',lw=1.)
 for ax in [a,b]:
  ax.legend(loc='upper left',ncol=2,fontsize=9)
  ax.set_xticks(jj,['S'+str(k) for k in Sectors]);ax.set_xlim(-.35,3.35)
 for j,(sector,pair,cn) in enumerate(zip(Sectors,grid,cent)):
  for k,im in enumerate(pair):
   ax=fig.add_subplot(gs[1+k,j]);ax.grid(False)
   mx=np.amax(abs(im))
   ax.imshow(im/mx,origin='lower',cmap='RdBu_r',vmin=-1.,vmax=1.)
   ax.plot(*cn,'+',ms=12,mew=1.6,color='black')
   ax.set(xticks=[],yticks=[],title=f'S{sector}    N = {7+k}    {z.iloc[j]["pix"+str(7+k)]:.2f} ppt')
   ax.title.set_fontsize(9)
 fig.supxlabel('Signed pixel coefficients along each aperture phase, scaled separately. Crosses mark the median source. These are measurements at fixed frequencies, without a mode identification.',fontsize=9)
 fig.savefig(O/'harmonics.png',dpi=151)
 plt.close(fig)
 return z

def theme():
 plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.titlelocation':'left','axes.titleweight':'bold','axes.labelcolor':'#253850','text.color':'#122840','axes.edgecolor':'#8796a5','axes.grid':True,'grid.alpha':.20,'legend.frameon':False,'savefig.facecolor':'white'})
def panel1(data,tm,v,e,raw,x,bb,info,maps):
 theme()
 sky='#135381';rust='#b84022';teal='#087d74'
 fig=plt.figure(figsize=(12.8,9.2),layout='constrained')
 gs=fig.add_gridspec(3,3,width_ratios=[1,1,.95],height_ratios=[1.05,1.,1.05])
 fig.suptitle('HD 59756    /    A repeating tidal pulse at the velocity period',fontsize=17,fontweight='bold',color='#113958')
 ax=fig.add_subplot(gs[0,:2])
 p=x[:6];rate=x[6];si=x[7]
 def phase0(tt):return ((tt-p[3])/p[0]+.5)%1-.5
 qs=np.linspace(-.5,.5,601);tt=p[3]+qs*p[0]
 ax.plot(qs,vel(tt,p,rate),color=sky,lw=2,label='Joint shape at reference epoch')
 ax.errorbar(phase0(tm),v,e,fmt='o',ms=4,c=sky,alpha=.72,label='Gaia epoch RV')
 ax.scatter(phase0(tm),raw[3],facecolors='none',edgecolors=rust,s=33,linewidth=.9,label='RVS profile refit')
 ax.axvline(0,color='#98aabc',lw=1)
 ax.set(title='A    Spectroscopy   /   30 visits',xlabel='Anomalistic phase from periastron',ylabel='Barycentric RV  (km/s)',xlim=(-.515,.515),ylim=(-110,203))
 ax.legend(loc='lower left',fontsize=8,ncol=1)
 ax=fig.add_subplot(gs[0,2])
 ax.grid(False);r=maps[1];mr=maps[0]
 ax.imshow(r,origin='lower',cmap='viridis',interpolation='nearest')
 ax.contour(mr,levels=[.10*mr.max(),.4*mr.max(),.8*mr.max()],colors='white',linewidths=.65,alpha=.85)
 ax.plot(*info['expected'],'+',color='white',mew=1.6,ms=15,label='Gaia')
 ax.plot(*info['locked'],'o',mfc='none',mec='#ff845e',mew=1.5,ms=9,label='Pulse')
 ax.set(title='B    TESS S61 response',xticks=[0,2,4,6,8],yticks=[0,2,4,6,8],xlabel='Pixel x   /   contours show median light',ylabel='Pixel y')
 ax.legend(loc='lower left',fontsize=8,ncol=2,labelcolor='white')
 for k,((name,t,y,s,n),row) in enumerate(zip(data,bb['series'])):
  ax=fig.add_subplot(gs[1+k//3,k%3])
  z=y-base(name,t)@np.array(row['baseline'])
  if name=='V':ttl='ASAS-3 V'
  elif name=='G':ttl='Gaia G'
  else:ttl='TESS '+name
  phi=phase0(t)
  ax.scatter(phi,z,alpha=.35 if name=='G' else .19,s=11 if name=='G' else 5,edgecolors='none',color=sky)
  bins=np.digitize(phi,np.linspace(-.5,.5,30))
  bins=np.array([(np.mean(phi[bins==i]),np.median(z[bins==i])) for i in np.unique(bins) if (bins==i).sum()>=2])
  ax.scatter(*bins.T,s=16,color=teal,linewidth=.3,edgecolors='white',zorder=4)
  ts=tt+round((np.median(t)-p[3])/p[0])*p[0]
  yy=row['amp']*tide(ts,p,si,rate)-.0055*(vel(ts,p,rate)-p[5])
  ax.plot(qs,yy,color=rust,lw=1.8,zorder=3)
  ax.set(xlim=(-.515,.515),title=f'{chr(67+k)}    {ttl}   /   {n:,} samples',xlabel='Anomalistic phase' if k>=3 else '',ylabel='Relative flux  (ppt)' if k%3==0 else '')
  ax.title.set_fontsize(10)
 fig.supxlabel('Blue points show individual visits or short TESS bins. Green marks show phase medians. Orange curves use the fitted orientation near each series midpoint.',fontsize=9)
 fig.savefig(O/'pulse.png',dpi=151)
 plt.close(fig)
def panel2(spec,tab,plx,main,p,controls):
 theme()
 fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
 fig.suptitle('HD 59756    /    What a second B spectrum would look like',fontsize=17,fontweight='bold',color='#113958')
 blue='#17597c';rust='#b43c28';teal='#05756a'
 a=ax[0,0]
 q=spec[(spec.fit=='joint')&np.isclose(spec.q,.631)].sort_values('vbroad')
 inds=np.arange(len(q))
 a.errorbar(inds-.095,100*q.fraction,yerr=100*q.scale,fmt='o',color=blue,label='Actual spectrum',capsize=3)
 a.plot(inds+.095,100*q.inj18,'D',color=teal,ms=4,label='18% injection')
 a.axhline(100*main.beta_858,color=rust,lw=1.5,ls='--',label='Nominal single B star')
 a.set_xticks(inds,[str(round(v)) for v in q.vbroad])
 a.set(title='A    Counter-moving light at q = 0.631',xlabel='Template broadening  (km/s)',ylabel='Fitted RVS light  (%)',ylim=(-10,31))
 a.legend(fontsize=8,loc='upper left',ncol=2)
 a=ax[0,1]
 for label,col in [('joint',blue),('pipeline',teal),('profile','#9565a8')]:
  s=spec[spec.fit==label].groupby('q').upper3.max()
  a.plot(s.index,100*s.values,'o-',ms=3.3,lw=1.6,c=col,label=label.capitalize()+' orbit')
 for label,name,symbol,col in [('nominal','Single B model','*',rust),('high_i','Higher inclination','^','#cd751d')]:
  z=tab[(tab['case']==label)&(tab.n==1)&(tab.m1==main.m1)&np.isclose(tab.plx,plx)].iloc[0]
  a.scatter([z.q],[z.beta_858*100],marker=symbol,c=col,s=95,label=name,zorder=9)
 a.set(title='B    Sensitivity to mass ratio and velocities',xlabel='Mass ratio  M2 / M1',ylabel='Largest template bound or model light  (%)',ylim=(0,35),xlim=(.38,.92))
 a.legend(fontsize=8,ncol=2,loc='upper left')
 a=ax[1,0]
 si=p[7];ms=np.linspace(7.5,23.,140)
 for sv,col,name in [(1.,'#636d79','Edge-on minimum'),(.85,teal,'sin i = 0.85'),(si,blue,'Tide-only shape')]:
  a.plot(ms,[companion(p,m,sv) for m in ms],c=col,lw=2,label=name)
 for m in [single('nss_masses0.csv').m1,main.m1]:
  a.axvline(m,color=rust,alpha=.7,ls='--')
  a.plot([m],[companion(p,m,si)],'o',color=rust)
 a.set(title='C    Conditional masses from the joint orbit',xlabel='Adopted primary mass  (solar)',ylabel='Companion mass  (solar)',xlim=(7.5,23.),ylim=(3,14))
 a.legend(fontsize=8,loc='upper left',frameon=True,framealpha=1.,edgecolor='white')
 a=ax[1,1]
 d=pd.read_csv(O/'light_control.csv')
 a.hist(d.score,bins=32,color=blue,alpha=.88,label='499 empirical phase shifts')
 a.axvline(controls['score'],color=rust,lw=2,label='Measured score')
 a.set(title='D    Light at the catalogued velocity phase',xlabel='Fixed-template improvement, positive amplitudes',ylabel='Trials per bin',xlim=(-10,1.10*controls['score']))
 a.legend(fontsize=8)
 fig.supxlabel('Bars show one working error. Panel B uses the largest nonnegative fit plus three errors across eight templates at each q. The limits depend on line strength, rotation and the assumed orbit.',fontsize=9)
 fig.savefig(O/'contrast.png',dpi=151)
 plt.close(fig)

def main():
 check()
 p=elements();data=samples()
 a=get('rv.csv')
 assert len(a)==30 and a.rv_validity_flag.all() and not a.rv_assumed_sb2.any()
 t=gaia(a.obs_time_rv.to_numpy());v=a.radial_velocity.to_numpy();e=a.radial_velocity_error.to_numpy()
 raw=spectra(a)
 orig=fit_vel(t,v,e,p)
 direct=fit_vel(t,raw[3],raw[4],p)
 drop=np.argmax(abs(v-raw[3]))
 keep=np.arange(len(t))!=drop
 alt=fit_vel(t[keep],raw[3][keep],raw[4][keep],p)
 fits0={}
 for name,d,rate,free,si in [('joint',data,True,False,None),('static',data,False,False,None),('extra',data,True,True,None),('higher_i',data,True,True,.85),('recent',data[1:],True,False,None)]:
  fits0[name]=joint(d,t,v,e,p,rate,free,si)
 bb=fits0['joint'];x=np.array(bb['params']);dw,si=x[6:8]
 ctr=test_light(data,p)
 ast=astrometry(x,dw)
 info,ref,diff=pixels(x,dw,si)
 np.savetxt(O/'pixel_response.csv',diff,fmt='%.8f',delimiter=',')
 tab,plx=scenarios(bb,fits0['static'],fits0['extra'])
 r=tab[(tab['case']=='nominal')&(tab.n==1)&(tab.m1==single('ap_xp.csv').mass_gspphot)&np.isclose(tab.plx,plx)].iloc[0]
 st=[]
 for tag,q,w in [('joint',x,dw),('pipeline',np.array(orig['values']),0.),('profile',np.array(direct['values']),0.)]:
  st.extend(contrast_table(raw,t,q,w,tag))
 spec=pd.DataFrame(st)
 csv('spectra.csv',spec)
 sn=spec[np.isclose(spec.q,.631)]
 summary=dict(tracks=len(sn),largest_z=sn.z.max(),largest_3scale_bound=sn.upper3.max(),injection_min_z=sn.inj_z.min(),injection_span=[sn.inj18.min(),sn.inj18.max()],surrogate_light=r.beta_858,matched_q=r.q,companion_mass=r.m2)
 csv('velocities.csv',dict(transit=a.transit_id,bjd=t+J,pipeline=v,pipeline_error=e,profile=raw[3],profile_error=raw[4],joint_rv=vel(t,x,dw),residual_data_minus_joint=v-vel(t,x,dw)))
 curves=[]
 for (name,tt,y,s,n),row in zip(data,bb['series']):
  normal=y-base(name,tt)@np.array(row['baseline'])
  pulse=row['amp']*tide(tt,x,si,dw)-.0055*(vel(tt,x,dw)-x[5])
  curves.append(pd.DataFrame(dict(band=name,day_from_J=tt,raw_ppt=y,working_error=s,relative_ppt=normal,joint_ppt=pulse,residual=normal-pulse)))
 csv('curves.csv',pd.concat(curves,ignore_index=True))
 write('result.json',dict(velocity=orig,profile=direct,profile_sensitivity=alt,most_discrepant_transit=str(a.transit_id.iloc[drop]),max_difference=abs(v[drop]-raw[3][drop]),light=fits0,control=ctr,al=ast,pixel=info,contrast=summary,ancillary=ancillary(),model_parallax=plx))
 panel1(data,t,v,e,raw,x,bb,info,(ref,diff))
 panel2(spec,tab,plx,r,x,ctr)
 modes(data,x)
 assert .45<orig['f']<.66 and .41<direct['f']<.66
 assert ctr['exceed']==0 and abs(ctr['recovered'][1]-14.)<1.
 assert info['offset']<.3 and sn.z.max()<2. and sn.inj_z.min()>3
 assert all(j['amp']>0 for j in bb['series'])
 print('HD 59756 | f %.5f, profile %.5f | joint P %.8f | %.2f solar conditional | injection min %.2f | null %d/%d'%(orig['f'],direct['f'],x[0],r.m2,sn.inj_z.min(),ctr['exceed'],ctr['trials']))
if __name__=='__main__':main()
