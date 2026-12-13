import numpy as np, pandas as pd, glob, healpy as hp
from colour import bb_rgb_fast, teff_bprp
def radec2vec(ra,dec):
    ra=np.radians(ra); dec=np.radians(dec); c=np.cos(dec)
    return np.stack([c*np.cos(ra),c*np.sin(ra),np.sin(dec)],-1)
NGP=radec2vec(192.85948,27.12825)
def frame(ra0,dec0,up=NGP):
    z=radec2vec(ra0,dec0); y=up-np.dot(up,z)*z; y/=np.linalg.norm(y); x=np.cross(z,y)   # x = image right (west for north up)
    return x,y,z
def load_central(pattern='tiles/b_*.csv'):
    return pd.concat([pd.read_csv(f) for f in glob.glob(pattern) if open(f).readline().startswith('ra')],ignore_index=True)
def load_glow(pattern='tiles/g_*.csv'):
    G=pd.concat([pd.read_csv(f) for f in glob.glob(pattern) if open(f).readline().startswith('hp9')],ignore_index=True)
    return G.groupby('hp9').sum().reset_index()
def star_rgb_flux(g,bprp):
    f=10**(-0.4*np.asarray(g,float)); col=bb_rgb_fast(teff_bprp(bprp)); return f[:,None]*col
class Gnomonic:
    """radiance map (linear RGB, flux per steradian, flux unit = G mag 0) on a tangent plane"""
    def __init__(s,fr,half_deg,N):
        s.x,s.y,s.z=fr; s.L=np.tan(np.radians(half_deg)); s.N=N; s.du=2*s.L/N; s.img=np.zeros((N,N,3),np.float32); s.half=np.radians(half_deg)
    def xy(s,v):
        w=v@s.z; return (v@s.x)/w,(v@s.y)/w,w
    def splat(s,v,rgbflux):
        X,Y,w=s.xy(v); ok=(w>0)&(abs(X)<s.L)&(abs(Y)<s.L)
        X,Y,F=X[ok],Y[ok],rgbflux[ok]; om=s.du**2/(1+X*X+Y*Y)**1.5
        fx=(X+s.L)/s.du-0.5; fy=(s.L-Y)/s.du-0.5; i0=np.floor(fx).astype(int); j0=np.floor(fy).astype(int); ax=fx-i0; ay=fy-j0
        for di,dj,wt in ((0,0,(1-ax)*(1-ay)),(1,0,ax*(1-ay)),(0,1,(1-ax)*ay),(1,1,ax*ay)):
            i=np.clip(i0+di,0,s.N-1); j=np.clip(j0+dj,0,s.N-1)
            for k in range(3): np.add.at(s.img[:,:,k],(j,i),(F[:,k]*wt/om).astype(np.float32))
    def add_glow(s,G,nside=512):
        npix=hp.nside2npix(nside); om=4*np.pi/npix
        f=np.zeros(npix); fc=np.zeros(npix); ring=hp.nest2ring(nside,G.hp9.values.astype(np.int64)); f[ring]=G.f.values; fc[ring]=G.fc.values
        X,Y=np.meshgrid((np.arange(s.N)+0.5)*s.du-s.L, s.L-(np.arange(s.N)+0.5)*s.du)
        v=X[...,None]*s.x+Y[...,None]*s.y+s.z; v/=np.linalg.norm(v,axis=-1,keepdims=True)
        th,ph=hp.vec2ang(v.reshape(-1,3))
        fi=hp.get_interp_val(f/om,th,ph); ci=hp.get_interp_val(fc/om,th,ph)
        bprp=np.where(fi>0,ci/np.maximum(fi,1e-30),1.5)
        rgb=bb_rgb_fast(teff_bprp(bprp))*fi[:,None]
        s.img+=rgb.reshape(s.N,s.N,3).astype(np.float32)
    def sample(s,v):
        X,Y,w=s.xy(v); fx=np.clip((X+s.L)/s.du-0.5,0,s.N-1.001); fy=np.clip((s.L-Y)/s.du-0.5,0,s.N-1.001)
        i0=fx.astype(int); j0=fy.astype(int); ax=(fx-i0)[:,None]; ay=(fy-j0)[:,None]; I=s.img
        return I[j0,i0]*(1-ax)*(1-ay)+I[j0,i0+1]*ax*(1-ay)+I[j0+1,i0]*(1-ax)*ay+I[j0+1,i0+1]*ax*ay
class Equirect:
    def __init__(s,fr,W=4096):
        s.x,s.y,s.z=fr; s.W=W; s.H=W//2; s.img=np.zeros((s.H,s.W,3),np.float32)
    def tp(s,v):
        th=np.arccos(np.clip(v@s.z,-1,1)); ph=np.arctan2(v@s.y,v@s.x)%(2*np.pi); return th,ph
    def splat(s,v,rgbflux):
        th,ph=s.tp(v); i=np.minimum((ph/(2*np.pi)*s.W).astype(int),s.W-1); j=np.minimum((th/np.pi*s.H).astype(int),s.H-1)
        om=(2*np.pi/s.W)*(np.pi/s.H)*np.maximum(np.sin((j+0.5)*np.pi/s.H),1e-4)
        for k in range(3): np.add.at(s.img[:,:,k],(j,i),(rgbflux[:,k]/om).astype(np.float32))
    def sample(s,v):
        th,ph=s.tp(v); fx=ph/(2*np.pi)*s.W-0.5; fy=np.clip(th/np.pi*s.H-0.5,0,s.H-1.001)
        i0=np.floor(fx).astype(int); j0=fy.astype(int); ax=(fx-i0)[:,None]; ay=(fy-j0)[:,None]; I=s.img; i0%=s.W; i1=(i0+1)%s.W
        return I[j0,i0]*(1-ax)*(1-ay)+I[j0,i1]*ax*(1-ay)+I[j0+1,i0]*(1-ax)*ay+I[j0+1,i1]*ax*ay

def _glow_add(s,T,weight,nside=64):
    import healpy as hp
    npix=hp.nside2npix(nside); om=4*np.pi/npix
    pix=hp.ang2pix(nside,T.ra.values,T.dec.values,lonlat=True)
    fl=10**(-0.4*T.g.values)*weight
    f=np.bincount(pix,fl,npix); fc=np.bincount(pix,fl*np.nan_to_num(T.bp_rp.values,nan=1.5),npix)
    f=np.maximum(hp.smoothing(f,fwhm=np.radians(1.6)),0); fc=np.maximum(hp.smoothing(fc,fwhm=np.radians(1.6)),0)
    jj,ii=np.meshgrid(np.arange(s.H),np.arange(s.W),indexing='ij')
    th=(jj+0.5)*np.pi/s.H; ph=(ii+0.5)*2*np.pi/s.W
    v=np.cos(th)[...,None]*s.z+(np.sin(th)*np.cos(ph))[...,None]*s.x+(np.sin(th)*np.sin(ph))[...,None]*s.y
    t2,p2=hp.vec2ang(v.reshape(-1,3))
    fi=hp.get_interp_val(f/om,t2,p2); ci=hp.get_interp_val(fc/om,t2,p2)
    bprp=np.where(fi>0,ci/np.maximum(fi,1e-30),1.5)
    s.img+=(bb_rgb_fast(teff_bprp(bprp))*fi[:,None]).reshape(s.H,s.W,3).astype(np.float32)
Equirect.add_glow_sample=_glow_add
def _gn_glow_sample(s,T,weight,nside=64):
    import healpy as hp
    npix=hp.nside2npix(nside); om=4*np.pi/npix
    pix=hp.ang2pix(nside,T.ra.values,T.dec.values,lonlat=True)
    fl=10**(-0.4*T.g.values)*weight
    f=np.bincount(pix,fl,npix); fc=np.bincount(pix,fl*np.nan_to_num(T.bp_rp.values,nan=1.5),npix)
    f=np.maximum(hp.smoothing(f,fwhm=np.radians(1.6)),0); fc=np.maximum(hp.smoothing(fc,fwhm=np.radians(1.6)),0)
    X,Y=np.meshgrid((np.arange(s.N)+0.5)*s.du-s.L, s.L-(np.arange(s.N)+0.5)*s.du)
    v=X[...,None]*s.x+Y[...,None]*s.y+s.z; v/=np.linalg.norm(v,axis=-1,keepdims=True)
    t2,p2=hp.vec2ang(v.reshape(-1,3))
    fi=hp.get_interp_val(f/om,t2,p2); ci=hp.get_interp_val(fc/om,t2,p2)
    bprp=np.where(fi>0,ci/np.maximum(fi,1e-30),1.5)
    s.img+=(bb_rgb_fast(teff_bprp(bprp))*fi[:,None]).reshape(s.N,s.N,3).astype(np.float32)
Gnomonic.add_glow_sample=_gn_glow_sample
