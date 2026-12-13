import numpy as np
# CIE 1931 2-degree colour matching functions, multi-lobe Gaussian fit (Wyman, Sloan & Shirley 2013)
def _g(x,mu,s1,s2): s=np.where(x<mu,s1,s2); return np.exp(-0.5*((x-mu)/s)**2)
def cmf(lam):
    x=1.056*_g(lam,599.8,37.9,31.0)+0.362*_g(lam,442.0,16.0,26.7)-0.065*_g(lam,501.1,20.4,26.2)
    y=0.821*_g(lam,568.8,46.9,40.5)+0.286*_g(lam,530.9,16.3,31.1)
    z=1.217*_g(lam,437.0,11.8,36.0)+0.681*_g(lam,459.0,26.0,13.8)
    return x,y,z
LAM=np.arange(380.,781.,2.)
XB,YB,ZB=cmf(LAM)
M=np.array([[3.2406,-1.5372,-0.4986],[-0.9689,1.8758,0.0415],[0.0557,-0.2040,1.0570]])   # XYZ -> linear sRGB (D65)
def planck(lam_nm,T):
    l=lam_nm*1e-9; return 1/(l**5*(np.exp(1.4388e-2/(l*T))-1))
def bb_rgb(T):
    """linear sRGB of a blackbody at T (K), normalised to luminance Y = 1"""
    T=np.atleast_1d(np.asarray(T,float)); out=np.zeros((T.size,3))
    for i,t in enumerate(T):
        B=planck(LAM,t); X,Y,Z=(B*XB).sum(),(B*YB).sum(),(B*ZB).sum()
        rgb=M@np.array([X,Y,Z])/Y; out[i]=rgb
    return out
_TT=np.geomspace(1500,40000,400); _RGB=bb_rgb(_TT)
def bb_rgb_fast(T):
    T=np.clip(np.asarray(T,float),1500,40000); return np.stack([np.interp(np.log(T),np.log(_TT),_RGB[:,k]) for k in range(3)],-1)
def teff_bprp(c):
    """apparent colour temperature from Gaia BP-RP (dwarf relation of Mucciarelli & Bellazzini 2020, clipped); reddened stars come out cooler, as they look"""
    c=np.clip(np.nan_to_num(np.asarray(c,float),nan=1.0),-0.2,3.0)
    th=0.4929+0.5092*c-0.0353*c**2
    return np.clip(5040/th,2600,30000)
def bb_rgb_abs(T):
    """linear sRGB of a blackbody surface at T (K), absolute scale (relative units, same for every T): what the eye sees"""
    T=np.atleast_1d(np.asarray(T,float)); out=np.zeros((T.size,3))
    for i,t in enumerate(T):
        B=planck(LAM,t); X,Y,Z=(B*XB).sum(),(B*YB).sum(),(B*ZB).sum(); out[i]=M@np.array([X,Y,Z])
    return out/1e17
