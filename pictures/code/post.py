import numpy as np
from numpy.fft import rfft2, irfft2
def psf_conv(img, core=0.7, halo_frac=0.02, halo_scale=6.0, spike=False, pad=None):
    """camera point-spread function: Gaussian core plus a faint wide halo (normalised), applied by FFT on a
    zero-padded frame so light does not wrap around the image edges"""
    H0,W0,_=img.shape; p=H0//2 if pad is None else pad
    img=np.pad(img,((p,p),(p,p),(0,0))); H,W,_=img.shape; y=np.fft.fftfreq(H)[:,None]*H; x=np.fft.fftfreq(W)[None,:]*W; r2=x*x+y*y
    k=np.exp(-0.5*r2/core**2); k/=k.sum()
    h=1/(1+r2/halo_scale**2)**1.5; h/=h.sum()
    K=(1-halo_frac)*k+halo_frac*h
    KF=rfft2(K)
    out=np.stack([irfft2(rfft2(img[:,:,c])*KF,s=(H,W)) for c in range(3)],-1)
    return out[p:p+H0,p:p+W0]
def tonemap(img, black, soft, white, sat=1.0, whiten=1.0):
    """asinh stretch on luminance, colours kept, bright cores fade to white; black/soft/white in radiance units"""
    Y=0.2126*img[...,0]+0.7152*img[...,1]+0.0722*img[...,2]
    Yb=np.maximum(Y-black,0)
    t=np.arcsinh(Yb/soft)/np.arcsinh((white-black)/soft)
    rgb=img/np.maximum(Y,1e-30)[...,None]*t[...,None]
    rgb=Yb[...,None]*0+rgb
    over=whiten*np.clip((t-0.75)/0.5,0,1)[...,None]   # cores of bright stars go white, like a real sensor
    rgb=rgb*(1-over)+t[...,None]*over
    m=rgb.mean(-1,keepdims=True); rgb=m+(rgb-m)*sat
    rgb=np.clip(rgb,0,1)
    return np.where(rgb<=0.0031308,12.92*rgb,1.055*rgb**(1/2.4)-0.055)
