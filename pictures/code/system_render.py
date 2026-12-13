# A companion from the Gaia DR4 red-dwarf paper and its host star, rendered from the posterior numbers:
# separation from Kepler's law at periastron, star colours and surface brightness from blackbody temperatures (CIE 1931),
# limb darkening, reflected light (Lambert) or the companion's own glow, and the real Gaia sky behind the system.
import numpy as np, pandas as pd, sys, json
import sky, post
from colour import bb_rgb_abs
from PIL import Image
RSUN=6.957e5; RJ=7.1492e4; AU=1.495978707e8
Mt=[0.08,0.10,0.13,0.16,0.20,0.25,0.30,0.40,0.50,0.60,0.70,0.80,0.90,1.00]
Tt=[2650,2800,2950,3050,3150,3250,3350,3500,3650,3850,4200,4800,5250,5770]
Rt=[0.10,0.12,0.15,0.18,0.21,0.26,0.30,0.39,0.48,0.58,0.66,0.75,0.85,1.00]
def host(m): return np.interp(m,Mt,Tt), np.interp(m,Mt,Rt)*RSUN
P=json.loads(sys.argv[1]); tag=P['tag']; W=int(P.get('W',2560)); H=W*9//16; SS=int(P.get('SS',2))
Th,Rh=host(P['m_host'])
a_au=((P['m_host']+P['m_comp_mj']*9.546e-4)*(P['P_d']/365.25)**2)**(1/3); d=a_au*(1-P['e'])*AU      # periastron
Rc=P['R_comp_rj']*RJ; Tc=P['T_comp']
fr=sky.frame(P['ra'],P['dec'])
A=pd.read_csv('allsky.csv'); Mi=pd.read_csv('mid.csv'); R=pd.read_csv('rand.csv')
env=sky.Gnomonic(fr,38,3600)
for T in (A,Mi): env.splat(sky.radec2vec(T.ra.values,T.dec.values),sky.star_rgb_flux(T.g.values,T.bp_rp.values))
env.add_glow_sample(R[R.g>=10.5],weight=1811709771/1500000)
x,y,z=fr; HF=np.radians(P.get('hfov',52.0)); f=(W/2)/np.tan(HF/2)
def sdir(X,Y): v=np.array([X,Y,1.0]); return v/np.linalg.norm(v)
dC=sdir(*P['comp_xy']); Dc=Rc/np.sin(np.radians(P['comp_ang_rad_deg'])); C=Dc*dC
dH=sdir(*P['host_xy']); b=dH@C; t=b+np.sqrt(b*b-(C@C-d*d)); Hp=t*dH       # host at distance d from the companion
Bh=bb_rgb_abs(Th)[0]; Bc=bb_rgb_abs(Tc)[0] if Tc>1000 else np.zeros(3)
alb=np.array(P.get('albedo',[0,0,0]))
LD=np.array(P.get('ld',[0.62,0.74,0.86]))      # linear limb darkening per colour channel (stronger in blue, as for cool dwarfs)
img=np.zeros((H,W,3)); bg=np.zeros((H,W,3))
for sy in range(SS):
    for sx in range(SS):
        X=(np.arange(W)[None,:]+(sx+0.5)/SS-W/2)/f; Y=(H/2-(np.arange(H)[:,None]+(sy+0.5)/SS))/f
        X,Y=np.broadcast_arrays(X,Y); D=np.stack([X,Y,np.ones_like(X)],-1); D/=np.linalg.norm(D,axis=-1,keepdims=True)
        def hit(cen,rad):
            bb=D@cen; c=cen@cen-rad*rad; disc=bb*bb-c; ok=(disc>0)&(bb>0); tt=np.where(ok,bb-np.sqrt(np.maximum(disc,0)),np.inf); return ok,tt
        okc,tc=hit(C,Rc); okh,th=hit(Hp,Rh)
        # background sky (camera frame axes = sky frame axes)
        v=(D[...,0:1]*x+D[...,1:2]*y+D[...,2:3]*z).reshape(-1,3)
        sk=env.sample(v).reshape(H,W,3); sk[okc|okh]=0; bg+=sk
        out=np.zeros((H,W,3))
        # host star surface, limb darkened
        Ph=D*th[...,None]; Nh=(Ph-Hp)/Rh; mu=np.clip(-(Nh*D).sum(-1),0,1)
        hs=okh&~(okc&(tc<th)); out[hs]=Bh[None,:]*(1-LD[None,:]*(1-mu[hs])[:,None])
        # companion: reflected host light (Lambert) + own glow
        Pc=D*np.where(okc,tc,0)[...,None]; Nc=(Pc-C)/Rc; L=Hp-Pc; dist=np.linalg.norm(L,axis=-1,keepdims=True); L/=dist
        cosi=np.clip((Nc*L).sum(-1),0,1)
        Om=np.pi*(Rh/dist[...,0])**2                     # solid angle of the host seen from that point
        refl=alb[None,None,:]*(Bh*0.8)[None,None,:]*(Om*cosi/np.pi)[...,None]   # 0.8 = mean limb-darkened intensity
        muc=np.clip(-(Nc*D).sum(-1),0,1)
        glow=Bc[None,None,:]*(1-LD[None,None,:]*(1-muc)[...,None])
        cs=okc&(tc<th); out[cs]=(refl+glow)[cs]
        img+=out
img/=SS*SS; bg/=SS*SS
np.save(f'sys_{tag}_lin.npy',img); np.save(f'sys_{tag}_bg.npy',bg)
info=dict(tag=tag,a_au=a_au,d_peri_au=d/AU,host_T=float(Th),host_R_rsun=float(Rh/RSUN),host_ang_rad_deg=float(np.degrees(np.arcsin(Rh/np.linalg.norm(Hp)))),comp_dist_km=float(Dc))
print(json.dumps(info))
