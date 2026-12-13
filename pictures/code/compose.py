import numpy as np, post
from PIL import Image
def compose(tag, white, kbg, cap=300, halo=0.004, halo_scale=40, soft=0.25, out=None, sat=1.1, whiten=1.0):
    I=np.load(f'sys_{tag}_lin.npy'); B=np.load(f'sys_{tag}_bg.npy')
    Ic=np.minimum(I, cap*white)                      # sensor full well: very bright pixels clip, then spill as glare
    G=post.psf_conv(Ic, core=0.6, halo_frac=halo, halo_scale=halo_scale)
    Bs=post.psf_conv(B*kbg, core=0.7, halo_frac=0.02, halo_scale=4)
    tot=G+Bs
    o=post.tonemap(tot, 0.0, soft*white, white, sat=sat, whiten=whiten)
    Image.fromarray((o*255+0.5).astype(np.uint8)).save(out or f'{tag}_test.png')
if __name__=='__main__':
    import sys, json; compose(**json.loads(sys.argv[1]))
