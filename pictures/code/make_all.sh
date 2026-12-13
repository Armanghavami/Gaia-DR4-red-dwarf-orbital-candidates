#!/bin/sh
# Renders the three pictures in ../ (2560 x 1440, 2 x 2 rays per pixel). Run from this folder.
set -e
python3 fetch_sky.py
for t in planet browndwarf star; do python3 system_render.py "$(python3 sys_params.py $t)"; done
python3 -c "
from compose import compose
compose('planet',white=1.5e8,kbg=1.2e4,cap=3000,halo=0.01,halo_scale=65,out='planet.png')
compose('browndwarf',white=1.2e7,kbg=1e3,cap=100,halo=0.02,halo_scale=30,whiten=0.3,out='browndwarf.png')
compose('star',white=7e11,kbg=7e7,cap=30,halo=0.05,halo_scale=50,soft=1.2,whiten=0.15,sat=1.08,out='star.png')"
