import json
S={
 'planet': dict(tag='planet',no=3,ra=111.99268,dec=-16.83968,m_host=0.78,m_comp_mj=2.1,P_d=676.65,e=0.37,R_comp_rj=1.1,T_comp=175,
                albedo=[0.52,0.47,0.38],comp_xy=[-0.30,-0.22],comp_ang_rad_deg=17,host_xy=[0.30,0.16]),
 'browndwarf': dict(tag='browndwarf',no=22,ra=223.81738,dec=-81.52407,m_host=0.14,m_comp_mj=22.1,P_d=962.48,e=0.94,R_comp_rj=0.92,T_comp=450,
                albedo=[0.08,0.06,0.06],comp_xy=[-0.30,-0.22],comp_ang_rad_deg=17,host_xy=[0.30,0.16]),
 'star': dict(tag='star',no=30,ra=266.29934,dec=38.57435,m_host=0.17,m_comp_mj=80.6,P_d=94.51,e=0.84,R_comp_rj=0.97,T_comp=2600,
                albedo=[0.3,0.3,0.3],comp_xy=[-0.22,-0.05],comp_ang_rad_deg=8,host_xy=[0.28,0.12]),
}
if __name__=='__main__':
    import sys; p=dict(S[sys.argv[1]]); p.update(json.loads(sys.argv[2]) if len(sys.argv)>2 else {}); print(json.dumps(p))
