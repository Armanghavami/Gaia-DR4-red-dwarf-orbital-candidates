# Download the Gaia DR3 sky used behind the systems (public Gaia archive, anonymous TAP; about 120 MB of CSV)
import os, tap
Q={'allsky.csv':"SELECT ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaiadr3.gaia_source WHERE phot_g_mean_mag < 8.5",
   'mid.csv':"SELECT ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaiadr3.gaia_source WHERE phot_g_mean_mag >= 8.5 AND phot_g_mean_mag < 10.5",
   'rand.csv':"SELECT ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaiadr3.gaia_source WHERE random_index < 1500000 AND phot_g_mean_mag >= 13"}
for out,q in Q.items():
    if not os.path.exists(out): tap.asyncq(q,out)
