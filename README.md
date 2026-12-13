# A colour-dependent error in Gaia DR4 epoch astrometry of red dwarfs, a correction, and 34 additional orbital candidates within 50 pc

Paper, tables, posterior samples and code. Author: Arman Ghavami.

- Paper: [PDF](paper/Ghavami_2026_Gaia_DR4_red_dwarfs_34_candidates.pdf) · [Markdown](paper/Gaia_DR4_red_dwarf_planet_paper.md)
- Archived release with DOI: https://doi.org/10.5281/zenodo.25138179
- Candidate table: [tables/gaia_dr4_orbital_candidates_v32.csv](tables/gaia_dr4_orbital_candidates_v32.csv)

![Companion mass against orbital period for the 36 signals not in the DR4 tables, and host-star mass against distance](paper/figures/p_fig2_candidates_v32.png)

## What the paper shows

1. For red stars (effective wavenumber below about 1.43 per micrometre, BP−RP ≳ 1.5) the Gaia DR4 along-scan residuals exceed the stated uncertainties, mostly after mid-2018. For red dwarfs with G = 11–13 the scatter after 2018.5 is 2.7 times the stated error (2.3 times with the source excess noise added), while Sun-like stars stay at 1.0.
2. The excess follows the per-CCD colour factor published with the epoch astrometry. A correction with one dimensionless coefficient per time span, given as a formula and as a table, removes most of it: on held-out stars it gives 95 % of the improvement of a free per-star term and does nothing to Sun-like stars. It lowers the detection threshold for orbits around red dwarfs by about 16 %.
3. A search of 26,588 stars within 50 pc finds 354 orbital signals with a nominal false-alarm probability below 10⁻⁶. Null tests that permute whole visits give about 0.65 false signals per search outside the list (95 % upper limit 1.0). 318 of the 354 (90 %) match DR4 tables.
4. Of the other 36, two are the known planets HD 20782 b and GJ 3512 b. The remaining 34 are candidate orbital signals not found in the DR4 tables we searched or in the NASA Exoplanet Archive (SIMBAD and other binary catalogues were not checked).
5. From full orbit posteriors that include the companion's light: 10 planet-mass candidates (median 0.7–10 Jupiter masses), 6 at the planet/brown-dwarf boundary, 16 brown dwarfs or low-mass stars and 2 unconstrained long-period orbits. All are candidates; radial velocities or Gaia DR5 are needed to confirm them.

## The correction

For a transit with mean colour factor `colour_factor_al` (mas µm) of a star with `nu_eff_used_in_astrometry` ν (µm⁻¹):

```
w_corr = w − β_k(ν) × colour_factor_al
β_k(ν) = c_k × max(0, ν0 − ν),   ν0 = 1.425 µm⁻¹
c_k = 0.0765 (before 2016.0), 0.0627 (2016.0–2018.5), 0.2481 (after 2018.5)
```

The table form (paper Table 2, also valid for the reddest stars) is in [tables/gaia_dr4_colour_correction_table.csv](tables/gaia_dr4_colour_correction_table.csv), and both forms are implemented in [code/correction.py](code/correction.py).

## Planet-mass candidates

Masses are posterior medians with 16–84 % ranges in Jupiter masses; periods in days. "Found" is the number of the four search versions that select the signal. Flags: E eccentricity poorly constrained, L period may exceed the data span, Y period near one year, W weak signal, C found only with free per-star colour terms, N bright neighbour, V variable radial velocities, G not supported by Gaia's own periodogram. The most secure are numbers 3, 5 and 9. Number 4 is unlikely to be a planet (five flags).

| No. | Gaia DR4 source_id | RA (deg) | Dec (deg) | G | d (pc) | P (d) | M (MJ) | Found | Flags |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 6366064851858896512 | 296.8147 | -76.7828 | 14.85 | 28.3 | 987 (955–1,022) | 0.7 (0.6–0.8) | 3 | EW |
| 2 | 4500722037941674496 | 265.4533 | +15.0321 | 14.12 | 34.7 | 479 (462–499) | 1.3 (1.1–1.6) | 2 | WCG |
| 3 | 3027746820345132160 | 111.9927 | -16.8397 | 9.61 | 47.6 | 677 (661–694) | 2.1 (1.7–2.7) | 4 |  |
| 4 | 334953061919167872 | 37.9758 | +40.0643 | 13.73 | 44.8 | 334 (330–339) | 2.9 (2.5–3.4) | 2 | YCNVG |
| 5 | 3946438125929224320 | 184.7762 | +16.5476 | 6.92 | 27.5 | 2,613 (1,754–6,618) | 3.6 (2.3–9.3) | 4 | L |
| 6 | 2109204154977821568 | 273.5123 | +38.8817 | 15.01 | 46.1 | 536 (526–548) | 4.0 (3.3–4.9) | 3 | WN |
| 7 | 512058237400513664 | 26.7071 | +63.3874 | 9.76 | 39.9 | 2,512 (1,736–5,199) | 4.0 (2.7–7.5) | 2 | L |
| 8 | 5438597210097344128 | 145.8317 | -33.5852 | 14.78 | 43.1 | 2,037 (1,412–4,388) | 4.7 (3.8–6.3) | 3 | L |
| 9 | 1493134527073265792 | 220.3605 | +43.4783 | 14.78 | 42.0 | 504 (499–509) | 5.5 (4.8–6.3) | 4 | E |
| 11 | 6205235124239018496 | 222.9812 | -32.4595 | 14.28 | 46.8 | 41.0 (40.9–41.4) | 10.0 (8.0–12.8) | 2 | WCG |

All 36 signals, with the brown-dwarf and stellar candidates and every diagnostic, are in the candidate table.

## Pictures: one system of each kind

Ray-traced views computed from the paper's orbits and masses, each at periastron (closest approach), in front of the real Gaia DR3 sky at the system's position. Click for full size (2560 × 1440). How they are made, and what is assumed, is in [pictures/code](pictures/code/README.md).

[![Planet No. 3: a gas giant seen as a thin crescent lit by its orange host star, with a dense star field behind](pictures/planet_No3_2MJ_K_dwarf_1280.jpg)](pictures/planet_No3_2MJ_K_dwarf.jpg)

**Planet, No. 3** (Gaia DR4 3027746820345132160, 47.6 pc). A 2.1 Jupiter-mass planet on a 677-day, e = 0.37 orbit around a 0.78 solar-mass K dwarf (4,700 K), seen from 269,000 km at its closest approach of 0.88 AU, where the star is 0.22° in radius. One of the three most secure planet candidates.

[![Brown dwarf No. 22: a dark sphere with a thin orange crescent next to a small bright red dwarf](pictures/brown_dwarf_No22_22MJ_1280.jpg)](pictures/brown_dwarf_No22_22MJ.jpg)

**Brown dwarf, No. 22** (Gaia DR4 5771915981123227904, 41.4 pc). A 22 Jupiter-mass brown dwarf on a 962-day orbit around a 0.14 solar-mass red dwarf (3,000 K). With e = 0.94 it swings in to 0.062 AU (9 million km); too cool (about 450 K) to glow in visible light, it shows only the crescent lit by its star. The eccentricity is poorly constrained (flag E), so the closest approach is uncertain.

[![Star companion No. 30: a glowing orange low-mass star in the foreground and its small, brighter host star](pictures/star_companion_No30_0.08Msun_1280.jpg)](pictures/star_companion_No30_0.08Msun.jpg)

**Star, No. 30** (Gaia DR4 1342856060928778624, 49.4 pc). An 80 Jupiter-mass (0.08 solar-mass) companion at the hydrogen-burning limit, glowing at about 2,600 K, on a 94.5-day orbit around a 0.17 solar-mass red dwarf (3,100 K), here at its closest approach of 0.041 AU (e = 0.84, flag E).

Assumed, not measured: the companions' radii, temperatures and cloud colours, and the camera position. The background stars are exposed separately, as in a composite photograph.

## Folders

| Folder | Content |
|---|---|
| paper | Manuscript (PDF and Markdown) and figures |
| tables | Candidate table, secondary signals, the correction (table and formula), posterior samples of all 36 orbits and of the prior-sensitivity runs, and the validation tables (null tests, injection-recovery, held-out test, Tables 1 and 1b, exact-weight check) |
| pictures | Ray-traced pictures of one planet, one brown dwarf and one star companion, and the scripts that make them |
| code | Transit averaging, correction, period search, orbit posterior and companion mass, a self-contained example on simulated data, and scripts that reproduce every table, figure and test of the paper; see [code/README.md](code/README.md) |

The transit-mean file of the 26,588 stars (107 MB) is too large for GitHub. It is in the Zenodo record, inside `gaia_dr4_red_dwarf_code.zip`; put it in `code/data/` to run the reproduction scripts.

## Quick start

```
pip install numpy scipy pandas matplotlib emcee
cd code
python3 example.py        # whole chain on a simulated red dwarf with a 3 Jupiter-mass companion
bash reproduce/run_all.sh # the paper (needs the transit-mean file, see above)
```

## Citation

Ghavami, A. (2026). A colour-dependent error in Gaia DR4 epoch astrometry of red dwarfs, a correction, and 34 additional orbital candidates within 50 pc (version 3.2). Zenodo. https://doi.org/10.5281/zenodo.25138179

## Licences

- Paper and tables: Creative Commons Attribution 4.0 International (CC BY 4.0).
- Code: MIT (see LICENSE).
- Derived Gaia data (in `code/data`, `code/results` and the posterior samples): based on data from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); shared under the Gaia data licence, CC BY-NC 3.0 IGO. Please acknowledge ESA/Gaia/DPAC.
