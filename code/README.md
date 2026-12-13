# Gaia DR4 red-dwarf astrometry: colour correction, period search and orbit posteriors

Code and derived data for

> Ghavami A. (2026), *A colour-dependent error in Gaia DR4 epoch astrometry of red dwarfs, a correction, and 34 additional
> orbital candidates within 50 pc*, version 3.2. Zenodo, doi:10.5281/zenodo.25138179

The scripts in `reproduce/` regenerate the tables, figures and tests of the paper from the files in `data/` (the correction coefficients themselves are given, see "Not included").

## Requirements

Tested with Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 and emcee 3.1.6.
Other recent versions should work. No other package is needed.

```
pip install numpy scipy pandas matplotlib emcee
```

## Contents

| File | What it does |
| --- | --- |
| `correction.py` | Eqs. 1–2 and Table 2 of the paper: the colour coefficient β_k(ν_eff) and the corrected along-scan positions. colour_factor_al is in mas µm, β_k in µm⁻¹. |
| `epoch.py` | Transit means of the DR4 epoch astrometry (CCDs used by AGIS, inverse-variance weights, optionally the exact per-CCD AGIS weights 1/(σ² + ε²)) and the design matrices: five-parameter model, acceleration, three colour terms, scan-angle terms. |
| `search.py` | Circular-orbit period search on the paper's grid (1,020 periods, 10–3,000 d) and the F-test false-alarm probability with 205 independent periods. |
| `orbit_posterior.py` | Keplerian posterior (emcee; period, eccentricity, phase, a₀, cos i, Ω, ω with proper priors; the 14 linear terms of the search, i.e. seven astrometric parameters with acceleration, three colour and four scan-angle terms, marginalised), the parallax of each sample from the joint fit, the excess noise re-evaluated under the orbit, and the companion mass from the photocentre orbit including the companion's light. Prior variants `base`, `pmax10k`, `ekipping`. |
| `mamajek_MG_mass.txt` | Mass and absolute G magnitude of main-sequence dwarfs from Pecaut & Mamajek (2013), table version 2022.04.16. Please cite that paper if you use it. |
| `example.py` | Runs the whole chain on a simulated red dwarf with a 3 Jupiter-mass companion (no Gaia data needed): `python3 example.py` |
| `reproduce/` | The scripts that reproduce the paper (below). |
| `data/` | Derived data (below). |
| `results/` | Outputs. It already holds the outputs of the paper run, so later steps can be run without the slow ones. |

## Data (`data/`)

| File | Content |
| --- | --- |
| `gaia_dr4_transit_means_50pc.npz` | **Not in this GitHub repository** (107 MB, above GitHub's file size limit): take it from `data/` in `gaia_dr4_red_dwarf_code.zip` of the Zenodo record (doi:10.5281/zenodo.25138179) and put it in `data/`. Transit means for the 26,588 stars of the sample: `source_id`, `offset` (rows of star i are `offset[i]:offset[i+1]`), `t` (years from J2017.5, TCB), `w` (along-scan position, mas), `e` (its uncertainty, mas), `s`, `c` (sine and cosine of the scan angle), `pf` (along-scan parallax factor), `cf` (transit mean of colour_factor_al, mas µm), `n` (number of CCDs). |
| `gaia_dr4_stars_50pc.csv` | One row per star: position, parallax and error, G, BP−RP, RUWE, ν_eff, the epoch-table agis_source_excess_noise, whether the star is in a DR4 non-single-star or exoplanet-candidate table, and the held-out split (`heldout_test_half`). |
| `heldout_training_coefficients.csv` | Coefficients fitted on the training half, used unchanged on the test half (Section 3.4). |
| `injection_stars.csv` | The 4,500 stars and seeds of the injection test (Section 3.5). |
| `matched_pairs_301.csv` | The 301 red dwarfs and their matched Sun-like stars (Figure 1). |
| `posterior_start_periods.csv` | Start periods of the orbit sampler used in the paper (Section 5). |
| `prior_test_ids.csv` | The 23 stars of the prior-sensitivity test (Appendix B): the 16 planet-mass and boundary candidates, the two known planets and five long-period candidates with unconstrained or stellar masses. |
| `dr4_crossmatch_36.csv` | DR4 checks of the 36 signals: Gaia's own periodogram (SpuriousSignal), RVS variability, neighbours within 10″, known planets. |

### How the data were obtained

All inputs are public Gaia DR4 products from the ESA Gaia Archive (TAP service and bulk download).

1. **Sample** (29,219 stars), from `gaiadr4.gaia_source`:

   ```sql
   SELECT source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe
   FROM gaiadr4.gaia_source
   WHERE astrometry_origin = 'all_source_astrometry'
     AND phot_g_mean_mag > 5 AND phot_g_mean_mag < 17
     AND parallax > 20 AND parallax / parallax_error > 20 AND ruwe < 3
   ```

2. **Epoch astrometry**: the per-CCD rows of these stars from the epoch astrometry (DataLink product
   `EPOCH_ASTROMETRY`, or the bulk files of the epoch astrometry sample). 26,588 stars have at least 30 transits; none
   of the selected stars fainter than G = 16 has per-transit data. Fields used: `obs_time_tcb`, `scan_pos_angle`,
   `centroid_pos_al`, `centroid_pos_error_al`, `used_by_agis_al`, `parallax_factor_al`, `colour_factor_al`,
   `agis_source_excess_noise`, `nu_eff_used_in_astrometry`. `epoch.transit_means()` turns them into the transit means
   in `gaia_dr4_transit_means_50pc.npz` (only CCDs with `used_by_agis_al` true).

3. **Tables queried for the cross-match** (all keyed by `source_id`, schema `gaiadr4`): `gaia_exoplanet_candidates`,
   `nss_two_body_orbit`, `nss_two_body_orbit_supp`, `nss_acceleration_astro`, `nss_acceleration_astro_supp`,
   `nss_masses`, `nss_masses_supp`, `nss_multiple_orbits`, `nss_multiple_orbits_supp`, `nss_multiplicity`,
   `nss_non_linear_spectro`, `nss_resolved_pair`, `nss_resolved_pair_supp`, `nss_vim_fl`, `rvs_two_body_orbit`,
   `rv_combined_orbital_solutions`, `rv_constrained_single_systems`, `rv_constrained_multiple_systems`,
   `resolved_pair_orbit`, `optical_pair`, `bh_two_body_orbit`, `vari_eclipsing_binary`, `vari_planetary_transit`,
   `vari_compact_companion`, `vari_rad_vel_statistics`, `vari_rotation_modulation`, `vari_flaring_star`,
   `nearest_stars_dynamics`, `all_source_rvs`, `spurious_signal`. Gaia's periodogram: `spurious_signal.astro_circ_freq`
   (period = 1/frequency) and `astro_circ_freq_fap`. RVS variability (DR3 rule): `rv_chisq_pvalue` ≤ 0.01,
   `rv_renormalised_gof` > 4, `rv_nb_transits` ≥ 10 in `all_source_rvs`. Neighbours: DR4 sources within 10″ that are at
   most 3 mag fainter. Known planets: NASA Exoplanet Archive, Planetary Systems table, within 90″ (13 December 2026).

## Reproducing the paper

```
cd reproduce
bash run_all.sh            # everything, a few hours on 4 cores
```

or step by step (set `NPROC` for the number of processes; outputs go to `results/`, or to `$GAIA_OUT` if set):

| Script | Paper |
| --- | --- |
| `01_search.py primary` / `orb` / `fixed` / `none` | Section 4: the four versions of the search (Table 3) |
| `02_excess_noise_orbit.py` | Section 4: excess noise re-evaluated under the orbit model (needed by `01_search.py orb`) |
| `03_select.py` | Section 4: selection counts, Table 3, the 36 signals, the ten secondary signals |
| `04_null.py SEED` and `04b_null_summary.py` | Section 4 and Table B1: visit-block null tests (seeds 1–20); the paper's runs are in `results/null_SEED.csv.gz` (colour-only columns kept only where `l_h < -6`), so `04b_null_summary.py` runs without step 04 |
| `05_inject.py` and `05b_inject_summary.py` | Section 3.5: injection-recovery and the 50 % thresholds with bootstrap intervals |
| `06_heldout.py` | Section 3.4: held-out test of the correction |
| `07_table1.py`, `07b_table1b.py` | Tables 1 and 1b, Section 3.2 |
| `08_posteriors.py base 24000` | Section 5: orbit posteriors of the 36 signals |
| `08_posteriors.py pmax10k 16000 IDS`, `08_posteriors.py ekipping 16000 IDS` | Appendix B: prior sensitivity |
| `09_candidate_table.py` | Tables 4 and 5 and `results/candidates.csv` |
| `10_figure2.py`, `11_figure1.py`, `12_figure3.py` | Figures 2, 1 and 3 |

**Seeds.** Held-out split: column `heldout_test_half` (drawn with `numpy.random.default_rng(7)`). Injections: stars
and seeds in `data/injection_stars.csv` (drawn with `default_rng(11)`; seed 1000 + k for injection k); bootstrap of the
thresholds: `default_rng(7)`, 1,000 resamplings. Null tests: per star `default_rng((source_id * 1000003 + SEED * 7919)
mod 2^32)`, SEED = 1–20. Orbit posteriors: `source_id mod 2^32` for the start, the sampler moves and the mass draws.
Figure 1 bootstrap: `default_rng(5)`.

**Exactness.** All steps reproduce the paper's numbers exactly; the paper's orbit posteriors were run with
`08_posteriors.py` itself (seeded starts, moves and mass draws), and `results/posterior_base.pkl` holds its chains,
with the 96,000-step chains of the seven slowly mixing stars merged in (see `run_all.sh`).

**Not included.** The fit that produced the Table 2 coefficients is not part of this release; the coefficients are
in `correction.py`, and those fitted on the training half are in `data/heldout_training_coefficients.csv`.

## Licences

- Code: MIT (see `LICENSE` in the top folder).
- Data in `data/` and `results/`: derived from Gaia DR4 data of the European Space Agency (ESA) mission Gaia, processed
  by the Gaia Data Processing and Analysis Consortium (DPAC). Gaia data are distributed under the CC BY-NC 3.0 IGO
  licence, and these derived files are shared under the same terms. Please acknowledge ESA/Gaia/DPAC when you use them.
- `mamajek_MG_mass.txt`: from Pecaut & Mamajek (2013), table version 2022.04.16; cite the paper.
