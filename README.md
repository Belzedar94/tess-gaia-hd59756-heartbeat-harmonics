# HD 59756 has a 24-year optical heartbeat and a change in its higher harmonics

Private P2 for review | [Jayasinghe's search for ellipsoidal compact companions](https://skydex.org/hunts/ellipsoidal-compact-companions) | proposed **A+ · E2 · [OBJ]** for the measured system. Proposed compact-object interpretation **E1**.

HD 59756, HIP 36459, TIC 112728215, ALS 469 and Gaia DR4 5592935107537583488 identify the same bright southern star at 112.531007, -32.344656 deg. SIMBAD lists B1 II. Gaia DR4 already publishes an eccentric single-lined orbit, a G power peak and a lower limit on companion mass. The new observable combines a periastron pulse from three instruments with a change in harmonic amplitudes and a quantitative test for secondary light.

**Falsifiable result.** Positive eccentric tidal templates locked to the published RV orbit are present in ASAS-3 V, Gaia G and TESS SAP. In TESS the fitted semi-amplitude difference A7 minus A8, at seven and eight cycles per anomalistic period, changes by **+2.664 ± 0.306 ppt** between the first two and last two sectors. Direct photometry of the same pixels gives **+2.560 ± 0.376 ppt**. The second extraction shares the exposures. No counter-moving B spectrum at the nominal mass ratio reaches 1.31 working errors in any of 24 tests. The evidence supports an unusual eccentric massive binary. A black hole, true secular precession, resonance locking and a particular intrinsic mode identity all remain open.

[Pulse and velocities](replay/pulse.png) | [Changing harmonics](replay/harmonics.png) | [Secondary-light test](replay/contrast.png) | [Quantitative results](replay/result.json) | [Gate V0](V0.md)

## Why it is interesting

A bright star with a large velocity excursion lets the same observations test two explanations for the missing companion. At the GSP-Phot mass of 18.693 solar and the nominal fitted shape, the secondary would weigh 11.80 solar. A normal single dwarf of that mass contributes about 18.55% of the light at 858 nm in our atmosphere screen. Our largest template-specific upper estimate is 17.85% at q = 0.631. **The difference is only 0.70 percentage points** and depends on both the orbit and the spectrum. The ordinary alternatives below prevent classification as a dormant BH. The object offers a direct, repeatable test at quadrature.

## Measured quantities

| Fit | Period in days | e | K1 in km/s | Mass function in solar units |
|---|---:|---:|---:|---:|
| All 30 Gaia epoch RVs | 6.975934 ± 0.000534 | 0.2814 ± 0.0435 | 95.36 ± 4.66 | 0.55391 ± 0.07818 |
| Direct profile shifts from all 30 RVS spectra | 6.976151 ± 0.000511 | 0.3057 ± 0.0353 | 94.40 ± 3.81 | 0.52495 ± 0.06226 |
| Joint pulse and velocity fit | 6.977002 ± 0.000136 | 0.2428 ± 0.0072 | 94.93 ± 3.47 | 0.5646 |
| Constant orientation sensitivity | 6.976634 | 0.2419 | 95.31 | 0.5718 |

The first two use the same photons. Their independent estimators start away from the Gaia optimum and fit locally in the published period basin. The pipeline and profile chi squares are 57.13 and 73.90 for 24 degrees of freedom. Errors include the excess residual scale. The mean profile includes these transits. The largest shift difference, 38.2 km/s on transit 85271208996000574, is retained. Omitting it gives f = 0.53077. The result uses f = 1.036149e-7 P K1^3 (1-e^2)^(3/2), with days and km/s. The profile fit uses continuum, slope and depth nuisance terms and a robust velocity shift across 847.7 to 868.45 nm.

The two photometric clocks fitted with and without a rotating orientation differ. The nominal anomalistic period fits 24.23 years. Its angular trend is 1.48 ± 0.57 deg/yr, but rises to 3.74 ± 0.77 without the old V data. We use this as a sensitivity check only. The static fit costs an additional 7.97 in weighted residual sum. The shape-only sin i = 0.684 ± 0.010 is conditional. Two extra terms change it to 0.607 ± 0.069. Fixing sin i = 0.85 with those terms costs only 4.61 relative to the free extension. No precise inclination is claimed.

| Series | Accepted frames or visits | Joint tidal coefficient in ppt | N = 7 in ppt | N = 8 in ppt |
|---|---:|---:|---:|---:|
| ASAS-3 V | 838 | 13.06 | | |
| Gaia G | 108 | 13.84 | | |
| S7 | 1,046 | 14.07 | 0.479 | 2.725 |
| S34 | 2,973 | 13.34 | 0.559 | 2.487 |
| S61 | 9,515 | 12.93 | 2.028 | 1.347 |
| S88 | 11,236 | 14.33 | 1.911 | 1.439 |

The coefficient multiplies (2/3)(1 - 3 sin² i sin² theta)(a/r)^3, where theta is the primary's orbital longitude from the ascending node. It differs from both the total peak-to-peak range and a sinusoidal semi-amplitude. Each series has a fitted zero point and its own coefficient. TESS also has a linear trend. The nominal small velocity term is -0.0055 ppt per km/s relative to systemic. The extended fit adds sin(theta)(a/r)^2 and the dimensionless RV template. Linear coefficients are profiled at each nonlinear orbit. Working errors use 0.45-day groups for light weighting and 0.7-day clusters for the joint covariance. They omit model uncertainty. The tidal expression is a leading-order approximation in the spirit of [Kumar et al.](https://ui.adsabs.harvard.edu/abs/1995ApJ...449..294K/abstract).

**Harmonic evidence.** We selected N = 7 and 8 after seeing structured residuals. The measurement uses simultaneous harmonics 1 to 14 and quadratic trends, with phase-independent amplitudes and covariance in 0.45-day blocks. The difference changes from -2.087 to +0.577 ppt in SAP. The quoted uncertainty propagates the covariance within a sector and treats sectors as independent, with equal weights for each pair. Late S88 alone is marginal. Letting both frequencies vary locally preserves the ordering in all four sectors. Some peak positions differ from exact integers. Beating or other intrinsic variability, near-daily systematics and dynamical tides remain plausible. These are descriptive estimates without a trial-corrected discovery probability. [Harmonic fits and pixel centroids](replay/harmonics.csv) include these checks. [Kołaczek-Szymański and colleagues' context](https://arxiv.org/abs/2109.11508) concerns the different system MACHO 80.7443.1718.

## Falsifiers and surviving rivals

* **Position.** The S61 response fit to 10,654 good cutout frames is 0.089 pixel from the Gaia position and 0.148 pixel from the median light centroid. There are 31 other DR4 catalogue sources brighter than the field limit G = 20.7 within 42 arcsec. Their combined G light is 0.52% of the target. G and TESS bandpasses differ. The weak early N = 7 centroids are correspondingly uncertain. The IPD multiple-peak fraction is zero and RUWE is 0.979. A closer unresolved source remains possible.
* **Orbit on the sky.** A fit to 886 accepted along-scan CCD positions compressed into 101 visits includes a 0.04 mas floor and the four linear orbital projections. The improvement is 4.21 for four terms. This supplies no astrometric mass or inclination. The main photometric scenario uses 0.197506 - (-0.054724) = 0.252230 mas following the [DR4 tentative bias convention](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_syst.html). The raw parallax also appears in [rivals.csv](replay/rivals.csv).
* **Secondary spectrum.** We shift each observed spectrum to the predicted primary frame. We remove continuum, slope, small primary velocity and depth changes, then the stationary weighted spectrum. We subject each counter-moving template to the same projections. At the nominal q, 8 observed B templates, approximately 99 to 277 km/s broadening, are tested on 3 velocity tracks. These share the target data. The working scale is the larger of the formal and transit-cluster terms. The descriptive upper estimate is max(0, fitted fraction) + 3 scales. The full grid spans q = 0.40 to 0.90. A synthetic 18% component at q = 0.631 gives fitted fractions 18.35% to 22.71%, at least 5.04 scales from zero. The observed residual is retained. This matched injection tests sensitivity at specified velocities with fixed weights and nuisance basis. It does not calibrate a blind search, self-consistent changes in the primary orbit or every possible stellar spectrum.
* **Stellar light.** Calibrated XP and 2MASS plus WISE photometry fit both the nominal dark and single B models at costs 11.96 and 12.25. We compare solar CK04 spectra, CCM89 with Rv = 3.1, fixed log g = 3.5 and 4.2, free primary temperature, radius and Av. The 3% XP floor rises to 5.5% shortward of 410 nm. The five IR floors are 0.055, 0.055, 0.05, 0.07, 0.08 mag. Correlated XP bins preclude a likelihood interpretation. The four historical TD1 UV comparisons are 180 A box averages relative to the catalogue, separate from the fit. Residuals up to 25% occur for both models. Extreme rotation, a hotter or weaker-lined secondary, interaction and mass loss are possible.
* **Alternatives with enough mass.** The NSS IsocLum_A0map estimate of 8.966 solar gives 7.97 solar at the nominal shape. Its single-dwarf fit has 7.94% RVS light, but the fitted 12.34 solar radii exceed the approximate 11.63 solar periastron Roche scale. The GSP-Phot 18.693 case at sin i = 0.85 allows an 8.87 solar star, 10.1% RVS light and a minimum projected separation of 22.1 solar radii for a combined radius of 16.8. A pair of 5.90 solar stars has 9.67% total light and a tidal scale close to the observed coefficient. An equal twin pair needs about 10.05 solar radii of separation for detached stars. The approximate [Mardling-Aarseth screen](https://arxiv.org/abs/2207.03151) gives upper scales of 7.70 prograde and 11.00 retrograde. A narrow retrograde window, contact pair and nonstandard stars survive. The instantaneous Roche and stability screens are approximate. They do not prove survival.
* **High energies.** No entries within 120 arcsec in the queried eRASS1 main, 4XMM catalogue service or Swift 2SXPS responses. Empty cones provide neither exposure guarantees nor physical upper limits. No independent ESO, DESI or SDSS spectrum was found in the returned cones.

## Empirical reference and archives

With the published RV orbit held fixed and sin i = 0.68, shift each ASAS or Gaia day and each entire TESS sector by a random phase. The score sums positive-template improvements after removing the same baselines. Zero of 499 trials equalled 1,102.35. The maximum was 742.85. Injecting a 14 ppt coefficient at those phases into the actual data gives a median recovery of 14.02, with the central 68% from 12.01 to 16.18 ppt. The analytic linear calculation adds the signal inner product before dividing by template power. The shape choice benefited from seeing the data. This control concerns the phase link, with no global survey false-alarm interpretation.

ASAS-3 has 1,032 rows in the source file. We retain grade A, MAG_1, positive errors under 0.07 mag, separation under 14 arcsec, the stated magnitude window, field and median cuts, and unique field/frame pairs. HJD is used as supplied for this days-long profile. A sub-minute to roughly minute timing offset is negligible here. Gaia epochs use TCB converted to TDB. TESS SAP uses quality zero and positive finite fluxes in 0.027 day medians for the fits. Sectors 7, 34 and 88 use QLP, S61 TESS-SPOC. The high-pass corrected series can attenuate the broad pulse. TESSCut uses separate sky-subtracted 1.6 pixel apertures. This is a second reduction of the same images.

Selection started with 7,505 high-significance Gaia solutions and 929 after orbital, mass-function and catalogue screens. Four targeted groups gave 7 extreme SB1s, 8 joint astrometric candidates, 8 high-contrast SB1s and 6 hot stars. All 29 have G and RV diagnostics. Of 40 selected star-sector windows for 22 sources, 39 yielded initial fits. All four sectors for this target were then extracted. The selection files preserve preliminary, sometimes strongly biased photometric mass and radius proxies. The reported physics uses the original observations and the separate fits above. Selection excerpts are provenance only.

## Replay

From a clean directory containing only the bundled verifier and input folder, run the following command using the project environment.

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:PYTHONHASHSEED='0'
& 'C:\Users\djime\Documents\ChatGPT\Claudestronomy 2\.venv\Scripts\python.exe' -B -W error::RuntimeWarning verify_offline.py
```

The verifier reads no external files for astronomical inputs. [Input provenance](input/sources.json) records public URLs, query or zip extractions and hashes. The explicit numerical inputs include a GaiaXPy 3.0.0 calibrated XP file beside its original coefficients, interpolated STScI CK04 atmosphere arrays and SVO responses, a CCM89 curve and the [Pecaut and Mamajek dwarf sequence](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt). Recalibration of the XP instrument or atmosphere library is outside the replay. Python 3.12.0, pandas 3.1.2 and pyerfa 2.0.1.5 supplement the versions in [the cold certificate](COLD_REPLAY.json). Parameter arrays in result.json contain period in days, eccentricity, omega in radians, time of periastron relative to JD 2458000, K and systemic RV in km/s. The four optional entries are angular drift in degrees per year, sin i, and two additional photometric coefficients in ppt. Residuals use data minus model.

A pair of high-S/N blue spectra near opposite RV extrema would directly test the missing counter-moving light. Stable secondary helium and metal lines at the predicted opposite velocities would change the compact-object interpretation while leaving the optical timing measurement intact.
