# Archival radial-velocity test of the DR4 dark-companion orbits (frozen before any RV value is looked at)

Written by the lead on 2026-12-03, before any archival RV value has been retrieved. Changes after this point are amendments and will be labelled as such.

## Targets (16)
The union of oddball-worlds tiers A–C (commit 1c0a945) and our 10 parallax-corrected rows:
- 6687541573416724608, 3723361785181985280, 5256040690352632064, 1826472402163269120, 5805568321200905728, 4483329000943305344, 1339962382546739072, 1850894135919411840, 1319279645410447744, 2820326936759269760
- 5486406346493956096, 5400670862165771008, 398878015123536000, 1976285499975087744, 1162338825994552960, 4274206214370247936

## Data
- **Ground-based survey RVs:** DESI DR1, SDSS (all public spectroscopic releases), LAMOST, APOGEE, GALAH, RAVE. One RV per exposure or per night where the survey gives it, otherwise per coadded spectrum.
  - Match within 2″ of the DR4 position propagated to the observation date.
  - Survey quality flags are applied as each survey documents them.
- **Gaia DR4 epoch RVs:** used only where the DR4 orbit is astrometric-only (solution type Orbital), because there they are independent of the orbit. For AstroSpectroSB1 they were used in the fit, so they are not an independent test.

## Prediction
- Primary RV curve from the DR4 orbit (period, eccentricity, t_periastron relative to gaia_source.ref_epoch, arg_periastron, inclination).
- K_pred = 29.7847 · (a0/ϖ_corr)[au] · sin i / (P[yr] · √(1−e²)), with ϖ_corr = parallax − tentative_parallax_bias.
- **Sign:** for astrometric-only orbits the node is not identified (DR4 data model), so the RV sign is unknown. Both curves, s = +1 and s = −1, are tested.
- **Systemic velocity γ:** unknown and fitted. If more than one survey contributes, one γ per survey.

## Test (per target with ≥ 2 usable epochs)
- **Errors:** σ_i² = (survey error)² + σ_sys², with σ_sys = 1 km/s within one survey and 3 km/s for every epoch when more than one survey contributes.
- **Models:**
  - Orbit models: K fixed at K_pred, γ fitted, for s = ±1, giving χ²_+ and χ²_−.
  - Constant model: K = 0, γ fitted, giving χ²_0.
  - dof = N − (number of γ).
- **Informative** only if the predicted curve spans more than 3 × the median σ_i across the epoch times, and dof ≥ 1. Otherwise the outcome is "uninformative".
- **Outcomes when informative:**
  - **consistent:** min(χ²_+, χ²_−) ≤ the 99th percentile of χ²(dof), and χ²_0 − min(χ²_±) ≥ 9.
  - **inconsistent:** min(χ²_+, χ²_−) > the 99th percentile of χ²(dof).
  - **inconclusive:** neither.
- **Look-elsewhere:** two signs are tried, so a chance "consistent" is roughly twice as likely as with one curve. This is noted in the write-up.

## Controls
- **Positive:** the same code on Gaia BH1 (4373465352415301632) and Gaia BH2, using whatever archival RVs the same queries return. If none are returned, the control is reported as unavailable, not as passed.
- **Null:** for each informative target, the epochs are shuffled among each other's predicted curves (all target pairs). We report how often a wrong prediction would also be "consistent".

## What a pass means
"Consistent" means the archival velocities agree with the amplitude a dark companion of that mass would cause. It is not a confirmation, because a companion of a different nature with the same orbit gives the same curve. Mass discrimination needs dedicated monitoring.
