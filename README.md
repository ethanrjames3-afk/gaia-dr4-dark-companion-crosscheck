# Independent cross-check of a Gaia DR4 dark-companion candidate list

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24810178.svg)](https://doi.org/10.5281/zenodo.24810178)

This repository independently checks the Gaia DR4 candidate list published by **[Antimatter543/oddball-worlds](https://github.com/Antimatter543/oddball-worlds)** (`results/gaia_bh/gaia_ns_candidates.csv`, commit `1c0a945`, MIT licence). That list covers normal low-mass stars whose unseen orbital companions have catalogue masses of about 1.4–5 solar masses. The candidates, the orbit refits and the method are theirs; please cite them first.

The check uses a separately written, pre-registered DR4 pipeline run on 2026-12-03, whose final shortlist of 10 (after a post-hoc parallax correction) is entirely contained in their list. It also uses Gaia's own epoch radial velocities and a search of ground-based survey archives.

## Findings
Full write-up: [VALIDATION.md](VALIDATION.md).
1. **Masses reproduce.** For all 104 rows, our parallax-bias-corrected companion masses match theirs to within 1.3% (median ratio 0.9998).
2. **Selection differences are explained.** Our stricter cuts on eccentricity error and significance, and a cruder light-only darkness test, account for 84 of the 92 rows we did not select; orbit flags, goodness of fit and our vetting account for the other 8. Their wobble-based (AMRF) darkness test uses more information than ours.
3. **Their top candidate's velocity check reproduces.** For 6687541573416724608, Gaia DR4's epoch radial velocities, which did not enter its orbit fit, match the velocity curve predicted from the astrometric orbit.
   - χ² is 39.6 for 38 dof, against 253 for no orbit.
   - The rules (`frozen/`) were fixed before we retrieved any velocities. But their result for this star was already known to us and we used the same Gaia epochs, so this is a reproduction with separate code, not a blind test.
   - The free amplitude is 0.972 ± 0.069 of the prediction, the same as their reported 0.97 ± 0.07.
4. **The faint candidates are untested.** The ground-based surveys (DESI, SDSS/APOGEE, LAMOST, GALAH, RAVE) hold no usable multi-epoch velocities for any of the 16 stars examined.
5. **Nothing here confirms the nature of any companion.** That needs dedicated spectroscopic monitoring.

## Citing
Please cite [Antimatter543/oddball-worlds](https://github.com/Antimatter543/oddball-worlds) first: the candidates and method are theirs. To cite this check:

> ethanrjames3-afk (2026). *Independent cross-check of the oddball-worlds Gaia DR4 dark-companion candidate list* (v0.1.0). Zenodo. https://doi.org/10.5281/zenodo.24810179

All versions: https://doi.org/10.5281/zenodo.24810178

## Contents
- `VALIDATION.md`: the write-up.
- `frozen/`: the radial-velocity test as written before we retrieved any velocities, with its sha256 and UTC time.
- `scripts/`: the scripts as run. They expect DR4 products and our pipeline's row table at the paths given in each docstring. They are included for transparency and are not yet a turnkey reproduction.
- `inputs/`: small DR4 extracts used: positions and parallax bias from `gaia_source`, and the RVS epoch velocities of 6687541573416724608.
- `results/`: our per-row cross-check (our values only, plus their tier label for reference), the radial-velocity test results, and the archival-survey query coverage (`rv_coverage.csv`).

## How this was made
The analysis was carried out with an AI coding assistant (Claude Code) under the author's direction. The author is responsible for the content.

## Licences
- **Code** (`scripts/`): MIT, see `LICENSE`.
- **Data derived from Gaia** (`inputs/`, `results/`): Gaia data are distributed under CC BY-NC 3.0 IGO (ESA). Derived tables here carry the same terms.
- **Tier labels** in `results/oddball104_crosscheck_ours.csv` come from Antimatter543/oddball-worlds. That project is MIT-licensed, and its notice is reproduced in `NOTICE.md`.

## Acknowledgements
This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

Guoshoujing Telescope (the Large Sky Area Multi-Object Fiber Spectroscopic Telescope LAMOST) is a National Major Scientific Project built by the Chinese Academy of Sciences. Funding for the project has been provided by the National Development and Reform Commission. LAMOST is operated and managed by the National Astronomical Observatories, Chinese Academy of Sciences.

Please also cite Gaia Collaboration et al. (2016b, the Gaia mission) and Gaia Collaboration et al. (2026b, Gaia Data Release 4: content and properties).
