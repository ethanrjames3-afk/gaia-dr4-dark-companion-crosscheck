# Independent check of a public Gaia DR4 dark-companion candidate list

**What was checked:** the candidate list in [Antimatter543/oddball-worlds](https://github.com/Antimatter543/oddball-worlds), file `results/gaia_bh/gaia_ns_candidates.csv` at commit `1c0a945` (MIT licence). It holds 104 Gaia DR4 binaries whose unseen companions have catalogue masses of about 1.4–5 solar masses, around low-mass stars. Their write-up is `docs/spikes/gaia_ns_search.md`.

**How:** with our own, separately written DR4 pipeline (pre-registered selection, run on 2026-12-03 before we knew of their list). We used their file as data only and ran none of their code. Our final shortlist of 10 (after a post-hoc parallax correction) is entirely contained in their list.

**Result in one line:**
- Our code reproduces their masses for all 104 rows to within 1.3%.
- Where our selections differ, the reasons are identifiable cuts.
- For their top candidate, our separately written code reproduces their Gaia epoch-velocity check on the same data: the velocities match the predicted orbit.
- Nothing here confirms the nature of any companion.

## 1. Masses: two pipelines, same numbers
| Quantity | Their value ÷ ours (104 rows) |
|---|---|
| Companion mass, median of the posterior | median 0.9998; 95% of rows within 0.990–1.008; largest deviation 1.3% |
| Companion mass, 16th percentile | median 0.9987; largest deviation 1.5% |
| Primary mass m1 | identical (both use DR4 `nss_masses`) |

- **Parallax correction:** these figures use DR4's `tentative_parallax_bias` (parallax − bias). Without it, our masses come out about 12% higher (their/ours median 0.888). Their catalogue masses therefore already include the correction.
- **Main-sequence offset:** their dG_ms and our dMG_ms differ by a median of −0.11 mag (16–84%: −0.19 to +0.05).

## 2. Why the two selections differ
Where each of their 104 rows leaves our selection:

| Our step | Their rows dropped | Of which their tiers A/B/C |
|---|---:|---:|
| eccentricity error ≥ 0.1 | 34 | 1 (4483329000943305344, B) |
| our darkness test (a pair of two half-mass stars not excluded by light alone) | 26 | 5 (6687541573416724608 A, 5256040690352632064 A, 1826472402163269120 B, 5805568321200905728 B, 1850894135919411840 C) |
| significance < 10 | 24 | 0 |
| orbit flag bits 0–2 | 2 | 0 |
| goodness of fit ≥ 4.01 | 2 | 0 |
| removed in our vetting (flagged 3, already published 1) | 4 | 0 |
| **in our final 23** (passed all cuts and our vetting) | 12 | 4 |

16 of their rows pass all our cuts; 4 of those are removed in our vetting.

**Notes:**
- **The darkness test.** Ours compares light only. Theirs (AMRF class III, plus a light test) also uses the size of the wobble: a luminous pair would shrink the photocentre orbit. Theirs uses more information; we did not re-derive it. Ours rejects G-type primaries that theirs keeps, and their top candidate is one of them (see Section 3).
- **Their hard exclusions.** Our pipeline independently rejected 23 of their 24 tier-X rows, including all 18 scan-angle failures, through other cuts or our vetting. The exception is 4274206214370247936.
- **Main-sequence offset of 4274206214370247936.** We agree it lies about 1 mag below the main sequence: +1.05 mag ours, +1.14 theirs. We kept it and they excluded it; it is a threshold choice, not a measurement disagreement. Two more of our ten, 1162338825994552960 and 398878015123536000, lie about 0.9–1.1 mag below. For such stars, possibly metal-poor, the isochrone primary mass, and so the companion mass, may be overestimated by several per cent.

## 3. Gaia DR4 epoch radial velocities (independent of the orbit fit)
**Method:**
- The test was written and hashed before we retrieved any velocities: `rv_test_frozen.md`, sha256 `fec3baf9…`.
- It uses the 16 stars in their tiers A–C plus our 10.
- The prediction is the primary's velocity curve from the DR4 astrometric orbit, with K from a0 / (parallax − bias).
- Both signs are tried, because an astrometric-only orbit does not fix which node is ascending.
- A systemic velocity is fitted.
- Gaia epoch velocities count only for astrometric-only (Orbital) solutions, where they did not enter the orbit fit, and only epochs DR4 marks valid are used.
- **Not blind.** Their reported result for 6687541573416724608 (amplitude 0.97 ± 0.07 of the prediction) was known to us before we froze the test, and we used the same Gaia epochs. This is a reproduction with separately written code, not a new data set.

**Data:** valid, independent epochs exist for one target. The others are fainter than Gaia's epoch-velocity limit (all their epochs are flagged invalid), except 1850894135919411840, whose solution already uses its velocities.

| Star | Valid epochs | K predicted (km/s) | χ² orbit (dof) | χ² constant | Frozen outcome |
|---|---:|---:|---|---:|---|
| 6687541573416724608 (their tier A) | 39 | 21.8 | 39.6 (38) | 253.3 | **consistent** |
| Gaia BH2 (control) | 22 | 24.7 | 14.2 (21) | 717.9 | consistent |
| Gaia BH1 (control) | 24 Gaia + 1 LAMOST | 68.8 | 49.6 (23) | 130.5 | inconsistent by the χ² limit (41.6), though the orbit is strongly preferred over a constant |

(BH1 includes one LAMOST epoch from Section 4, so by the frozen rule all its epochs carry 3 km/s for survey offsets; Gaia-only gives χ² 54.7 against 144.0 for a constant.)

**Checks on the result:**
- **Null test:** the other 15 targets' predicted curves were fitted to this star's epochs, and none came out "consistent".
- **Post hoc (not in the frozen test), free amplitude:**
  - 6687541573416724608: |A| / K_pred = **0.972 ± 0.069**. Their write-up reports 0.97 ± 0.07, so independent code gives the same number.
  - Gaia BH2: 1.005 ± 0.038.
  - Gaia BH1: 1.08 ± 0.18, with χ²/dof 2.5. Gaia's velocity errors for BH1 may be underestimated, which may explain its frozen-test result.
- **What it means:** an amplitude ratio near 1 says the wobble Gaia measures is the visible star's own orbit, so the companion adds little light. It is consistent with a dark companion of about 1.5 solar masses. It cannot separate a neutron star from a massive white dwarf near 1.3–1.4 solar masses: their write-up notes this would need a ~13% overestimate.

## 4. Ground-based archival velocities
**Surveys queried** for all 16 targets and both controls, matching within 2″:
- DESI DR1 (MWS per-exposure values)
- SDSS DR19 optical and SDSS-V BOSS
- APOGEE DR17/DR19 visits
- LAMOST DR12 low- and medium-resolution
- GALAH DR4/DR3
- RAVE DR6

Each survey's query was first checked on a known object. Every star × survey cell was queried successfully (`results/rv_coverage.csv`).

**What exists:**
- **Targets:** one epoch in total, a LAMOST velocity for 1850894135919411840. No target has the two or more epochs the frozen test needs, so no ground-based test is possible for any of them.
- **Controls:** one low signal-to-noise LAMOST epoch for Gaia BH1. One GALAH epoch for Gaia BH2, excluded by the quality rule set before the values were read.

**Post hoc (not in the frozen test):**
- The DR4 solution of 1850894135919411840 is spectroscopic as well as astrometric, so it fixes the systemic velocity, the amplitude and the sign. That allows its single LAMOST epoch to be compared directly.
- Observed −12.56 ± 2.73 km/s; DR4 predicts −2.85 km/s at that date (γ −12.64, K 14.76).
- The difference is 9.7 km/s, or 2.4σ after allowing 3 km/s for offsets between surveys. No survey zero-point correction was applied.
- **Method check:** the same fixed model fits the star's own 48 valid Gaia epochs (which DR4 used) with χ²/n = 0.64; the opposite sign gives 11.5. So the comparison method is sound.
- One point is inconclusive.
- **Agreement with their later sweep.** After our pinned commit, oddball-worlds added an archive sweep (commit `8698771`, `results/gaia_bh/gaia_ns_archives.csv` and `gaia_ns_archive_rvs.csv`). It also finds only this one LAMOST epoch among these stars, with predicted −2.49 km/s against our −2.85 and residual −10.1 km/s against our −9.7. They quote z = −1.7 because they allow 5 km/s for the survey zero point plus the prediction's own uncertainty; we allowed 3 km/s and got 2.4σ. Their tiers are unchanged between `1c0a945` and `8698771`.

**Conclusion:** the faint candidates, including all ten of ours, have no archival velocities. Only new spectroscopy can test them.

## 5. What this does and does not show
- **Shown:**
  - Two independently written pipelines give the same companion masses for the same DR4 rows.
  - The selection differences have identifiable causes.
  - For one candidate, Gaia's epoch velocities, which did not enter its orbit fit, agree with the astrometric orbit. This reproduces their own check with separate code.
- **Not shown:**
  - That any companion is a neutron star or any other specific kind of object.
  - That the faint candidates' orbits are real. Their own orbit refits, which we did not repeat, flag 1319279645410447744 (period not pinned) and 2820326936759269760 (bootstrap failure).
  - Confirmation needs dedicated spectroscopic monitoring.

## Credits
- **Candidate list, refits, method:** Antimatter543/oddball-worlds (MIT licence; commit `1c0a945`, 2026-12-03/04).
- **Other public mentions found:** pwyhack/gaia-dr4-3529448096281322368 lists 1319279645410447744 as a runner-up; a page in RhysSullivan/personal-site features 3723361785181985280.
- **LAMOST:** one LAMOST DR12 velocity is used (Section 4). The acknowledgement LAMOST requests, quoted from www.lamost.org/dr12/:
  > Guoshoujing Telescope (the Large Sky Area Multi-Object Fiber Spectroscopic Telescope LAMOST) is a National Major Scientific Project built by the Chinese Academy of Sciences. Funding for the project has been provided by the National Development and Reform Commission. LAMOST is operated and managed by the National Astronomical Observatories, Chinese Academy of Sciences.
- **Gaia data:** the acknowledgement below is quoted from ESA's DR4 credit page (gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/). That page also asks users to cite Gaia Collaboration et al. (2016b, the mission paper) and Gaia Collaboration et al. (2026b, "Gaia Data Release 4: content and properties").
  > This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.
