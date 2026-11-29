# Web readiness: cohorts

The cohort builder: a draft cohort from a donor query and/or list, its members, and covariate balance against existing cohorts.

**View-model:** `metaatlas.gui.viewmodels.CohortsVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/cohorts` | Cohorts with their definition (static list and/or query) and size. |
| POST | `/cohorts/preview` | A cohort being built: its members and their covariate balance. |
| GET | `/cohorts/balance` | Covariate balance of existing cohorts side by side (sex, age band, site, numeric covariates). |

## Plot specifications

`plotspec.balance_bars`

## Desktop-only

Copy manifest row uses the clipboard (in a browser: the Clipboard API). Saving a cohort into the catalogue goes through a manifest import (curated records), not this section.
