# Residual-noise benchmark: exp_br4_seattle_asc137

**Report only. Not an evidence entry: it changes no tier and no release.**

Requirement: OPERA DISP-S1: 5 mm/yr or better over 0.1 km < L < 50 km (OPERA-Cal-Val/calval-DISP README, read 16 Nov 2026); 68% of residuals under it (arXiv:2511.12051, sec. V).

Rule: In each distance bin, the 68th percentile of |rate_a - rate_b| over pairs of delivered cells on ground not mapped as moving is at or under 5 mm/yr LOS. A bin with fewer than 1000 pairs is not testable. The record meets the requirement when every testable bin does. Report only.

**Reading: meets** over 0.1-50 km (2,966,374 delivered cells, temporal coherence 0.7 or more; box 64.6 x 70.1 km).

Ground used: 1 --exclude file(s), no buffer; cells with temporal coherence >= 0.7 (the protocol's floor; the product delivers from 0.4). OPERA VA2 uses average interferometric coherence; this run has temporal coherence only, which stands in for it.

## The product as delivered

| Distance | Pairs | 68th percentile (mm/yr) | Median (mm/yr) | Share within the requirement | Reading |
|---|---|---|---|---|---|
| 0.1-0.2 km | 50000 | 1.58 | 1.03 | 96.3% | meets |
| 0.2-0.5 km | 50000 | 1.62 | 1.06 | 96.2% | meets |
| 0.5-1 km | 50000 | 1.66 | 1.08 | 96.1% | meets |
| 1-2 km | 50000 | 1.70 | 1.12 | 95.9% | meets |
| 2-5 km | 50000 | 1.78 | 1.16 | 95.3% | meets |
| 5-10 km | 47513 | 1.90 | 1.24 | 94.6% | meets |
| 10-20 km | 31275 | 2.15 | 1.41 | 92.0% | meets |
| 20-50 km | 12132 | 3.53 | 2.18 | 79.8% | meets |

## Sensitivity: temporal coherence 0.7 or more (2,966,374 cells)

OPERA's 0.7 is average interferometric coherence, ours temporal coherence: a sensitivity row, not the same mask.

| Distance | Pairs | 68th percentile (mm/yr) | Median (mm/yr) | Share within the requirement | Reading |
|---|---|---|---|---|---|
| 0.1-0.2 km | 50000 | 1.58 | 1.03 | 96.3% | meets |
| 0.2-0.5 km | 50000 | 1.62 | 1.06 | 96.2% | meets |
| 0.5-1 km | 50000 | 1.66 | 1.08 | 96.1% | meets |
| 1-2 km | 50000 | 1.70 | 1.12 | 95.9% | meets |
| 2-5 km | 50000 | 1.78 | 1.16 | 95.3% | meets |
| 5-10 km | 47513 | 1.90 | 1.24 | 94.6% | meets |
| 10-20 km | 31275 | 2.15 | 1.41 | 92.0% | meets |
| 20-50 km | 12132 | 3.53 | 2.18 | 79.8% | meets |

## What this does not show

- Accuracy on moving ground: this measures noise where nothing should be measured.
- Unmapped movement inside the cells used counts as error, so a failed bin means noise or movement.
- Error the per-date plane and the weather correction already removed is not seen.
- Pairs share cells, so no confidence interval is given.

Seed 20261130; made 2026-12-08T20:19:13Z; code {"version": "2026.10.16", "hash": "186060f2b335"}.
