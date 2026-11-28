# Cross-view presence on twoview_v26_nagara30 + twoview_v26_nagara80

110 events; union pool per view (A + top 770 B'); present = a pool candidate of B within 12 um in XY and 30 um in depth after the pair offset. Cells: embedded (real views alone).

| tol | found in A | in B | in both |
|---|---|---|---|
| 6 | 25% (3%) | 28% (8%) | 11% (1%) |
| 12 | 62% (24%) | 66% (17%) | 46% (9%) |

| candidates of A in the overlap | n | present in B |
|---|---|---|
| capture (within 12 um), embedded, A | 54 | 83% |
| capture (within 12 um), embedded, Bprime | 59 | 88% |
| other, embedded, A | 44293 | 52% |
| other, embedded, Bprime | 48866 | 61% |
| other, real, A | 44136 | 52% |
| other, real, Bprime | 49017 | 60% |

Capture found among the top K of A by darkness: embedded (real), G = difference with 95 % bootstrap interval; 'present first' ranks the present candidates above the rest.

## capture within 6 um

| ranker | K=16 | K=64 | K=256 | K=770 |
|---|---|---|---|---|
| darkness | 2% (0%) G +2% [+0%, +5%] | 3% (0%) G +3% [+0%, +6%] | 10% (0%) G +10% [+5%, +15%] | 18% (0%) G +18% [+12%, +25%] |
| present first | 3% (0%) G +3% [+0%, +6%] | 8% (0%) G +8% [+4%, +14%] | 15% (0%) G +15% [+9%, +23%] | 21% (2%) G +19% [+12%, +26%] |

## capture within 12 um

| ranker | K=16 | K=64 | K=256 | K=770 |
|---|---|---|---|---|
| darkness | 3% (0%) G +3% [+0%, +6%] | 6% (0%) G +6% [+2%, +11%] | 20% (0%) G +20% [+13%, +28%] | 35% (0%) G +35% [+25%, +44%] |
| present first | 5% (0%) G +5% [+2%, +10%] | 15% (0%) G +15% [+9%, +22%] | 30% (0%) G +30% [+22%, +38%] | 51% (15%) G +35% [+25%, +45%] |

