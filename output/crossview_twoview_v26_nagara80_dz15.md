# Cross-view presence on twoview_v26_nagara80

80 events; union pool per view (A + top 770 B'); present = a pool candidate of B within 12 um in XY and 15 um in depth after the pair offset. Cells: embedded (real views alone).

| tol | found in A | in B | in both |
|---|---|---|---|
| 6 | 22% (2%) | 30% (6%) | 12% (1%) |
| 12 | 61% (22%) | 66% (16%) | 49% (8%) |

| candidates of A in the overlap | n | present in B |
|---|---|---|
| capture (within 12 um), embedded, A | 39 | 69% |
| capture (within 12 um), embedded, Bprime | 38 | 89% |
| other, embedded, A | 32122 | 40% |
| other, embedded, Bprime | 35530 | 50% |
| other, real, A | 32044 | 40% |
| other, real, Bprime | 35641 | 50% |

Capture found among the top K of A by darkness: embedded (real), G = difference with 95 % bootstrap interval; 'present first' ranks the present candidates above the rest.

## capture within 6 um

| ranker | K=16 | K=64 | K=256 | K=770 |
|---|---|---|---|---|
| darkness | 1% (0%) G +1% [+0%, +4%] | 2% (0%) G +2% [+0%, +6%] | 9% (0%) G +9% [+4%, +16%] | 16% (0%) G +16% [+9%, +25%] |
| present first | 4% (0%) G +4% [+0%, +9%] | 6% (0%) G +6% [+1%, +12%] | 18% (1%) G +16% [+9%, +25%] | 19% (1%) G +18% [+10%, +26%] |

## capture within 12 um

| ranker | K=16 | K=64 | K=256 | K=770 |
|---|---|---|---|---|
| darkness | 2% (0%) G +2% [+0%, +6%] | 6% (0%) G +6% [+1%, +11%] | 19% (0%) G +19% [+11%, +28%] | 32% (0%) G +32% [+22%, +42%] |
| present first | 6% (0%) G +6% [+1%, +12%] | 14% (0%) G +14% [+8%, +21%] | 31% (4%) G +28% [+19%, +38%] | 45% (11%) G +34% [+22%, +45%] |

