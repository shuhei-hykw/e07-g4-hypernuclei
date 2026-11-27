# Cross-view presence on twoview_v26_nagara30

30 events; union pool per view (A + top 770 B'); present = a pool candidate of B within 12 um in XY and 15 um in depth after the pair offset. Cells: embedded (real views alone).

| tol | found in A | in B | in both |
|---|---|---|---|
| 6 | 30% (3%) | 23% (13%) | 7% (0%) |
| 12 | 63% (27%) | 67% (20%) | 40% (13%) |

| candidates of A in the overlap | n | present in B |
|---|---|---|
| capture (within 12 um), embedded, A | 15 | 73% |
| capture (within 12 um), embedded, Bprime | 21 | 71% |
| other, embedded, A | 12171 | 40% |
| other, embedded, Bprime | 13336 | 49% |
| other, real, A | 12092 | 40% |
| other, real, Bprime | 13376 | 49% |

Capture found among the top K of A by darkness: embedded (real), G = difference with 95 % bootstrap interval; 'present first' ranks the present candidates above the rest.

## capture within 6 um

| ranker | K=16 | K=64 | K=256 | K=770 |
|---|---|---|---|---|
| darkness | 3% (0%) G +3% [+0%, +10%] | 3% (0%) G +3% [+0%, +10%] | 13% (0%) G +13% [+3%, +27%] | 23% (0%) G +23% [+10%, +40%] |
| present first | 3% (0%) G +3% [+0%, +10%] | 13% (0%) G +13% [+3%, +27%] | 17% (0%) G +17% [+3%, +30%] | 23% (3%) G +20% [+3%, +37%] |

## capture within 12 um

| ranker | K=16 | K=64 | K=256 | K=770 |
|---|---|---|---|---|
| darkness | 3% (0%) G +3% [+0%, +10%] | 7% (0%) G +7% [+0%, +17%] | 23% (0%) G +23% [+10%, +40%] | 40% (0%) G +40% [+23%, +57%] |
| present first | 3% (0%) G +3% [+0%, +10%] | 17% (0%) G +17% [+3%, +30%] | 23% (0%) G +23% [+10%, +37%] | 50% (13%) G +37% [+17%, +57%] |

