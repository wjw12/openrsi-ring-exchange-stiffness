# Drafting excerpts (redacted)

Reviewed excerpts of the agent run that drafted this problem (Pi coding agent, Claude Opus 5.6), 25 December 2026, times in US Eastern. Local paths and scheduler output are removed. Commands run from the materials folder.

**10:12 · First run of `ed.py`, before set C was added.** The nearest-neighbour energy on 16 sites is the published −0.701780.

```
NN  N = 16  E/N = -0.7017802  N*gap = 9.25757  M2 = 0.276527
A  N = 16  E/N = -0.6349756  N*gap = 6.25850  M2 = 0.288327
B  N = 16  E/N = -0.5844700  N*gap = 4.27948  M2 = 0.291793
```

**10:13 · First run of `spinwave.py`.** Linear and self-consistent spin waves separate as ring exchange grows:

```
A linear          0.2335 1.2894 0.3110   ratio to NN 0.9340 0.9117 1.0251
A self-consistent  0.1728 1.4210 0.3222   ratio to NN 0.9836 0.8677 1.0618
B linear          0.2185 1.1751 0.3190   ratio to NN 0.8740 0.8309 1.0513
B self-consistent  0.1701 1.2218 0.3420   ratio to NN 0.9682 0.7461 1.1271
```

An older program with the same equations gives 0.172778, 1.420982, 0.322155 for A.

**10:15 · Set C added** for a case with larger J′ (`points.py`), both programs run again. The 18-site cluster breaks the trend:

```
C  N = 16  E/N = -0.5419300  N*gap = 4.24910  M2 = 0.286307
C  N = 18  E/N = -0.5429563  N*gap = 4.90324  M2 = 0.266538
C  N = 20  E/N = -0.5379227  N*gap = 4.14802  M2 = 0.264431
```

**10:16 · What the answer would decide.** With J = 148 meV and a = 3.81 Å:

```
set A with J = 148 meV, a = 3.81 A: c = 853 (linear), 811 (self-consistent) meV A
```

The measured velocity is 850 ± 20 meV Å (arXiv:cond-mat/9708060, table).

**10:28 · The jump at 18 sites comes from the ring term** (`python3 ed.py parts`).

```
ring only  N = 16  E/N = -0.6036638  N*gap = 4.31807  M2 = 0.293776
ring only  N = 18  E/N = -0.6024037  N*gap = 4.78580  M2 = 0.279084
ring only  N = 20  E/N = -0.5981121  N*gap = 4.38844  M2 = 0.274002
```
