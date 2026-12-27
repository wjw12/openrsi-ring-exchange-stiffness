# Spin-wave velocity, stiffness and moment of the square-lattice antiferromagnet with ring exchange

**Question.** For the spin-1/2 model with nearest-neighbour J, diagonal J′, axial second-distance J″ and four-spin exchange Jc, what are c and ρ_s of the infinite lattice at T = 0 at the couplings A, B and C of [points.py](points.py), and m at C, each to 2%? The full statement is in the issue that links here.

| File | Content |
|---|---|
| `points.py` | the couplings |
| `spinwave.py`, `spinwave.txt` | linear and self-consistent spin waves, scaled to the Monte Carlo values of the nearest-neighbour model |
| `ed.py`, `ed.txt` | exact ground states on 16, 18 and 20 sites |
| `ed_parts.txt` | the same for the ring term alone and for J′ and J″ alone (`python3 ed.py parts`) |
| `log.md` | what was tried |
| `trace/excerpts.md` | redacted excerpts of the drafting run |

## Run

```
python3 spinwave.py      # seconds, numpy
python3 ed.py            # about 2 minutes and 2 GB on one core, numpy and scipy
```

## Conventions

- Each pair and each elementary square is summed once. On the 16-site cluster the two sites at distance 2 along an axis are reached in both directions, so their coupling counts twice.
- The ring term is the one of Coldea et al. (2001): Jc [(S1·S2)(S3·S4) + (S1·S4)(S2·S3) − (S1·S3)(S2·S4)] with corners 1 to 4 clockwise.
- ρ_s is defined by the energy ½ρ_s θ² per site for a turn of θ per lattice spacing, c by ω = c|q|, m as the staggered moment per site.

## Spin-wave equations

With S = 1/2, B = b0 f1 and A = b0 − d2 (1 − f2) − J″ g3 (1 − f3), the magnon energy is 2√(A² − B²). Here f1 = (cos kx + cos ky)/2, f2 = cos kx cos ky, f3 = (cos 2kx + cos 2ky)/2, b0 = J g1 − (Jc/2) r1 and d2 = J′ g2 − (Jc/4) r2.

- **Linear:** all g and r equal 1, ρ_s = D/4 and c = √(2 b0 D) with D = b0 − 2 d2 − 4 J″ g3.
- **Self-consistent:** the g and r are the bond averages of Katanin and Kampf, PRB 66, 100403 (2002), iterated to convergence, and ρ_s = m D/2.

Both are divided by their own nearest-neighbour value and multiplied by the Monte Carlo value (ρ_s = 0.1808 J, c = 1.6585 Ja, m = 0.3074, from arXiv:1011.6205 and arXiv:1505.02535).

## Test for a new program

`ed.txt` lists E/N, N[E(S^z = 1) − E(S^z = 0)] and the squared staggered moment for all sets and clusters. The nearest-neighbour energies −0.701780 (16) and −0.690808 (20) are those of Schulz, Ziman and Poilblanc, arXiv:cond-mat/9402061.

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
