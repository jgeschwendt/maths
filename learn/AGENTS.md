# learn

```stele
kind: container
purpose: teach a machine to look — predict where a curve's generators sit on its real torus from L-function data alone; PARI and numpy under mise and uv; `mise run learn` writes the summary
commands:
  check: mise run check
  learn: mise run learn
```

| where                       | what                                                                                                                                                                                                 |
| --------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `learn/cremona.py`          | Cremona's allgens lines parsed (generators first, then torsion, `[X:Y:Z]` = (X/Z, Y/Z)); families joined by isogeny class and shared j-invariant; one family in five held out by hash             |
| `learn/torus.py`            | the position convention z = t·ω1 + c·ω2/2; Carlson's elliptic log as an independent check of PARI's; torsion orbits; Lagrange–Gauss reduction and every equally reduced basis at rank 2            |
| `learn/curve.py`            | one curve by PARI: a_p/(2√p), log N, root number, torsion order, real period, lattice shape; the stated target and its orbit                                                                        |
| `learn/circle.py`           | scores on R/Z against the nearest orbit member, chance per curve, the best constant guess                                                                                                         |
| `learn/model.py`            | ridge regression by alternating assignment, and a two-layer MLP trained by Adam, both on the min-over-orbit loss                                                                                    |
| `learn/run.py`              | the experiment and its four controls; samples cached per allgens file beside the data, so a stopped run resumes                                                                                   |
| `learn/fetch.sh`            | the allgens download into `~/.cache/maths/ecdata`, outside git                                                                                                                                      |
| `results.json`, `positions.tsv` | the committed summary of the last `mise run learn`; `bsd/figure-learn.ts` draws `positions.tsv` and the scores into `docs/bsd.html`                                                             |
| `tests/`                    | the gate's checks on `tests/allgens.txt`, lines of Cremona's table: 100 % lines and branches or `mise run check` fails                                                                          |

## Working here

- Inputs never touch the generators, the regulator or the BSD value of Sha; a new input says in `curve.py` why it is on the L-side.
- The split is by family (isogeny class joined with every class sharing a j-invariant), never by curve.
- `mise run learn` loads the machine (PARI over every class to conductor 100 000, then training) and runs under `run-loaded`, which lowers its priority and stops it at 30 minutes; run it again and it resumes from the per-file caches. After it, `mise run docs` redraws the page.

<!-- @stele --><!-- @end -->
