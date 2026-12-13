# learn

```stele
kind: container
purpose: generators on the real torus from L-data; the lines Kolyvagin's and Kato's classes pick at rank 2, E(Q) from the shadows, its size from BSD; Mazur–Tate and Darmon leading terms; PARI, numpy, uv
commands:
  check: mise run check
  darmon: mise run darmon
  kato: mise run kato
  kolyvagin: mise run kolyvagin
  learn: mise run learn
  mazur-tate: mise run mazur-tate
  rebuild: mise run rebuild
  size: mise run size
  two-primes: mise run two-primes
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
| `kolyvagin/forms.py`        | binary quadratic forms: reduction, class representatives, the Heegner forms of conductor ℓ on X0(N), one per class                                                                                   |
| `kolyvagin/fp.py`           | linear algebra over F_p by enumeration: solutions, kernels, lines normalised to a:b                                                                                                                  |
| `kolyvagin/heegner.py`      | Heegner points of conductor ℓ numerically, K_ℓ recognised exactly, σ of order ℓ + 1, the derived class read off at split primes; the local kernel on E(Q)/p and the twist generator's test at ℓ       |
| `kolyvagin/shadow.py`       | 389a1's predicted line, the kernel of E(Q)/p → E(F_ℓ²)/p, at every Kolyvagin prime below 2000 for p = 3 and 5; `mise run kolyvagin` writes `kolyvagin/shadow.tsv`, which `bsd/shadow.ts` draws          |
| `kolyvagin/sieve.py`        | shadows as sieve conditions: E(F_q) walked and labelled by φ_q, the x mod q a class's coset or line allows, the standard sieve, and a CRT search by naive height ≤ h on x = a/s² |
| `kolyvagin/rebuild.py`      | rebuild E(Q) from shadows alone: the derived points at split primes (`shadows.tsv`), blind against standard against conditioned search per height (`ladder.tsv`), a basis from the conditioned points and the BSD regulator (`rebuild.json`); `mise run rebuild`, which `bsd/figure-rebuild.ts` draws; Cremona's generators only judge, their naive heights in `generators.tsv` |
| `kolyvagin/size.py`         | give the shadows a size: R·\|Sha\| from L″(1), the Cremona–Prickett–Siksek bound on naive minus canonical height, every rational point to the naive height those two fix, and the reduced basis among them (`size.json`); the lattice in that basis with the shadows' lines marked (`size.tsv`); `mise run size`, which `bsd/figure-size.ts` draws; Cremona's generators only judge |
| `kolyvagin/padic.py`        | the p-adic regulators p-adic BSD predicts from `ellpadicbsd`, at good ordinary p, against pairs of points on the basis `size.py` finds: the height matrix moves with the basis, its determinant reads the index (`padic.json`); `mise run size` |
| `kolyvagin/kato.py`         | the line of Darmon–Rotger's generalised Kato class on 389a1, (log_p Q, −log_p P) by Castella–Hsieh's Cor. 5.1, at p = 5, 7, 11, 13, log_p two ways; every shadow at the ℓ ≤ 10⁷ with p \| ℓ + 1 and p \| a_ℓ counted by line against it; the replication its docstring fixes, on 389a1 to 10⁸ and at 17 ≤ p ≤ 47 and on 433a1, 563a1, 571b1, Stouffer-combined; Chebotarev in the largest 5-Kummer group against the primes to 10⁶ (`kato.json`); `mise run kato`, which `bsd/figure-kato.ts` draws |
| `kolyvagin/stein.py`        | Stein's published classes (2011 preprint, Tables 8.2–8.4) as printed                                                                                                                               |
| `kolyvagin/run.py`          | the experiment: every Kolyvagin prime to a bound on the rank-2 curves in `CURVES`, cached per (curve, D, ℓ) in `~/.cache/maths/kolyvagin`; `mise run kolyvagin` writes `kolyvagin/classes.tsv`, `stein.tsv`, `summary.json`, which `bsd/figure-kolyvagin.ts` draws |
| `mazurtate/darmon.py`       | Darmon's refined conjecture for Heegner points (Invent. Math. 1992, Conj. 2.3) at S = ℓ₁ℓ₂ mod p: the class side one prime at a time on the degree-p layer of K_ℓ, Gross's norm relation assumed, against the pairing side by Portillo-Bobadilla's cross-ratio; every case, rule and chance estimate read from `registered.json`, written before any case was computed; each leg a child with the class side under the registered CPU cap, cached per (curve, D, p, ℓ, π) in `~/.cache/maths/darmon` (`darmon.json`); `mise run darmon`, which `bsd/figure-darmon.ts` draws |
| `mazurtate/leading.py`      | Mazur–Tate's refined conjecture at prime level ℓ ∤ N, its own package since it shares no machinery with Heegner points or shadows: Θ_ℓ's class in I^r/I^{r+1} from PARI's modular symbols against (−1)^{r+1}·j·det of the pairing by Portillo-Bobadilla's (18); the symbols' normalisation and the pairing's checks (`leading.json`); `mise run mazur-tate`, which `bsd/figure-mazur-tate.ts` draws |
| `mazurtate/pairs.py`        | the same at S = ℓ₁ℓ₂ on five rank-2 curves, Tamagawa product and torsion included: Θ_S's mixed coefficient in I²/I³ against u·[det(Φ₁ + Φ₂) − det Φ₁ − det Φ₂], Φ_ℓ = ⟨x, c·N·y⟩, u = Ш/(c·T²) fixed in advance; the symbols from a table of Manin symbols, all a at once in numpy; the lemma on Φ_ℓ mod p; the lines ker(E(Q)/p → E(F_ℓ)/p) on 389a1 against the mixed coefficients mod p (`pairs.json`); `mise run two-primes`, which `bsd/figure-two-primes.ts` draws |
| `results.json`, `positions.tsv` | the committed summary of the last `mise run learn`; `bsd/figure-learn.ts` draws `positions.tsv` and the scores into `docs/bsd.html`                                                             |
| `tests/`                    | the gate's checks on `tests/allgens.txt`, lines of Cremona's table: 100 % lines and branches or `mise run check` fails                                                                          |

## Working here

- Inputs never touch the generators, the regulator or the BSD value of Sha; a new input says in `curve.py` why it is on the L-side.
- The split is by family (isogeny class joined with every class sharing a j-invariant), never by curve.
- `mise run kolyvagin` loads the machine too, under `run-loaded` at 30 minutes a slot; run it again and it resumes from the per-case JSON. `mise run rebuild` does the same with its own cache, `~/.cache/maths/kolyvagin/shadow`.
- `mise run learn` loads the machine (PARI over every class to conductor 100 000, then training) and runs under `run-loaded`, which lowers its priority and stops it at 30 minutes; run it again and it resumes from the per-file caches. After it, `mise run docs` redraws the page.

<!-- @stele --><!-- @end -->
