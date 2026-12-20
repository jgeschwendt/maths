# maths

```stele
kind: system
purpose: open problems in mathematics probed by computation — Birch–Swinnerton-Dyer modelled, each figure computed, each number checked against published values; Yang–Mills and Hodge stated and surveyed
commands:
  check: mise run check
  docs: mise run docs
  lint: bunx oxlint
  test: bun test --coverage
```

The design and the write-up are the pages under `docs/` (GitHub Pages, https://jgeschwendt.github.io/maths/), the only prose source: `index.html` the cover, then `bsd.html`, `yang-mills.html` and `hodge.html`, one per problem.

| where                                                 | what                                                                                                                                                                                                                                                                        |
| ----------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `bsd/`                                                | the BSD model, one module per layer: `ec.ts` exact curve arithmetic and a_n by point counting over `allgens.txt` (three lines of Cremona's table, source in its header); `analytic.ts` L(s) by the smoothed sum, the AGM periods, ℘; `height.ts` canonical heights and the regulator; `heegner.ts` Heegner points at level 1 and conductor 5 with the class-group action; `family.ts` the family y² + y = x³ + x + t over `family.txt` (Cremona's lines for t = −5 … 5), and `dial.ts` its dial's browser module; `sister.ts` the function-field analogue, exact: y² + xy = x³ − t⁶ over F₅(t), its L-polynomial by fibre counts and two independent points; `model.ts` everything computed once; `draw*.ts` the SVG primitives; `figure-*.ts` one per computed figure; `hands.ts` the by-hand figure's browser module, which `figure-hands.ts` bundles into the page; `shadow.ts` likewise for the shadow-turning figure, over `learn/kolyvagin/shadow.tsv`, bundled by `figure-shadow.ts`; `page.ts` renders them into the page |
| `bsd/*.test.ts`                                       | the published-value checks — L-values, a_n, periods, heights, the Heegner landings, the trace relations, the non-cancelling weighted sum — that `docs/bsd.html` is current, that the four pages share one head, appbar, footer and script byte for byte, and that every link between them lands; 100 % line and function coverage or the gate fails (`bunfig.toml`)                                 |
| `probe/`                                              | the Rust probe: exact L-polynomials of E and 1250 quadratic twists, their BSD invariants and Yun–Zhang's predicted self-intersection (`bsd.rs`, `yz.rs`); `mise run docs` sweeps it into `bsd/twists.tsv`, which `bsd/twists.ts` reads and `figure-twists.ts` draws; gated by fmt, clippy and tests with no uncovered line |
| `learn/`                                              | teach a machine to look: predict where a curve's generators sit on its real torus from L-function data alone, rank 1 and rank 2, against four controls; Python pinned by mise, packages by uv, PARI (cypari2) for the arithmetic, numpy for the models; gated by ruff, mypy and pytest at 100 % lines and branches; `mise run learn` fetches Cremona's table and writes `learn/results.json` and `learn/positions.tsv`, which `figure-learn.ts` draws; `learn/kolyvagin/` computes Kolyvagin's classes from Heegner points of conductor ℓ on rank-2 curves, and `mise run kolyvagin` writes `learn/kolyvagin/classes.tsv`, which `figure-kolyvagin.ts` draws; `mise run rebuild` rebuilds E(Q) from those classes' shadows into `learn/kolyvagin/ladder.tsv`, which `figure-rebuild.ts` draws; `mise run size` bounds the search by the BSD regulator and returns a basis into `learn/kolyvagin/size.json` and `size.tsv`, which `figure-size.ts` draws, and sets the p-adic regulators beside it in `padic.json`; `mise run kato` sets the line of a generalised Kato class against every shadow to 10⁷, then against the replication fixed before its counts, in `learn/kolyvagin/kato.json`, which `figure-kato.ts` draws; `learn/mazurtate/` tests Mazur–Tate's leading term at prime level, modular symbols against the pairing's regulator, and `mise run mazur-tate` writes `learn/mazurtate/leading.json`, which `figure-mazur-tate.ts` draws; `mise run two-primes` tests it at two primes and reads the lines of E(Q)/p from the mixed coefficients into `learn/mazurtate/pairs.json`, which `figure-two-primes.ts` draws; `mise run darmon` tests Darmon's refined conjecture for Heegner points at two primes mod p against the cases `learn/mazurtate/registered.json` fixed in advance, into `learn/mazurtate/darmon.json`, which `figure-darmon.ts` draws |
| `docs/`                                               | `index.html`, the cover, and a page per problem; the head, appbar, footer and script are the same bytes in each, so a change to one is made in all four. On `bsd.html` each computed figure sits inline between `<!-- figure:<id> -->` and `<!-- /figure -->`, which `mise run docs` rewrites; `page.css` holds only what is these pages'                                                                                    |
| `LICENSE.md`, `LICENSE-CC-BY-4.0.txt`, `CITATION.cff` | code under MIT; writing, figures and data under CC BY 4.0; how to cite — kept verbatim, outside the formatter; `.zenodo.json` is the Zenodo record's metadata for each GitHub release, read before `CITATION.cff`, whose two-licence list Zenodo rejects                                                                                                                                                                 |

## Working here

- `mise run check` is the gate, and hk's pre-push and CI run it: the frozen install, format, lint, `tsc`, the probe's and `learn/`'s checks, the suite under coverage, `stele check`, `stele emit --check`. `hk install --mise` once per clone arms the hook.
- A change to a computed figure lands with `mise run docs`; the suite fails while the page is stale.
- Figures draw in `currentColor` and opacity only, so both themes of a page carry them.
- Literature before computation: sweep what is published (gigaresearch; ledgers in `~/.claude/research/bsd-*`) and enter every known result in its problem page's status table with its source before a probe computes anything. A probe targets only what the sweep found undone. (since 2026-11-26 · "If something was discovered we should know it. Not discover ourselves")

<!-- @stele -->

## Hazards (0 active)


## Map

| node  | kind      | purpose                                                                                                                                                                                              | unfold                                           |
| ----- | --------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------ |
| docs  | container | the site (GitHub Pages), the only prose source — `index.html` the cover; `bsd.html` BSD in computed figures, claim statuses, the open step; `yang-mills.html`, `hodge.html` the statement and status | `stele unfold docs` · or read `docs/AGENTS.md`   |
| learn | container | generators on the real torus from L-data; the lines Kolyvagin's and Kato's classes pick at rank 2, E(Q) from the shadows, its size from BSD; Mazur–Tate and Darmon leading terms; PARI, numpy, uv    | `stele unfold learn` · or read `learn/AGENTS.md` |
| probe | container | the Rust probe — exact L-polynomials of Ulmer's curve and its quadratic twists over F5(t), their BSD invariants and Yun–Zhang's self-intersection; `mise run docs` writes `bsd/twists.tsv`           | `stele unfold probe` · or read `probe/AGENTS.md` |

## Indexes

All invariants: `.stele/index/invariants.md` · all hazards: `.stele/index/hazards.md`

## Engine

`stele` CLI available → `stele root | unfold <id> | invariants --touching <path> | hazards | nodes --kind <k>`. MCP: `stele serve`.
No engine → everything above is complete; nested AGENTS.md files carry the detail (nearest file wins).
<!-- @end -->
