import { biggerWorld } from './figure-bigger-world.ts';
import { clue } from './figure-clue.ts';
import { darmon, darmonTable } from './figure-darmon.ts';
import { derivative } from './figure-derivative.ts';
import { familyDial } from './figure-family.ts';
import { graphs } from './figure-graphs.ts';
import { hands } from './figure-hands.ts';
import { kato } from './figure-kato.ts';
import { kolyvagin } from './figure-kolyvagin.ts';
import { learn } from './figure-learn.ts';
import { machineRank1 } from './figure-machine-rank1.ts';
import { machineRank2 } from './figure-machine-rank2.ts';
import { mazurTate } from './figure-mazur-tate.ts';
import { measures } from './figure-measures.ts';
import { pointsRank0 } from './figure-points-rank0.ts';
import { pointsRank1 } from './figure-points-rank1.ts';
import { pointsRank2 } from './figure-points-rank2.ts';
import { rebuild } from './figure-rebuild.ts';
import { shadow } from './figure-shadow.ts';
import { sisterWorld } from './figure-sister.ts';
import { size } from './figure-size.ts';
import { twists } from './figure-twists.ts';
import { twoPrimes } from './figure-two-primes.ts';

/**
Every computed figure by the id of its markers in docs/bsd.html
*/
const figures: Readonly<Record<string, () => string>> = {
  'bigger-world': biggerWorld,
  clue,
  darmon,
  'darmon-table': darmonTable,
  derivative,
  'family': familyDial,
  graphs,
  hands,
  kato,
  kolyvagin,
  learn,
  'machine-rank1': machineRank1,
  'machine-rank2': machineRank2,
  'mazur-tate': mazurTate,
  measures,
  'points-rank0': pointsRank0,
  'points-rank1': pointsRank1,
  'points-rank2': pointsRank2,
  rebuild,
  shadow,
  'sister-world': sisterWorld,
  size,
  twists,
  'two-primes': twoPrimes,
};

/**
The page with each `<!-- figure:id -->…<!-- /figure -->` span re-rendered
*/
const render = (html: string): string =>
  html.replaceAll(
    /<!-- figure:(?<id>[\w-]+) -->[\s\S]*?<!-- \/figure -->/gu,
    (_, id: string) => `<!-- figure:${id} -->${figures[id]()}<!-- /figure -->`,
  );

/**
docs/bsd.html; `mise run docs` writes `render` of it back
*/
const page = new URL('../docs/bsd.html', import.meta.url);

export { figures, page, render };
