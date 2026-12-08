import { type Win, dot, line, mapper, ring, svg, text } from './draw.ts';

/**
One test curve's coordinate as `learn/` wrote it: the position the model guessed, and the true one nearest it
*/
type Guess = Readonly<{
  coordinate: number;
  guess: number;
  model: string;
  rank: number;
  truth: number;
}>;

/**
A score on R/Z: the mean distance to the nearest equivalent answer, and the share within 0.05
*/
type Score = Readonly<{ mean: number; se: number; within: number }>;

/**
`learn/results.json`, the scores of the last `mise run learn`
*/
type Results = Readonly<
  Record<'rank1' | 'rank2', Readonly<{ scores: Readonly<Record<string, Score>> }>>
>;

const folder = new URL('../learn/', import.meta.url);

/**
The rows of `learn/positions.tsv`, header dropped
*/
const parse = (tsv: string): readonly Guess[] =>
  tsv
    .trim()
    .split('\n')
    .slice(1)
    .map((row) => {
      const [rank, model, , coordinate, truth, guess] = row.split('\t', 6);
      return {
        coordinate: Number(coordinate),
        guess: Number(guess),
        model,
        rank: Number(rank),
        truth: Number(truth),
      };
    });

/**
The summary as `learn/run.py` writes it: both ranks present, each with its scores
*/
const isResults = (value: unknown): value is Results =>
  typeof value === 'object' && value !== null && 'rank1' in value && 'rank2' in value;

const read = (value: unknown): Results => {
  if (!isResults(value)) {
    throw new TypeError('learn/results.json lacks rank1 or rank2');
  }
  return value;
};

const guesses = parse(await Bun.file(new URL('positions.tsv', folder)).text());
const results = read(await Bun.file(new URL('results.json', folder)).json());

/**
The scores the figure names, in the order it names them
*/
const named = [
  ['mlp', 'network'],
  ['shuffled', 'shuffled labels'],
  ['constant', 'best constant'],
  ['mlp-leak', 'log N, torsion only'],
  ['chance', 'uniform guess'],
] as const;

/**
One panel: true position across, guess up, both on R/Z; the diagonal is a perfect guess, the band within 0.05
*/
const panel = (px0: number, py0: number, rank: number, model: string, title: string): string => {
  const win: Win = { px0, px1: px0 + 150, py0, py1: py0 + 150, x0: 0, x1: 1, y0: 0, y1: 1 };
  const m = mapper(win);
  const marks = guesses
    .filter((g) => g.rank === rank && g.model === model)
    .map((g) =>
      g.coordinate === 0
        ? dot(m.px(g.truth), m.py(g.guess), 1.6)
        : ring(m.px(g.truth), m.py(g.guess), 2, '', " fill='none' stroke='currentColor'"),
    );
  const band = `<path d='M${px0} ${py0 + 150}L${px0 + 7.5} ${py0 + 150}L${px0 + 150} ${py0 + 7.5}L${px0 + 150} ${py0}L${px0 + 142.5} ${py0}L${px0} ${py0 + 142.5}Z' fill='currentColor' fill-opacity='.08'/>`;
  return [
    band,
    `<rect x='${px0}' y='${py0}' width='150' height='150' fill='none' stroke='currentColor' stroke-opacity='.35'/>`,
    line(
      [px0, py0 + 150],
      [px0 + 150, py0],
      " stroke='currentColor' stroke-opacity='.35' stroke-dasharray='3 3'",
    ),
    `<g opacity='.65'>${marks.join('')}</g>`,
    text(px0 + 75, py0 - 6, title, '', 'middle'),
  ].join('');
};

/**
Each named score of one rank as a line: mean distance and the share within 0.05
*/
const scores = (rank: 1 | 2, x: number): string =>
  named
    .map(([key, name], k) => {
      const s = results[`rank${rank}`].scores[key];
      return text(
        x,
        420 + k * 14,
        `${name}: ${s.mean.toFixed(3)} · ${(100 * s.within).toFixed(1)} %`,
      );
    })
    .join('');

/**
Where the generators sit on the real torus, true against guessed, for held-out curves of rank 1 and rank 2: the network trained on L-side data above, the same network trained on shuffled labels below, and every score
*/
const learn = (): string =>
  svg(
    'true against guessed positions of generators on the real torus for held-out curves of rank 1 and rank 2, with a control trained on shuffled labels',
    500,
    [
      text(105, 16, 'rank 1: t(P)', '', 'middle'),
      text(295, 16, 'rank 2: t(P) •, t(Q) ○', '', 'middle'),
      panel(30, 40, 1, 'mlp', 'network'),
      panel(220, 40, 2, 'mlp', 'network'),
      panel(30, 230, 1, 'shuffled', 'control: shuffled labels'),
      panel(220, 230, 2, 'shuffled', 'control: shuffled labels'),
      text(105, 396, 'true position →, guess ↑', '', 'middle'),
      text(295, 396, 'mean distance · share within 0.05', '', 'middle'),
      scores(1, 30),
      scores(2, 220),
    ].join(''),
  );

export { learn, parse, read };
