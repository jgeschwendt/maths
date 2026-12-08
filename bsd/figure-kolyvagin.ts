import { svg, text } from './draw.ts';

/**
One row of `learn/kolyvagin/classes.tsv`: the line the derived class spans in E(Q)/p ('0' for a zero class, '?' when the primes used left it undetermined) and the line the localisation at ℓ predicts
*/
type Case = Readonly<{ found: string; p: number; predicted: string }>;

/**
The rows of `classes.tsv`, header dropped
*/
const parse = (tsv: string): readonly Case[] =>
  tsv
    .trim()
    .split('\n')
    .slice(1)
    .map((row) => {
      const cells = row.split('\t', 9);
      return { found: cells[5], p: Number(cells[3]), predicted: cells[8] };
    });

const cases = parse(
  await Bun.file(new URL('../learn/kolyvagin/classes.tsv', import.meta.url)).text(),
);

/**
The answers on one axis for p: the zero class, then the p + 1 lines of F_p², each a:b with its first nonzero coordinate 1; '?' last when some class was left undetermined
*/
const axis = (p: number, hasUndetermined: boolean): readonly string[] => [
  '0',
  '0:1',
  ...Array.from({ length: p }, (_, b) => `1:${b}`),
  ...(hasUndetermined ? ['?'] : []),
];

const cell = 15;

/**
One p: predicted across, found down, each case counted in its cell; the diagonal is agreement, shaded, and a count off it is a mismatch, boxed
*/
const panel = (x0: number, y0: number, p: number): string => {
  const mine = cases.filter((c) => c.p === p);
  const across = axis(p, false);
  const down = axis(
    p,
    mine.some((c) => c.found === '?'),
  );
  const body = down.flatMap((found, i) =>
    across.flatMap((predicted, j) => {
      const n = mine.filter((c) => c.found === found && c.predicted === predicted).length;
      const [x, y] = [x0 + j * cell, y0 + i * cell];
      const shade =
        found === predicted
          ? `<rect x='${x}' y='${y}' width='${cell}' height='${cell}' fill='currentColor' fill-opacity='.1'/>`
          : '';
      const box =
        found !== predicted && n > 0
          ? `<rect x='${x + 1}' y='${y + 1}' width='${cell - 2}' height='${cell - 2}' fill='none' stroke='currentColor' stroke-width='1.5'/>`
          : '';
      return [
        shade,
        box,
        n > 0 ? text(x + cell / 2, y + cell / 2 + 3.5, String(n), '', 'middle') : '',
      ];
    }),
  );
  return [
    text(x0 + (across.length * cell) / 2, y0 - 20, `p = ${p}: ${mine.length}`, '', 'middle'),
    `<g style='font-size:9px' opacity='.7'>${[
      ...across.map((a, j) => text(x0 + j * cell + cell / 2, y0 - 4, a, '', 'middle')),
      ...down.map((d, i) => text(x0 - 3, y0 + i * cell + cell / 2 + 3, d, '', 'end')),
    ].join('')}</g>`,
    `<rect x='${x0}' y='${y0}' width='${across.length * cell}' height='${down.length * cell}' fill='none' stroke='currentColor' stroke-opacity='.35'/>`,
    `<g style='font-size:10px'>${body.join('')}</g>`,
  ].join('');
};

/**
Kolyvagin's classes computed from Heegner points, by p: the line each predicts (across) against the line each derived class spans (down), with every mismatch boxed
*/
const kolyvagin = (): string => {
  const ps = [...new Set(cases.map((c) => c.p))].toSorted((a, b) => a - b);
  const x0 = ps.map((_, k) => 30 + ps.slice(0, k).reduce((x, p) => x + (p + 2) * cell + 30, 0));
  return svg(
    'the derived Kolyvagin classes on rank-2 curves: for each p, the predicted line against the line found, with mismatches boxed',
    100 + (Math.max(...ps) + 3) * cell,
    [
      text(200, 16, 'predicted line →, found line ↓, in E(Q)/p', '', 'middle'),
      text(200, 31, 'shaded: agreement · boxed: a mismatch', '', 'middle'),
      ...ps.map((p, k) => panel(x0[k], 86, p)),
    ].join(''),
  );
};

export { axis, kolyvagin, parse };
