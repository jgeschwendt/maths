import { type Win, dot, line, mapper, pathD, svg, text } from './draw.ts';

/**
One row of `learn/kolyvagin/ladder.tsv`: at naive height ≤ h, the blind grid and the abscissas each sieve keeps
*/
type Rung = Readonly<{
  blind: number;
  coset: number;
  curve: string;
  h: number;
  joint: number;
  line: number;
  points: number;
  standard: number;
}>;

/**
One row of `learn/kolyvagin/generators.tsv`: the naive height of a generator in Cremona's table
*/
type Mark = Readonly<{ curve: string; h: number }>;

const rowsOf = (tsv: string): readonly (readonly string[])[] =>
  tsv
    .trim()
    .split('\n')
    .slice(1)
    .map((r) => r.split('\t', 8));

/**
The ladder's rows, header dropped
*/
const parseLadder = (tsv: string): readonly Rung[] =>
  rowsOf(tsv).map(([curve, h, blind, standard, lineCount, coset, joint, points]) => ({
    blind: Number(blind),
    coset: Number(coset),
    curve,
    h: Number(h),
    joint: Number(joint),
    line: Number(lineCount),
    points: Number(points),
    standard: Number(standard),
  }));

/**
The generators' rows, header dropped
*/
const parseMarks = (tsv: string): readonly Mark[] =>
  rowsOf(tsv).map(([curve, h]) => ({ curve, h: Number(h) }));

const read = async (name: string): Promise<string> =>
  Bun.file(new URL(`../learn/kolyvagin/${name}`, import.meta.url)).text();
const rungs = parseLadder(await read('ladder.tsv'));
const marks = parseMarks(await read('generators.tsv'));

const log = Math.log10;

/**
An exponent in superscript digits
*/
const sup = (n: number): string =>
  Array.from(String(n), (c) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(c)] ?? '⁻').join('');

/**
Where (h, v) falls on log-log axes, a value under the window's floor on it
*/
const at = (w: Win, h: number, v: number): readonly [number, number] => {
  const m = mapper(w);
  return [m.px(log(h)), m.py(Math.max(log(v), w.y0))];
};

/**
Log-log axes over height: decades on both, labelled
*/
const axes = (w: Win): string => {
  const m = mapper(w);
  const xs = Array.from({ length: w.x1 - w.x0 + 1 }, (_, k) => w.x0 + k);
  const ys = Array.from({ length: w.y1 - w.y0 + 1 }, (_, k) => w.y0 + k);
  const ticks = [
    ...xs.map((x) => text(m.px(x), w.py1 + 11, `10${sup(x)}`, '', 'middle')),
    ...ys.map((y) => text(w.px0 - 3, m.py(y) + 3, `10${sup(y)}`, '', 'end')),
  ];
  return [
    line([w.px0, w.py1], [w.px1, w.py1], " stroke='currentColor' opacity='.4'"),
    line([w.px0, w.py0], [w.px0, w.py1], " stroke='currentColor' opacity='.4'"),
    `<g style='font-size:9px' opacity='.7'>${ticks.join('')}</g>`,
    text((w.px0 + w.px1) / 2, w.py1 + 24, 'height bound h', '', 'middle'),
  ].join('');
};

/**
▼ over each generator's naive height on `curve`, a faint rule down to the axis
*/
const generators = (w: Win, curve: string): string =>
  marks
    .filter((g) => g.curve === curve)
    .map((g) => {
      const [x] = at(w, g.h, 1);
      const rule = line([x, w.py0 + 4], [x, w.py1], " stroke='currentColor' opacity='.25'");
      return `${rule}<g style='font-size:8px'>${text(x, w.py0 + 3, '▼', '', 'middle')}</g>`;
    })
    .join('');

/**
The searches drawn, each with its stroke and how far its name sits above its last point
*/
const kinds = [
  ['blind', " stroke-dasharray='3 3' opacity='.5'", 3],
  ['standard', " opacity='.5'", -2],
  ['line', " stroke-width='1.5'", 8],
  ['joint', " stroke-width='2.5'", 3],
] as const;

/**
One curve: the candidates a search must test at each height bound, the blind grid, the standard sieve at the shadows' primes, any one class's line, and every class's coset at once; small dots, the rational points there are; ▼ a true generator's height
*/
const panel = (w: Win, curve: string): string => {
  const mine = rungs.filter((r) => r.curve === curve);
  const drawn = kinds.map(([k, style, dy]) => {
    const px = mine.map((row) => at(w, row.h, row[k]));
    const [x, y] = px.at(-1) ?? [w.px0, w.py1];
    return [
      px.length > 0 ? `<path d='${pathD(px)}' fill='none' stroke='currentColor'${style}/>` : '',
      `<g style='font-size:9px'>${text(x + 3, y + dy, k)}</g>`,
    ].join('');
  });
  const exist = mine.map((row) => dot(...at(w, row.h, row.points), 1.8));
  return [
    text((w.px0 + w.px1) / 2, 31, curve, '', 'middle'),
    axes(w),
    generators(w, curve),
    ...drawn,
    `<g opacity='.6'>${exist.join('')}</g>`,
  ].join('');
};

/**
Two curves side by side: one with a class at each of p = 2, 3, 5, one with a single class at p = 2
*/
const rebuild = (curves: readonly [string, string] = ['389a1', '571b1']): string =>
  svg(
    `rebuilding the Mordell–Weil group from Kolyvagin shadows: candidates kept per height bound on ${curves.join(' and ')}, blind, by the standard sieve, and by the shadows`,
    260,
    [
      text(200, 16, 'candidates x = a/s², max(|a|, s²) ≤ h · ● points · ▼ generator', '', 'middle'),
      panel({ px0: 40, px1: 165, py0: 58, py1: 228, x0: 0, x1: 4, y0: 0, y1: 7 }, curves[0]),
      panel({ px0: 235, px1: 360, py0: 58, py1: 228, x0: 0, x1: 4, y0: 0, y1: 7 }, curves[1]),
    ].join(''),
  );

export { parseLadder, parseMarks, rebuild, sup };
