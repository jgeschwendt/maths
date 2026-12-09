import { type Win, dot, line, mapper, ring, svg, text } from './draw.ts';

/**
One row of `learn/kolyvagin/size.tsv`: the point m·P₁ + n·P₂ of E(Q) in the basis found, its canonical and naive heights, and the p of each chosen Kolyvagin class whose line it lies on
*/
type Site = Readonly<{
  curve: string;
  height: number;
  lines: string;
  m: number;
  n: number;
  naive: number;
}>;

/**
What the figure reads of one curve in `learn/kolyvagin/size.json`: the height matrix (ĥ(P₁), ⟨P₁, P₂⟩, ĥ(P₂)), the Hermite bound on the least vector, and the second search's bound on ĥ and on the naive height
*/
type Size = Readonly<{
  gram: readonly [number, number, number];
  hermite: number;
  second: Readonly<{ bound: number; height: number }>;
}>;

/**
The lattice's rows, header dropped
*/
const parseSites = (tsv: string): readonly Site[] =>
  tsv
    .trim()
    .split('\n')
    .slice(1)
    .map((row) => {
      const [curve, m, n, height, naive, lines] = row.split('\t', 6);
      return {
        curve,
        height: Number(height),
        lines,
        m: Number(m),
        n: Number(n),
        naive: Number(naive),
      };
    });

/**
The report as `learn/kolyvagin/size.py` writes it: an object keyed by curve
*/
const isSizes = (value: unknown): value is Readonly<Record<string, Size>> =>
  typeof value === 'object' && value !== null;

const read = (value: unknown): Readonly<Record<string, Size>> => {
  if (!isSizes(value)) {
    throw new TypeError('learn/kolyvagin/size.json is not an object');
  }
  return value;
};

const folder = new URL('../learn/kolyvagin/', import.meta.url);
const sites = parseSites(await Bun.file(new URL('size.tsv', folder)).text());
const sizes = read(await Bun.file(new URL('size.json', folder)).json());

/**
Where m·P₁ + n·P₂ sits when ĥ is the squared length: P₁ along the x-axis
*/
const place = (
  [a, b, c]: readonly [number, number, number],
  m: number,
  n: number,
): readonly [number, number] => [
  (a * m + b * n) / Math.sqrt(a),
  n * Math.sqrt((a * c - b * b) / a),
];

/**
One curve's lattice: the dashed circle holds its least vector, the solid one a basis; a full dot is a point the search to that circle's naive height lists, a hollow one lies beyond it, and a digit is the p of a shadow line through the point
*/
const panel = (px0: number, curve: string): string => {
  const size = sizes[curve];
  const mine = sites.filter((s) => s.curve === curve);
  const reach = 1.05 * Math.sqrt(Math.max(...mine.map((s) => s.height)));
  const w: Win = {
    px0,
    px1: px0 + 160,
    py0: 44,
    py1: 204,
    x0: -reach,
    x1: reach,
    y0: -reach,
    y1: reach,
  };
  const map = mapper(w);
  const at = (m: number, n: number): readonly [number, number] => {
    const [x, y] = place(size.gram, m, n);
    return [map.px(x), map.py(y)];
  };
  const [ox, oy] = at(0, 0);
  const circle = (bound: number, extra: string): string =>
    ring(ox, oy, (Math.sqrt(bound) / reach) * 80, '', ` fill='none' stroke='currentColor'${extra}`);
  const points = mine.flatMap((s) =>
    [1, -1].map((sign) => {
      const [x, y] = at(sign * s.m, sign * s.n);
      const mark =
        s.naive <= size.second.height
          ? dot(x, y, 2.4)
          : ring(x, y, 2, '', " fill='none' stroke='currentColor' opacity='.45'");
      return s.lines === '-'
        ? mark
        : `${mark}<g style='font-size:7px' opacity='.8'>${text(x + 3.5, y - 2.5, s.lines.replaceAll(' ', '·'))}</g>`;
    }),
  );
  const arrows = [
    [1, 0, 'P₁'],
    [0, 1, 'P₂'],
  ].map(([m, n, name]) => {
    const [x, y] = at(Number(m), Number(n));
    return `${line([ox, oy], [x, y], " stroke='currentColor' stroke-width='1.2'")}<g style='font-size:8px'>${text(x - 4, y + 10, String(name), '', 'end')}</g>`;
  });
  return [
    text(px0 + 80, 36, `${curve} · naive height ≤ ${size.second.height}`, '', 'middle'),
    circle(size.hermite, " stroke-dasharray='3 3' opacity='.6'"),
    circle(size.second.bound, " opacity='.6'"),
    ...arrows,
    ...points,
  ].join('');
};

/**
Two curves side by side: the regulator's circles on the lattice the search returns, the shadows' lines marked on it
*/
const size = (curves: readonly [string, string] = ['389a1', '563a1']): string =>
  svg(
    `the Mordell–Weil lattice of ${curves.join(' and ')} drawn with the canonical height as squared length: the circles the BSD regulator gives hold a basis, and digits mark the points on the line of a Kolyvagin shadow`,
    230,
    [
      text(200, 16, 'E(Q), ĥ as squared length · ● listed · ○ beyond the search', '', 'middle'),
      panel(30, curves[0]),
      panel(210, curves[1]),
      text(
        200,
        222,
        'dashed: least vector · solid: a basis · digit: p of a shadow line',
        '',
        'middle',
      ),
    ].join(''),
  );

export { parseSites, place, read, size };
