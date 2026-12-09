import { line, svg, text } from './draw.ts';

/**
One curve of `learn/mazurtate/leading.json`: a row per prime ℓ, [ℓ, n, the class of Θ_ℓ, (−1)^{r+1}·j·det, j]
*/
type Run = Readonly<{
  bound: number;
  levels: number;
  match: number;
  rows: readonly (readonly [number, number, number, number, number])[];
}>;

/**
The report as `learn/mazurtate/leading.py` writes it: an object keyed by curve
*/
type Report = Readonly<{ curves: Readonly<Record<string, Run>> }>;

const isReport = (value: unknown): value is Report =>
  typeof value === 'object' && value !== null && 'curves' in value;

const read = (value: unknown): Report => {
  if (!isReport(value)) {
    throw new TypeError('learn/mazurtate/leading.json lacks curves');
  }
  return value;
};

const report = read(
  await Bun.file(new URL('../learn/mazurtate/leading.json', import.meta.url)).json(),
);

/**
389a1 at every ℓ: across, the class of Θ_ℓ from modular symbols over n; up, the pairing's (−1)^{r+1}·j·det over n. A dot per ℓ, on the diagonal where the two agree; hollow, 433a1's pairing at the same ℓ set against 389a1's Θ_ℓ, the control that agreement is not built in
*/
const mazurTate = (): string => {
  const { bound, levels, match, rows } = report.curves['389a1'];
  const other = new Map(report.curves['433a1'].rows.map((r) => [r[0], r[3]]));
  const [x0, x1, y0, y1] = [96, 316, 40, 260];
  const px = (v: number): number => x0 + (x1 - x0) * v;
  const py = (v: number): number => y1 - (y1 - y0) * v;
  const dot = (x: number, y: number, extra: string): string =>
    `<circle cx='${px(x).toFixed(1)}' cy='${py(y).toFixed(1)}' r='2.2'${extra}/>`;
  const control = rows
    .filter(([ell]) => other.has(ell))
    .map(([ell, n, analytic]) =>
      dot(
        analytic / n,
        (other.get(ell) ?? 0) / n,
        " fill='none' stroke='currentColor' opacity='.35'",
      ),
    );
  const agree = rows.map(([, n, analytic, algebraic]) =>
    dot(analytic / n, algebraic / n, " fill='currentColor' opacity='.75'"),
  );
  const ticks = [0, 0.5, 1].map((v) =>
    [
      line([px(v), y1], [px(v), y1 + 3], " stroke='currentColor'"),
      line([x0 - 3, py(v)], [x0, py(v)], " stroke='currentColor'"),
      `<g style='font-size:9px'>${text(px(v), y1 + 14, ['0', '½', '1'][2 * v], '', 'middle')}${text(x0 - 6, py(v) + 3, ['0', '½', '1'][2 * v], '', 'end')}</g>`,
    ].join(''),
  );
  return svg(
    `389a1 at the ${levels} primes ℓ below ${bound}: the class of the Mazur–Tate element from modular symbols against the regulator of the Mazur–Tate pairing, both as fractions of n = (ℓ − 1)/2; ${match} of ${levels} dots lie on the diagonal, and 433a1's pairing at the same primes, drawn hollow, scatters`,
    312,
    [
      text(
        200,
        16,
        `389a1 · ${levels} primes ℓ &lt; ${bound} · ${match} on the diagonal`,
        '',
        'middle',
      ),
      line([x0, y1], [x1, y1], " stroke='currentColor' stroke-opacity='.5'"),
      line([x0, y0], [x0, y1], " stroke='currentColor' stroke-opacity='.5'"),
      line([x0, y1], [x1, y0], " stroke='currentColor' stroke-dasharray='4 3' opacity='.4'"),
      ...ticks,
      ...control,
      ...agree,
      text(px(0.5), y1 + 30, 'modular symbols: class of Θ / n', '', 'middle'),
      `<g transform='rotate(-90 ${x0 - 22} ${(y0 + y1) / 2})'>${text(x0 - 22, (y0 + y1) / 2, 'pairing: ±j·det / n', '', 'middle')}</g>`,
      `<g style='font-size:9px' opacity='.75'>${text(200, y1 + 46, 'dot: 389a1 · hollow: 433a1’s pairing against 389a1’s Θ', '', 'middle')}</g>`,
    ].join(''),
  );
};

export { mazurTate, read };
