import { line, svg, text } from './draw.ts';

/**
One window of `learn/kolyvagin/kato.json` at one p: the shadows counted by line, Q first and then P + bQ for b = 0 … p − 1, and the count each line would get at 1/(p + 1)
*/
type Census = Readonly<{
  counts: readonly number[];
  expected: number;
  lines: number;
  window: readonly [number, number];
}>;

/**
What the figure reads of one p: κ's line as a:b on (P, Q), and the census windows
*/
type Prime = Readonly<{ census: readonly Census[]; kappa: string }>;

/**
The report as `learn/kolyvagin/kato.py` writes it: an object keyed by p
*/
const isKato = (value: unknown): value is Readonly<{ p: Readonly<Record<string, Prime>> }> =>
  typeof value === 'object' && value !== null && 'p' in value;

const read = (value: unknown): Readonly<{ p: Readonly<Record<string, Prime>> }> => {
  if (!isKato(value)) {
    throw new TypeError('learn/kolyvagin/kato.json lacks p');
  }
  return value;
};

const report = read(
  await Bun.file(new URL('../learn/kolyvagin/kato.json', import.meta.url)).json(),
);

/**
The bar of a line a:b: Q is 0:1 and comes first, P + bQ is 1:b and comes at b + 1
*/
const slot = (ab: string): number => {
  const [a, b] = ab.split(':', 2);
  return a === '0' ? 0 : Number(b) + 1;
};

/**
The shadows at p = 11 counted by line in the first census window: a bar per line, the level 1/12 of them would give dashed, κ's line solid and named
*/
const kato = (): string => {
  const p = 11;
  const { census, kappa } = report.p[String(p)];
  const [{ counts, expected, lines, window }] = census;
  const top = 10 * Math.ceil((1.15 * Math.max(...counts)) / 10);
  const [x0, x1, y0, y1] = [44, 384, 40, 196];
  const step = (x1 - x0) / counts.length;
  const py = (v: number): number => y1 - ((y1 - y0) * v) / top;
  const k = slot(kappa);
  const bars = counts.map((c, i) => {
    const x = x0 + i * step + step * 0.18;
    const isKappa = i === k;
    return [
      `<rect x='${x.toFixed(1)}' y='${py(c).toFixed(1)}' width='${(step * 0.64).toFixed(1)}' height='${(y1 - py(c)).toFixed(1)}' fill='currentColor' opacity='${isKappa ? '.85' : '.3'}'/>`,
      text(x + step * 0.32, y1 + 13, i === 0 ? 'Q' : String(i - 1), '', 'middle'),
      `<g style='font-size:8px' opacity='.75'>${text(x + step * 0.32, y1 + 25, String(c), '', 'middle')}</g>`,
    ].join('');
  });
  const kx = x0 + (k + 0.5) * step;
  const ticks = [0, expected, top].map(
    (v) =>
      `${line([x0 - 3, py(v)], [x0, py(v)], " stroke='currentColor'")}<g style='font-size:8px'>${text(x0 - 5, py(v) + 3, String(v), '', 'end')}</g>`,
  );
  return svg(
    `the Kolyvagin shadows of 389a1 at p = ${p}: for each of the ${counts.length} lines of E(Q)/${p}, how many of the ${lines} primes ℓ below ${window[1]} with ${p} dividing ℓ + 1 and a_ℓ have that line as their shadow; all bars sit near the level of 1 in ${counts.length}, the line of the Kato class among them`,
    250,
    [
      text(
        200,
        16,
        `389a1 · shadows at p = ${p} by line · ℓ ≤ ${window[1] / 1e6}·10⁶ · ${lines} lines`,
        '',
        'middle',
      ),
      line([x0, y1], [x1, y1], " stroke='currentColor' stroke-opacity='.5'"),
      line([x0, y0], [x0, y1], " stroke='currentColor' stroke-opacity='.5'"),
      ...ticks,
      ...bars,
      line(
        [x0, py(expected)],
        [x1, py(expected)],
        " stroke='currentColor' stroke-dasharray='4 3' opacity='.7'",
      ),
      line([kx, y0 - 2], [kx, py(counts[k]) - 2], " stroke='currentColor' opacity='.5'"),
      text(kx, y0 - 6, `κ: P − ${p + 1 - k}Q`, '', 'middle'),
      text(
        200,
        y1 + 44,
        `line Q, then P + bQ, b = 0 … ${p - 1} · count · dashed: 1 in ${counts.length}`,
        '',
        'middle',
      ),
    ].join(''),
  );
};

export { kato, read, slot };
