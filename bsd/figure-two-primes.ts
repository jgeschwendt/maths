import { ring, svg, text } from './draw.ts';

/**
One p of `learn/mazurtate/pairs.json`'s lines: each level ℓ with its line in E(Q)/p from the points ('0:1' is Q, '1:t' is P + tQ), and the mixed coefficient of Θ at every pair of levels, mod p, in the levels' order
*/
type Lines = Readonly<{
  levels: readonly Readonly<{ l: number; line: string }>[];
  matrix: readonly (readonly number[])[];
  same: readonly [number, number];
}>;

/**
The report as `learn/mazurtate/pairs.py` writes it: an object keyed by p
*/
type Report = Readonly<{ lines: Readonly<Record<string, Lines>> }>;

const isReport = (value: unknown): value is Report =>
  typeof value === 'object' && value !== null && 'lines' in value;

const read = (value: unknown): Report => {
  if (!isReport(value)) {
    throw new TypeError('learn/mazurtate/pairs.json lacks lines');
  }
  return value;
};

const report = read(
  await Bun.file(new URL('../learn/mazurtate/pairs.json', import.meta.url)).json(),
);

const name = (l: string): string => {
  const t = l.split(':', 2)[1] ?? '0';
  if (l === '0:1') {
    return 'Q';
  }
  return t === '0' ? 'P' : `P+${t === '1' ? '' : t}Q`;
};

/**
389a1 at p = 5. Left, the six lines of E(Q)/5 as the points of P¹(F₅) on a circle, each with the levels ℓ whose shadow it is, found from P and Q. Right, what modular symbols give with no point: the mixed coefficient of Θ at every pair of those levels, mod 5, shaded by value, the levels grouped by line; a ring marks a zero, and the zeros are exactly the blocks of levels sharing a line
*/
const twoPrimes = (): string => {
  const { levels, matrix, same } = report.lines['5'];
  const lines = ['0:1', '1:0', '1:1', '1:2', '1:3', '1:4'];
  const order = levels
    .map(({ l, line }, k) => ({ at: lines.indexOf(line), ell: String(l), k }))
    .toSorted((a, b) => a.at - b.at || Number(a.ell) - Number(b.ell));
  const [cx, cy, r] = [96, 100, 38];
  const circle = lines.map((l, i) => {
    const a = -Math.PI / 2 + (2 * Math.PI * i) / lines.length;
    const [x, y] = [cx + r * Math.cos(a), cy + r * Math.sin(a)];
    const at = order.filter((o) => o.at === i).map((o) => o.ell);
    return [
      `<circle cx='${x.toFixed(1)}' cy='${y.toFixed(1)}' r='3' fill='currentColor'/>`,
      `<g style='font-size:8px'>${text(cx + (r + 8) * Math.cos(a), cy + (r + 13) * Math.sin(a) + 3, name(l), '', ['middle', 'start', 'start', 'middle', 'end', 'end'][i])}</g>`,
      `<g style='font-size:8px'>${text(70, 172 + 14 * i, name(l), '', 'end')}<g opacity='.7'>${text(78, 172 + 14 * i, at.join(' · '))}</g></g>`,
    ].join('');
  });
  const [x0, y0, s] = [224, 50, 10];
  const cells = order.flatMap((row, i) =>
    order.map((col, j) => {
      if (i === j) {
        return '';
      }
      const v = matrix[row.k][col.k];
      const [x, y] = [x0 + j * s, y0 + i * s];
      return v === 0
        ? ring(x + s / 2, y + s / 2, 2.2, '', " fill='none' stroke='currentColor' opacity='.8'")
        : `<rect x='${x}' y='${y}' width='${s - 1}' height='${s - 1}' fill='currentColor' opacity='${(0.12 + (0.6 * v) / 4).toFixed(2)}'/>`;
    }),
  );
  const labels = order.map((o, i) =>
    [
      text(x0 - 3, y0 + i * s + 7, o.ell, '', 'end'),
      `<g transform='rotate(-90 ${x0 + i * s + 7} ${y0 - 3})'>${text(x0 + i * s + 7, y0 - 3, o.ell)}</g>`,
    ].join(''),
  );
  const n = order.length;
  return svg(
    `389a1 at p = 5: the six lines of E(Q)/5 as the points of P¹(F₅), each with the ${n} levels ℓ whose shadow it is, from the points; beside them the mixed coefficient of Θ at each pair of levels, mod 5, from modular symbols alone, zero exactly when the two levels share a line at ${same[0]} of ${same[1]} pairs`,
    290,
    [
      text(200, 16, `389a1 · p = 5 · ${n} levels ℓ ≤ 2000 with 5 | #E(Fℓ)`, '', 'middle'),
      `<circle cx='${cx}' cy='${cy}' r='${r}' fill='none' stroke='currentColor' stroke-opacity='.35'/>`,
      ...circle,
      `<g style='font-size:6px' opacity='.75'>${labels.join('')}</g>`,
      ...cells,
      `<g style='font-size:9px' opacity='.75'>${text(96, 264, 'from the points:', '', 'middle')}${text(96, 276, 'each ℓ on its line of E(Q)/5', '', 'middle')}${text(x0 + (n * s) / 2, 264, 'from modular symbols alone:', '', 'middle')}${text(x0 + (n * s) / 2, 276, 'x₁x₂ coefficient mod 5 · ring 0', '', 'middle')}</g>`,
    ].join(''),
  );
};

export { name, read, twoPrimes };
