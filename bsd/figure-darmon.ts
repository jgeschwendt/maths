import { dot, ring, svg, text } from './draw.ts';

/**
One two-prime case of `learn/mazurtate/darmon.json`: the F each coefficient fixes (all of F_p^× where both sides are 0, none where they differ), the F registered last, the rival values that survive, and the verdict
*/
type Case = Readonly<{
  curve: string;
  d: number;
  f?: Readonly<Record<string, readonly number[]>>;
  iA: number;
  id: string;
  l1: number;
  l2: number;
  p: number;
  predicted?: number;
  set: string;
  survives?: readonly string[];
  verdict: string;
  w?: readonly (readonly number[])[];
  zp?: readonly (readonly number[])[];
}>;

/**
The report as `learn/mazurtate/darmon.py` writes it
*/
type Report = Readonly<{ cases: readonly Case[] }>;

const isReport = (value: unknown): value is Report =>
  typeof value === 'object' && value !== null && 'cases' in value;

const read = (value: unknown): Report => {
  if (!isReport(value)) {
    throw new TypeError('learn/mazurtate/darmon.json lacks cases');
  }
  return value;
};

const report = read(
  await Bun.file(new URL('../learn/mazurtate/darmon.json', import.meta.url)).json(),
);

const coefficients = [
  ['x1^2', 'x₁²'],
  ['x2^2', 'x₂²'],
  ['x1x2', 'x₁x₂'],
] as const;
const rivals = [
  ['H0', '1/iA²'],
  ['H1', '4/iA²'],
  ['H2', '1/(4iA²)'],
  ['H6', '(c/2)²'],
] as const;
const sets = [
  ['apart', 'lines apart'],
  ['same', 'lines coincide'],
  ['scale', 'F fixed in advance'],
] as const;

/**
A coefficient's mark: a dot where it fixes the registered F, a ring where the case was not computed, a cross where it fixes another F or none
*/
const mark = (c: Case, key: string, x: number, y: number): string => {
  const f = c.f?.[key];
  if (f === undefined) {
    return ring(x, y, 2.6, '', " fill='none' stroke='currentColor' opacity='.5'");
  }
  return f.length === 1 && f[0] === c.predicted
    ? dot(x, y, 2.6)
    : `<path d='M${x - 2.5} ${y - 2.5}l5 5m0-5l-5 5' stroke='currentColor'/>`;
};

/**
Every registered two-prime case as a column, grouped by the file that fixed it: per coefficient of Darmon's identity mod p, whether the class side equals F = 1/(4·iA²) times the pairing side; under the last group, which of the four values of F fixed in advance survive
*/
const darmon = (): string => {
  const [x0, step, gap] = [72, 11, 14];
  let x = x0;
  let scaleAt = x0;
  const columns = sets.flatMap(([set, name]) => {
    const here = report.cases.filter((c) => c.set === set);
    const start = x;
    scaleAt = start;
    const cols = here.map((c) => {
      const cx = x + step / 2;
      x += step;
      const marks = coefficients.map(([key], i) => mark(c, key, cx, 66 + 14 * i));
      const scale =
        set === 'scale'
          ? rivals.map(([h], i) =>
              c.survives?.includes(h) === true
                ? dot(cx, 130 + 14 * i, 2.6)
                : ring(
                    cx,
                    130 + 14 * i,
                    2.6,
                    '',
                    " fill='none' stroke='currentColor' opacity='.35'",
                  ),
            )
          : [];
      return [
        `<g style='font-size:7px' opacity='.75'>${text(cx, 44, c.id, '', 'middle')}${text(cx, 112, String(c.p), '', 'middle')}</g>`,
        ...marks,
        ...scale,
      ].join('');
    });
    const head = `<g style='font-size:8px'>${text((start + x) / 2, 32, name, '', 'middle')}</g>`;
    x += gap;
    return [head, cols.join('')];
  });
  const agree = report.cases.filter((c) => c.verdict === 'agree').length;
  const labels = [
    ...coefficients.map(([, name], i) => text(x0 - 8, 69 + 14 * i, name, '', 'end')),
    text(x0 - 8, 115, 'p', '', 'end'),
    ...rivals.map(([, name], i) => text(scaleAt - 4, 133 + 14 * i, `F = ${name}`, '', 'end')),
  ];
  return svg(
    `Darmon's refined conjecture at S = ℓ₁ℓ₂ mod p, ${report.cases.length} registered cases: ${agree} agree at every coefficient with F = 1/(4·iA²); the four values of F fixed before the last eight cases, and which survive`,
    200,
    [
      text(
        200,
        14,
        `Darmon, Conj. 2.3, mod p · ${agree} of ${report.cases.length} cases agree`,
        '',
        'middle',
      ),
      ...columns,
      `<g style='font-size:8px' opacity='.75'>${labels.join('')}</g>`,
      `<g style='font-size:8px' opacity='.75'>${text(200, 192, 'dot: F = 1/(4·iA²) fits · ring: not computed · cross: does not fit', '', 'middle')}</g>`,
    ].join(''),
  );
};

/**
A vector (a, b) of E(Q)/p written aP + bQ; 0 for the zero vector, — when absent
*/
const point = (v?: readonly number[]): string => {
  if (v === undefined) {
    return '—';
  }
  const terms = (
    [
      [v[0], 'P'],
      [v[1], 'Q'],
    ] as const
  ).filter(([k]) => k !== 0);
  return terms.length === 0
    ? '0'
    : terms.map(([k, n]) => `${k === 1 ? '' : String(k)}${n}`).join(' + ');
};

/**
The F a coefficient fixes: one value, — where the case was not computed, the count where both sides vanish
*/
const fixed = (f?: readonly number[]): string => {
  if (f === undefined) {
    return '—';
  }
  return f.length === 1 ? String(f[0]) : `${f.length} values`;
};

/**
Every registered two-prime case as a table row: both sides mod p and the F each coefficient fixes
*/
const darmonTable = (): string => {
  const head = [
    'case',
    'curve',
    'D',
    'p',
    'ℓ₁, ℓ₂',
    'iA',
    'Z₁′',
    'Z₂′',
    'W₁',
    'W₂',
    'F at x₁², x₂², x₁x₂',
    'verdict',
  ];
  const body = report.cases.map((c) =>
    [
      c.id,
      c.curve,
      String(c.d).replace('-', '−'),
      c.p,
      `${c.l1}, ${c.l2}`,
      c.iA,
      point(c.zp?.[0]),
      point(c.zp?.[1]),
      point(c.w?.[0]),
      point(c.w?.[1]),
      coefficients.map(([key]) => fixed(c.f?.[key])).join(', '),
      c.verdict,
    ]
      .map((v) => `<td>${v}</td>`)
      .join(''),
  );
  return `<div class="table-wrap"><table data-table><thead><tr>${head.map((h) => `<th>${h}</th>`).join('')}</tr></thead><tbody>${body.map((r) => `<tr>${r}</tr>`).join('')}</tbody></table></div>`;
};

export { darmon, darmonTable, fixed, mark, point, read };
