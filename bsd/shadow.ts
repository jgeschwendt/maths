/// <reference lib="dom" />
import { type Px, dot, f, line, ring, svg, text } from './draw.ts';

/**
A computed class at one D: the line it spans, a:b, or '0' for a zero class
*/
type Computed = Readonly<{ d: number; found: string }>;

/**
One Kolyvagin prime: the predicted line (a:b, or `all` / `zero` when the kernel is not a line), the D for which ℓ is
inert, and the classes computed there
*/
type Prime = Readonly<{
  computed: readonly Computed[];
  ell: number;
  inert: readonly number[];
  kernel: string;
}>;

/**
Every prime by p, smallest ℓ first
*/
type Data = Readonly<Record<string, readonly Prime[]>>;

/**
What the figure shows: p and the index of ℓ among its primes
*/
type State = Readonly<{ at: number; p: number }>;

/**
The parts of an element the figure reads or writes, one shape for all of them so a stand-in serves the suite
*/
type Element = {
  addEventListener: (type: string, listener: () => void) => void;
  dataset: Readonly<{ p?: string; step?: string }>;
  innerHTML: string;
  max: string;
  setAttribute: (name: string, value: string) => void;
  textContent: string | null;
  value: string;
};

/**
A `[data-shadow]` root; the figure's markup always holds what it asks for
*/
type Host = Readonly<{
  querySelector: (selector: string) => Element;
  querySelectorAll: (selector: string) => Iterable<Element>;
}>;

const rowsOf = (tsv: string): readonly (readonly string[])[] =>
  tsv
    .trim()
    .split('\n')
    .slice(1)
    .map((row) => row.split('\t'));

/**
learn/kolyvagin's shadow.tsv joined with the classes of classes.tsv computed on 389a1 at the same p and ℓ
*/
const parse = (shadow: string, classes: string): Data => {
  const found = rowsOf(classes).filter((r) => r[0] === '389a1');
  const data: Record<string, Prime[]> = {};
  for (const [p, ell, kernel, inert] of rowsOf(shadow)) {
    (data[p] ??= []).push({
      computed: found
        .filter((r) => r[3] === p && r[2] === ell)
        .map((r) => ({ d: Number(r[1]), found: r[5] })),
      ell: Number(ell),
      inert: inert.split(',').map(Number),
      kernel,
    });
  }
  return data;
};

/**
The point aP + bQ by name: `O`, `Q`, `2P + Q`
*/
const name = ([a, b]: Px): string =>
  (
    [
      [a, 'P'],
      [b, 'Q'],
    ] as const
  )
    .filter(([k]) => k !== 0)
    .map(([k, s]) => `${k === 1 ? '' : k}${s}`)
    .join(' + ') || 'O';

const vector = (kernel: string): Px => {
  const [a, b] = kernel.split(':').map(Number);
  return [a, b];
};

/**
The rows of the strip: the p + 1 lines, P's and Q's first, then `no line`
*/
const lines = (p: number): readonly string[] => [
  '1:0',
  '0:1',
  ...Array.from({ length: p - 1 }, (_, b) => `1:${b + 1}`),
  'none',
];
const rowOf = (kernel: string): string => (kernel.includes(':') ? kernel : 'none');
const label = (row: string): string => (row === 'none' ? 'no line' : name(vector(row)));

/**
The grid: dots at 0 … p − 1 each way, the torus's edges half a cell out
*/
const [gx, gy, size] = [40, 42, 168];
const at = (p: number, [u, v]: Px): Px => [
  gx + ((u + 0.5) * size) / p,
  gy + size - ((v + 0.5) * size) / p,
];

/**
The line t·v for real t, wrapped onto the torus [−½, p − ½)², as segments in grid units; v taken short, each
coordinate in (−p/2, p/2], so it crosses the edges as few times as it can
*/
const segments = (p: number, [a, b]: Px): readonly (readonly [Px, Px])[] => {
  const v: Px = [a > p / 2 ? a - p : a, b > p / 2 ? b - p : b];
  const cuts = v
    .filter((c) => c !== 0)
    .flatMap((c) => Array.from({ length: 2 * p + 1 }, (_, k) => ((k - p) * p - 0.5) / c))
    .filter((t) => t > 0 && t < p);
  const ts = [0, ...new Set(cuts), p].toSorted((x, y) => x - y);
  return ts.slice(1).map((t1, i) => {
    const t0 = ts[i];
    const shift = v.map((c) => Math.floor((((t0 + t1) / 2) * c + 0.5) / p) * p);
    const point = (t: number): Px => [t * v[0] - shift[0], t * v[1] - shift[1]];
    return [point(t0), point(t1)];
  });
};

/**
The points the kernel holds, origin first
*/
const members = (p: number, kernel: string): readonly Px[] => {
  if (kernel === 'all') {
    return Array.from({ length: p * p }, (_, k): Px => [k % p, Math.floor(k / p)]);
  }
  if (kernel === 'zero') {
    return [[0, 0]];
  }
  const [a, b] = vector(kernel);
  return Array.from({ length: p }, (_, k): Px => [(k * a) % p, (k * b) % p]);
};

const minus = (d: number): string => String(d).replace('-', '−');

/**
The grid with the predicted line through it, its points lit and named, dashed while only predicted
*/
const grid = (p: number, prime: Prime): string => {
  const { kernel } = prime;
  const lit = members(p, kernel);
  const isLit = (u: number, v: number): boolean => lit.some(([x, y]) => x === u && y === v);
  const dash = prime.computed.length > 0 ? '' : " stroke-dasharray='5 4'";
  const cells = Array.from({ length: p * p }, (_, k): Px => [k % p, Math.floor(k / p)]);
  return [
    `<rect x='${gx}' y='${gy}' width='${size}' height='${size}' stroke-opacity='.3' stroke-width='1'/>`,
    `<g opacity='.6' style='font-size:10px'>${Array.from({ length: p }, (_, k) => {
      const [x, y] = at(p, [k, k]);
      return `${text(x, gy + size + 14, name([k, 0]), '', 'middle')}${text(gx - 6, y + 3.5, name([0, k]), '', 'end')}`;
    }).join(
      '',
    )}${text(gx + size, gy + size + 28, 'a·P →', '', 'end')}${text(gx - 6, gy - 8, '↑ b·Q', '', 'middle')}</g>`,
    kernel.includes(':')
      ? `<g stroke-opacity='.7'${dash}>${segments(p, vector(kernel))
          .map(([u, v]) => line(at(p, u), at(p, v)))
          .join('')}</g>`
      : '',
    ...cells.map(([u, v]) =>
      isLit(u, v)
        ? dot(...at(p, [u, v]), 4.5)
        : `<g opacity='.35'>${dot(...at(p, [u, v]), 2.5)}</g>`,
    ),
    ring(...at(p, [0, 0]), 8, '', " stroke-width='1'"),
    `<g style='font-size:10px'>${lit
      .filter(([u, v]) => u + v > 0 && kernel !== 'all')
      .map(([u, v]) => {
        const [x, y] = at(p, [u, v]);
        // the last column names its points below and leftward, clear of the panel beside the grid
        return u === p - 1
          ? text(x - 6, y + 15, name([u, v]), '', 'end')
          : text(x + 6, y - 6, name([u, v]));
      })
      .join('')}</g>`,
  ].join('');
};

/**
The panel beside the grid: ℓ, the line, and whether a class was computed there or the line is only predicted
*/
const notLine: Readonly<Record<string, readonly string[]>> = {
  all: ['no single line: P and Q', 'both vanish mod p at ℓ;', 'the rule predicts zero'],
  zero: ['no line: no point', 'vanishes mod p at ℓ'],
};

/**
Where one computed class landed, said against the predicted line
*/
const landed = (c: Computed, kernel: string): string => {
  if (c.found === '0') {
    return 'computed: zero';
  }
  return c.found === kernel ? 'the class lands here' : `lands off it, on ${name(vector(c.found))}`;
};

const panel = (prime: Prime): string => {
  const x = 228;
  const said = notLine[prime.kernel] ?? [`the line of ${name(vector(prime.kernel))}`];
  const isComputed = prime.computed.length > 0;
  const status = isComputed
    ? prime.computed.map((c) => `D = ${minus(c.d)}: ${landed(c, prime.kernel)}`)
    : ['no class computed here;', 'the line is the rule’s'];
  return [
    `<g style='font-size:16px'>${text(x, 58, `ℓ = ${prime.ell}`)}</g>`,
    ...said.map((s, k) => text(x, 78 + k * 14, s)),
    `<rect x='${x}' y='112' width='${isComputed ? 86 : 80}' height='20' rx='4'${isComputed ? '' : " stroke-dasharray='4 3'"} stroke-width='1.5'/>`,
    text(x + 8, 126, isComputed ? 'COMPUTED' : 'PREDICTED'),
    `<g style='font-size:11px'>${status.map((s, k) => text(x, 148 + k * 14, s)).join('')}</g>`,
    `<g opacity='.6' style='font-size:10px'>${text(x, 206, 'a Kolyvagin prime in Q(√D)')}${text(x, 219, `for D = ${prime.inert.map(minus).join(', ')}`)}</g>`,
  ].join('');
};

/**
The strip: one tick per ℓ in its line's row, a dot where a class was computed, ℓ's column boxed; counts at the right
*/
const top = 268;
const pitch = 13;
const strip = (p: number, primes: readonly Prime[], current: number): string => {
  const rows = lines(p);
  const [x0, x1] = [62, 360];
  const xOf = (i: number): number => x0 + (i * (x1 - x0)) / Math.max(1, primes.length - 1);
  return [
    `<g opacity='.6' style='font-size:10px'>${text(x0, top - 10, `ℓ from ${primes[0].ell} to ${primes.at(-1)?.ell} →`)}${text(396, top - 10, 'count', '', 'end')}</g>`,
    ...rows.map((row, r) => {
      const y = top + r * pitch;
      const mine = primes.map((q, i) => [q, i] as const).filter(([q]) => rowOf(q.kernel) === row);
      return `<g style='font-size:10px'><g opacity='.6'>${text(x0 - 8, y + 3.5, label(row), '', 'end')}</g><g opacity='.25'>${line([x0, y], [x1, y], " stroke-width='1'")}</g>${mine
        .map(([q, i]) =>
          q.computed.length > 0
            ? dot(xOf(i), y, 2.6)
            : `<g opacity='.7'>${line([xOf(i), y - 4], [xOf(i), y + 4], " stroke-width='1.5'")}</g>`,
        )
        .join('')}${text(396, y + 3.5, String(mine.length), '', 'end')}</g>`;
    }),
    `<rect x='${f(xOf(current) - 4)}' y='${top - 7}' width='8' height='${rows.length * pitch + 1}' rx='3' opacity='.45' stroke-width='1'/>`,
  ].join('');
};

const height = top + 7 * pitch + 4;

/**
What the figure says in words, for a reader that cannot see it
*/
const describe = (p: number, prime: Prime): string =>
  `p = ${p}, ℓ = ${prime.ell}: ${prime.kernel.includes(':') ? `the predicted line is the line of ${name(vector(prime.kernel))}` : 'no single predicted line'}; ${prime.computed.length > 0 ? prime.computed.map((c) => `computed for D = ${minus(c.d)}: ${c.found === '0' ? 'zero' : name(vector(c.found))}`).join(', ') : 'predicted only'}`;

/**
The SVG for one state
*/
const live = (data: Data, { at: i, p }: State): string => {
  const primes = data[p];
  const prime = primes[i];
  return svg(
    describe(p, prime),
    height,
    `${text(200, 16, `E(Q)/${p}E(Q) for 389a1: ${p * p} classes a·P + b·Q`, '', 'middle')}${grid(p, prime)}${panel(prime)}${strip(p, primes, i)}`,
  );
};

/**
The state at index `to`, held to the primes there are
*/
const step = (data: Data, state: State, to: number): State => ({
  ...state,
  at: Math.min(Math.max(to, 0), data[state.p].length - 1),
});

/**
The state for another p, at its first ℓ no smaller than the one shown
*/
const switchTo = (data: Data, state: State, p: number): State => {
  const { ell } = data[state.p][state.at];
  const found = data[p].findIndex((q) => q.ell >= ell);
  return { at: found === -1 ? data[p].length - 1 : found, p };
};

const initial: State = { at: 0, p: 3 };

/**
The controls: p's toggle, then ‹ range › and the readout
*/
const controls = (data: Data, { at: i, p }: State): string =>
  `<div class="row dial"><div class="segmented" role="group" aria-label="p">${Object.keys(data)
    .map(
      (q) =>
        `<button type="button" data-p="${q}" aria-pressed="${String(Number(q) === p)}">p = ${q}</button>`,
    )
    .join(
      '',
    )}</div><button type="button" class="btn btn-sm btn-outline" data-step="-1" aria-label="smaller ℓ">‹</button><input type="range" min="0" max="${data[p].length - 1}" step="1" value="${i}" aria-label="ℓ, the Kolyvagin prime, by its place in the list"><button type="button" class="btn btn-sm btn-outline" data-step="1" aria-label="larger ℓ">›</button><output aria-live="polite">ℓ = ${data[p][i].ell}</output></div>`;

/**
The figure as first served: the live SVG, the controls, and the two tables the script parses again
*/
const view = (shadow: string, classes: string): string => {
  const data = parse(shadow, classes);
  return `<div data-shadow><div data-live>${live(data, initial)}</div>${controls(data, initial)}<script type="text/tab-separated-values" data-shadow-tsv>${shadow}</script><script type="text/tab-separated-values" data-classes-tsv>${classes}</script></div>`;
};

/**
Wire one figure: the toggle switches p, the buttons and the slider step ℓ
*/
const mount = (host: Host): void => {
  const [region, input, output, shadow, classes] = [
    '[data-live]',
    'input',
    'output',
    '[data-shadow-tsv]',
    '[data-classes-tsv]',
  ].map((s) => host.querySelector(s));
  const data = parse(shadow.textContent ?? '', classes.textContent ?? '');
  const toggles = [...host.querySelectorAll('[data-p]')];
  let state = initial;
  const draw = (next: State): void => {
    state = next;
    region.innerHTML = live(data, state);
    input.max = String(data[state.p].length - 1);
    input.value = String(state.at);
    output.textContent = `ℓ = ${data[state.p][state.at].ell}`;
    for (const toggle of toggles) {
      toggle.setAttribute('aria-pressed', String(toggle.dataset.p === String(state.p)));
    }
  };
  const by = (delta: number) => (): void => {
    draw(step(data, state, state.at + delta));
  };
  const toP = (p: number) => (): void => {
    draw(switchTo(data, state, p));
  };
  input.addEventListener('input', () => {
    draw(step(data, state, Number(input.value)));
  });
  for (const button of host.querySelectorAll('[data-step]')) {
    button.addEventListener('click', by(Number(button.dataset.step)));
  }
  for (const toggle of toggles) {
    toggle.addEventListener('click', toP(Number(toggle.dataset.p)));
  }
};

/**
Mount every figure on the page; outside a browser there is none
*/
const start = (
  page: Readonly<{ querySelectorAll: (selector: string) => Iterable<Host> }>,
): void => {
  for (const host of page.querySelectorAll('[data-shadow]')) {
    mount(host);
  }
};

start('document' in globalThis ? globalThis.document : { querySelectorAll: (): Host[] => [] });

export {
  type Data,
  type Element,
  type Host,
  type Prime,
  label,
  lines,
  live,
  members,
  mount,
  name,
  parse,
  rowOf,
  segments,
  start,
  step,
  switchTo,
  view,
};
