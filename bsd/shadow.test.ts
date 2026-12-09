import { describe, expect, test } from 'bun:test';
import { bundle, classesTsv, shadow, shadowTsv } from './figure-shadow.ts';
import {
  type Element,
  type Host,
  label,
  lines,
  live,
  members,
  name,
  parse,
  rowOf,
  segments,
  start,
  step,
  switchTo,
  view,
} from './shadow.ts';

const data = parse(shadowTsv, classesTsv);

describe('the tables', () => {
  test('a shadow row joins the classes computed on 389a1 at its p and ℓ, and no other curve’s', () => {
    const one = parse(
      'p\tell\tkernel\tinert\n3\t41\t1:1\t-7,-67\n',
      'header\n389a1\t-7\t41\t3\t1:1\t1:1\n389a1\t-67\t41\t3\t0:0\t0\n389a1\t-7\t41\t2\t1:0\t1:0\n433a1\t-7\t41\t3\t1:0\t1:0\n',
    );
    expect(one).toEqual({
      3: [
        {
          computed: [
            { d: -7, found: '1:1' },
            { d: -67, found: '0' },
          ],
          ell: 41,
          inert: [-7, -67],
          kernel: '1:1',
        },
      ],
    });
  });

  test('every class computed at p = 3 and 5 on 389a1 is zero or the predicted line, and most are the line', () => {
    const computed = Object.values(data).flatMap((primes) =>
      primes.flatMap((q) => q.computed.map((c) => [c.found, q.kernel] as const)),
    );
    expect(computed.length).toBe(12);
    expect(computed.filter(([found, kernel]) => found !== '0' && found !== kernel)).toEqual([]);
    expect(computed.filter(([found]) => found !== '0').length).toBe(9);
  });

  test('every Kolyvagin prime below 2000: 69 mod 3, 22 mod 5, smallest first', () => {
    expect([data[3].length, data[5].length]).toEqual([69, 22]);
    expect(data[3].map((q) => q.ell).slice(0, 4)).toEqual([5, 17, 29, 41]);
  });
});

describe('the grid', () => {
  test('a point is named by its coordinates mod p', () => {
    expect([name([0, 0]), name([0, 1]), name([2, 1]), name([1, 4])]).toEqual([
      'O',
      'Q',
      '2P + Q',
      'P + 4Q',
    ]);
  });

  test('the strip has a row per line, P’s and Q’s first, and one for no line', () => {
    expect(lines(3)).toEqual(['1:0', '0:1', '1:1', '1:2', 'none']);
    expect(lines(3).map((row) => label(row))).toEqual(['P', 'Q', 'P + Q', 'P + 2Q', 'no line']);
    expect([rowOf('1:2'), rowOf('all'), rowOf('zero')]).toEqual(['1:2', 'none', 'none']);
  });

  test('a line holds p points, the whole kernel p², the zero kernel the origin alone', () => {
    expect(members(3, '1:2')).toEqual([
      [0, 0],
      [1, 2],
      [2, 1],
    ]);
    expect(members(3, 'all').length).toBe(9);
    expect(members(5, 'zero')).toEqual([[0, 0]]);
  });

  test('the line wraps on the torus through exactly its points, edge to edge', () => {
    expect(segments(3, [0, 1])).toEqual([
      [
        [0, 0],
        [0, 2.5],
      ],
      [
        [0, -0.5],
        [0, 0],
      ],
    ]);
    const wrapped = segments(5, [1, 2]);
    expect(wrapped.length).toBeGreaterThan(1);
    const onIt = members(5, '1:2').filter(([u, v]) =>
      wrapped.some(([[x0, y0], [x1, y1]]) => {
        const cross = (x1 - x0) * (v - y0) - (y1 - y0) * (u - x0);
        const isBetween = Math.min(x0, x1) <= u && u <= Math.max(x0, x1);
        return Math.abs(cross) < 1e-9 && isBetween;
      }),
    );
    expect(onIt.length).toBe(5);
    const ends = wrapped.flatMap(([[x0, y0], [x1, y1]]) => [x0, y0, x1, y1]);
    expect(ends.every((c) => c >= -0.5 - 1e-9 && c <= 4.5 + 1e-9)).toBe(true);
  });
});

const at = (p: number, ell: number): number => data[p].findIndex((q) => q.ell === ell);

describe('a frame', () => {
  test('a computed ℓ draws its line solid and says where each class landed', () => {
    const html = live(data, { at: at(3, 41), p: 3 });
    expect(html).toContain('COMPUTED');
    expect(html).toContain('the class lands here');
    expect(html).toContain('computed: zero');
    expect(html).not.toContain("stroke-dasharray='5 4'");
  });

  test('a predicted ℓ draws it dashed', () => {
    const html = live(data, { at: at(5, 1759), p: 5 });
    expect(html).toContain('PREDICTED');
    expect(html).toContain("stroke-dasharray='5 4'");
  });

  test('a kernel that is not a line draws no line and says so', () => {
    expect(live(data, { at: at(3, 269), p: 3 })).toContain('no single line');
    const zero = { 3: [{ computed: [], ell: 7, inert: [-7], kernel: 'zero' }] };
    expect(live(zero, { at: 0, p: 3 })).toContain('no line: no point');
    const off = {
      3: [{ computed: [{ d: -7, found: '1:0' }], ell: 7, inert: [-7], kernel: '0:1' }],
    };
    expect(live(off, { at: 0, p: 3 })).toContain('lands off it, on P');
  });

  test('stepping stops at the ends; another p keeps ℓ where it can', () => {
    expect(step(data, { at: 0, p: 3 }, -1)).toEqual({ at: 0, p: 3 });
    expect(step(data, { at: 0, p: 3 }, 99)).toEqual({ at: 68, p: 3 });
    expect(switchTo(data, { at: at(3, 41), p: 3 }, 5)).toEqual({ at: at(5, 149), p: 5 });
    expect(switchTo(data, { at: 0, p: 5 }, 3)).toEqual({ at: at(3, 29), p: 3 });
    expect(switchTo(data, { at: 21, p: 5 }, 3)).toEqual({ at: 68, p: 3 });
  });
});

/**
A stand-in element recording what the figure writes, its listeners fired by `fire`
*/
const element = (
  dataset: Element['dataset'] = {},
  textContent: string | null = '',
): Element &
  Readonly<{ attributes: Map<string, string>; drawn: () => string; fire: () => void }> => {
  const listeners: (() => void)[] = [];
  const attributes = new Map<string, string>();
  let html = '';
  return {
    addEventListener: (_, listener) => {
      listeners.push(listener);
    },
    attributes,
    dataset,
    drawn: () => html,
    fire: () => {
      for (const listener of listeners) {
        listener();
      }
    },
    get innerHTML(): string {
      return html;
    },
    set innerHTML(next: string) {
      html = next;
    },
    max: '',
    setAttribute: (key, value) => {
      attributes.set(key, value);
    },
    textContent,
    value: '0',
  };
};

describe('the figure on the page', () => {
  test('served with its first frame, its controls and both tables for the script', () => {
    const html = view(shadowTsv, classesTsv);
    expect(html).toContain('aria-pressed="true">p = 3');
    expect(html).toContain(`max="68"`);
    expect(html).toContain(shadowTsv);
  });

  test('the bundle is shadow.ts, with no `</script>` to end its inline script early', () => {
    expect(bundle).toContain('data-shadow');
    expect(bundle).not.toContain('</script');
    expect(shadow()).toContain(`<script>${bundle.trim()}</script>`);
  });

  test('wired: the buttons and slider step ℓ, the toggle switches p', () => {
    const [region, input, output] = [element(), element(), element()];
    const tables = [element({}, shadowTsv), element({}, classesTsv)];
    const [down, up] = ['-1', '1'].map((s) => element({ step: s }));
    const [three, five] = ['3', '5'].map((p) => element({ p }));
    const parts: Readonly<Record<string, Element>> = {
      '[data-classes-tsv]': tables[1],
      '[data-live]': region,
      '[data-shadow-tsv]': tables[0],
      input,
      output,
    };
    const host: Host = {
      querySelector: (s) => parts[s],
      querySelectorAll: (s) => (s === '[data-p]' ? [three, five] : [down, up]),
    };
    start({ querySelectorAll: () => [host] });
    up.fire();
    expect([input.value, output.textContent]).toEqual(['1', 'ℓ = 17']);
    expect(region.drawn()).toContain('ℓ = 17');
    down.fire();
    down.fire();
    expect(output.textContent).toBe('ℓ = 5');
    input.value = '3';
    input.fire();
    expect(output.textContent).toBe('ℓ = 41');
    five.fire();
    expect([output.textContent, input.max, five.attributes.get('aria-pressed')]).toEqual([
      'ℓ = 149',
      '21',
      'true',
    ]);
    expect(three.attributes.get('aria-pressed')).toBe('false');
  });
});
