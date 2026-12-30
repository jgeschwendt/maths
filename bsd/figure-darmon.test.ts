import { describe, expect, test } from 'bun:test';
import { darmon, darmonTable, fixed, mark, point, read } from './figure-darmon.ts';

const base = {
  curve: '389a1',
  d: -7,
  iA: 2,
  id: 'x',
  l1: 3,
  l2: 5,
  p: 5,
  set: 'apart',
  verdict: 'agree',
};

describe("learn/mazurtate's two-prime cases of Darmon's conjecture", () => {
  test('a report without cases is refused', () => {
    expect(() => read({})).toThrow('lacks cases');
    expect(() => read(5)).toThrow(TypeError);
    expect(read({ cases: [] })).toEqual({ cases: [] });
  });

  test('a coefficient is a dot where it fixes F, a cross where it does not, a ring where nothing was computed', () => {
    expect(mark({ ...base, f: { a: [1] }, predicted: 1 }, 'a', 0, 0)).toContain(
      "fill='currentColor'",
    );
    expect(mark({ ...base, f: { a: [2] }, predicted: 1 }, 'a', 0, 0)).toContain('<path');
    expect(mark({ ...base, f: { a: [1, 2] }, predicted: 1 }, 'a', 0, 0)).toContain('<path');
    expect(mark(base, 'a', 0, 0)).toContain("fill='none'");
  });

  test('a vector of E(Q)/p is written aP + bQ', () => {
    expect(
      [
        [0, 0],
        [1, 0],
        [0, 1],
        [2, 3],
      ].map((v: readonly number[]) => point(v)),
    ).toEqual(['0', 'P', 'Q', '2P + 3Q']);
    expect(point()).toBe('—');
    expect([fixed([3]), fixed([1, 2, 3, 4]), fixed()]).toEqual(['3', '4 values', '—']);
  });

  test('every registered case is drawn and tabled', () => {
    const drawn = darmon();
    expect(drawn).toContain('lines apart');
    expect(drawn).toContain('F fixed in advance');
    expect(drawn).toContain('707a1');
    expect(drawn).toContain('>g1*<');
    expect(drawn).toMatch(/\d+ of 44 cases agree/u);
    const table = darmonTable();
    expect(table.match(/<tr>/gu)?.length).toBe(45);
    expect(table).toContain('<td>m4</td>');
    expect(table).toContain('agree, past its CPU cap');
    expect(table).not.toContain('undefined');
  });
});
