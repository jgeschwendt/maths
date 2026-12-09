import { describe, expect, test } from 'bun:test';
import { name, read, twoPrimes } from './figure-two-primes.ts';

describe("learn/mazurtate's lines from two primes", () => {
  test('a report without lines is refused', () => {
    expect(() => read({})).toThrow('lacks lines');
    expect(() => read(5)).toThrow(TypeError);
    expect(read({ lines: {} })).toEqual({ lines: {} });
  });

  test('the six lines are named by their points', () => {
    expect(['0:1', '1:0', '1:1', '1:2', '1:3', '1:4'].map((l) => name(l))).toEqual([
      'Q',
      'P',
      'P+Q',
      'P+2Q',
      'P+3Q',
      'P+4Q',
    ]);
  });

  test('six points on the circle, a ring at every zero, and the zeros are the same-line pairs', () => {
    const drawn = twoPrimes();
    expect(drawn.match(/r='3' fill='currentColor'/gu)?.length).toBe(6);
    const rings = drawn.match(/r='2\.2' fill='none'/gu)?.length ?? 0;
    const cells = drawn.match(/<rect /gu)?.length ?? 0;
    expect(rings + cells).toBe(16 * 15);
    expect(rings).toBe(2 * 15);
    expect(drawn).toContain('16 levels ℓ ≤ 2000');
    expect(drawn).toContain('share a line at 120 of 120 pairs');
  });
});
