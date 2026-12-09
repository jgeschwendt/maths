import { describe, expect, test } from 'bun:test';
import { mazurTate, read } from './figure-mazur-tate.ts';

describe("learn/mazurtate's leading term", () => {
  test('a report without curves is refused', () => {
    expect(() => read({})).toThrow('lacks curves');
    expect(() => read(165)).toThrow(TypeError);
    expect(read({ curves: {} })).toEqual({ curves: {} });
  });

  test('165 dots for 389a1, all on the diagonal, and 433a1’s pairing hollow beside them', () => {
    const drawn = mazurTate();
    const dots = drawn
      .matchAll(/<circle cx='(?<cx>[\d.]+)' cy='(?<cy>[\d.]+)' r='2\.2' fill='currentColor'/gu)
      .toArray();
    expect(dots).toHaveLength(165);
    for (const { groups } of dots) {
      expect(Math.abs(Number(groups?.['cx']) - 96 + (Number(groups?.['cy']) - 260))).toBeLessThan(
        0.2,
      );
    }
    expect(drawn.match(/fill='none' stroke='currentColor' opacity='\.35'/gu)?.length).toBe(75);
    expect(drawn).toContain('165 primes ℓ &lt; 1000 · 165 on the diagonal');
  });
});
