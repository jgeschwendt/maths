import { describe, expect, test } from 'bun:test';
import { parseSites, place, read, size } from './figure-size.ts';

describe("learn/kolyvagin's size", () => {
  test('a lattice row is the curve, the coordinates, the two heights and the shadow lines', () => {
    expect(parseSites('header\n389a1\t3\t-2\t4.25\t51\t2 3\n')).toEqual([
      { curve: '389a1', height: 4.25, lines: '2 3', m: 3, n: -2, naive: 51 },
    ]);
  });

  test('a report that is not an object is refused', () => {
    expect(() => read('389a1')).toThrow(TypeError);
    expect(() => read(7)).toThrow('not an object');
    expect(read({})).toEqual({});
  });

  test('the canonical height is the squared length', () => {
    const gram = [0.327, 0.0585, 0.4767] as const;
    const [x, y] = place(gram, 2, -3);
    expect(x * x + y * y).toBeCloseTo(4 * 0.327 - 12 * 0.0585 + 9 * 0.4767, 12);
  });

  test('both lattices are drawn: two circles each, the basis named, a shadow line marked', () => {
    const drawn = size();
    expect(drawn.match(/P₁<\/text>/gu)?.length).toBe(2);
    expect(drawn.match(/stroke-dasharray='3 3'/gu)?.length).toBe(2);
    expect(drawn).toContain('389a1 · naive height ≤ 2<');
    expect(drawn).toContain('>2·3</text>');
  });
});
