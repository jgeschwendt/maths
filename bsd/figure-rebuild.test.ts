import { describe, expect, test } from 'bun:test';
import { parseLadder, parseMarks, rebuild, sup } from './figure-rebuild.ts';

describe("learn/kolyvagin's rebuild", () => {
  test('a ladder row is the curve, the height and the six counts', () => {
    expect(parseLadder('header\n389a1\t10\t45\t11\t5\t5\t0\t11\n')).toEqual([
      { blind: 45, coset: 5, curve: '389a1', h: 10, joint: 0, line: 5, points: 11, standard: 11 },
    ]);
  });

  test('a generator row is the curve and the naive height', () => {
    expect(parseMarks('header\n389a1\t1\n')).toEqual([{ curve: '389a1', h: 1 }]);
  });

  test('exponents print as superscripts, signs included', () => {
    expect(sup(-2)).toBe('⁻²');
    expect(sup(10)).toBe('¹⁰');
  });

  test('both curves are drawn, each generator marked; a curve with no rungs still gets its frame', () => {
    expect(rebuild().match(/▼<\/text>/gu)?.length).toBeGreaterThanOrEqual(2);
    expect(rebuild(['389a1', 'none'])).toContain('>none</text>');
  });
});
