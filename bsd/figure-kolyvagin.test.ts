import { describe, expect, test } from 'bun:test';
import { axis, parse } from './figure-kolyvagin.ts';

describe("learn/kolyvagin's classes", () => {
  test('a row gives p, the line found and the line predicted', () => {
    expect(parse('header\n389a1\t-7\t3\t2\t1:0\t1:0\t1:0\t0\t1:0\t1\t30\t40\t8\t0.1\n')).toEqual([
      { found: '1:0', p: 2, predicted: '1:0' },
    ]);
  });

  test('the axis is the zero class, then the p + 1 lines, then undetermined if any', () => {
    expect(axis(3, false)).toEqual(['0', '0:1', '1:0', '1:1', '1:2']);
    expect(axis(2, true)).toEqual(['0', '0:1', '1:0', '1:1', '?']);
  });
});
