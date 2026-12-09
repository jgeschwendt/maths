import { describe, expect, test } from 'bun:test';
import { kato, read, slot } from './figure-kato.ts';

describe("learn/kolyvagin's kato", () => {
  test('a report without p is refused', () => {
    expect(() => read({})).toThrow('lacks p');
    expect(() => read(11)).toThrow(TypeError);
    expect(read({ p: {} })).toEqual({ p: {} });
  });

  test('Q is the first bar, P + bQ the (b + 1)th', () => {
    expect([slot('0:1'), slot('1:0'), slot('1:3'), slot('1:10')]).toEqual([0, 1, 4, 11]);
  });

  test('twelve bars at 11, one of them κ’s, and the level of one in twelve', () => {
    const drawn = kato();
    expect(drawn.match(/<rect /gu)?.length).toBe(12);
    expect(drawn.match(/opacity='\.85'/gu)?.length).toBe(1);
    expect(drawn).toContain('>κ: P − 8Q</text>');
    expect(drawn).toContain('dashed: 1 in 12<');
    expect(drawn).toContain('>124.75</text>');
  });
});
