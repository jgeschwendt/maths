import { describe, expect, test } from 'bun:test';
import { parse, read } from './figure-learn.ts';

describe("learn/'s summary", () => {
  test('a positions row is rank, model, label, coordinate, truth and guess', () => {
    expect(parse('header\n2\tmlp\t389a1\t1\t0.5802\t0.1000\n')).toEqual([
      { coordinate: 1, guess: 0.1, model: 'mlp', rank: 2, truth: 0.5802 },
    ]);
  });

  test('a summary without both ranks is refused', () => {
    expect(() => read({ rank1: {} })).toThrow('lacks rank1 or rank2');
    expect(() => read('rank1 rank2')).toThrow(TypeError);
  });
});
