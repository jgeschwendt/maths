import { describe, expect, test } from 'bun:test';
import { models, tally } from './model.ts';
import { figures, page, render } from './page.ts';

const html = await Bun.file(page).text();
const byText = (x: string, y: string): number => x.localeCompare(y);
// drawing every figure takes ~1 s idle and passed bun's 5 s default on a loaded machine
const drawsAll = 30_000;

describe('the page', () => {
  test(
    'docs/bsd.html is current with its figures: `mise run docs` rewrites it',
    () => {
      expect(render(html) === html).toBe(true);
    },
    drawsAll,
  );

  test('every computed figure has its markers on the page, and every id on the page is its own', () => {
    const markers = (html.match(/<!-- figure:[\w-]+ -->/gu) ?? []).map((m) => m.slice(12, -4));
    expect(markers.toSorted(byText)).toEqual(Object.keys(figures).toSorted(byText));
    const ids = html.match(/ id=["'][^"']+["']/gu) ?? [];
    const unique = new Set(ids);
    expect(unique.size).toBe(ids.length);
  });

  test(
    'a figure draws in the text colour and opacity only: no fixed colour',
    () => {
      expect(
        Object.values(figures).filter((draw) => /#[\da-f]{3}\b|rgb|hsl/iu.test(draw())),
      ).toEqual([]);
    },
    drawsAll,
  );
});

const names = ['bsd.html', 'hodge.html', 'index.html', 'yang-mills.html'];
const pages = await Promise.all(names.map(async (name) => Bun.file(new URL(name, page)).text()));

describe('the site', () => {
  test('the cover and the problem pages share one head, appbar, footer and script, byte for byte', () => {
    const shell = pages.map(
      (text) =>
        text.slice(0, text.indexOf('<main')).replace(/<title>[^<]*<\/title>/u, '') +
        text.slice(text.indexOf('<footer class="docs-foot"')),
    );
    expect(shell[0]).toContain('<nav class="appbar-nav"');
    expect(shell.filter((one) => one !== shell[0])).toEqual([]);
  });

  test('every link between the pages lands on a page, and on a section of it when it names one', () => {
    const targets = new Set(
      pages.flatMap((text, at) => [
        names[at],
        ...(text.match(/ id=["'][\w-]+["']/gu) ?? []).map(
          (id) => `${names[at]}#${id.slice(5, -1)}`,
        ),
      ]),
    );
    const lost = pages.flatMap((text, at) =>
      (text.match(/ href="(?:[\w-]+\.html)?(?:#[\w-]+)?"/gu) ?? [])
        .map((href) => href.slice(7, -1))
        .filter((to) => !targets.has(to.startsWith('#') ? names[at] + to : to)),
    );
    expect(lost).toEqual([]);
  });
});

describe('the clue', () => {
  test('the running total of log(N_p/p) to 12 000 climbs with slope within 0.35 of the rank', () => {
    for (const series of Object.values(models)) {
      expect(Math.abs(tally(series).slope - series.curve.rank)).toBeLessThan(0.35);
    }
  });
});
