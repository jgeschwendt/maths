import { view } from './shadow.ts';

const read = async (file: string): Promise<string> =>
  Bun.file(new URL(`../learn/kolyvagin/${file}`, import.meta.url)).text();

/**
389a1's predicted lines, and the classes computed, as learn/kolyvagin wrote them
*/
const [shadowTsv, classesTsv] = await Promise.all([read('shadow.tsv'), read('classes.tsv')]);

/**
shadow.ts bundled for the browser: the tested module itself, inlined so the static page needs no build
*/
const entry = new URL('shadow.ts', import.meta.url);
const build = await Bun.build({
  entrypoints: [entry.pathname],
  format: 'iife',
  minify: true,
  target: 'browser',
});
const built = await build.outputs[0].text();
// the module writes its own data's `</script>` tags, which would close the inline script early
const bundle = built.replaceAll('</script', String.raw`<\/script`);

/**
The shadow turning: the grid E(Q)/p of 389a1 with the line each Kolyvagin prime ℓ predicts, stepped through ℓ
*/
const shadow = (): string => `${view(shadowTsv, classesTsv)}<script>${bundle.trim()}</script>`;

export { bundle, classesTsv, shadow, shadowTsv };
