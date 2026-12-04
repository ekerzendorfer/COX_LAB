import { cp, mkdir, readFile, rm, stat } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { join } from 'node:path';

const root = fileURLToPath(new URL('../', import.meta.url));
const output = join(root, 'dist');
const entries = ['index.html', 'comparison.html', 'matrix.html', 'methods.html', 'web', 'vendor', 'assets', 'data', 'docs'];

// Verify the complete input set before replacing this generated directory.
for (const entry of entries) await stat(join(root, entry));
const html = await readFile(join(root, 'index.html'), 'utf8');
if (!html.includes('./web/app.mjs')) throw new Error('Missing reference application entry point.');
await rm(output, { recursive: true, force: true });
await mkdir(output, { recursive: true });
for (const entry of entries) {
  await cp(join(root, entry), join(output, entry), { recursive: true });
}
console.log('Built COX-LAB V0.5d in dist/ with the guided research path, optional reviewed AF3 comparison and unchanged reference/Boltz data.');
