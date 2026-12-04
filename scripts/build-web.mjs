import { cp, mkdir, readFile, rm, stat } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { join } from 'node:path';

const root = fileURLToPath(new URL('../', import.meta.url));
const output = join(root, 'dist');
const entries = ['index.html', 'comparison.html', 'matrix.html', 'methods.html', 'materialien.html', 'web', 'vendor', 'assets', 'data', 'docs'];

// Verify the complete input set before replacing this generated directory.
for (const entry of entries) await stat(join(root, entry));
const html = await readFile(join(root, 'index.html'), 'utf8');
if (!html.includes('./web/app.mjs')) throw new Error('Missing reference application entry point.');
await rm(output, { recursive: true, force: true });
await mkdir(output, { recursive: true });
for (const entry of entries) {
  await cp(join(root, entry), join(output, entry), { recursive: true });
}
console.log('Built COX-LAB V0.5e in dist/ with the guided research path, integrated AF3 comparison and illustrated teacher guide and unchanged reference/Boltz data.');
