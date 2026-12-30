// build-web.mjs
//
// Web 版を dist-web/ に作る
//
// 使い方: node scripts/build-web.mjs (wasm-pack が必要)

import { execFileSync } from 'node:child_process';
import { cpSync, rmSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
const CRATE_DIR = join(ROOT, 'src-tauri');
const OUTPUT_DIR = join(ROOT, 'dist-web');

rmSync(OUTPUT_DIR, { recursive: true, force: true });
cpSync(join(ROOT, 'src'), OUTPUT_DIR, { recursive: true });
cpSync(join(ROOT, 'web'), OUTPUT_DIR, { recursive: true }); // デスクトップ版の js/platform.js を上書きする
for (const file of ['LICENSE-APACHE', 'LICENSE-MIT', 'src-tauri/THIRD_PARTY_LICENSES.txt']) {
    cpSync(join(ROOT, file), join(OUTPUT_DIR, file.split('/').at(-1)));
}

execFileSync('wasm-pack', [
    'build', CRATE_DIR,
    '--target', 'web',
    '--release',
    '--no-typescript',
    '--no-pack',
    '--out-dir', join(OUTPUT_DIR, 'pkg'),
    '--out-name', 'newton_scope',
], { stdio: 'inherit' });
