// test-web.mjs
//
// dist-web/ の wasm を Node.js で動かし、各精度の描画と、画像の保存・読み込みを確かめる
//
// 使い方: node scripts/build-web.mjs の後に、node --test scripts/test-web.mjs

import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';

const ROOT = new URL('../', import.meta.url);
const PKG = new URL('dist-web/pkg/', ROOT);
const wasm = await import(new URL('newton_scope.js', PKG));
wasm.initSync({ module: readFileSync(new URL('newton_scope_bg.wasm', PKG)) });

const SIZE = 64;
const MAX_ITER = 16; // F512 の特殊関数は重いので、少なくする

const execute = (command, args = {}) => JSON.parse(wasm.execute(JSON.stringify({ command, args })));

const render = () => new Uint16Array(wasm.render_tile(0, 0, SIZE, SIZE).buffer);

function setUp(formula) {
    execute('initialize');
    execute('set_size', { size: SIZE });
    execute('set_max_iter', { maxIter: MAX_ITER });
    execute('set_formula', { formula });
}

/** ズーム段階ごとに、使われるはずの精度 */
const LEVELS = [[0, 'f64'], [480, 'F106'], [1200, 'F256'], [3000, 'F512']];

for (const formula of ['z^3 - 1', 'gamma(z) - 1', 'zeta(z)']) {
    for (const [level, precision] of LEVELS) {
        test(`${formula} in ${precision}`, () => {
            setUp(formula);
            // 中心から少しずらした位置を拡大し、中心座標にその精度の桁を持たせる
            assert.equal(execute('zoom_view', { level, x: 0.6, y: 0.45 }), level !== 0);
            assert.equal(execute('get_precision_str'), precision);

            const pixels = render();
            assert.equal(pixels.length, SIZE * SIZE);
            assert.ok(pixels.every((iter) => iter <= MAX_ITER));

            const center = execute('get_center_str');
            const png = wasm.encode_png();
            execute('initialize');

            const loaded = JSON.parse(wasm.import_png(png));
            assert.deepEqual(
                [loaded.formula, loaded.size, loaded.maxIter, loaded.precisionStr, loaded.centerStr],
                [formula, SIZE, MAX_ITER, precision, center],
            );
            assert.deepEqual(render(), pixels);
        });
    }
}

// 上のテストで拡大した位置では、すべてのピクセルが同じ値になる.
// ピクセルごとの計算も確かめるために、境界を追いながら拡大する
test('renders the boundaries of the basins in every precision', () => {
    const MAX_ITER_ON_BOUNDARY = 2048; // 深く拡大するほど、収束までの反復回数が増える
    const LEVEL_STEP = 24;
    const MIN_COLORS = 10;

    setUp('z^3 - 1');
    execute('set_max_iter', { maxIter: MAX_ITER_ON_BOUNDARY });
    const found = [];
    while (found.length < LEVELS.length) {
        const pixels = render();
        assert.ok(new Set(pixels).size >= MIN_COLORS, `flat image at ${execute('get_scale_str')}`);
        const precision = execute('get_precision_str');
        if (found.at(-1) !== precision) found.push(precision);

        // 収束が最も遅いピクセルは、境界に近い
        const converged = pixels.map((iter) => (iter < MAX_ITER_ON_BOUNDARY ? iter : 0));
        const slowest = converged.indexOf(Math.max(...converged));
        const [x, y] = [slowest % SIZE, Math.floor(slowest / SIZE)];
        // 計算結果は、画像の下端の行から並ぶ
        assert.ok(execute('zoom_view', { level: LEVEL_STEP, x: x / SIZE, y: 1 - y / SIZE }));
    }
    assert.deepEqual(found, LEVELS.map(([, precision]) => precision));
});

/** 画面の JavaScript が呼び出すコマンドの名前 */
function findCommands(path) {
    const source = readFileSync(new URL(path, ROOT), 'utf8');
    return [...source.matchAll(/\binvoke\(\s*["'](\w+)["']/g)].map(([, name]) => name);
}

test('every command called by the UI exists', () => {
    const names = new Set(['src/js/ui.js', 'src/js/shader.js', 'web/js/platform.js'].flatMap(findCommands));
    assert.ok(names.size > 10);
    for (const name of names) {
        if (Object.hasOwn(wasm, name)) continue; // バイト列を扱うコマンド
        try {
            execute(name);
        } catch (e) {
            assert.doesNotMatch(e, /unknown variant/); // 引数が足りないエラーは、コマンドがあれば起きる
        }
    }
});

test('both versions of platform.js export the same names', async () => {
    globalThis.window = { __TAURI__: { app: {}, core: {}, dialog: {}, path: {} } };
    globalThis.Worker = class { addEventListener() {} };
    const [desktop, web] = await Promise.all(
        ['src/js/platform.js', 'web/js/platform.js'].map((path) => import(new URL(path, ROOT))),
    );
    assert.deepEqual(Object.keys(web), Object.keys(desktop));
});

test('commands of the UI are accepted', () => {
    setUp('z^3 - 1');
    execute('move_view', { dx: 0.25, dy: -0.25 });
    assert.equal(execute('get_center_str'), '(-5.0e-1, -5.0e-1)');
    assert.equal(execute('get_scale_str'), '1.0e0');
    assert.equal(execute('get_size'), SIZE);

    const custom = [{ position: 0, color: [1, 2, 3] }, { position: 1, color: [4, 5, 6] }];
    execute('set_palette', { palette: { custom } });
    assert.deepEqual(execute('get_palette_stops'), custom);
    const colors = wasm.get_color_table();
    assert.equal(colors.length, (MAX_ITER + 1) * 4);
    assert.deepEqual([...colors.subarray(-4)], [4, 5, 6, 255]);

    const defaultPalette = execute('get_default_palette');
    execute('set_palette', { palette: defaultPalette });
    assert.ok(execute('get_palettes').some(({ id }) => id === defaultPalette));

    assert.equal(execute('get_default_formula'), 'z^3 - 1');
    assert.ok(execute('get_default_size') > 0);
    assert.ok(execute('get_default_max_iter') > 0);
    assert.ok(execute('get_available_syntax').functions.includes('zeta'));
    // デスクトップ版は、tauri.conf.json のバージョンを表示する
    const { version } = JSON.parse(readFileSync(new URL('src-tauri/tauri.conf.json', ROOT), 'utf8'));
    assert.equal(execute('get_version'), version);
});

test('errors are thrown as strings, and the state is kept', () => {
    setUp('z^3 - 1');
    const pixels = render();
    const isMessage = (e) => typeof e === 'string' && e.length > 0;
    assert.throws(() => execute('set_formula', { formula: 'z +* 1' }), isMessage);
    assert.throws(() => execute('unknown_command'), isMessage);
    assert.throws(() => wasm.import_png(new Uint8Array([1, 2, 3])), isMessage);
    assert.deepEqual(render(), pixels);
});
