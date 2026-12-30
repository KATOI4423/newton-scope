// worker.js
//
// wasm で計算する Worker. platform.js から { id, command, args } を受け取り、 { id, result } または { id, error } を返す.
// 計算を続けられなくなった場合は { fatal } を返す

import init, * as wasm from '../pkg/newton_scope.js';

/** バイト列を扱うので、JSON を使わずに呼び出すコマンド */
const BINARY_COMMANDS = {
    render_tile: ({ x, y, w, h }) => wasm.render_tile(x, y, w, h).buffer,
    get_color_table: () => wasm.get_color_table().buffer,
    encode_png: () => wasm.encode_png().buffer,
    import_png: ({ data }) => JSON.parse(wasm.import_png(new Uint8Array(data))),
};

function execute(command, args) {
    return Object.hasOwn(BINARY_COMMANDS, command)
        ? BINARY_COMMANDS[command](args)
        : JSON.parse(wasm.execute(JSON.stringify({ command, args })));
}

const ready = init();

self.addEventListener('message', async ({ data: { id, command, args } }) => {
    try {
        await ready; // 読み込みが終わる前に届いた要求も、順番どおりに処理する
        const result = execute(command, args);
        self.postMessage({ id, result }, result instanceof ArrayBuffer ? [result] : []);
    } catch (e) {
        // Rust の関数が返すエラーは文字列. それ以外は、読み込みの失敗や wasm の異常終了
        self.postMessage(typeof e === 'string' ? { id, error: e } : { fatal: String(e) });
    }
});
