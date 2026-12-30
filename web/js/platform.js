// platform.js
//
// 動作環境によって異なる処理 (Web 版)
// ビルド時に src/js/platform.js と差し替えるので、export する関数をそろえること

const FILE_NAME = 'NewtonFractal.png';

const FATAL_MESSAGE = 'The calculation has stopped unexpectedly. Please reload the page.';

/** 計算中も画面を操作できるように、計算は Worker で行う */
const worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });

/** 応答を待っている要求. 番号 -> Promise の { resolve, reject } */
const pending = new Map();
let nextId = 0;
let isStopped = false;

worker.addEventListener('message', ({ data: { id, result, error, fatal } }) => {
    if (fatal !== undefined) {
        stop(fatal);
        return;
    }
    const { resolve, reject } = pending.get(id);
    pending.delete(id);
    if (error !== undefined) {
        reject(error);
    } else {
        resolve(result);
    }
});
// worker.js を読み込めなかった場合など
worker.addEventListener('error', (e) => stop(e.message));
worker.addEventListener('messageerror', () => stop('Failed to receive a message'));

/**
 * 計算を続けられなくなったことを、1回だけ知らせる
 *
 * wasm が異常終了すると、その後の計算結果も信用できない.
 * 応答を待ったまま画面が固まらないように、すべての要求を失敗させる
 */
function stop(reason) {
    if (isStopped) return;
    isStopped = true;
    console.error(reason);
    worker.terminate();
    for (const { reject } of pending.values()) reject(FATAL_MESSAGE);
    pending.clear();
    window.alert(FATAL_MESSAGE);
}

/** Rust の関数を呼び出す */
export function invoke(command, args = {}) {
    return new Promise((resolve, reject) => {
        if (isStopped) {
            reject(FATAL_MESSAGE);
            return;
        }
        const id = nextId++;
        pending.set(id, { resolve, reject });
        worker.postMessage({ id, command, args });
    });
}

export function getVersion() {
    return invoke('get_version');
}

export async function confirm(text) {
    return window.confirm(text);
}

export async function message(text, { title }) {
    if (text === FATAL_MESSAGE) return; // stop() で表示済み
    window.alert(`${title}\n\n${text}`);
}

/**
 * 現在の画像をダウンロードする. 結果はブラウザが表示する
 * @returns {Promise<void>}
 */
export async function savePng() {
    const REVOKE_DELAY_MSEC = 60_000; // ダウンロードの開始前に破棄しないための余裕

    const url = URL.createObjectURL(new Blob([await invoke('encode_png')], { type: 'image/png' }));
    const link = document.createElement('a');
    link.href = url;
    link.download = FILE_NAME;
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), REVOKE_DELAY_MSEC);
}

/**
 * 読み込む画像を選ぶ
 * @returns {Promise<File | null>} loadPng に渡す値. 取り消した場合は null
 */
export function pickPng() {
    return new Promise((resolve) => {
        const input = document.createElement('input');
        input.type = 'file';
        input.accept = 'image/png';
        input.addEventListener('change', () => resolve(input.files[0] ?? null));
        input.addEventListener('cancel', () => resolve(null));
        input.click();
    });
}

/**
 * 画像から、数式や表示範囲を復元する
 * @param {File} source pickPng で選んだ画像
 */
export async function loadPng(source) {
    return await invoke('import_png', { data: await source.arrayBuffer() });
}
