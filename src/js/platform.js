// platform.js
//
// 動作環境によって異なる処理 (デスクトップ版)
// Web 版では、ビルド時に web/js/platform.js に差し替えるので、export する関数をそろえること

const { join, pictureDir } = window.__TAURI__.path;
const { open, save } = window.__TAURI__.dialog;

const PNG_FILTERS = [{
    name: 'Newton Fractal Image (PNG)',
    extensions: ['png'],
}];

/** Rust の関数を呼び出す */
export const { invoke } = window.__TAURI__.core;

export const { getVersion } = window.__TAURI__.app;

export const { confirm, message } = window.__TAURI__.dialog;

async function getDefaultPath() {
    return await join(await pictureDir(), 'NewtonFractal.png');
}

/**
 * 保存先を選んで、現在の画像を保存する
 * @returns {Promise<void>}
 */
export async function savePng() {
    let path = await save({
        title: 'Save to File',
        defaultPath: await getDefaultPath(),
        filters: PNG_FILTERS,
    });
    if (!path) {
        console.info('Save canceled.');
        return;
    }
    if (!path.toLowerCase().endsWith('.png')) {
        path += '.png';
    }

    await invoke('save_png', { path });
    console.info('Success to save to:', path);
    await message(`Success to save to ${path}`, {
        title: 'Finished to save',
        kind: 'info'
    });
}

/**
 * 読み込む画像を選ぶ
 * @returns {Promise<string | null>} loadPng に渡す値. 取り消した場合は null
 */
export async function pickPng() {
    return await open({
        title: 'Import from File',
        defaultPath: await getDefaultPath(),
        multiple: false,
        directory: false,
        filters: PNG_FILTERS,
    }) || null;
}

/**
 * 画像から、数式や表示範囲を復元する
 * @param {string} source pickPng で選んだ画像
 */
export async function loadPng(source) {
    return await invoke('import_from_png', { path: source });
}
