// ui.js

import {
    initGLSetup,
    resizeTexture,
    updateColorTable,
    updateViewport,
    updateTile,
} from "./shader.js";

/* DOM Elements */
const elements = {
    wrap:       document.querySelector('.canvas-wrap'),
    canvas:     document.getElementById('fractal'),
    coords:     document.querySelector('.coords'),
    colorBar:   document.getElementById('colorBar'),
    colorScale: document.getElementById('colorScale'),
    colorTicks: document.getElementById('colorTicks'),
    precision:  document.getElementById('precision'),
    center:     document.getElementById('center'),
    scale:      document.getElementById('scale'),
    fexpr:      document.getElementById('fexpr'),
    helpBtn:    document.getElementById('helpBtn'),
    syntaxHelp: document.getElementById('syntaxHelp'),
    presetSize: document.getElementById('presetSize'),
    maxIter:    document.getElementById('maxIter'),
    iterRange:  document.getElementById('iterRange'),
    zoomSpeed:  document.getElementById('zoomSpeed'),
    palette:    document.getElementById('palette'),
    showColorBar: document.getElementById('showColorBar'),
    resetBtn:   document.getElementById('resetBtn'),
    saveBtn:    document.getElementById('saveBtn'),
    importBtn:  document.getElementById('importBtn'),
    spinner:    document.getElementById('spinner'),
};

/** 1回のマウスホイール操作で進める、ズーム段階の数の初期値 */
const DEFAULT_ZOOM_SPEED = 1;

/* State Management */
const state = {
    prevFormula:    "",
    prevMaxIter:    0,
    size:           0, // 適用済みの画像サイズ (選択直後のpresetSizeの値とは異なることがある)
    wheelAccum:     0,
    isDragging:     false,
    dragPos:        { x: 0, y: 0 }, // ドラッグ中に最後に処理したマウスの位置
    // 入力蓄積用バッファ
    pendingMove:    { dx: 0, dy: 0 },
    pendingZoom:    { level: 0, x: 0, y: 0 },
    // 描画領域のキャッシュ
    rect:           { width: 1, height: 1, left: 0, top: 0 },
    // IPC制御フラグ
    isRendering:    false,
};

const invoke = window.__TAURI__.core.invoke;
const {
    confirm,
    message,
    open,
    save,
} = window.__TAURI__.dialog;
const {
    join,
    pictureDir,
} = window.__TAURI__.path;
// ----- Utilities -----------------------------

/**
 * 一定時間経過しても処理が完了しない場合、スピナーを表示する
 * @param {Function} func 実行する処理
 * @param {Number} delayMsec スピナーを表示するまでの時間[msec]
 */
async function withSpinner(func, delayMsec = 500) {
    let showSpinner = true;
    const timer = setTimeout(() => {
        if (showSpinner) {
            elements.spinner.style.display = "flex";
        }
    }, delayMsec);

    try {
        await func();
    } catch (e) {
        console.error(e);
    } finally {
        showSpinner = false;
        clearTimeout(timer);
        elements.spinner.style.display = "none";
    }
}

/** 最後に登録された描画処理 */
let lastRender = Promise.resolve();

/**
 * 設定の変更から描画までの処理を、登録順に1つずつ実行する
 * 同時に実行すると、変更前の設定で計算した結果を、変更後のテクスチャに書き込むことがある
 * @param {Function} func 実行する処理
 * @returns {Promise} funcの結果
 */
function enqueueRender(func) {
    const result = lastRender.then(func);
    lastRender = result.catch(() => {}); // エラーは呼び出し元に伝わるので、ここでは後続の処理を続けるために無視する
    return result;
}


// ----- Initialization & Config ---------------

/**
 * 設定値を初期化する
 * Resetボタンによる初期化の場合は、確認ダイアログを表示する
 * @param {Boolean} isUserClidked Resetボタンによる初期化かどうか
 */
async function setDefault(isUserClidked) {
    if (isUserClidked) {
        if(!await confirm('Are you sure to reset all configures?', { title: '', type: 'warning' }))
        {
            return;
        }
    }

    await enqueueRender(applyDefault);
}

async function applyDefault() {
    await invoke("initialize");

    const [defaultFormula, defaultSize, defaultMaxIter, defaultPalette] = await Promise.all([
        invoke("get_default_formula"),
        invoke("get_default_size"),
        invoke("get_default_max_iter"),
        invoke("get_default_palette"),
    ]);

    elements.fexpr.value = defaultFormula;
    state.prevFormula = defaultFormula;

    setSize(defaultSize);
    elements.presetSize.value = defaultSize;

    elements.palette.value = defaultPalette;
    syncMaxIterInputs(defaultMaxIter);
    await updateColors();
    state.prevMaxIter = defaultMaxIter;

    elements.zoomSpeed.value = DEFAULT_ZOOM_SPEED;
    setColorBarVisible(true);

    await invoke("set_size", { size: defaultSize });
    await updateInfoStr();
    await withSpinner(async () => updateTile(defaultSize, defaultSize));
}

async function initSyntaxHelp() {
    try {
        const syntax = await invoke("get_available_syntax");
        const categories = [
            { label: 'Operators', keys: syntax.operators },
            { label: 'Constants', keys: syntax.constants },
            { label: 'Functions', keys: syntax.functions },
        ];

        elements.syntaxHelp.innerHTML = categories.map(cat => `
            <div class="syntax-section">
                <strong>${cat.label}</strong>
                ${cat.keys.map(k => `<span class="clickable">${k}</span>`).join('')}
            </div>
        `).join('');
        elements.syntaxHelp.innerHTML += `
            <div class="syntax-actions">
                <button id="applyFexprBtn" class="primary-sm">Apply Formula</button>
            </div>
        `;

        document.getElementById('applyFexprBtn').addEventListener('click', setFexpr);

        elements.syntaxHelp.addEventListener('click', (e) => {
            if (e.target.classList.contains('clickable')) {
                const text = e.target.innerText;
                const isFunction = syntax.functions.includes(text);
                insertAtCursor(elements.fexpr, text, isFunction);
            }
        });
    } catch (e) {
        console.error("Failed to load syntax help:", e);
    }
}

/** パレットの選択肢を作る */
async function initPalettes() {
    const palettes = await invoke("get_palettes");
    elements.palette.replaceChildren(...palettes.map(({ id, label }) => new Option(label, id)));
}

function insertAtCursor(input, text, isFunction) {
    const start = input.selectionStart;
    const end = input.selectionEnd;
    const val = input.value;

    const insertText = isFunction ? `${text}()` : text;
    input.value = val.substring(0, start) + insertText + val.substring(end);

    // 関数の場合、括弧 "(" の直後にカーソル移動させる
    const newPos = isFunction ? start + text.length + 1 : start + text.length;

    input.focus();
    input.setSelectionRange(newPos, newPos);
    elements.fexpr.value = input.value;

    updateApplyButtonState();
}

/** GLSLと設定値を初期化 */
async function initialize() {
    await initGLSetup();
    await initSyntaxHelp();
    await initPalettes();
    await setDefault(false);
}


// ----- Update Logic --------------------------

/** 計算精度とCenterとScaleの情報を更新する */
async function updateInfoStr() {
    const [precision, center, scale] = await Promise.all([
        invoke("get_precision_str"),
        invoke("get_center_str"),
        invoke("get_scale_str")
    ]);
    elements.precision.textContent = precision;
    elements.center.textContent = center;
    elements.scale.textContent = scale;
}

/** 画像と色バーの色を、現在の設定に合わせて更新する. 画像は描画し直さない */
async function updateColors() {
    drawColorBar(await updateColorTable());
}

/**
 * 色バーを描く. 下端が反復回数 0、上端が最大反復回数を表す
 * @param {Uint8Array} colors 反復回数の順に並べた色 (RGBA)
 */
function drawColorBar(colors) {
    const TICK_INTERVALS = 4;
    const BYTES_PER_COLOR = 4;
    const maxIter = colors.length / BYTES_PER_COLOR - 1;

    const { width, height } = elements.colorScale;
    const context = elements.colorScale.getContext('2d');
    for (let y = 0; y < height; ++y) {
        const iter = Math.round(maxIter * (1 - y / (height - 1)));
        const [r, g, b] = colors.subarray(iter * BYTES_PER_COLOR);
        context.fillStyle = `rgb(${r}, ${g}, ${b})`;
        context.fillRect(0, y, width, 1);
    }

    const ticks = Array.from({ length: TICK_INTERVALS + 1 }, (_, i) => {
        const tick = document.createElement('span');
        tick.textContent = Math.round(maxIter * (1 - i / TICK_INTERVALS));
        return tick;
    });
    elements.colorTicks.replaceChildren(...ticks);
}

/** fexprの状態をチェックして、applyボタンの見た目を更新する */
function updateApplyButtonState() {
    const applyBtn = document.getElementById('applyFexprBtn');
    if (!applyBtn) return;

    const isChanged = (elements.fexpr.value !== state.prevFormula);
    if (isChanged) {
        applyBtn.classList.add('is-dirty');
    } else {
        applyBtn.classList.remove('is-dirty');
    }
}


// ----- Interaction Handlers ------------------

/** 空いている領域に合わせて画像の表示サイズを決め、rectをキャッシュする */
function layoutCanvas() {
    const wrapRect = elements.wrap.getBoundingClientRect();
    const coordsRect = elements.coords.getBoundingClientRect();

    const rowGap = parseFloat(getComputedStyle(elements.wrap).rowGap) || 0;
    const availableHeight = wrapRect.height - coordsRect.height - rowGap;
    // 色バーを表示していないときは、画像との間隔も含めて 0 になる
    const colorBarWidth = elements.colorBar.hidden
        ? 0
        : elements.colorBar.offsetWidth + parseFloat(getComputedStyle(elements.colorBar.parentElement).columnGap);
    const availableWidth = wrapRect.width - colorBarWidth;
    const sizeVal = Math.min(availableWidth, availableHeight);

    elements.canvas.style.width = `${sizeVal}px`;
    elements.canvas.style.height = `${sizeVal}px`;

    // canvasのgetBoundingClientRectを呼ぶ回数を減らすため、値をグローバル変数にキャッシュする
    const r = elements.canvas.getBoundingClientRect();
    state.rect = {
        width: r.width,
        height: r.height,
        left: r.left,
        top: r.top,
    };
}
const resizeObserver = new ResizeObserver(layoutCanvas);
resizeObserver.observe(elements.wrap);
// 座標の桁数が増えて行数が変わると、画像に使える高さも変わる
resizeObserver.observe(elements.coords);

/** zoom処理 */
async function zoomProcess() {
    const { level, x, y } = state.pendingZoom;

    // バッファをリセット
    state.pendingZoom = { level: 0, x: 0, y: 0 };

    await withSpinner(async () => {
        try {
            const isChanged = await invoke("zoom_view", { level, x, y });
            // 計算精度の限界に達して拡大できないときは、描画し直す必要がない
            if (!isChanged) return;
            await updateInfoStr();
            await updateTile(state.size, state.size);
        } finally {
            state.isRendering = false;
            // 処理中に入力があれば、次のループにて処理する
            requestAnimationFrame(interactionLoop);
        }
    });
}

/** move処理 */
async function moveProcess() {
    const texSize = state.size;

    // ゼロ除算防止
    const rectW = state.rect.width || 1;
    const rectH = state.rect.height || 1;

    const ratioX = texSize / rectW;
    const ratioY = texSize / rectH;

    // マウス移動量（screen）をテクスチャ移動量（Texture）に変換する
    // pendingMoveは非整数の可能性があるため、roundで整数に変換して、移動量とする
    const pixelDx = Math.round(state.pendingMove.dx * ratioX);
    const pixelDy = Math.round(state.pendingMove.dy * ratioY);

    // 移動した分を元に戻す（少数点が残る場合は蓄積する）
    state.pendingMove.dx -= pixelDx / ratioX;
    state.pendingMove.dy -= pixelDy / ratioY;

    if (pixelDx === 0 && pixelDy  === 0) {
        state.isRendering = false;
        requestAnimationFrame(interactionLoop);
        return;
    }

    await withSpinner(async () => {
        try {
            const normalizedDx = pixelDx / texSize;
            const normalizedDy = pixelDy / texSize;

            await invoke("move_view", {
                dx: normalizedDx,
                dy: normalizedDy
            });
            await updateInfoStr();
            await updateTile(pixelDx, pixelDy);
        } finally {
            state.isRendering = false;
            // 処理中に入力があれば、次のループにて処理する
            requestAnimationFrame(interactionLoop);
        }
    });
}

/**
 * Input Loop: requestAnimationFrameを使用して、GPUの準備ができている時だけ処理を行う
 * かつ、Rust側がBusyの場合は入力を蓄積する
 */
async function interactionLoop() {
    // 初期化が終わるまで (sizeが0の間) は、入力を蓄積するだけにする
    if (state.isRendering || state.size === 0) {
        requestAnimationFrame(interactionLoop);
        return;
    }

    if (state.pendingZoom.level !== 0) {
        state.isRendering = true;
        await enqueueRender(zoomProcess);
        return;
    }

    if ((state.pendingMove.dx !== 0) || (state.pendingMove.dy !== 0)) {
        state.isRendering = true;
        await enqueueRender(moveProcess);
        return;
    }

    requestAnimationFrame(interactionLoop);
}
// ループ開始
requestAnimationFrame(interactionLoop);


// ----- Event Listeners -----------------------

elements.canvas.addEventListener('pointerdown', (e) => {
    elements.canvas.setPointerCapture(e.pointerId);
    state.isDragging = true;
    state.dragPos = { x: e.clientX, y: e.clientY };
});
elements.canvas.addEventListener('pointerup', (e) => {
    elements.canvas.releasePointerCapture(e.pointerId);
    accumulateDrag(e);
    state.isDragging = false;
});
elements.canvas.addEventListener('pointermove', (e) => {
    accumulateDrag(e);
})

/**
 * 前回のイベントからの移動量を蓄積する
 *
 * 描画中などで処理が遅れると、複数の移動が1つのイベントにまとめられることがある。
 * WebKitのmovementX/Yには最後の1回分しか含まれず、画像がマウスから遅れていくため、座標の差から求める
 */
function accumulateDrag(e) {
    if (!state.isDragging) {
        return;
    }

    state.pendingMove.dx += e.clientX - state.dragPos.x;
    state.pendingMove.dy += e.clientY - state.dragPos.y;
    state.dragPos = { x: e.clientX, y: e.clientY };
}

elements.canvas.addEventListener('wheel', (e) => {
    e.preventDefault();

    // e.clientX/Y はViewport基準なので、rect.left/topを引けばCanvas内座標になる
    const canvasX = e.clientX - state.rect.left;
    const canvasY = e.clientY - state.rect.top;

    const normX = canvasX / state.rect.width;
    const normY = canvasY / state.rect.height;

    const speed = Number(elements.zoomSpeed.value);
    const level = (e.deltaY > 0) ? -speed : speed;

    // 蓄積ではなく、最新のターゲットを更新する
    state.pendingZoom = { level, x: normX, y: normY };
}, { passive: false });

window.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && elements.syntaxHelp.style.display === 'block') {
        e.preventDefault();
        elements.helpBtn.click(); // EscapeでsyntaxHelpを閉じる
    }
});

// ----- UI Component Handlers -----------------

async function setFexpr() {
    const f = elements.fexpr.value; // 順番を待つ間に編集されても、確定した時点の数式を使う
    await enqueueRender(() => withSpinner(async () => {
        if (f === state.prevFormula) {
            return;
        }
        try {
            await invoke("set_formula", { formula: f });
        } catch (e) {
            elements.fexpr.value = state.prevFormula;
            await message(e, { title: "Failed to set f(z)", kind: "error" });
            throw Error("Failed to set formula", f, e);
        }

        await updateTile(state.size, state.size);
        state.prevFormula = f;
        updateApplyButtonState();
    }));
}
elements.fexpr.addEventListener('input', updateApplyButtonState); // 入力を削除して元に戻した際に、ApplyBtnの状態を元に戻せるようにする
elements.fexpr.addEventListener('keydown', async (e) => {
    if (e.key === 'Enter') {
        e.preventDefault();
        // 入力欄からフォーカスを外して、入力が確定したことを視覚的に伝える
        elements.fexpr.blur();
        await setFexpr();
    }
});

elements.helpBtn.addEventListener('click', () => {
    const isHidden = elements.syntaxHelp.style.display === 'none';
    elements.syntaxHelp.style.display = isHidden ? 'block' : 'none';
    elements.helpBtn.innerText = isHidden ? 'x' : '?';
    elements.helpBtn.title = isHidden ? 'Close syntax help' : 'Show syntax help';
});

function syncMaxIterInputs(value) {
    elements.maxIter.value = value;
    elements.iterRange.value = value;

    const baseColor = '#ccc';
    const activeColor = '#ff4500';

    const progress = (elements.iterRange.value / elements.iterRange.max) * 100;
    elements.iterRange.style.background = `linear-gradient(to right, ${activeColor} ${progress}%, ${baseColor} ${progress}%)`;
}


elements.palette.addEventListener('change', async () => {
    const palette = elements.palette.value;
    await enqueueRender(async () => {
        await invoke("set_palette", { palette });
        await updateColors();
        await updateTile(0, 0); // 反復回数は変わらないので、計算し直さずに塗り直す
    });
});

/** 色バーの表示を切り替え、空いた幅に合わせて画像の表示サイズを変える */
function setColorBarVisible(isVisible) {
    elements.showColorBar.checked = isVisible;
    elements.colorBar.hidden = !isVisible;
    layoutCanvas();
}
elements.showColorBar.addEventListener('change', () => {
    setColorBarVisible(elements.showColorBar.checked);
});

// iterRangeはinputイベントが大量に来るので、Debounce処理を行う
let iterTimer;
elements.iterRange.addEventListener('input', () => {
    const value = elements.iterRange.valueAsNumber;
    syncMaxIterInputs(value);

    clearTimeout(iterTimer);
    iterTimer = setTimeout(async () => {
        await enqueueRender(() => innerSetMaxIter(value));
    }, 100);
});

elements.maxIter.addEventListener('change', async () => {
    const value = elements.maxIter.valueAsNumber;
    if (!elements.maxIter.validity.valid) {
        await message("Out of range", { title: "Error", kind: "error" });
        syncMaxIterInputs(state.prevMaxIter);
        return;
    }
    syncMaxIterInputs(value);
    await enqueueRender(() => innerSetMaxIter(value));
})

async function innerSetMaxIter(value) {
    if (value !== elements.maxIter.valueAsNumber) {
        return; // 順番を待つ間に別の値が入力されたので、古い値での計算は省く
    }

    try {
        await invoke("set_max_iter", { maxIter: value });
        await updateColors();
        await withSpinner(async () => updateTile(state.size, state.size));
        state.prevMaxIter = value;
    } catch (error) {
        await message(error, { title: "Error", kind: "error" });
        syncMaxIterInputs(state.prevMaxIter);
    }
}

function setSize(value) {
    state.size = value;
    elements.canvas.width = value;
    elements.canvas.height = value;

    updateViewport(value);
    resizeTexture(value);
}
elements.presetSize.addEventListener('change', async () => {
    const size = Number(elements.presetSize.value);
    await enqueueRender(async () => {
        setSize(size);
        await invoke("set_size", { size });
        await updateInfoStr(); // 画像サイズによって計算精度が変わる
        await withSpinner(async () => updateTile(size, size));
    });
});

elements.resetBtn.addEventListener('click', () => {
    setDefault(true);
});

elements.saveBtn.addEventListener('click', async () => {
    await withSpinner(async () => {
        try {
            const defaultPath = await join(await pictureDir(), 'NewtonFractal.png');
            let path = await save({
                title: 'Save to File',
                defaultPath: defaultPath,
                filters: [{
                    name: 'Newton Fractal Image (PNG)',
                    extensions: ['png'],
                }],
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
        } catch (error) {
            console.error('Failed to save:', error);
            await message(error, { title: 'Failed to save png file', kind: 'error' });
        }
    });
})

elements.importBtn.addEventListener('click', async () => {
    await withSpinner(async () => {
        let path = null;

        try {
            const defaultPath = await join(await pictureDir(), 'NewtonFractal.png');
            path = await open({
                title: 'Import from File',
                defaultPath: defaultPath,
                multiple: false,
                directory: false,
                filters: [{
                    name: 'Newton Fractal Image (PNG)',
                    extensions: ['png'],
                }],
            });
            if (!path) {
                console.info('Import canceled.');
                return;
            }
        } catch (error) {
            console.error('Failed to import:', error);
            await message(error, { title: 'Failed to import png file', kind: 'error' });
            return;
        }

        await enqueueRender(() => importPng(path));
    })
})

async function importPng(path) {
    let formula = "";
    let size = 0;
    let maxIter = 0;
    let palette = "";
    let precision = "";
    let center = "";
    let scale = "";

    try {
        let importResults = await invoke('import_from_png', { path });

        formula = importResults.formula;
        size = Number(importResults.size);
        maxIter = Number(importResults.maxIter);
        palette = importResults.palette;
        precision = importResults.precisionStr;
        center = importResults.centerStr;
        scale = importResults.scaleStr;
    } catch (error) {
        console.error('Failed to import:', error);
        await message(error, { title: 'Failed to import png file', kind: 'error' });
        return;
    }

    // tryの中でパラメータ類を更新すると、エラー時にcatchの中でエラー前の値に復元する必要があるため、
    // 処理が成功した後でパラメータ類を更新する
    elements.fexpr.value = formula;     state.prevFormula = formula;
    elements.presetSize.value = size;
    setSize(size);

    elements.palette.value = palette;
    syncMaxIterInputs(maxIter); await updateColors(); state.prevMaxIter = maxIter;
    elements.precision.textContent = precision;
    elements.center.textContent = center;
    elements.scale.textContent = scale;

    await updateTile(size, size);
}

window.addEventListener("DOMContentLoaded", initialize);
