// shader.js

import { invoke } from "./platform.js";

let gl;
let program;
let uniforms = {};
const texture = {
    front: null,
    back:  null,
    colors: null, // 反復回数ごとの色
};
const fbo = {
    read: null,
    draw: null,
};

/** 移動後の計算がこの時間[msec]を超えたら、計算の完了を待たずに画像だけを先に動かす */
const PREVIEW_DELAY_MSEC = 100;

/**
 * WebGL2初期化関数
 * @param {string} canvasId canvas要素のID
 * @param {string} vertexPath vertex.glslのパス
 * @param {string} fragmentPath fragment.glslのパス
 * @returns {Promise<void>}
 */
async function initGL(canvasId, vertexPath, fragmentPath) {
    const canvas = document.getElementById(canvasId);
    gl = canvas.getContext("webgl2", {
        antialias: false,
        depth: false,
        preserveDrawingBuffer: true
    });
    if (!gl) {
        throw new Error("WebGL2 is not available. Please check that hardware acceleration is enabled, or try another browser (web version).");
    }

    if (fbo.read) gl.deleteFramebuffer(fbo.read);
    if (fbo.draw) gl.deleteFramebuffer(fbo.draw);
    fbo.read = gl.createFramebuffer();
    fbo.draw = gl.createFramebuffer();

    const [vsSource, fsSource] = await Promise.all([
        fetch(vertexPath).then(r => r.text()),
        fetch(fragmentPath).then(r => r.text())
    ]);

    const vs = compileShader(gl.VERTEX_SHADER, vsSource);
    const fs = compileShader(gl.FRAGMENT_SHADER, fsSource);
    program = linkProgram(vs, fs);
    gl.useProgram(program);

    gl.viewport(0, 0, gl.canvas.width, gl.canvas.height);
    gl.clearColor(0, 0, 0, 1);
}

/**
 * Shaderをコンパイル
 * @param {GLenum} type gl.VERTEX_SHADER または gl.FRAGMENT_SHADER
 * @param {string} src Shaderソースコード
 * @returns {WebGLShader} コンパイル済みシェーダオブジェクト
 */
function compileShader(type, src) {
    const shader = gl.createShader(type);
    gl.shaderSource(shader, src);
    gl.compileShader(shader);
    if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) {
        console.error(gl.getShaderInfoLog(shader));
        throw new Error("Shader compile failed");
    }
    return shader;
}

/**
 * shaderとfragmentをprogramにセットし、リンクする
 * @param {WebGLShader} vs 頂点シェーダ
 * @param {WebGLShader} fs フラグメントシェーダ
 * @returns {WebGLProgram} リンク済みプログラム
 */
function linkProgram(vs, fs) {
    const program = gl.createProgram();
    gl.attachShader(program, vs);
    gl.attachShader(program, fs);
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
        console.error(gl.getProgramInfoLog(program));
        throw new Error("Program link frailed");
    }
    return program;
}

/**
 * フルスクリーン矩形のVAOを作成
 * @returns {void}
 */
function createQuad() {
    const quad = new Float32Array([
        -1, -1,  1, -1, -1,  1,
         1, -1,  1,  1, -1,  1,
    ]);

    const vao = gl.createVertexArray();
    gl.bindVertexArray(vao);

    const vbo = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, vbo);
    gl.bufferData(gl.ARRAY_BUFFER, quad, gl.STATIC_DRAW);

    const loc = gl.getAttribLocation(program, "a_pos");
    gl.enableVertexAttribArray(loc);
    gl.vertexAttribPointer(loc, 2, gl.FLOAT, false, 0, 0);
}

/** テクスチャ作成ヘルパー */
function createTextureObject() {
    gl.activeTexture(gl.TEXTURE0);
    const tex = gl.createTexture();
    if (!tex) throw new Error("Failed to create texture object");

    gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    gl.bindTexture(gl.TEXTURE_2D, null);
    return tex;
}

function initTexture() {
    if (!gl) return;

    if (texture.front) gl.deleteTexture(texture.front);
    if (texture.back) gl.deleteTexture(texture.back);
    if (texture.colors) gl.deleteTexture(texture.colors);
    texture.front = createTextureObject();
    texture.back = createTextureObject();
    texture.colors = createTextureObject();

    gl.useProgram(program);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, texture.front);

    uniforms.u_tex = gl.getUniformLocation(program, "u_tex");
    gl.uniform1i(uniforms.u_tex, 0);

    // 色の表は、反復回数とは別のテクスチャユニットに割り当てたままにする
    gl.activeTexture(gl.TEXTURE1);
    gl.bindTexture(gl.TEXTURE_2D, texture.colors);
    uniforms.u_colors = gl.getUniformLocation(program, "u_colors");
    gl.uniform1i(uniforms.u_colors, 1);
    gl.activeTexture(gl.TEXTURE0);

    // 描写毎にu_shift_offsetの値が変わるので、値の設定はrenderFrameに任せる
    uniforms.u_shift_offset = gl.getUniformLocation(program, "u_shift_offset");

    // Uint16Array (2Byte) のデータ転送時、幅が奇数だとアライメントズレが発生するため、
    // パッキングのアライメントを 1Byte に設定して防ぐ
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
}

/**
 * テクスチャのメモリ領域をsizeに応じて確保する
 * データ転送は行わず、VRAMの確保のみを行う
 * @param {number} size
 */
export function resizeTexture(size) {
    if (!gl) return;

    if (!texture.front || !texture.back) {
        console.warn("Textures not initialized, initializing now...");
        initTexture();
    }

    if (!texture.front || !texture.back) {
        throw new Error("Texture initialization failed insize resizeTextrue");
    }

    gl.activeTexture(gl.TEXTURE0);

    gl.bindTexture(gl.TEXTURE_2D, texture.front);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, size, size, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, null);

    gl.bindTexture(gl.TEXTURE_2D, texture.back);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, size, size, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, null);

    gl.bindTexture(gl.TEXTURE_2D, texture.front);
    renderFrame(); // canvasのサイズ変更で消えた画面を塗り直す
}

/**
 * テクスチャにデータをアップロードする
 * @param {Uint16Array} data 更新するピクセルデータ
 * @param {number} width データの幅 (x方向)
 * @param {number} height データの高さ (y方向)
 * @param {number} x 更新開始位置 (default: 0)
 * @param {number} y 更新開始位置 (default: 0)
 */
export function updateTexture(data, width, height, x = 0, y = 0) {
    if (!texture.front || !gl) return;

    gl.bindTexture(gl.TEXTURE_2D, texture.front);
    gl.texSubImage2D(
        gl.TEXTURE_2D,
        0,      // level
        x, y,   // offset
        width, height,
        gl.RED_INTEGER,
        gl.UNSIGNED_SHORT,
        data
    );
}

/**
 * 反復回数に割り当てる色を、現在の設定に合わせて更新する. 画面は描画し直さない
 * @returns {Promise<Uint8Array>} 反復回数の順に並べた色 (RGBA)
 */
export async function updateColorTable() {
    const colors = new Uint8Array(toArrayBuffer(await invoke("get_color_table")));

    gl.activeTexture(gl.TEXTURE1);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, colors.length / 4, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, colors);
    gl.activeTexture(gl.TEXTURE0);
    return colors;
}

/**
 * ビューポートサイズを更新する
 * @param {number} size 新しいcanvasサイズ
 */
export function updateViewport(size) {
    if (!gl) return;
    gl.viewport(0, 0, size, size);
}

/**
 * 移動によって新規描写する領域を計算する
 * @param {number} dx 移動したピクセル量
 * @param {number} dy 移動したピクセル量
 * @param {number} size canvasのサイズ
 */
function calc_request_rects(dx, dy, size) {
    const requests = [];

    if (dx !== 0) {
        // 角を二重に計算しないように、dy による空白の行を除く
        const y = Math.max(-dy, 0);
        const h = size - Math.abs(dy);

        // dx > 0 の場合、左側に空白ができる
        if (dx > 0) {
            requests.push({ x: 0, y, w: dx, h });
        }
        // dx < 0 の場合、右側に空白ができる
        else {
            const absDx = Math.abs(dx);
            requests.push({ x: size - absDx, y, w: absDx, h });
        }
    }

    if (dy !== 0) {
        // dy > 0 の場合、下側に空白ができる
        if (dy > 0) {
            requests.push({ x: 0, y: size - dy, w: size, h: dy });
        }
        // dy < 0 の場合、上川に空白ができる
        else {
            const absDy = Math.abs(dy);
            requests.push({ x: 0, y: 0, w: size, h: absDy });
        }
    }

    return requests;
}

/**
 * FrameBufferObjectを使用して、 texture.front から texture.back へずらしてコピーする (Blit)
 * @param {number} size canvasのサイズ
 * @param {number} pixelDx 移動ピクセル数
 * @param {number} pixelDy 移動ピクセル数
 */
function slideCopyTexture(size, pixelDx, pixelDy) {
    gl.bindFramebuffer(gl.READ_FRAMEBUFFER, fbo.read);
    gl.framebufferTexture2D(gl.READ_FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, texture.front, 0);

    gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, fbo.draw);
    gl.framebufferTexture2D(gl.DRAW_FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, texture.back, 0);

    const statusRead = gl.checkFramebufferStatus(gl.READ_FRAMEBUFFER);
    const statusDraw = gl.checkFramebufferStatus(gl.DRAW_FRAMEBUFFER);
    if (statusRead !== gl.FRAMEBUFFER_COMPLETE || statusDraw !== gl.FRAMEBUFFER_COMPLETE) {
        console.error("Framebuffer incomplete", statusRead, statusDraw);
        return;
    }

    let srcX0 = 0, srcY0 = 0, srcX1 = size, srcY1 = size;
    let dstX0 = 0, dstY0 = 0, dstX1 = size, dstY1 = size;

    if (pixelDx > 0) {
        srcX1 = size - pixelDx;
        dstX0 = pixelDx;
    } else {
        srcX0 = -pixelDx;
        dstX1 = size + pixelDx;
    }

    // ブラウザのy軸は下方向が正だが、canvasのy軸は上方向が正のため、処理を逆転させる
    if (pixelDy > 0) {
        srcY0 = pixelDy;
        dstY1 = size - pixelDy;
    } else {
        srcY1 = size + pixelDy;
        dstY0 = -pixelDy;
    }

    gl.blitFramebuffer(
        srcX0, srcY0, srcX1, srcY1,
        dstX0, dstY0, dstX1, dstY1,
        gl.COLOR_BUFFER_BIT, gl.NEAREST // 整数テクスチャのため NEAREST 必須
    );

    gl.bindFramebuffer(gl.READ_FRAMEBUFFER, null);
    gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, null);
}

/**
 * Rust から受け取ったバイト列を ArrayBuffer にそろえる
 * @param {ArrayBuffer | number[]} data
 * @returns {ArrayBuffer}
 */
function toArrayBuffer(data) {
    // 通常は ArrayBuffer だが、IPCがpostMessageにフォールバックした場合は、バイト値の配列になることがある
    return (data instanceof ArrayBuffer) ? data : Uint8Array.from(data).buffer;
}

/**
 * 矩形領域の反復回数を計算する
 * @param {{x: number, y: number, w: number, h: number}} rect 計算する矩形領域
 * @returns {Promise<Uint16Array>}
 */
async function fetchTile(rect) {
    return new Uint16Array(toArrayBuffer(await invoke("render_tile", rect)));
}

/** texture.front と texture.back を入れ替える (Ping-Pong) */
function switchTexture() {
    let temp = texture.front;
    texture.front = texture.back;
    texture.back = temp;
    gl.bindTexture(gl.TEXTURE_2D, texture.front);
}

/**
 * GPUテクスチャに部分更新をかける
 * @param {number} pixelDx X軸方向の移動量
 * @param {number} pixelDy Y軸方向の移動量
 * @returns {Promise<void>}
 */
export async function updateTile(pixelDx, pixelDy) {
    if (!gl) return;
    const totalSize = await invoke("get_size");

    if ((pixelDx === 0) && (pixelDy === 0)) {
        renderFrame();
        return;
    }

    // 移動量が画面サイズ以上の場合はBlitできないので、全画面書き換えとする
    if (Math.abs(pixelDx) >= totalSize || Math.abs(pixelDy) >= totalSize) {
        const array = await fetchTile({ x: 0, y: 0, w: totalSize, h: totalSize });
        updateTexture(array, totalSize, totalSize, 0, 0);
        renderFrame();
        return;
    }

    // 描きかけの画像を見せないように、計算が終わってから、画像の移動と空白の描画をまとめて行う
    // ただし、計算が長引くと固まったように見えるので、その場合は画像だけを先に動かす
    const previewTimer = setTimeout(() => {
        // canvasのy軸は上方向が正のため、yの符号を反転する
        renderFrame(pixelDx / totalSize, -pixelDy / totalSize);
    }, PREVIEW_DELAY_MSEC);

    const requests = calc_request_rects(pixelDx, pixelDy, totalSize);
    let tiles = [];
    try {
        tiles = await Promise.all(requests.map(fetchTile));
    } finally {
        // 計算に失敗しても表示範囲は移動しているので、画像の位置は必ず合わせる
        clearTimeout(previewTimer);
        slideCopyTexture(totalSize, pixelDx, pixelDy);
        switchTexture();
        tiles.forEach((tile, i) => {
            const { x, y, w, h } = requests[i];
            updateTexture(tile, w, h, x, y);
        });
        renderFrame();
    }
}

/**
 * 画面を描画する. 毎フレームではなく、表示内容が変わったときだけ呼ぶ
 * @param {number} shiftX 画像を右にずらす量 (画面の幅に対する比率)
 * @param {number} shiftY 画像を上にずらす量 (画面の高さに対する比率)
 * @returns {void}
 */
function renderFrame(shiftX = 0.0, shiftY = 0.0) {
    if (!gl) return;
    gl.clear(gl.COLOR_BUFFER_BIT);
    gl.uniform2f(uniforms.u_shift_offset, shiftX, shiftY);
    gl.drawArrays(gl.TRIANGLES, 0, 6);
}

/**
 * 初期化エントリポイント
 * @returns {Promise<void>}
 */
export async function initGLSetup() {
    const texSize = await invoke("get_default_size");

    await initGL("fractal", "./glsl/vertex.glsl", "./glsl/fragment.glsl");
    createQuad();

    initTexture();
    resizeTexture(texSize);
    await updateColorTable();

    await updateTile(0, 0);
}
