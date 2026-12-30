// third-party-licenses.mjs
//
// アプリに同梱する、依存 crate のライセンス一覧 (src-tauri/THIRD_PARTY_LICENSES.txt) を作る
//
// cargo-about は、著作権表示だけが違う本文を別のものとして出力するので、同じ MIT License が100回以上並ぶ.
// JSON で受け取り、著作権表示と本文に分けて、本文が同じものをまとめる
//
// 使い方: node scripts/third-party-licenses.mjs (cargo-about が必要)

import { execFileSync } from 'node:child_process';
import { mkdtempSync, readdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const APP_NAME = 'newton-scope';
const CRATE_DIR = join(dirname(fileURLToPath(import.meta.url)), '..', 'src-tauri');
const OUTPUT = join(CRATE_DIR, 'THIRD_PARTY_LICENSES.txt');
const RULE = '='.repeat(80);

/** 本文が始まる行. これより前に著作権表示が書かれるライセンスだけを対象にする */
const BODY_START = /^\W*(Permission is hereby granted|Redistribution and use|This software is provided)/i;

/** ライセンスごとの、本文に必ず含まれる語句. 見つけたファイルが目的のライセンスかどうかを確かめる */
const LICENSE_PHRASES = {
    'MIT': 'Permission is hereby granted, free of charge',
    'Apache-2.0': 'Apache License',
    'BSD-3-Clause': 'Redistribution and use in source and binary forms',
};

const compareText = (a, b) => (a < b ? -1 : a > b ? 1 : 0);

/** 改行の位置や記号の違いを無視して比べるための文字列 */
const normalize = (text) => text.replace(/[\W_]+/g, ' ').trim().toLowerCase();

/** Map の値の配列に追加する */
function push(map, key, value) {
    if (!map.has(key)) map.set(key, []);
    map.get(key).push(value);
}

function loadLicenses() {
    // cargo-about は、PowerShell から起動されていると標準出力への書き出しを拒否するので、ファイルで受け取る
    const dir = mkdtempSync(join(tmpdir(), `${APP_NAME}-`));
    try {
        const output = join(dir, 'licenses.json');
        // ビルドで使うバージョンと一致させるため、Cargo.lock が Cargo.toml と食い違う場合は失敗させる
        execFileSync('cargo', ['about', 'generate', '--locked', '--fail', '--format', 'json', '--output-file', output], {
            cwd: CRATE_DIR,
            stdio: ['ignore', 'inherit', 'inherit'],
        });
        return JSON.parse(readFileSync(output, 'utf8')).licenses;
    } finally {
        rmSync(dir, { recursive: true, force: true });
    }
}

/** パッケージの最上位にある、ライセンスや著作権に関するファイルの内容を返す */
function readLegalFiles(crate) {
    const dir = dirname(crate.manifest_path);
    return readdirSync(dir, { withFileTypes: true })
        .filter((entry) => entry.isFile() && /^(licen[sc]e|copying|copyright|notice)/i.test(entry.name))
        .map((entry) => ({ name: entry.name, text: readFileSync(join(dir, entry.name), 'utf8') }));
}

/** ライセンスの文章を、著作権表示と本文に分ける */
function splitNotice(text) {
    const lines = text.replaceAll('\r\n', '\n').split('\n').map((line) => line.trimEnd());
    const start = lines.findIndex((line) => BODY_START.test(line));
    if (start < 0) return { notice: '', body: lines.join('\n').replace(/^\n+|\n+$/g, '') };

    // ソースコードの先頭から抜き出された文章には、コメントの記号が付いている
    const header = lines.slice(0, start).map((line) => line.replace(/^\s*(\/\/|\/\*|\*|#)?\s*/, ''));
    const first = header.findIndex((line) => /copyright|\(c\)|©/i.test(line));
    return {
        notice: first < 0 ? '' : header.slice(first).filter((line) => line !== '').join('\n'),
        body: lines.slice(start).join('\n').trimEnd(),
    };
}

/** crate の著作権表示と、適用するライセンスの本文を求める */
function resolve(license, crate) {
    if (license.source_path) return splitNotice(license.text);

    // cargo-about がライセンスファイルを見つけられなかった場合は、著作権者が空欄のひな形が入っている
    const files = readLegalFiles(crate);
    const phrase = normalize(LICENSE_PHRASES[license.id] ?? license.name);
    const [text] = files
        .filter(({ name, text }) => /^licen[sc]e/i.test(name) && normalize(text).includes(phrase))
        .map(({ text }) => text)
        // 複数のライセンスを1つにまとめたファイルより、目的のライセンスだけのファイルを優先する
        .sort((a, b) => a.length - b.length);
    if (text !== undefined) return splitNotice(text);

    // 本文を含まないファイルや、他のライブラリから取り込んだ部分の表示にも、著作権者が書かれている
    const copyrights = files.flatMap(({ text }) => text.split(/\r?\n/).filter((line) => /^copyright\b.*\d{4}/i.test(line)));
    const authors = crate.authors.length > 0 ? crate.authors.join(', ') : `see ${crate.repository}`;
    return {
        notice: [`(The package does not contain the license text. Authors: ${authors})`, ...new Set(copyrights)].join('\n'),
        body: splitNotice(license.text).body,
    };
}

/** 同じ crate のバージョン違いを1つにまとめて、 "name 1.0.0, 2.0.0" の形にする */
function formatCrates(crates) {
    const versions = new Map();
    for (const { name, version } of crates) push(versions, name, version);
    return [...versions]
        .map(([name, list]) => `${name} ${[...new Set(list)].sort(compareText).join(', ')}`)
        .sort(compareText);
}

/** ライセンスと本文の組ごとに、著作権表示と crate をまとめる */
function groupByBody(licenses) {
    const groups = new Map();
    for (const license of licenses) {
        for (const { crate } of license.used_by) {
            if (crate.name === APP_NAME) continue;
            const { notice, body } = resolve(license, crate);
            const key = `${license.id}\n${normalize(body)}`;
            if (!groups.has(key)) groups.set(key, { id: license.id, name: license.name, body, crates: [], notices: new Map() });
            const group = groups.get(key);
            group.crates.push(crate);
            push(group.notices, notice, crate);
        }
    }
    return [...groups.values()].sort((a, b) => compareText(a.id, b.id) || b.crates.length - a.crates.length);
}

/** すべての crate の一覧. MPL-2.0 で必要な、ソースコードの入手先も示す */
function formatIndex(groups) {
    const index = new Map();
    for (const { id, crates } of groups) {
        for (const crate of crates) push(index, crate.name, { id, crate });
    }
    return [...index]
        .sort(([a], [b]) => compareText(a, b))
        .map(([, entries]) => {
            const [name] = formatCrates(entries.map(({ crate }) => crate));
            const ids = [...new Set(entries.map(({ id }) => id))].sort(compareText).join(' AND ');
            const { repository, name: crateName } = entries[0].crate;
            return `${name} (${ids})\n    ${repository ?? `https://crates.io/crates/${crateName}`}`;
        });
}

function formatGroup({ id, name, body, crates, notices }) {
    const sections = [...notices]
        .sort(([a], [b]) => compareText(a, b))
        .map(([notice, list]) => {
            const title = notice || (notices.size > 1 ? '(No copyright notice in the license file)' : '');
            const names = formatCrates(list).map((crate) => `    ${crate}`).join('\n');
            return title ? `${title}\n${names}` : names;
        });
    const count = formatCrates(crates).length;
    return [
        `${RULE}\n${name} (${id}) - ${count} ${count === 1 ? 'crate' : 'crates'}\n${RULE}`,
        ...sections,
        `${'-'.repeat(80)}\n${body}`,
    ].join('\n\n');
}

const groups = groupByBody(loadLicenses());
const index = formatIndex(groups);
writeFileSync(OUTPUT, `${[
    'THIRD PARTY LICENSES',
    'This application includes the following third party crates, and the Rust standard library\n'
        + '(MIT OR Apache-2.0, https://github.com/rust-lang/rust).\n'
        + 'The source code of each crate is available at the URL below, or at https://crates.io.',
    index.join('\n'),
    ...groups.map(formatGroup),
].join('\n\n')}\n`);
console.log(`${index.length} crates, ${groups.length} license texts: ${OUTPUT}`);
