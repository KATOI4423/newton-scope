#version 300 es

precision highp float;
precision highp usampler2D;

uniform usampler2D u_tex;
// 反復回数ごとの色を横に並べたテクスチャ
uniform sampler2D u_colors;

in vec2 v_uv;
out vec4 outColor;

// 画像を先に動かしたときにできる、未計算の領域の色
const vec3 UNCALCULATED_COLOR = vec3(0.15);

void main() {
    if (any(lessThan(v_uv, vec2(0.0))) || any(greaterThan(v_uv, vec2(1.0)))) {
        outColor = vec4(UNCALCULATED_COLOR, 1.0);
        return;
    }

    int iter = int(texture(u_tex, v_uv).r);
    int last = textureSize(u_colors, 0).x - 1;
    outColor = texelFetch(u_colors, ivec2(min(iter, last), 0), 0);
}
