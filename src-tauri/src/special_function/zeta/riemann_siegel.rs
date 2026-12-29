//! riemann_siegel.rs
//!
//! 虚部が大きい引数で使う、f64 の Riemann-Siegel 公式
//!
//! Euler-Maclaurin 展開では |Im(s)| に比例する数の項が必要になるが、この公式では √|Im(s)| に比例する数で済む.
//! 次の積分 R(s) を使うと、 ζ(s) = R(s) + χ(s) conj(R(1 - conj(s))) となる
//! (Arias de Reyna, "High precision computation of Riemann's zeta function by the Riemann-Siegel formula, I").
//!
//!   R(s) = ∫_(0↙1) f(x) dx = Σ_(n<=N) n^-s + ∫_(N↙N+1) f(x) dx,  f(x) = x^-s e^(πix^2) / (e^(πix) - e^(-πix))
//!
//! 積分路 N↙N+1 は、実軸を N と N + 1 の間で、右上から左下に横切る直線を表す

use num_complex::Complex;
use once_cell::sync::Lazy;
use std::f64::consts::{
    FRAC_PI_4,
    PI,
    TAU,
};

use super::{
    chi,
    fill_terms,
    Pair,
    MAX_SERIES_IM,
};

type C64 = Complex<f64>;

/// この公式を使う |Im(s)| の下限. これより小さいと、補正に必要な項数が増え、Euler-Maclaurin 展開のほうが速い
const MIN_IM: f64 = 300.0;

/// この公式を使う |Re(s) - 1/2| の上限. これより外側では、級数の直接和のほうが速い
const MAX_RE_OFFSET: f64 = 10.0;

/// 1 / NODES の間隔で、積分の値を表にする. 鞍点に近い点で展開するほど、補正の項数が少なくて済む
const NODES: usize = 32;

/// 補正の項数の上限. MIN_IM と MAX_RE_OFFSET の範囲では、実測で最大 55 項で収束する. 範囲を広げる場合は見直すこと
const MOMENTS: usize = 56;

/// # I_m(q) = e^(πiq^2) ∫_(-q↙1-q) z^m e^(2πiz^2) / (2i sin π(z + q)) dz (m = 0, 1, ...)
///
/// j 番目の要素は、 q = j / NODES での値
static INTEGRALS: Lazy<Vec<[C64; MOMENTS]>> = Lazy::new(|| {
    /// 台形公式の刻み幅. 誤差は exp(-2πd / STEP) 程度 (d = √2 / 4 は、積分路から極までの距離) で、f64 の精度より小さい
    const STEP: f64 = 1.0 / 24.0;
    /// 片側の点の数. e^(2πiz^2) は、中心から u だけ離れると e^(-2πu^2) 程度に減衰する
    const HALF_POINTS: i32 = 110;

    let direction = -C64::from_polar(1.0, FRAC_PI_4);
    (0..=NODES).map(|j| {
        let q = j as f64 / NODES as f64;
        let mut integrals = [C64::ZERO; MOMENTS];
        for k in -HALF_POINTS..=HALF_POINTS {
            // 積分路は、隣り合う極 -q と 1 - q の中間を通す
            let z = direction * (f64::from(k) * STEP) + (0.5 - q);
            let gaussian = (C64::I * (z * z * TAU + PI * q * q)).exp();
            let mut value = gaussian / (C64::I * 2.0 * ((z + q) * PI).sin()) * direction * STEP;
            for integral in &mut integrals {
                *integral += value;
                value *= z;
            }
        }
        integrals
    }).collect()
});

/// # 鞍点の近くでの、被積分関数の展開
///
/// x = x0 + z として、 x^-s e^(πix^2) = x0^-s e^(πix0^2) e^(2πiz^2) Σ c_m z^m とおくと、
/// 両辺の対数微分から、 c_m は次の漸化式を満たす
///
///   x0 (m + 1) c_(m+1) = -(s - 2πix0^2 + m) c_m - 2πi c_(m-2)
struct SaddleExpansion {
    /// s - 2πix0^2
    offset: C64,
    /// c_m, c_(m-1), c_(m-2)
    coefficients: [C64; 3],
    /// その s についての微分
    derivatives: [C64; 3],
    /// Σ c_m I_m と、その s についての微分
    sums: Pair<f64>,
}

impl SaddleExpansion {
    fn new(offset: C64) -> Self {
        Self {
            offset,
            coefficients: [C64::ONE, C64::ZERO, C64::ZERO],
            derivatives: [C64::ZERO; 3],
            sums: (C64::ZERO, C64::ZERO),
        }
    }

    /// # m 番目の項を加えて、係数を m + 1 番目に進める
    ///
    /// ## Returns
    /// 加えた項の大きさ
    #[inline(always)]
    fn step(&mut self, m: f64, integral: C64, x0_inv: f64) -> f64 {
        let ([c0, c1, c2], [d0, d1, d2]) = (self.coefficients, self.derivatives);
        let terms = (c0 * integral, d0 * integral);
        self.sums.0 += terms.0;
        self.sums.1 += terms.1;

        let factor = -x0_inv / (m + 1.0);
        let a = self.offset + m;
        // 2πi z
        let rotate = |z: C64| C64::new(-TAU * z.im, TAU * z.re);
        self.coefficients = [(a * c0 + rotate(c2)) * factor, c0, c1];
        self.derivatives = [(a * d0 + c0 + rotate(d2)) * factor, d0, d1];
        terms.0.l1_norm() + terms.1.l1_norm()
    }
}

/// # 虚部が大きい点で、ζ(s) と ζ'(s) を求める. この公式を使わない範囲なら None
pub(super) fn zeta_from_riemann_siegel(s: C64) -> Option<Pair<f64>> {
    // NaN も範囲外になる
    let is_applicable = (MIN_IM..=MAX_SERIES_IM).contains(&s.im.abs()) && (s.re - 0.5).abs() <= MAX_RE_OFFSET;
    if !is_applicable {
        return None;
    }
    if s.im < 0.0 {
        let (value, derivative) = zeta_upper_half(s.conj());
        return Some((value.conj(), derivative.conj()));
    }
    Some(zeta_upper_half(s))
}

fn zeta_upper_half(s: C64) -> Pair<f64> {
    /// 級数の項数の上限. √(MAX_SERIES_IM / 2π) より大きい値
    const MAX_COUNT: usize = 127;
    const _: () = assert!((MAX_COUNT * MAX_COUNT) as f64 * TAU > MAX_SERIES_IM);

    // 被積分関数の鞍点は √(t / 2π) にある. 積分を表にした点のうち、最も近い点 x0 = n + j / NODES で展開する
    let saddle = (s.im / TAU).sqrt();
    let n = saddle.trunc();
    let j = ((saddle - n) * NODES as f64).round() as usize;
    let x0 = n + j as f64 / NODES as f64;
    let count = n as usize;

    let mut terms = [(C64::ZERO, 0.0); MAX_COUNT + 1];
    let terms = &mut terms[..=count];
    fill_terms(s, terms);
    // Σ n^-s と Σ n^(s-1) と、それぞれの導関数. 後者は conj(R(1 - conj(s))) の級数になる
    let mut direct = (C64::ZERO, C64::ZERO);
    let mut reflected = (C64::ZERO, C64::ZERO);
    for (n, &(power, ln)) in terms.iter().enumerate().skip(1).rev() {
        direct.0 += power;
        direct.1 -= power * ln;
        // n^(s-1) = 1 / (n n^-s)
        let power = power.conj() / (n as f64 * power.norm_sqr());
        reflected.0 += power;
        reflected.1 += power * ln;
    }

    // R(s) と R(1 - conj(s)) の引数は、実部だけが異なる
    let offset_im = s.im - TAU * x0 * x0;
    let mut expansions = [s.re, 1.0 - s.re].map(|re| SaddleExpansion::new(C64::new(re, offset_im)));
    let x0_inv = 1.0 / x0;
    let mut negligible_terms = 0;
    for (m, &integral) in INTEGRALS[j].iter().enumerate() {
        let size = expansions.each_mut().map(|expansion| expansion.step(m as f64, integral, x0_inv));
        // 漸化式が3つ前の係数を使うので、3項続けて無視できるまで続ける
        negligible_terms = if size[0].max(size[1]) < 0.25 * f64::EPSILON { negligible_terms + 1 } else { 0 };
        if negligible_terms == 3 {
            break;
        }
    }

    // sin(π(z + x0)) = (-1)^n sin(π(z + q)) なので、補正には x0^-s e^(πix0^2) (-1)^n を掛ける.
    // e^(πix0^2) (-1)^n = e^(πiq^2) e^(2πinq) で、 e^(πiq^2) は I_m(q) に含めてある
    let ln_x0 = x0.ln();
    let turns = (count * j % NODES) as f64 / NODES as f64;
    let phase = C64::cis(TAU * turns) * C64::cis(-s.im * ln_x0);
    let [remainder, reflected_remainder] = expansions.map(|SaddleExpansion { offset, sums: (sum, derivative), .. }| {
        let factor = phase * (-offset.re * ln_x0).exp();
        (factor * sum, factor * (derivative - sum * ln_x0))
    });
    let direct = (direct.0 + remainder.0, direct.1 + remainder.1);
    // conj(R(1 - conj(s))) を s で微分すると、符号が反転する
    let reflected = (reflected.0 + reflected_remainder.0.conj(), reflected.1 - reflected_remainder.1.conj());

    let (chi, chi_derivative) = chi(s);
    (
        direct.0 + chi * reflected.0,
        direct.1 + chi_derivative * reflected.0 + chi * reflected.1,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::multi_precision::{
        CalcComplex,
        ComplexF106,
    };
    use crate::special_function::zeta::Zeta;
    use rayon::prelude::*;

    /// 項数や展開の中心が切り替わる境界の両側を含めて、別の公式で計算する F106 と一致すること
    #[test]
    fn agrees_with_f106() {
        let saddle_im = |x: f64| TAU * x * x;
        let half_node = 0.5 / NODES as f64;
        let ims = [MIN_IM, 333.3, 612.0, 1.0e3, 5.0e3, 2.0e4, MAX_SERIES_IM].into_iter()
            .chain([7.0, 8.0, 20.0, 60.0, 7.0 + half_node, 31.5 + half_node].into_iter()
                .flat_map(|x| [saddle_im(x) - 1e-9, saddle_im(x) + 1e-9]));
        let points: Vec<C64> = ims
            .flat_map(|im| [-9.5, -3.2, 0.0, 0.5, 1.0, 4.1, 10.5].map(|re| C64::new(re, im)))
            .collect();
        points.par_iter().for_each(|&s| {
            let (value, derivative) = zeta_from_riemann_siegel(s).unwrap();
            let exact = ComplexF106::from_c64(s).zeta_pair();
            let exact = (exact.0.to_c64(), exact.1.to_c64());
            // n^-s の指数の丸め誤差が |s| に比例する
            let tolerance = 32.0 * f64::EPSILON * s.norm();
            let errors = (
                (value - exact.0).norm() / (exact.0.norm() + exact.1.norm()),
                (derivative - exact.1).norm() / exact.1.norm(),
            );
            assert!(errors.0 <= tolerance && errors.1 <= tolerance, "{s}: {errors:?} > {tolerance:e}");
        });
    }

    #[test]
    fn is_symmetric_about_real_axis() {
        let s = C64::new(0.3, 1234.5);
        let (upper, lower) = (zeta_from_riemann_siegel(s).unwrap(), zeta_from_riemann_siegel(s.conj()).unwrap());
        assert_eq!((upper.0.conj(), upper.1.conj()), lower);
    }

    #[test]
    fn rejects_arguments_out_of_range() {
        for (re, im) in [
            (0.5, 299.9), (0.5, 1.1e5), (0.5, -1.1e5), (10.6, 1e3), (-9.6, 1e3),
            (f64::NAN, 1e3), (0.5, f64::NAN), (0.5, f64::INFINITY), (f64::NEG_INFINITY, 1e3),
        ] {
            assert!(zeta_from_riemann_siegel(C64::new(re, im)).is_none(), "{re}, {im}");
        }
    }
}
