//! gamma_big.rs
//!
//! F256 / F512 の、複素数引数の Gamma 関数と Digamma 関数
//!
//! 精度ごとに係数表を用意しなくて済むように、どちらも漸化式で |z| を大きくしてから漸近展開で計算する

use dashu::integer::UBig;
use formulac::core::Real;
use num_complex::Complex;
use num_traits::{
    One,
    Zero,
};
use once_cell::sync::Lazy;

use super::gamma::{
    Digamma,
    Gamma,
};
use crate::multi_precision::{
    big_float::{
        BigFloat,
        Wide,
    },
    ComplexMath,
    RealMath,
    WrappedComplex,
};

/// 漸近展開に用意する項数. F512 でも、|z| >= min_norm なら、これより少ない項数で収束する
const MAX_TERMS: usize = 120;

/// B_2k / 2k (k = 1..=MAX_TERMS). B_2k はベルヌーイ数
pub(super) static BERNOULLI: Lazy<Vec<Wide>> = Lazy::new(|| {
    // 正接数 T_k から、 B_2k / 2k = (-1)^(k-1) T_k / (4^k (4^k - 1)) で求める.
    // T_k は整数の加算と乗算だけで正確に求められる (Brent, Harvey, "Fast computation of Bernoulli, Tangent and Secant numbers")
    let mut tangent = vec![UBig::ONE; MAX_TERMS + 1];
    for k in 2..=MAX_TERMS {
        tangent[k] = &tangent[k - 1] * UBig::from(k - 1);
    }
    for k in 2..=MAX_TERMS {
        for j in k..=MAX_TERMS {
            tangent[j] = &tangent[j - 1] * UBig::from(j - k) + &tangent[j] * UBig::from(j - k + 2);
        }
    }
    tangent.iter().enumerate().skip(1)
        .map(|(k, t)| {
            let pow4 = Wide::pow2(2 * k as i32);
            let value = Wide::from_ubig(t) / (pow4 * (pow4 - Wide::one()));
            if k % 2 == 1 { value } else { -value }
        })
        .collect()
});

static SQRT_TAU: Lazy<Wide> = Lazy::new(|| Wide::tau().sqrt());

/// 漸近展開が十分に収束する |z| の下限
///
/// 展開の誤差は exp(-2π|z|) 程度までしか小さくならないので、必要なビット数に比例して大きくする
const fn min_norm<const N: usize>() -> f64 {
    // exp(-2π * 0.16 * bits) ~ 2^(-1.45 * bits)
    0.16 * BigFloat::<N>::BITS as f64
}

/// 漸近展開を使える大きさにするために、z に 1 を足す回数. 実部が 0.5 以上であること
fn shift_count<const N: usize>(z: &Complex<BigFloat<N>>) -> u32 {
    let (re, im) = (z.re.to_f64(), z.im.to_f64());
    let min_re = (min_norm::<N>().powi(2) - im * im).max(0.0).sqrt();
    // NaN の場合は 0 になる
    (min_re - re).ceil().max(0.0) as u32
}

/// # Σ (B_2k / 2k) / divisor(k) / z^(2k) を求める
fn asymptotic_series<const N: usize>(z_inv: Complex<BigFloat<N>>, divisor: impl Fn(usize) -> f64) -> Complex<BigFloat<N>> {
    let exponent = |z: &Complex<BigFloat<N>>| z.re.exponent().max(z.im.exponent());

    let z2_inv = z_inv * z_inv;
    let mut power = Complex::one();
    let mut sum = Complex::<BigFloat<N>>::zero();
    for (i, bernoulli) in BERNOULLI.iter().enumerate() {
        let k = i + 1;
        power *= z2_inv;
        let term = power * (bernoulli.resize() / BigFloat::from_f64(divisor(k)));
        sum += term;
        // 0 と NaN の指数は None で、どの値よりも小さい
        if exponent(&term) < exponent(&sum).map(|exp| exp - BigFloat::<N>::BITS as i32) || exponent(&term).is_none() {
            break;
        }
    }
    sum
}

/// z に最も近い整数 n と、 z - n を求める
fn split_nearest_integer<const N: usize>(z: Complex<BigFloat<N>>) -> (BigFloat<N>, Complex<BigFloat<N>>) {
    let half = BigFloat::from_f64(if z.re.is_sign_negative() { -0.5 } else { 0.5 });
    let n = (z.re + half).trunc();
    (n, Complex::new(z.re - n, z.im))
}

/// 相反公式で実部を 0.5 以上にする必要があるかどうか
fn needs_reflection<const N: usize>(z: &Complex<BigFloat<N>>) -> bool {
    z.re < BigFloat::from_f64(0.5)
}

fn gamma<const N: usize>(z: Complex<BigFloat<N>>) -> Complex<BigFloat<N>> {
    let one = Complex::one();
    if needs_reflection(&z) {
        // Γ(z) = π / (sin(πz) Γ(1 - z)), sin(πz) = (-1)^n sin(π(z - n))
        // πz のまま計算すると、極の近くで πz の丸め誤差が拡大される
        let (n, rest) = split_nearest_integer(z);
        if rest.is_zero() {
            return Complex::new(BigFloat::INFINITY, BigFloat::zero());
        }
        let pi = BigFloat::pi();
        let is_odd = !n.mul_pow2(-1).fract().is_zero();
        let sin = ComplexMath::sin(rest * if is_odd { -pi } else { pi });
        return Complex::from(pi) / (sin * gamma(one - z));
    }

    // Γ(z) = Γ(z + m) / (z (z + 1) ... (z + m - 1))
    let mut product = one;
    let mut q = z;
    for _ in 0..shift_count(&z) {
        product *= q;
        q += one;
    }

    // ln Γ(q) = (q - 1/2) ln q - q + ln(2π) / 2 + Σ B_2k / (2k (2k - 1) q^(2k - 1))
    let series = q * asymptotic_series(one / q, |k| (2 * k - 1) as f64);
    let half = Complex::from(BigFloat::pow2(-1));
    let ln_gamma = (q - half) * ComplexMath::ln(q) - q + series;
    ComplexMath::exp(ln_gamma) * SQRT_TAU.resize() / product
}

fn digamma<const N: usize>(z: Complex<BigFloat<N>>) -> Complex<BigFloat<N>> {
    let one = Complex::one();
    if needs_reflection(&z) {
        // ψ(z) = ψ(1 - z) - π cot(πz)
        let (_, rest) = split_nearest_integer(z);
        let pi = BigFloat::pi();
        return digamma(one - z) - Complex::from(pi) / ComplexMath::tan(rest * pi);
    }

    // ψ(z) = ψ(z + m) - Σ 1 / (z + i)
    let mut sum = Complex::zero();
    let mut q = z;
    for _ in 0..shift_count(&z) {
        sum += one / q;
        q += one;
    }

    // ψ(q) = ln q - 1 / 2q - Σ B_2k / (2k q^2k)
    let q_inv = one / q;
    ComplexMath::ln(q) - q_inv * BigFloat::pow2(-1) - asymptotic_series(q_inv, |_| 1.0) - sum
}

pub(super) fn resize<const N: usize, const M: usize>(z: Complex<BigFloat<N>>) -> Complex<BigFloat<M>> {
    Complex::new(z.re.resize(), z.im.resize())
}

/// 仮数の桁数 => 途中の計算に使う桁数
///
/// ln Γ(q) は数百になり、その丸め誤差が Γ(q) の相対誤差になるので、1桁多くする
macro_rules! impl_gamma {
    ($($n:literal => $guarded:literal),*) => {
        $(
            impl Gamma for WrappedComplex<BigFloat<$n>> {
                fn gamma(&self) -> Self { Self(resize(gamma::<$guarded>(resize(self.0)))) }
            }

            impl Digamma for WrappedComplex<BigFloat<$n>> {
                fn digamma(&self) -> Self { Self(resize(digamma::<$guarded>(resize(self.0)))) }
            }
        )*
    };
}
impl_gamma!(4 => 5, 8 => 9);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::multi_precision::{
        CalcComplex,
        ComplexF106,
        F106,
        F256,
        F512,
    };
    use formulac::core::ComplexNum;

    /// 許容する相対誤差. 公式の両辺で引数の丸め誤差が拡大されるので、精度の限界より大きくする
    const EPSILON_F256: f64 = 1.0e-74;
    const EPSILON_F512: f64 = 1.0e-151;

    const POINTS: [(f64, f64); 16] = [
        (0.3, 0.7), (1.0, 1.0), (0.5, 0.0), (2.5, -3.0), (-0.4, 0.2), (-3.7, 1.1), (-12.3, -0.01), (0.1, 30.0),
        (0.6, 45.0), (-5.5, 60.0), (30.0, 5.0), (41.5, 0.5), (90.0, -20.0), (0.001, -0.002), (-60.2, 0.3), (7.0, 100.0),
    ];

    fn c<const N: usize>(re: f64, im: f64) -> WrappedComplex<BigFloat<N>> {
        WrappedComplex(Complex::new(BigFloat::from_f64(re), BigFloat::from_f64(im)))
    }

    fn relative_error<const N: usize>(actual: WrappedComplex<BigFloat<N>>, expected: WrappedComplex<BigFloat<N>>) -> f64 {
        ((actual - expected).abs() / expected.abs()).to_f64()
    }

    fn assert_close<const N: usize>(
        actual: WrappedComplex<BigFloat<N>>, expected: WrappedComplex<BigFloat<N>>, epsilon: f64, name: &str,
    ) {
        let error = relative_error(actual, expected);
        assert!(error <= epsilon, "{name}: {error}");
    }

    fn check_known_values<const N: usize>(epsilon: f64)
    where WrappedComplex<BigFloat<N>>: Gamma + Digamma
    {
        let real = |v: BigFloat<N>| WrappedComplex(Complex::from(v));
        let mut factorial = BigFloat::one();
        for n in 1..=60 {
            assert_close(c(n.into(), 0.0).gamma(), real(factorial), epsilon, "Γ(n)");
            factorial *= BigFloat::from_f64(n.into());
        }
        let sqrt_pi = BigFloat::pi().sqrt();
        assert_close(c(0.5, 0.0).gamma(), real(sqrt_pi), epsilon, "Γ(1/2)");
        assert_close(c(-0.5, 0.0).gamma(), real(-sqrt_pi.mul_pow2(1)), epsilon, "Γ(-1/2)");

        // ψ(1) - ψ(1/2) = 2 ln2, ψ(1/4) - ψ(3/4) = -π
        let difference = c(1.0, 0.0).digamma() - c(0.5, 0.0).digamma();
        assert_close(difference, real(BigFloat::ln_2().mul_pow2(1)), epsilon, "ψ(1) - ψ(1/2)");
        let difference = c(0.25, 0.0).digamma() - c(0.75, 0.0).digamma();
        assert_close(difference, real(-BigFloat::pi()), epsilon, "ψ(1/4) - ψ(3/4)");
    }

    #[test]
    fn matches_known_values() {
        check_known_values::<4>(EPSILON_F256);
        check_known_values::<8>(EPSILON_F512);

        let euler: F256 = "0.5772156649015328606065120900824024310421593359399235988057672348848677".parse().unwrap();
        assert!((c::<4>(1.0, 0.0).digamma().re() + euler).to_f64().abs() < 1e-69);
    }

    /// 倍数公式と漸化式が成り立つこと. z と 2z で、漸化式と漸近展開の使われ方が異なる
    fn check_identities<const N: usize>(epsilon: f64)
    where WrappedComplex<BigFloat<N>>: Gamma + Digamma
    {
        let half = c::<N>(0.5, 0.0);
        let one = c::<N>(1.0, 0.0);
        let two = c::<N>(2.0, 0.0);
        let real = |v: BigFloat<N>| WrappedComplex(Complex::from(v));
        for (re, im) in POINTS {
            let z = c::<N>(re, im);
            let name = format!("({re}, {im})");
            assert_close((z + one).gamma(), z * z.gamma(), epsilon, &format!("recurrence of Γ {name}"));
            assert_close((z + one).digamma(), z.digamma() + one / z, epsilon, &format!("recurrence of ψ {name}"));

            // Γ(z) Γ(z + 1/2) = 2^(1 - 2z) √π Γ(2z)
            let scale = ((one - two * z) * real(BigFloat::ln_2())).exp() * real(BigFloat::pi().sqrt());
            assert_close(z.gamma() * (z + half).gamma(), scale * (two * z).gamma(), epsilon, &format!("duplication of Γ {name}"));
            // ψ(z) + ψ(z + 1/2) = 2 ψ(2z) - 2 ln2
            let expected = two * ((two * z).digamma() - real(BigFloat::ln_2()));
            assert_close(z.digamma() + (z + half).digamma(), expected, epsilon, &format!("duplication of ψ {name}"));
        }
    }

    #[test]
    fn f256_satisfies_identities() {
        check_identities::<4>(EPSILON_F256);
    }

    #[test]
    fn f512_satisfies_identities() {
        check_identities::<8>(EPSILON_F512);
    }

    /// 漸近展開を始める大きさが異なる F512 や、別の方法で計算する F106 と一致すること
    #[test]
    fn precisions_agree() {
        const EPSILON: f64 = 4.0 * <F256 as RealMath>::EPSILON;
        let shrink = |z: WrappedComplex<F512>| WrappedComplex(resize(z.0));
        let to_f106 = |v: F256| {
            let hi = v.to_f64();
            F106::from_f64(hi) + F106::from_f64((v - F256::from_f64(hi)).to_f64())
        };
        for (re, im) in POINTS {
            let (z, w) = (c::<4>(re, im), c::<8>(re, im));
            assert_close(z.gamma(), shrink(w.gamma()), EPSILON, &format!("Γ({re}, {im})"));
            assert_close(z.digamma(), shrink(w.digamma()), EPSILON, &format!("ψ({re}, {im})"));

            let low = ComplexF106::from_c64(Complex::new(re, im));
            for (actual, expected) in [(low.gamma(), z.gamma()), (low.digamma(), z.digamma())] {
                let expected = ComplexF106::from_parts(to_f106(expected.re()), to_f106(expected.im()));
                let error = ((actual - expected).abs() / expected.abs()).to_f64();
                assert!(error < 1e-27, "({re}, {im}): {error}");
            }
        }
    }

    /// 極のすぐ近くでも、相対誤差が大きくならないこと
    #[test]
    fn stays_accurate_near_poles() {
        let d = BigFloat::<4>::pow2(-150);
        let euler = -c::<4>(1.0, 0.0).digamma().re();
        // z = -3 + d で Γ(z) = -1/6 (1/d + ψ(4) + O(d)), ψ(z) = -1/d + ψ(4) + O(d)
        let z = WrappedComplex(Complex::from(BigFloat::from_f64(-3.0) + d));
        let psi_4 = BigFloat::from_f64(11.0) / BigFloat::from_f64(6.0) - euler;
        let gamma = -(BigFloat::one() / d + psi_4) / BigFloat::from_f64(6.0);
        assert_close(z.gamma(), WrappedComplex(Complex::from(gamma)), 1e-73, "Γ");
        assert_close(z.digamma(), WrappedComplex(Complex::from(psi_4 - BigFloat::one() / d)), 1e-73, "ψ");
    }

    #[test]
    fn terminates_for_special_arguments() {
        for (re, im) in [
            (0.0, 0.0), (-4.0, 0.0), (1e30, 0.0), (-1e30, 1.0), (1.0, 1e30), (1e300, 1e300), (f64::NAN, 0.0),
            (f64::INFINITY, 0.0), (f64::NEG_INFINITY, f64::INFINITY),
        ] {
            let z = c::<4>(re, im);
            let _ = (z.gamma(), z.digamma());
        }
        assert_eq!(c::<4>(-4.0, 0.0).gamma().re(), BigFloat::INFINITY);
        assert!(c::<4>(f64::NAN, 0.0).gamma().re().is_nan());
    }
}
