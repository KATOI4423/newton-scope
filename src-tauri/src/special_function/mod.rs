//! special_function
//!
//! 特殊関数の実装

mod asymptotic;
mod beta;
pub(crate) mod gamma;
mod gamma_big;
mod zeta;

use formulac::{
    core::ComplexNum,
    functions::UserFn,
};

use beta::Beta;
use gamma::{
    Digamma,
    Gamma,
};
use zeta::Zeta;

/// # x * a + b を、使える命令のうち最も速い方法で計算する
///
/// wasm には FMA 命令がなく、`f64::mul_add` はソフトウェアで計算するので、大幅に遅くなる
#[inline]
fn mul_add(x: f64, a: f64, b: f64) -> f64 {
    if cfg!(target_arch = "wasm32") {
        x * a + b
    } else {
        x.mul_add(a, b)
    }
}

/// 数式で使える特殊関数を計算できる複素数型
pub(crate) trait SpecialFunctions: Gamma + Digamma + Beta + Zeta {}

impl<T: Gamma + Digamma + Beta + Zeta> SpecialFunctions for T {}

/// # 数式で使える特殊関数の一覧
///
/// ニュートン法で使うので、導関数も定義する
pub(crate) fn user_functions<C: ComplexNum + SpecialFunctions + 'static>() -> Vec<UserFn<C>> {
    let gamma = UserFn::new("gamma", |[z]: [C; 1]| z.gamma())
        .with_derivative([
            UserFn::new("gamma'", |[z]: [C; 1]| z.gamma() * z.digamma()),
        ]);
    let beta = UserFn::new("beta", |[a, b]: [C; 2]| C::beta(a, b))
        .with_derivative([
            UserFn::new("beta_a", |[a, b]: [C; 2]| C::beta_derivative(a, b)),
            UserFn::new("beta_b", |[a, b]: [C; 2]| C::beta_derivative(b, a)),
        ]);
    let zeta = UserFn::new("zeta", |[z]: [C; 1]| z.zeta())
        .with_derivative([
            UserFn::new("zeta'", |[z]: [C; 1]| z.zeta_derivative()),
        ]);
    [gamma, beta, zeta].into_iter()
        .map(|function| function.expect("The number of derivatives must be equal to the number of arguments"))
        .collect()
}
