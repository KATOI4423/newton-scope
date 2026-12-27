//! consts.rs
//!
//! BigFloat の数学定数
//!
//! 整数演算で求めた級数の値を、上位の桁から切り出したもの

use super::BigFloat;

/// BigFloat より長い桁数を持つ正の定数. 桁の並びと指数の意味は BigFloat と同じ
pub(super) struct Constant<const L: usize> {
    exp: i32,
    limbs: [u64; L],
}

impl<const L: usize> Constant<L> {
    /// 四捨五入した値を返す
    pub fn get<const N: usize>(&self) -> BigFloat<N> {
        BigFloat::from_mantissa(&self.limbs).mul_pow2(self.exp)
    }

    /// # 値を上位と下位の2つに分ける
    ///
    /// 上位は最下位の64ビットが 0 なので、64ビット以下の整数を掛けても丸め誤差が生じない
    pub fn split<const N: usize>(&self) -> (BigFloat<N>, BigFloat<N>) {
        let (low, high) = self.limbs.split_at(L - (N - 1));
        let hi = BigFloat::from_mantissa(high).mul_pow2(self.exp);
        let lo = BigFloat::from_mantissa(low);
        (hi, lo.mul_pow2(self.exp - (high.len() * u64::BITS as usize) as i32))
    }
}

/// π
pub(super) const PI: Constant<17> = Constant {
    exp: 2,
    limbs: [
        0x69163fa8fd24cf5f, 0x98da48361c55d39a, 0xc2007cb8a163bf05, 0x49286651ece45b3d,
        0xae9f24117c4b1fe6, 0xee386bfb5a899fa5, 0x0bff5cb6f406b7ed, 0xf44c42e9a637ed6b,
        0xe485b576625e7ec6, 0x4fe1356d6d51c245, 0x302b0a6df25f1437, 0xef9519b3cd3a431b,
        0x514a08798e3404dd, 0x020bbea63b139b22, 0x29024e088a67cc74, 0xc4c6628b80dc1cd1,
        0xc90fdaa22168c234,
    ],
};

/// ln(2)
pub(super) const LN_2: Constant<17> = Constant {
    exp: 0,
    limbs: [
        0x07f4ca11fb5bfb90, 0xda2d97c50f3fd5c6, 0x655fa1872f20e3a2, 0xf5dfa6bd38303248,
        0x72ce87b19d6548ca, 0x256fa0ec7657f74b, 0xb9ea9bc3b136603b, 0x1acbda11317c387e,
        0x3e96ca16224ae8c5, 0x27573b291169b825, 0xed2eae35c1382144, 0x559552fb4afa1b10,
        0xe7b876206debac98, 0x8a0d175b8baafa2b, 0x40f343267298b62d, 0xc9e3b39803f2f6af,
        0xb17217f7d1cf79ab,
    ],
};

/// ln(10)
pub(super) const LN_10: Constant<10> = Constant {
    exp: 2,
    limbs: [
        0x765aa6c3b0d831fb, 0x782cf8a28a8c911e, 0xfb8f788402e516d6, 0x2c622418410be2da,
        0xcc70cbc02c5f0d68, 0x962f02d7b1a8105c, 0x83c61e8201f02d72, 0xe28fecf9da5df90e,
        0xea56d62b82d30a28, 0x935d8dddaaa8ac16,
    ],
};

/// e
pub(super) const E: Constant<10> = Constant {
    exp: 2,
    limbs: [
        0x856365553ded1af3, 0x2433f51f5f066ed0, 0xd3df1ed5d5fd6561, 0xf681b202aec4617a,
        0x7d2fe363630c75d8, 0xcc939dce249b3ef9, 0xa9e13641146433fb, 0xd8b9c583ce2d3695,
        0xafdc5620273d3cf1, 0xadf85458a2bb4a9a,
    ],
};

/// √2
pub(super) const SQRT_2: Constant<10> = Constant {
    exp: 1,
    limbs: [
        0x53059c6011bc337b, 0xd2202e8742af1f4e, 0x780487363dfa2768, 0x0f74a85e439c7b4a,
        0xa8b1fe6fdc83db39, 0x4afc83043ab8a2c3, 0xed17ac8583339915, 0x1d6f60ba893ba84c,
        0x597d89b3754abe9f, 0xb504f333f9de6484,
    ],
};
