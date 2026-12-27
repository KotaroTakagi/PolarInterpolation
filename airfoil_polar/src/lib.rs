#![no_std]

#[cfg(all(feature = "f32", feature = "f64"))]
compile_error!("feature `f32` と `f64` は同時に有効にできません。--no-default-features を付けてください。");

#[cfg(not(any(feature = "f32", feature = "f64")))]
compile_error!("feature `f32` または `f64` のどちらかを有効にしてください。");

#[cfg(feature = "f32")]
type Float = f32;
#[cfg(feature = "f64")]
type Float = f64;

#[derive(Clone, Copy, Debug)]
pub struct AirfoilPolar {
    pub breaks: &'static [Float],
    pub pp_cl: &'static [[Float; 4]],
    pub pp_cd: &'static [[Float; 4]],
    pub pp_cm: &'static [[Float; 4]],
}

impl AirfoilPolar {
    /// `alpha`は呼び出し側で`[-\pi,\pi)`にラップ
    #[inline(always)]
    pub fn calc_wrenchfac(&self, alpha: Float) -> PolarWrenchFac {
        let last = self.pp_cl.len() - 1;
        let seg = self.breaks.partition_point(|&b| b <= alpha).saturating_sub(1).min(last);
        let t = alpha - self.breaks[seg];
        PolarWrenchFac {
            cl: pp_eval(&self.pp_cl[seg], t),
            cd: pp_eval(&self.pp_cd[seg], t),
            cm: pp_eval(&self.pp_cm[seg], t),
        }
    }

    /// `alpha`は呼び出し側で`[-\pi,\pi)`にラップ
    #[inline(always)]
    pub fn calc_wrenchfac_deriv(&self, alpha: Float) -> PolarWrenchFacDeriv {
        let last = self.pp_cl.len() - 1;
        let seg = self.breaks.partition_point(|&b| b <= alpha).saturating_sub(1).min(last);
        let t = alpha - self.breaks[seg];
        PolarWrenchFacDeriv {
            dcl: pp_eval_deriv(&self.pp_cl[seg], t),
            dcd: pp_eval_deriv(&self.pp_cd[seg], t),
            dcm: pp_eval_deriv(&self.pp_cm[seg], t),
        }
    }

    /// `alpha`は呼び出し側で`[-\pi,\pi)`にラップ
    #[inline(always)]
    pub fn calc_wrenchfac_and_deriv(&self, alpha: Float) -> (PolarWrenchFac, PolarWrenchFacDeriv) {
        let last = self.pp_cl.len() - 1;
        let seg = self.breaks.partition_point(|&b| b <= alpha).saturating_sub(1).min(last);
        let t = alpha - self.breaks[seg];
        (
            PolarWrenchFac {
                cl: pp_eval(&self.pp_cl[seg], t),
                cd: pp_eval(&self.pp_cd[seg], t),
                cm: pp_eval(&self.pp_cm[seg], t),
            },
            PolarWrenchFacDeriv {
                dcl: pp_eval_deriv(&self.pp_cl[seg], t),
                dcd: pp_eval_deriv(&self.pp_cd[seg], t),
                dcm: pp_eval_deriv(&self.pp_cm[seg], t),
            },
        )
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PolarWrenchFac {
    cl: Float,
    cd: Float,
    cm: Float,
}

#[derive(Clone, Copy, Debug)]
pub struct PolarWrenchFacDeriv {
    dcl: Float,
    dcd: Float,
    dcm: Float,
}

impl PolarWrenchFac {
    #[inline(always)]
    pub fn get_cl(&self) -> Float {
        self.cl
    }
    #[inline(always)]
    pub fn get_cd(&self) -> Float {
        self.cd
    }
    #[inline(always)]
    pub fn get_cm(&self) -> Float {
        self.cm
    }
}

impl PolarWrenchFacDeriv {
    #[inline(always)]
    pub fn get_dcl(&self) -> Float {
        self.dcl
    }
    #[inline(always)]
    pub fn get_dcd(&self) -> Float {
        self.dcd
    }
    #[inline(always)]
    pub fn get_dcm(&self) -> Float {
        self.dcm
    }
}

#[inline(always)]
fn pp_eval(pp: &[Float; 4], t: Float) -> Float {
    ((pp[0] * t + pp[1]) * t + pp[2]) * t + pp[3]
}

#[inline(always)]
fn pp_eval_deriv(pp: &[Float; 4], t: Float) -> Float {
    ((3.0 * pp[0]) * t + (2.0 * pp[1])) * t + pp[2]
}