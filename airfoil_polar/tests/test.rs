#[path = "data/polar_mh102.rs"]
mod polar_mh102;
#[path = "data/polar_mh102_ref.rs"]
mod polar_mh102_ref;

use polar_mh102::POLAR_MH102;
use polar_mh102_ref::POLAR_MH102_REF;

#[cfg(feature = "f32")]
const TOL_VAL: f64 = 1e-4;
#[cfg(feature = "f32")]
const TOL_DERIV: f64 = 1e-3;

#[cfg(feature = "f64")]
const TOL_VAL: f64 = 1e-12;
#[cfg(feature = "f64")]
const TOL_DERIV: f64 = 1e-11;

#[test]
fn test_mh102_matches_matlab() {
    for &(a, cl_ref, cd_ref, cm_ref, dcl_ref, dcd_ref, dcm_ref) in POLAR_MH102_REF {
        #[cfg(feature = "f32")]
        let alpha = a as f32;
        #[cfg(feature = "f64")]
        let alpha = a;

        let (w, d) = POLAR_MH102.calc_wrenchfac_and_deriv(alpha);

        assert!(
    (w.get_cl() as f64 - cl_ref).abs() <= TOL_VAL,
    "CL mismatch at a={a}: rust={}, matlab={}, diff={}",
    w.get_cl(),
    cl_ref,
    (w.get_cl() as f64 - cl_ref).abs()
);
        assert!((w.get_cd() as f64 - cd_ref).abs() <= TOL_VAL, "CD mismatch at a={a}: rust={}, matlab={}, diff={}",
    w.get_cd(),
    cd_ref,
    (w.get_cd() as f64 - cd_ref).abs()
);
        assert!((w.get_cm() as f64 - cm_ref).abs() <= TOL_VAL, "Cm mismatch at a={a}: rust={}, matlab={}, diff={}",
    w.get_cm(),
    cm_ref,
    (w.get_cm() as f64 - cm_ref).abs()
);

        assert!((d.get_dcl() as f64 - dcl_ref).abs() <= TOL_DERIV, "dCL mismatch at a={a}: rust={}, matlab={}, diff={}",
    d.get_dcl(),
    dcl_ref,
    (d.get_dcl() as f64 - dcl_ref).abs()
);
        assert!((d.get_dcd() as f64 - dcd_ref).abs() <= TOL_DERIV, "dCD mismatch at a={a}: rust={}, matlab={}, diff={}",
    d.get_dcd(),
    dcd_ref,
    (d.get_dcd() as f64 - dcd_ref).abs()
);
        assert!((d.get_dcm() as f64 - dcm_ref).abs() <= TOL_DERIV, "dCm mismatch at a={a}: rust={}, matlab={}, diff={}",
    d.get_dcm(),
    dcm_ref,
    (d.get_dcm() as f64 - dcm_ref).abs()
);
    }
}