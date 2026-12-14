// use crate::core::flux::shared::{Conservative, Primitive};
//
// //check out https://www.researchgate.net/publication/268177691 and http://www.aero.ynu.ac.jp/Preprint_Kitamura2016CAF_AssessSLAU2.pdf
// pub fn slau2_flux(left: &Primitive, right: &Primitive, n: [f64; 3]) -> Conservative {
//     let u_l = left.to_conservative();
//     let u_r = right.to_conservative();
//
//     let vn_l = left.u[0] * n[0] + left.u[1] * n[1] + left.u[2] * n[2];
//     let vn_r = left.u[0] * n[0] + left.u[1] * n[1] + left.u[2] * n[2];
//
//     let h_l = (u_l.energy + left.p)/left.rho;
//     let h_r = (u_r.energy + right.p)/right.rho;
//
//     let a_bar = 0.5 * (left.a + right.a);
//     let inv_a_bar = 1.0 / a_bar;
//     let m_l = vn_l * inv_a_bar;
//     let m_r = vn_r * inv_a_bar;
//
//     let vel_sq_l = left.u[0] * left.u[0] + left.u[1] * left.u[1] + left.u[2] * left.u[2];
//     let vel_sq_r = right.u[0] * right.u[0] + right.u[1] * right.u[1] + right.u[2] * right.u[2];
//     let v_mag_bar = (0.5 * (vel_sq_l + vel_sq_r)).sqrt();
//
//     let m_hat = 1.0_f64.min(v_mag_bar * inv_a_bar);
//     let chi = (1.0 - m_hat) * (1.0 - m_hat);
//
//     let beta_plus = if m_l.abs >= 1.0 {
//         if m_l > 0.0 {
//             1.0
//         }else {
//             0.0
//         }
//     }else {
//         0.25 * (m_r - 1.0) * (m_r - 1.0) * (2.0 * m_r)
//     };
//
//
// }