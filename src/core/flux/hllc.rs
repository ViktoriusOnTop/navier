//based on https://arxiv.org/pdf/2106.10294
#[derive(Clone, Copy, Debug, Default)]
pub struct Conservative{
    pub rho: f64,
    pub rho_u: [f64; 3],
    pub energy: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Primitive{
    pub rho: f64,
    pub u: [f64; 3],
    pub p: f64,
    pub a: f64,
    pub gamma: f64,
}

impl Primitive{
    #[inline]
    pub fn to_conservative(&self) -> Conservative{
        let ke = 0.5 * self.rho * (self.u[0] * self.u[0] + self.u[1] * self.u[1] + self.u[2] * self.u[2]);
        Conservative{
            rho: self.rho,
            rho_u: [self.rho * self.u[0], self.rho * self.u[1], self.rho * self.u[2]],
            energy: self.p / (self.gamma - 1.0) + ke,
        }
    }

    #[inline]
    pub fn physical_flux(&self, u_cons: &Conservative, n: [f64; 3]) -> Conservative{
        let vn = self.u[0] * n[0] + self.u[1] * n[1] + self.u[2] * n[2];
        Conservative{
            rho: self.rho * vn,
            rho_u: [
                u_cons.rho_u[0] * vn + self.p * n[0],
                u_cons.rho_u[1] * vn + self.p * n[1],
                u_cons.rho_u[2] * vn + self.p * n[2],
            ],
            energy: (u_cons.energy + self.p) * vn,
        }
    }

    pub fn hllc_flux(left: &Primitive, right: &Primitive, n: [f64; 3]) -> Conservative{
        let u_l = left.to_conservative();
        let u_r = right.to_conservative();

        let vn_l = left.u[0] * n[0] + left.u[1] * n[1] + left.u[2] * n[2];
        let vn_r = right.u[0] * n[0] + right.u[1] * n[1] + right.u[2] * n[2];

        let sqrt_rho_l = left.rho.sqrt();
        let sqrt_rho_r = right.rho.sqrt();
        let inv_denom = 1.0 / (sqrt_rho_l + sqrt_rho_r);

        let roe_u = [
            (sqrt_rho_l * left.u[0] + sqrt_rho_r * right.u[0]) * inv_denom,
            (sqrt_rho_l * left.u[1] + sqrt_rho_r * right.u[1]) * inv_denom,
            (sqrt_rho_l * left.u[2] + sqrt_rho_r * right.u[2]) * inv_denom,
        ];
        let roe_vn = roe_u[0] * n[0] + roe_u[1] * n[1] + roe_u[2] * n[2];

        let hl = (u_l.energy + left.p) / left.rho;
        let hr = (u_r.energy + right.p) / right.rho;
        let roe_h = (sqrt_rho_l * hl  + sqrt_rho_r * hr  ) * inv_denom;
        let roe_gamma = 0.5 * (left.gamma + right.gamma);
        let roe_ke = 0.5 * (roe_u[0] * roe_u[0] + roe_u[1] * roe_u[1] + roe_u[2] * roe_u[2]);
        let roe_a = ((roe_gamma - 1.0) * (roe_h - roe_ke).max(1e-12)).sqrt();

        let s_l = (vn_l - left.a).min(roe_vn - roe_a);
        let s_r = (vn_r + right.a).max(roe_vn + roe_a);

        if 0.0 <= s_l {
            return left.physical_flux(&u_l, n)
        }

        if 0.0 >= s_r {
            return right.physical_flux(&u_r, n)
        }

        let lhs_num = right.p - left.p + left.rho * vn_l * (s_l - vn_l) - right.rho * vn_r * (s_r - vn_r);
        let lhs_den = left.rho * (s_l - vn_l) - right.rho * (s_r - vn_r);
        let s_star = lhs_num / lhs_den;

        let star_flux = |state: &Primitive, u_k: &Conservative, vn_k: f64, s_k: f64| -> Conservative{
            let f_k = state.physical_flux(&u_k, n);
            let factor = state.rho * (s_k - vn_k)/(s_k - s_star);
            let dv = s_star - vn_k;

            let u_star = Conservative{
                rho: factor,
                rho_u: [
                    factor * (state.u[0] + dv * n[0]),
                    factor * (state.u[1] + dv * n[1]),
                    factor * (state.u[2] + dv * n[2]),
                ],
                energy: factor * ((u_k.energy/state.rho)+dv*(s_star + state.p/(state.rho*(s_k-vn_k)))),
            };

            Conservative{
                rho: f_k.rho + s_k * (u_star.rho - u_k.rho),
                rho_u: [
                    f_k.rho_u[0] + s_k * (u_star.rho_u[0] - u_k.rho_u[0]),
                    f_k.rho_u[1] + s_k * (u_star.rho_u[1] - u_k.rho_u[1]),
                    f_k.rho_u[2] + s_k * (u_star.rho_u[2] - u_k.rho_u[2]),
                ],
                energy: f_k.energy + s_k * (u_star.energy - u_k.energy),
            }
        };

        if 0.0 <= s_star {
            star_flux(left, &u_l, vn_l, s_l)
        }else {
            star_flux(right, &u_r, vn_r, s_r)
        }
    }
}

impl Conservative{
    #[inline]
    pub fn to_primitive(&self, gamma: f64) -> Primitive{
        let rho = self.rho.max(1e-9);
        let inv_rho = 1.0 / rho;
        let u = [
            self.rho_u[0] * inv_rho,
            self.rho_u[1] * inv_rho,
            self.rho_u[2] * inv_rho,
        ];
        let ke = 0.5 * rho * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
        let p = ((gamma - 1.0) * (self.energy - ke)).max(1e-9);
        let a = (gamma * p * inv_rho).sqrt();

        Primitive{
            rho,
            u,
            p,
            a,
            gamma,
        }
    }
}