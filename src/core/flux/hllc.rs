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

    // pub fn hllc_flux(left: &Primitive, right: &Primitive, n: [f64; 3]) -> Conservative{
    //     let u_l = left.to_conservative()
    //     let u_r = right.to_conservative();
    //
    //     let vn_l = left.u[0] * n[0] + left.u[1] * n[1] + left.u[2] * n[2];
    //     let vn_r = right.u[0] * n[0] + right.u[1] * n[1] + right.u[2] * n[2];
    //
    //     let sqrt_rho_l = left.rho.sqrt();
    //     let sqrt_rho_r = right.rho.sqrt();
    //     let inv_denom = 1.0 / (sqrt_rho_l + sqrt_rho_r);
    //
    //     let roe_u = [
    //         (sqrt_rho_l * left.u[0] + sqrt_rho_r * right.u[0]) * inv_denom,
    //         (sqrt_rho_l * left.u[1] + sqrt_rho_r * right.u[1]) * inv_denom,
    //         (sqrt_rho_l * left.u[2] + sqrt_rho_r * right.u[2]) * inv_denom,
    //     ];
    //     let roe_vn = roe_u[0] * n[0] + roe_u[1] * n[1] + roe_u[2] * n[2];
    //
    //     let hl = (u_l.energy + left.p) / left.rho;
    //     let hr = (u_l.energy + right.p) / right.rho;
    //     let roe_h = (sqrt_rho_l)
    // }
}