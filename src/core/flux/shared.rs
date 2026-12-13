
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
    pub fn new(rho: f64, u: [f64; 3], p: f64, gamma: f64) -> Self{
        let a = (gamma * p / rho).sqrt();
        Self{
            rho,
            u,
            p,
            a,
            gamma,
        }
    }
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
impl std::ops::Add for Conservative{
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self {
            rho: self.rho + rhs.rho,
            rho_u: [
                self.rho_u[0] + rhs.rho_u[0],
                self.rho_u[1] + rhs.rho_u[1],
                self.rho_u[2] + rhs.rho_u[2],
            ],
            energy: self.energy + rhs.energy,
        }
    }
}

impl std::ops::Sub for Conservative{
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self{
            rho: self.rho - rhs.rho,
            rho_u: [
                self.rho_u[0] - rhs.rho_u[0],
                self.rho_u[1] - rhs.rho_u[1],
                self.rho_u[2] - rhs.rho_u[2],
            ],
            energy: self.energy - rhs.energy,
        }
    }
}

impl std::ops::Mul<f64> for Conservative{
    type Output = Self;
    #[inline]
    fn mul(self, rhs: f64) -> Self {
        Self {
            rho: self.rho * rhs,
            rho_u: [
                self.rho_u[0] * rhs,
                self.rho_u[1] * rhs,
                self.rho_u[2] * rhs,
            ],
            energy: self.energy * rhs,
        }
    }
}

impl std::ops::Div<f64> for Conservative {
    type Output = Self;
    #[inline]
    fn div(self, rhs: f64) -> Self {
        Self{
            rho: self.rho / rhs,
            rho_u: [
                self.rho_u[0] / rhs,
                self.rho_u[1] / rhs,
                self.rho_u[2] / rhs,
            ],
            energy: self.energy / rhs,
        }
    }
}

impl std::ops::Mul<Conservative> for f64{
    type Output = Conservative;
    #[inline]
    fn mul(self, rhs: Conservative) -> Conservative {
        rhs * self
    }
}