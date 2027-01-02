//shared between AUSM fluxes:
pub struct Conservative {
    pub density: f64,
    pub momentum: [f64; 3],
    pub energy: f64,
}

pub struct Primitive {
    pub density: f64,
    pub velocity: [f64; 3],
    pub pressure: f64,
    pub speed_of_sound: f64,
    pub heat_ratio: f64,
}

pub fn compute_ausm_flux(
    m_dot: f64,
    p_tilde: f64,
    psi_l: f64,
    psi_r: f64,
    normal: f64,
    point_a: [f64; 3],
    point_b: [f64; 3],
) -> [f64; 5] {
    let m_plus = 0.5 * (m_dot + m_dot.abs());
    let m_minus = 0.5 * (m_dot - m_dot.abs());
    let n = calculate_n(point_a, point_b);

    let flux = [
        m_dot + m_minus + (p_tilde * n[0]),
        m_dot + m_minus + (p_tilde * n[1]),
        m_dot + m_minus + (p_tilde * n[2]),
        m_dot + m_minus + (p_tilde * n[3]),
        m_dot + m_minus + (p_tilde * n[4]),
    ];
    return flux;
}

pub fn calculate_n(point_a: [f64; 3], point_b: [f64; 3]) -> [f64; 5] {
    let cx = point_a[1] * point_b[2] - point_a[2] * point_b[1];
    let cy = point_a[2] * point_b[0] - point_a[0] * point_b[2];
    let cz = point_a[0] * point_b[1] - point_a[1] * point_b[0];

    return [0.0, cx, cy, cz, 0.0];
}

fn calculate_psi() -> f64 {
    todo!("make this fn")
}

fn calculate_h(energy: f64, density: f64, pressure: f64) -> f64 {
    return energy + (pressure / density);
}
