//shared between AUSM fluxes:
pub struct Conservative{
    pub density: f64,
    pub momentum: [f64; 3],
    pub energy: f64,
}

pub struct Primitive{
    pub density: f64,
    pub velocity: [f64; 3],
    pub pressure: f64,
    pub speed_of_sound: f64,
    pub heat_ratio: f64,
}

