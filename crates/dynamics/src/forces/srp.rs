use nalgebra::{SMatrix, SVector};
use std::f64::consts::PI;

const SOLAR_LUMINOSITY: f64 = 3.8e26; // W
const SPEED_OF_LIGHT: f64 = 299792458.0; // m/s

/// Acceleration outputs in meters/second^2
pub fn srp_acceleration(
    r_sc: SVector<f64, 3>,
    r_sun: SVector<f64, 3>,
    area_mass_ratio: f64,
    reflectivity: f64,
) -> SVector<f64, 3> {
    let r_sun_to_sc = r_sc - r_sun;
    let d_sun_to_sc = r_sun_to_sc.norm();
    let u_sun_to_sc = r_sun_to_sc / d_sun_to_sc;

    let i_s = SOLAR_LUMINOSITY / (4.0 * PI * d_sun_to_sc * d_sun_to_sc);

    let p = i_s / SPEED_OF_LIGHT;

    p * area_mass_ratio * reflectivity * u_sun_to_sc
}

pub fn srp_gradient(
    r_sc: SVector<f64, 3>,
    r_sun: SVector<f64, 3>,
    area_mass_ratio: f64,
    reflectivity: f64,
) -> SMatrix<f64, 3, 3> {
    let r_sun_to_sc = r_sc - r_sun;
    let d = r_sun_to_sc.norm();
    let u = r_sun_to_sc / d;

    let k = SOLAR_LUMINOSITY / (4.0 * PI * SPEED_OF_LIGHT) * area_mass_ratio * reflectivity;
    let scale = k / (d * d * d);
    scale * (SMatrix::<f64, 3, 3>::identity() - 3.0 * u * u.transpose())
}
