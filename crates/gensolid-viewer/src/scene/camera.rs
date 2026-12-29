//! Orthographic CAD camera. The GPU receives coordinates relative to the scene center.
use gensolid_math::{Aabb, Vec3};

/// Preset camera directions in a Z-up model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum View {
    /// Equal foreshortening on each axis.
    Iso,
    /// Looking along positive Y.
    Front,
    /// Looking down the Z axis.
    Top,
    /// Looking along negative X.
    Right,
}

/// Orbit, pan and cursor-anchored zoom. Screen positions use a top-left origin.
pub struct Camera {
    azimuth: f64,
    elevation: f64,
    pan: [f64; 2],
    zoom: f64,
    span: [f64; 2],
    diagonal: Vec3,
}

impl Camera {
    /// Frame an assembly using the model's world bounds.
    pub fn new(bounds: Aabb) -> Self {
        let mut camera = Self {
            azimuth: 0.0,
            elevation: 0.0,
            pan: [0.0; 2],
            zoom: 1.0,
            span: [1.0; 2],
            diagonal: bounds.diagonal(),
        };
        camera.preset(View::Iso);
        camera
    }

    /// Set orientation and refit.
    pub fn preset(&mut self, view: View) {
        use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
        (self.azimuth, self.elevation) = match view {
            View::Iso => (FRAC_PI_4, (1.0 / 3.0_f64.sqrt()).asin()),
            View::Front => (0.0, 0.0),
            View::Top => (0.0, FRAC_PI_2),
            View::Right => (FRAC_PI_2, 0.0),
        };
        self.fit();
    }

    /// Screen right, screen up and the direction towards the eye.
    pub fn axes(&self) -> [Vec3; 3] {
        let (s, c) = self.azimuth.sin_cos();
        let (v, h) = self.elevation.sin_cos();
        [
            Vec3::new(c, s, 0.0),
            Vec3::new(-s * v, c * v, h),
            Vec3::new(s * h, -c * h, v),
        ]
    }

    /// Center the complete assembly at the current orientation.
    pub fn fit(&mut self) {
        let [right, up, _] = self.axes();
        let projected = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs()).dot(self.diagonal);
        self.span = [projected(right), projected(up)];
        self.pan = [0.0; 2];
        self.zoom = 1.0;
    }

    /// Rotate by a drag in logical pixels, retaining scale throughout the gesture.
    pub fn orbit(&mut self, dx: f64, dy: f64) {
        self.azimuth -= dx * 0.008;
        self.elevation += dy * 0.008;
    }

    /// Move the picture by a screen displacement.
    pub fn pan(&mut self, dx: f64, dy: f64) {
        self.pan[0] += dx;
        self.pan[1] += dy;
    }

    /// Zoom at an anchor given relative to the viewport center.
    pub fn zoom_at(&mut self, factor: f64, anchor: [f64; 2]) {
        let next = (self.zoom * factor).clamp(0.025, 4096.0);
        for (offset, coordinate) in self.pan.iter_mut().zip(anchor) {
            *offset = coordinate + (*offset - coordinate) * next / self.zoom;
        }
        self.zoom = next;
    }

    /// Column-major transform with WebGPU depth in [0, 1]. Viewport dimensions
    /// and the input gestures must use the same logical units.
    pub fn clip_from_scene(&self, width: f64, height: f64) -> [[f32; 4]; 4] {
        let w = width.max(1.0);
        let h = height.max(1.0);
        let [right, up, back] = self.axes();
        let span = (self.span[0] / w).max(self.span[1] / h);
        let scale = if span.is_normal() {
            2.0 * 0.84 * self.zoom / span
        } else {
            1.0
        };
        let x = right * (scale / w);
        let y = up * (scale / h);
        let depth = self.diagonal.length();
        let z = if depth.is_normal() {
            back * (-0.96 / depth)
        } else {
            Vec3::ZERO
        };
        [
            [x.x as f32, y.x as f32, z.x as f32, 0.0],
            [x.y as f32, y.y as f32, z.y as f32, 0.0],
            [x.z as f32, y.z as f32, z.z as f32, 0.0],
            [
                (2.0 * self.pan[0] / w) as f32,
                (-2.0 * self.pan[1] / h) as f32,
                0.5,
                1.0,
            ],
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_core::{Error, Result};
    use gensolid_math::Point3;

    #[test]
    fn all_presets_keep_box_in_clip_volume() -> Result<()> {
        let bounds = Aabb::from_points([Point3::ORIGIN, Point3::new(7.0, 3.0, 10.0)])
            .ok_or_else(|| Error::internal("bounds"))?;
        let mut camera = Camera::new(bounds);
        for view in [View::Iso, View::Front, View::Top, View::Right] {
            camera.preset(view);
            for (w, h) in [(100.0, 500.0), (1280.0, 720.0)] {
                let m = camera.clip_from_scene(w, h);
                for i in 0..8 {
                    let x = if i & 1 == 0 { -3.5 } else { 3.5 };
                    let y = if i & 2 == 0 { -1.5 } else { 1.5 };
                    let z = if i & 4 == 0 { -5.0 } else { 5.0 };
                    let clip = |j: usize| m[0][j] * x + m[1][j] * y + m[2][j] * z + m[3][j];
                    assert!(clip(0).abs() < 1.0 && clip(1).abs() < 1.0);
                    assert!((0.0..=1.0).contains(&clip(2)));
                }
            }
        }
        Ok(())
    }
}
