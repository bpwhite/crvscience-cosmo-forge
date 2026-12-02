// CosmoForge Studio v1.0.0 — wgpu 24.0 WGSL Compute Shader
struct LensParams {
    width: u32,
    height: u32,
    fov_arcsec: f32,
    einstein_r: f32,
    ellipticity: f32,
    beta_x: f32,
    beta_y: f32,
    asinh_q: f32,
};

@group(0) @binding(0) var<uniform> params: LensParams;
@group(0) @binding(1) var<storage, read_write> out_intensity: array<f32>;

@compute @workgroup_size(16, 16, 1)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= params.width || gid.y >= params.height) {
        return;
    }
    let idx = gid.y * params.width + gid.x;
    let fx = (f32(gid.x) / f32(max(params.width - 1u, 1u)) - 0.5) * params.fov_arcsec;
    let fy = (f32(gid.y) / f32(max(params.height - 1u, 1u)) - 0.5) * params.fov_arcsec;

    let q = max(1.0 - clamp(params.ellipticity, 0.0, 0.6), 0.35);
    let psi_r = max(sqrt(q * q * (fx * fx + 0.25) + fy * fy), 0.35);
    let ax_main = params.einstein_r * fx / psi_r;
    let ay_main = params.einstein_r * fy / psi_r;

    let dx_s = fx - 16.0;
    let dy_s = fy - 11.0;
    let r_sub = sqrt(dx_s * dx_s + dy_s * dy_s + 1.2);
    let bx = fx - (ax_main + 3.6 * dx_s / r_sub);
    let by = fy - (ay_main + 3.6 * dy_s / r_sub);

    let ds2 = (bx - params.beta_x) * (bx - params.beta_x) + (by - params.beta_y) * (by - params.beta_y);
    let flux = exp(-ds2 / (2.0 * 1.35 * 1.35));
    let stretched = asinh(params.asinh_q * flux) / max(asinh(params.asinh_q), 1e-4);
    out_intensity[idx] = clamp(stretched, 0.0, 1.0);
}
