// Coordinates have already been rebased independently for the part and assembly.
struct Camera {
    clip: mat4x4f,
    right: vec4f, // w selects manual output encoding for non-sRGB targets
    up: vec4f,
    eye: vec4f,
}

@group(0) @binding(0) var<uniform> camera: Camera;

struct VertexOut {
    @builtin(position) position: vec4f,
    @location(0) normal: vec3f,
    @location(1) @interpolate(flat) style: vec4f,
}

fn decode_normal(p: vec2f) -> vec3f {
    let z = 1.0 - abs(p.x) - abs(p.y);
    let fold = max(-z, 0.0);
    let xy = p + select(vec2f(fold), vec2f(-fold), p >= vec2f(0.0));
    return normalize(vec3f(xy, z));
}

@vertex fn project(
    @location(0) position: vec3f,
    @location(1) oct: vec2f,
    @location(2) x: vec4f,
    @location(3) y: vec4f,
    @location(4) z: vec4f,
    @location(5) style: vec4f,
) -> VertexOut {
    let p = vec4f(position, 1.0);
    let world = vec3f(dot(x, p), dot(y, p), dot(z, p));
    let n = decode_normal(oct);
    let normal = vec3f(dot(x.xyz, n), dot(y.xyz, n), dot(z.xyz, n));
    var out: VertexOut;
    out.position = camera.clip * vec4f(world, 1.0);
    out.normal = vec3f(dot(camera.right.xyz, normal),
                       dot(camera.up.xyz, normal),
                       dot(camera.eye.xyz, normal));
    // Treat unprofiled CAD colours as sRGB. Shade in linear space.
    let rgb = pow((style.rgb + 0.055) / 1.055, vec3f(2.4));
    out.style = vec4f(select(rgb, style.rgb / 12.92, style.rgb <= vec3f(0.04045)), style.a);
    return out;
}

fn output_color(rgb: vec3f) -> vec4f {
    let linear = saturate(rgb);
    if camera.right.w > 0.0 {
        let gamma = 1.055 * pow(linear, vec3f(1.0 / 2.4)) - 0.055;
        return vec4f(select(gamma, 12.92 * linear, linear <= vec3f(0.0031308)), 1.0);
    }
    return vec4f(linear, 1.0);
}

@fragment fn surfaces(in: VertexOut, @builtin(front_facing) front: bool) -> @location(0) vec4f {
    let n = normalize(select(-in.normal, in.normal, front));
    let base = select(in.style.rgb, vec3f(1.0, 0.38, 0.045), in.style.a > 0.0);
    let key = normalize(vec3f(-0.46, 0.78, 0.61));
    let fill = normalize(vec3f(0.86, 0.09, 0.42));
    let view = vec3f(0.0, 0.0, 1.0);
    let sky = 0.37 + 0.14 * n.y;
    let diffuse = sky + 0.66 * saturate(dot(n, key)) + 0.25 * saturate(dot(n, fill));
    let highlight = pow(saturate(dot(n, normalize(key + view))), 36.0);
    let glint = pow(saturate(dot(n, normalize(fill + view))), 64.0);
    let rim = pow(1.0 - saturate(n.z), 3.0);
    let specular = vec3f(0.31 * highlight + 0.16 * glint) + vec3f(0.07, 0.11, 0.14) * rim;
    return output_color(base * diffuse + specular);
}

@fragment fn edges(in: VertexOut) -> @location(0) vec4f {
    return output_color(select(vec3f(0.022, 0.056, 0.092), vec3f(0.85, 0.17, 0.012), in.style.a > 0.0));
}
