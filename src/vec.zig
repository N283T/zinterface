//! Small 3-vector helpers.

const std = @import("std");

pub const Vec3 = [3]f64;

pub fn sub(a: Vec3, b: Vec3) Vec3 {
    return .{ a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}

pub fn add(a: Vec3, b: Vec3) Vec3 {
    return .{ a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}

pub fn scale(a: Vec3, s: f64) Vec3 {
    return .{ a[0] * s, a[1] * s, a[2] * s };
}

pub fn dot(a: Vec3, b: Vec3) f64 {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

pub fn cross(a: Vec3, b: Vec3) Vec3 {
    return .{ a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
}

pub fn norm(a: Vec3) f64 {
    return @sqrt(dot(a, a));
}

pub fn dist2(a: Vec3, b: Vec3) f64 {
    const d = sub(a, b);
    return dot(d, d);
}

pub fn dist(a: Vec3, b: Vec3) f64 {
    return @sqrt(dist2(a, b));
}

pub fn normalize(a: Vec3) Vec3 {
    const n = norm(a);
    return if (n == 0) a else scale(a, 1.0 / n);
}

/// Angle between two vectors in degrees, in [0, 180].
pub fn angleBetween(a: Vec3, b: Vec3) f64 {
    const na = norm(a);
    const nb = norm(b);
    if (na == 0 or nb == 0) return 0;
    const c = std.math.clamp(dot(a, b) / (na * nb), -1.0, 1.0);
    return std.math.radiansToDegrees(std.math.acos(c));
}

/// Angle a-b-c at vertex b, in degrees.
pub fn angle(a: Vec3, b: Vec3, c: Vec3) f64 {
    return angleBetween(sub(a, b), sub(c, b));
}

/// Angle between two lines/planes given their direction (normal) vectors,
/// folded into [0, 90].
pub fn lineAngle(a: Vec3, b: Vec3) f64 {
    const t = angleBetween(a, b);
    return if (t > 90) 180 - t else t;
}

pub fn centroid(points: []const Vec3) Vec3 {
    var c: Vec3 = .{ 0, 0, 0 };
    for (points) |p| c = add(c, p);
    return scale(c, 1.0 / @as(f64, @floatFromInt(points.len)));
}

/// Unit normal of a (near-)planar ordered polygon by Newell's method.
pub fn polygonNormal(points: []const Vec3) Vec3 {
    var n: Vec3 = .{ 0, 0, 0 };
    for (points, 0..) |p, i| {
        const q = points[(i + 1) % points.len];
        n[0] += (p[1] - q[1]) * (p[2] + q[2]);
        n[1] += (p[2] - q[2]) * (p[0] + q[0]);
        n[2] += (p[0] - q[0]) * (p[1] + q[1]);
    }
    return normalize(n);
}

/// Distance from `p` to the plane through `origin` with unit normal `n`.
pub fn planeDistance(p: Vec3, origin: Vec3, n: Vec3) f64 {
    return @abs(dot(sub(p, origin), n));
}

/// In-plane (lateral) distance between `p` projected onto the plane and `origin`.
pub fn lateralOffset(p: Vec3, origin: Vec3, n: Vec3) f64 {
    const d = sub(p, origin);
    const h = dot(d, n);
    return @sqrt(@max(0, dot(d, d) - h * h));
}

test "angles and polygon normal" {
    try std.testing.expectApproxEqAbs(@as(f64, 90), angle(.{ 1, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 1, 0 }), 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 0), lineAngle(.{ 0, 0, 1 }, .{ 0, 0, -1 }), 1e-9);
    const square = [_]Vec3{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 1, 1, 0 }, .{ 0, 1, 0 } };
    const n = polygonNormal(&square);
    try std.testing.expectApproxEqAbs(@as(f64, 1), @abs(n[2]), 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 2), lateralOffset(.{ 2, 0, 5 }, .{ 0, 0, 0 }, .{ 0, 0, 1 }), 1e-9);
}
