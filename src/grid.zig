//! Uniform cell list for fixed-radius neighbor queries.

const std = @import("std");
const vec = @import("vec.zig");
const Vec3 = vec.Vec3;

const max_cells: usize = 16 * 1024 * 1024;

pub const Grid = struct {
    points: []const Vec3,
    cell: f64,
    origin: Vec3,
    dims: [3]usize,
    /// cell_start[c]..cell_start[c+1] indexes `items`.
    cell_start: []u32,
    items: []u32,

    /// Index the points listed in `subset` (all points when null).
    pub fn init(allocator: std.mem.Allocator, points: []const Vec3, subset: ?[]const u32, cell: f64) !Grid {
        std.debug.assert(cell > 0);
        const n: usize = if (subset) |s| s.len else points.len;
        var lo: Vec3 = .{ 0, 0, 0 };
        var hi: Vec3 = .{ 0, 0, 0 };
        for (0..n) |k| {
            const p = points[if (subset) |s| s[k] else k];
            if (k == 0) {
                lo = p;
                hi = p;
            }
            for (0..3) |d| {
                lo[d] = @min(lo[d], p[d]);
                hi[d] = @max(hi[d], p[d]);
            }
        }
        // Very large structures (e.g. cryo-EM assemblies) get coarser cells
        // instead of failing; queries stay exact for any cell size.
        var cell_size = cell;
        var dims: [3]usize = undefined;
        var total: usize = undefined;
        while (true) {
            total = 1;
            for (0..3) |d| {
                dims[d] = @as(usize, @intFromFloat(@floor((hi[d] - lo[d]) / cell_size))) + 1;
                total *= dims[d];
            }
            if (total <= max_cells) break;
            cell_size *= 2;
        }
        const cell_start = try allocator.alloc(u32, total + 1);
        errdefer allocator.free(cell_start);
        @memset(cell_start, 0);
        const items = try allocator.alloc(u32, n);
        errdefer allocator.free(items);
        var g = Grid{ .points = points, .cell = cell_size, .origin = lo, .dims = dims, .cell_start = cell_start, .items = items };
        for (0..n) |k| {
            const idx = if (subset) |s| s[k] else @as(u32, @intCast(k));
            cell_start[g.cellIndex(g.cellOf(points[idx])) + 1] += 1;
        }
        for (1..total + 1) |c| cell_start[c] += cell_start[c - 1];
        const fill = try allocator.alloc(u32, total);
        defer allocator.free(fill);
        @memcpy(fill, cell_start[0..total]);
        for (0..n) |k| {
            const idx = if (subset) |s| s[k] else @as(u32, @intCast(k));
            const c = g.cellIndex(g.cellOf(points[idx]));
            items[fill[c]] = idx;
            fill[c] += 1;
        }
        return g;
    }

    pub fn deinit(self: *Grid, allocator: std.mem.Allocator) void {
        allocator.free(self.cell_start);
        allocator.free(self.items);
    }

    fn cellOf(self: *const Grid, p: Vec3) [3]i64 {
        var c: [3]i64 = undefined;
        for (0..3) |d| c[d] = @intFromFloat(@floor((p[d] - self.origin[d]) / self.cell));
        return c;
    }

    fn cellIndex(self: *const Grid, c: [3]i64) usize {
        return (@as(usize, @intCast(c[0])) * self.dims[1] + @as(usize, @intCast(c[1]))) * self.dims[2] + @as(usize, @intCast(c[2]));
    }

    /// Append indexed points within `radius` of `p` (inclusive) to `out`.
    pub fn query(self: *const Grid, allocator: std.mem.Allocator, p: Vec3, radius: f64, out: *std.ArrayListUnmanaged(u32)) !void {
        const r2 = radius * radius;
        const reach: i64 = @intFromFloat(@ceil(radius / self.cell));
        const c = self.cellOf(p);
        var x = c[0] - reach;
        while (x <= c[0] + reach) : (x += 1) {
            if (x < 0 or x >= self.dims[0]) continue;
            var y = c[1] - reach;
            while (y <= c[1] + reach) : (y += 1) {
                if (y < 0 or y >= self.dims[1]) continue;
                var z = c[2] - reach;
                while (z <= c[2] + reach) : (z += 1) {
                    if (z < 0 or z >= self.dims[2]) continue;
                    const ci = self.cellIndex(.{ x, y, z });
                    for (self.items[self.cell_start[ci]..self.cell_start[ci + 1]]) |idx| {
                        if (vec.dist2(self.points[idx], p) <= r2) try out.append(allocator, idx);
                    }
                }
            }
        }
    }
};

test "far-apart points coarsen the grid instead of failing" {
    const pts = [_]Vec3{ .{ 0, 0, 0 }, .{ 5000, 5000, 5000 }, .{ 1, 0, 0 } };
    var g = try Grid.init(std.testing.allocator, &pts, null, 3.0);
    defer g.deinit(std.testing.allocator);
    try std.testing.expect(g.cell > 3.0);
    var out = std.ArrayListUnmanaged(u32).empty;
    defer out.deinit(std.testing.allocator);
    try g.query(std.testing.allocator, .{ 0, 0, 0 }, 1.5, &out);
    try std.testing.expectEqual(@as(usize, 2), out.items.len);
}

test "grid query matches brute force" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(7);
    const r = prng.random();
    var pts: [300]Vec3 = undefined;
    for (&pts) |*p| p.* = .{ r.float(f64) * 20, r.float(f64) * 20, r.float(f64) * 20 };
    var g = try Grid.init(allocator, &pts, null, 4.0);
    defer g.deinit(allocator);
    var out = std.ArrayListUnmanaged(u32).empty;
    defer out.deinit(allocator);
    for (pts) |p| {
        out.clearRetainingCapacity();
        try g.query(allocator, p, 5.5, &out);
        var brute: usize = 0;
        for (pts) |q| {
            if (vec.dist2(p, q) <= 5.5 * 5.5) brute += 1;
        }
        try std.testing.expectEqual(brute, out.items.len);
    }
}
