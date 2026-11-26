//! Geometric interaction detection between two atom selections.
//!
//! Every criterion is documented in docs/INTERACTIONS.md. Distances are in
//! Å and angles in degrees; all comparisons are inclusive.

const std = @import("std");
const model = @import("model.zig");
const vec = @import("vec.zig");
const grid_mod = @import("grid.zig");
const topo_mod = @import("topology.zig");
const typing = @import("typing.zig");
const Element = @import("element.zig").Element;
const Topology = topo_mod.Topology;
const Features = typing.Features;
const Vec3 = vec.Vec3;

pub const Kind = enum {
    hbond,
    weak_hbond,
    halogen_bond,
    ionic,
    pi_stacking,
    cation_pi,
    hydrophobic,
    metal,
    water_bridge,
    clash,
};

pub const Detail = enum {
    none,
    donor1,
    donor2,
    either,
    cation1,
    cation2,
    parallel,
    tshaped,
    metal1,
    metal2,

    pub fn text(self: Detail) []const u8 {
        return if (self == .none) "." else @tagName(self);
    }
};

pub const KindSet = std.EnumSet(Kind);

pub fn defaultKinds() KindSet {
    return KindSet.init(.{
        .hbond = true,
        .halogen_bond = true,
        .ionic = true,
        .pi_stacking = true,
        .cation_pi = true,
        .hydrophobic = true,
        .metal = true,
        .water_bridge = true,
    });
}

/// Tunable thresholds. Field names are exposed on the CLI as `--set name=value`.
pub const Params = struct {
    hbond_max_da: f64 = 3.5,
    hbond_max_ha: f64 = 2.5,
    hbond_min_dha: f64 = 120,
    /// Without explicit hydrogens: minimum X-D...A angle over the donor's heavy neighbours X.
    hbond_min_xda: f64 = 90,
    weak_hbond_max_da: f64 = 3.6,
    weak_hbond_max_ha: f64 = 2.7,
    weak_hbond_min_dha: f64 = 130,
    halogen_max_xa: f64 = 4.0,
    halogen_min_cxa: f64 = 135,
    halogen_min_xay: f64 = 90,
    halogen_max_xay: f64 = 150,
    ionic_max_centroid: f64 = 5.5,
    pi_max_centroid: f64 = 5.5,
    pi_max_parallel_angle: f64 = 30,
    pi_min_tshaped_angle: f64 = 60,
    pi_max_offset: f64 = 2.0,
    cation_pi_max_centroid: f64 = 6.0,
    cation_pi_max_offset: f64 = 2.0,
    hydrophobic_max: f64 = 4.0,
    metal_max: f64 = 3.0,
    water_bridge_min: f64 = 2.5,
    water_bridge_max: f64 = 3.5,
    water_bridge_min_angle: f64 = 70,
    water_bridge_max_angle: f64 = 140,
    /// 1: require the water to relay a donor on one side to an acceptor on
    /// the other (PLIP's convention); 0: any two valid H-bond legs.
    water_bridge_relay_only: u8 = 0,
    clash_overlap: f64 = 0.5,
    /// Atom pairs separated by this many bonds or fewer are never reported.
    min_bond_separation: u8 = 3,

    pub fn set(self: *Params, assignment: []const u8) !void {
        const eq = std.mem.indexOfScalar(u8, assignment, '=') orelse return error.InvalidParam;
        const name = std.mem.trim(u8, assignment[0..eq], " ");
        const value = std.mem.trim(u8, assignment[eq + 1 ..], " ");
        const info = @typeInfo(Params).@"struct";
        inline for (info.field_names, info.field_types) |field_name, field_type| {
            if (std.mem.eql(u8, field_name, name)) {
                @field(self, field_name) = switch (field_type) {
                    f64 => try std.fmt.parseFloat(f64, value),
                    u8 => try std.fmt.parseInt(u8, value, 10),
                    else => unreachable,
                };
                return;
            }
        }
        return error.UnknownParam;
    }
};

pub const max_group_atoms = 6;

pub const Record = struct {
    kind: Kind,
    detail: Detail = .none,
    atoms1: [max_group_atoms]u32 = undefined,
    len1: u8 = 0,
    atoms2: [max_group_atoms]u32 = undefined,
    len2: u8 = 0,
    /// Bridging water oxygen for water bridges.
    water: ?u32 = null,
    distance: f64,
    angle: ?f64 = null,
    angle2: ?f64 = null,
    offset: ?f64 = null,

    pub fn side1(self: *const Record) []const u32 {
        return self.atoms1[0..self.len1];
    }

    pub fn side2(self: *const Record) []const u32 {
        return self.atoms2[0..self.len2];
    }
};

pub const Sides = struct {
    in1: []const bool,
    in2: []const bool,
};

const Ctx = struct {
    allocator: std.mem.Allocator,
    structure: *const model.Structure,
    t: *const Topology,
    f: *const Features,
    sides: Sides,
    params: Params,
    kinds: KindSet,
    out: *std.ArrayListUnmanaged(Record),

    fn pos(self: *const Ctx, i: u32) Vec3 {
        return self.t.positions[i];
    }

    /// Decide orientation of an unordered atom-set pair. Returns true when
    /// `a` is side 1, false when `b` is side 1, null when not a cross pair.
    fn orient(self: *const Ctx, a: []const u32, b: []const u32) ?bool {
        const a1 = allIn(self.sides.in1, a);
        const a2 = allIn(self.sides.in2, a);
        const b1 = allIn(self.sides.in1, b);
        const b2 = allIn(self.sides.in2, b);
        const ra = self.t.residue_of[a[0]];
        const rb = self.t.residue_of[b[0]];
        if (ra == rb) return null;
        if (a1 and b2 and b1 and a2) return ra < rb;
        if (a1 and b2) return true;
        if (b1 and a2) return false;
        return null;
    }

    fn covalentlyClose(self: *const Ctx, a: u32, b: u32) bool {
        return self.t.withinBonds(a, b, self.params.min_bond_separation);
    }

    fn emit(self: *Ctx, kind: Kind, detail: Detail, a: []const u32, b: []const u32, a_is_1: bool, distance: f64, angle: ?f64, angle2: ?f64, offset: ?f64) !void {
        var r = Record{ .kind = kind, .detail = detail, .distance = distance, .angle = angle, .angle2 = angle2, .offset = offset };
        const s1 = if (a_is_1) a else b;
        const s2 = if (a_is_1) b else a;
        r.len1 = @intCast(@min(s1.len, max_group_atoms));
        r.len2 = @intCast(@min(s2.len, max_group_atoms));
        @memcpy(r.atoms1[0..r.len1], s1[0..r.len1]);
        @memcpy(r.atoms2[0..r.len2], s2[0..r.len2]);
        try self.out.append(self.allocator, r);
    }
};

fn allIn(mask: []const bool, list: []const u32) bool {
    for (list) |i| if (!mask[i]) return false;
    return list.len > 0;
}

fn flipDetail(d: Detail, a_is_1: bool) Detail {
    if (a_is_1) return d;
    return switch (d) {
        .donor1 => .donor2,
        .donor2 => .donor1,
        .cation1 => .cation2,
        .cation2 => .cation1,
        .metal1 => .metal2,
        .metal2 => .metal1,
        else => d,
    };
}

pub fn detect(
    allocator: std.mem.Allocator,
    structure: *const model.Structure,
    t: *const Topology,
    f: *const Features,
    sides: Sides,
    params: Params,
    kinds: KindSet,
) !std.ArrayListUnmanaged(Record) {
    var out = std.ArrayListUnmanaged(Record).empty;
    errdefer out.deinit(allocator);
    var ctx = Ctx{ .allocator = allocator, .structure = structure, .t = t, .f = f, .sides = sides, .params = params, .kinds = kinds, .out = &out };

    // Atom-level pairs via a grid over atoms in either side.
    var subset = std.ArrayListUnmanaged(u32).empty;
    defer subset.deinit(allocator);
    for (0..t.positions.len) |i| {
        if (sides.in1[i] or sides.in2[i]) try subset.append(allocator, @intCast(i));
    }
    if (subset.items.len > 0) {
        var g = try grid_mod.Grid.init(allocator, t.positions, subset.items, 4.5);
        defer g.deinit(allocator);
        var found = std.ArrayListUnmanaged(u32).empty;
        defer found.deinit(allocator);
        const reach = @max(params.hbond_max_da, params.weak_hbond_max_da, params.halogen_max_xa, params.hydrophobic_max, params.metal_max, 3.5);
        for (subset.items) |i| {
            if (t.elements[i] == .H) continue;
            found.clearRetainingCapacity();
            try g.query(allocator, t.positions[i], reach, &found);
            for (found.items) |j| {
                if (j <= i or t.elements[j] == .H) continue;
                const a_is_1 = ctx.orient(&.{i}, &.{j}) orelse continue;
                if (ctx.covalentlyClose(i, j)) continue;
                try atomPair(&ctx, i, j, a_is_1);
            }
        }
    }

    if (kinds.contains(.ionic)) try ionic(&ctx);
    if (kinds.contains(.pi_stacking)) try piStacking(&ctx);
    if (kinds.contains(.cation_pi)) try cationPi(&ctx);
    if (kinds.contains(.water_bridge)) try waterBridges(&ctx);

    sortRecords(out.items);
    return out;
}

fn atomPair(ctx: *Ctx, i: u32, j: u32, a_is_1: bool) !void {
    const p = ctx.params;
    const t = ctx.t;
    const fl = ctx.f.flags;
    const d = vec.dist(t.positions[i], t.positions[j]);

    if (ctx.kinds.contains(.hbond) and d <= p.hbond_max_da) {
        const ij = hbondGeometry(ctx, i, j);
        const ji = hbondGeometry(ctx, j, i);
        if (ij != null or ji != null) {
            // Prefer a direction confirmed by an explicit-H angle (the better
            // one if both are); `either` only when neither has hydrogens.
            const i_donates = if (ij == null) false else if (ji == null) true else blk: {
                const ai = ij.?.angle orelse -1;
                const aj = ji.?.angle orelse -1;
                break :blk ai >= aj;
            };
            const both_unresolved = ij != null and ji != null and ij.?.angle == null and ji.?.angle == null;
            const detail: Detail = if (both_unresolved) .either else if (i_donates) .donor1 else .donor2;
            const geom = if (i_donates) ij.? else ji.?;
            // detail donor1 here means "i donates"; flip to side numbering.
            try ctx.emit(.hbond, if (detail == .either) .either else flipDetail(detail, a_is_1), &.{i}, &.{j}, a_is_1, d, geom.angle, null, null);
        }
    }
    if (ctx.kinds.contains(.weak_hbond) and d <= p.weak_hbond_max_da) {
        if (weakHbond(ctx, i, j)) |ang| {
            try ctx.emit(.weak_hbond, flipDetail(.donor1, a_is_1), &.{i}, &.{j}, a_is_1, d, ang, null, null);
        } else if (weakHbond(ctx, j, i)) |ang| {
            try ctx.emit(.weak_hbond, flipDetail(.donor2, a_is_1), &.{i}, &.{j}, a_is_1, d, ang, null, null);
        }
    }
    if (ctx.kinds.contains(.halogen_bond) and d <= p.halogen_max_xa) {
        if (halogenGeometry(ctx, i, j)) |g| {
            try ctx.emit(.halogen_bond, flipDetail(.donor1, a_is_1), &.{i}, &.{j}, a_is_1, d, g[0], g[1], null);
        } else if (halogenGeometry(ctx, j, i)) |g| {
            try ctx.emit(.halogen_bond, flipDetail(.donor2, a_is_1), &.{i}, &.{j}, a_is_1, d, g[0], g[1], null);
        }
    }
    if (ctx.kinds.contains(.hydrophobic) and d <= p.hydrophobic_max and fl[i].hydrophobic and fl[j].hydrophobic) {
        try ctx.emit(.hydrophobic, .none, &.{i}, &.{j}, a_is_1, d, null, null, null);
    }
    if (ctx.kinds.contains(.metal) and d <= p.metal_max) {
        if (fl[i].metal and isLigandAtom(t.elements[j])) {
            try ctx.emit(.metal, flipDetail(.metal1, a_is_1), &.{i}, &.{j}, a_is_1, d, null, null, null);
        } else if (fl[j].metal and isLigandAtom(t.elements[i])) {
            try ctx.emit(.metal, flipDetail(.metal2, a_is_1), &.{i}, &.{j}, a_is_1, d, null, null, null);
        }
    }
    if (ctx.kinds.contains(.clash) and !fl[i].metal and !fl[j].metal) {
        const limit = t.elements[i].vdwRadius() + t.elements[j].vdwRadius() - p.clash_overlap;
        const polar_pair = (fl[i].donor and fl[j].acceptor) or (fl[j].donor and fl[i].acceptor);
        if (d < limit and !(polar_pair and d >= 2.5)) {
            try ctx.emit(.clash, .none, &.{i}, &.{j}, a_is_1, d, null, null, null);
        }
    }
}

fn isLigandAtom(el: Element) bool {
    return el == .N or el == .O or el == .S;
}

const HbondGeom = struct { angle: ?f64 };

/// D...A hydrogen-bond test with `donor` donating to `acceptor`.
fn hbondGeometry(ctx: *const Ctx, donor: u32, acceptor: u32) ?HbondGeom {
    const t = ctx.t;
    const p = ctx.params;
    const fl = ctx.f.flags;
    if (!fl[donor].donor or !fl[acceptor].acceptor) return null;
    if (t.elements[donor] == .C or t.elements[acceptor] == .C) return null;
    const pd = t.positions[donor];
    const pa = t.positions[acceptor];
    var best: ?f64 = null;
    var has_explicit = false;
    for (t.bonded(donor)) |nb| {
        if (t.elements[nb.atom] != .H) continue;
        has_explicit = true;
        const ph = t.positions[nb.atom];
        if (vec.dist(ph, pa) > p.hbond_max_ha) continue;
        const ang = vec.angle(pd, ph, pa);
        if (ang >= p.hbond_min_dha and (best == null or ang > best.?)) best = ang;
    }
    if (has_explicit) return if (best) |b| .{ .angle = b } else null;
    // Hydrogens absent: require the acceptor not to sit behind the donor.
    for (t.bonded(donor)) |nb| {
        if (t.elements[nb.atom] == .H) continue;
        if (vec.angle(t.positions[nb.atom], pd, pa) < p.hbond_min_xda) return null;
    }
    return .{ .angle = null };
}

fn weakHbond(ctx: *const Ctx, donor: u32, acceptor: u32) ?f64 {
    const t = ctx.t;
    const p = ctx.params;
    if (!ctx.f.flags[donor].weak_donor or !ctx.f.flags[acceptor].acceptor or t.elements[donor] != .C) return null;
    const pd = t.positions[donor];
    const pa = t.positions[acceptor];
    var best: ?f64 = null;
    for (t.bonded(donor)) |nb| {
        if (t.elements[nb.atom] != .H) continue;
        const ph = t.positions[nb.atom];
        if (vec.dist(ph, pa) > p.weak_hbond_max_ha) continue;
        const ang = vec.angle(pd, ph, pa);
        if (ang >= p.weak_hbond_min_dha and (best == null or ang > best.?)) best = ang;
    }
    return best;
}

/// Returns {C-X...A, X...A-Y} when `x` halogen-bonds to `acceptor`.
fn halogenGeometry(ctx: *const Ctx, x: u32, acceptor: u32) ?[2]f64 {
    const t = ctx.t;
    const p = ctx.params;
    if (!ctx.f.flags[x].halogen_donor or !ctx.f.flags[acceptor].acceptor) return null;
    var carbon: ?u32 = null;
    for (t.bonded(x)) |nb| if (t.elements[nb.atom] == .C) {
        carbon = nb.atom;
    };
    const c = carbon orelse return null;
    const cxa = vec.angle(t.positions[c], t.positions[x], t.positions[acceptor]);
    if (cxa < p.halogen_min_cxa) return null;
    var best_xay: ?f64 = null;
    var any_neighbor = false;
    for (t.bonded(acceptor)) |nb| {
        if (t.elements[nb.atom] == .H) continue;
        any_neighbor = true;
        const ang = vec.angle(t.positions[x], t.positions[acceptor], t.positions[nb.atom]);
        if (ang >= p.halogen_min_xay and ang <= p.halogen_max_xay) {
            if (best_xay == null or @abs(ang - 120) < @abs(best_xay.? - 120)) best_xay = ang;
        }
    }
    if (any_neighbor and best_xay == null) return null;
    return .{ cxa, best_xay orelse std.math.nan(f64) };
}

fn ionic(ctx: *Ctx) !void {
    const groups = ctx.f.groups;
    for (groups, 0..) |ga, ia| {
        for (groups[ia + 1 ..]) |gb| {
            if (ga.sign == gb.sign) continue;
            const a_is_1 = ctx.orient(ga.atoms, gb.atoms) orelse continue;
            const d = vec.dist(ga.centroid, gb.centroid);
            if (d > ctx.params.ionic_max_centroid) continue;
            const detail: Detail = if (ga.sign > 0) .cation1 else .cation2;
            try ctx.emit(.ionic, flipDetail(detail, a_is_1), ga.atoms, gb.atoms, a_is_1, d, null, null, null);
        }
    }
}

fn piStacking(ctx: *Ctx) !void {
    const p = ctx.params;
    const rings = ctx.f.rings;
    for (rings, 0..) |ra, ia| {
        for (rings[ia + 1 ..]) |rb| {
            const a_is_1 = ctx.orient(ra.atoms, rb.atoms) orelse continue;
            const d = vec.dist(ra.centroid, rb.centroid);
            if (d > p.pi_max_centroid) continue;
            const ang = vec.lineAngle(ra.normal, rb.normal);
            const offset = @min(vec.lateralOffset(rb.centroid, ra.centroid, ra.normal), vec.lateralOffset(ra.centroid, rb.centroid, rb.normal));
            if (offset > p.pi_max_offset) continue;
            const detail: Detail = if (ang <= p.pi_max_parallel_angle) .parallel else if (ang >= p.pi_min_tshaped_angle) .tshaped else continue;
            try ctx.emit(.pi_stacking, detail, ra.atoms, rb.atoms, a_is_1, d, ang, null, offset);
        }
    }
}

fn cationPi(ctx: *Ctx) !void {
    const p = ctx.params;
    for (ctx.f.groups) |g| {
        if (g.sign <= 0) continue;
        for (ctx.f.rings) |r| {
            const a_is_1 = ctx.orient(g.atoms, r.atoms) orelse continue;
            const d = vec.dist(g.centroid, r.centroid);
            if (d > p.cation_pi_max_centroid) continue;
            const offset = vec.lateralOffset(g.centroid, r.centroid, r.normal);
            if (offset > p.cation_pi_max_offset) continue;
            try ctx.emit(.cation_pi, flipDetail(.cation1, a_is_1), g.atoms, r.atoms, a_is_1, d, null, null, offset);
        }
    }
}

fn waterBridges(ctx: *Ctx) !void {
    const t = ctx.t;
    const fl = ctx.f.flags;
    const p = ctx.params;
    var polar = std.ArrayListUnmanaged(u32).empty;
    defer polar.deinit(ctx.allocator);
    for (0..t.positions.len) |ii| {
        const i: u32 = @intCast(ii);
        if (fl[i].water or t.elements[i] == .H) continue;
        if (!(ctx.sides.in1[i] or ctx.sides.in2[i])) continue;
        if (!(fl[i].donor or fl[i].acceptor)) continue;
        if (t.elements[i] != .N and t.elements[i] != .O) continue;
        try polar.append(ctx.allocator, i);
    }
    if (polar.items.len == 0) return;
    var g = try grid_mod.Grid.init(ctx.allocator, t.positions, polar.items, 4.0);
    defer g.deinit(ctx.allocator);
    var near = std.ArrayListUnmanaged(u32).empty;
    defer near.deinit(ctx.allocator);
    for (0..t.positions.len) |ww| {
        const w: u32 = @intCast(ww);
        if (!fl[w].water or t.elements[w] != .O) continue;
        if (ctx.sides.in1[w] or ctx.sides.in2[w]) continue;
        near.clearRetainingCapacity();
        try g.query(ctx.allocator, t.positions[w], p.water_bridge_max, &near);
        // Keep only atoms that form a valid H-bond leg with this water.
        var write: usize = 0;
        for (near.items) |a| {
            if (vec.dist(t.positions[a], t.positions[w]) < p.water_bridge_min or !waterLeg(ctx, a, w)) continue;
            near.items[write] = a;
            write += 1;
        }
        near.items.len = write;
        std.mem.sort(u32, near.items, {}, std.sort.asc(u32));
        for (near.items, 0..) |a, k| {
            const da = vec.dist(t.positions[a], t.positions[w]);
            for (near.items[k + 1 ..]) |b| {
                const db = vec.dist(t.positions[b], t.positions[w]);
                const a_is_1 = ctx.orient(&.{a}, &.{b}) orelse continue;
                if (p.water_bridge_relay_only != 0) {
                    const relay = (fl[a].donor and fl[b].acceptor) or (fl[a].acceptor and fl[b].donor);
                    if (!relay) continue;
                }
                const ang = vec.angle(t.positions[a], t.positions[w], t.positions[b]);
                if (ang < p.water_bridge_min_angle or ang > p.water_bridge_max_angle) continue;
                const start = ctx.out.items.len;
                try ctx.emit(.water_bridge, .none, &.{a}, &.{b}, a_is_1, @max(da, db), ang, null, null);
                ctx.out.items[start].water = w;
            }
        }
    }
}

/// A water-bridge leg is an H-bond in either direction between a polar
/// atom and the water oxygen, judged by the same rules as `hbond`.
fn waterLeg(ctx: *const Ctx, polar: u32, water: u32) bool {
    return hbondGeometry(ctx, polar, water) != null or hbondGeometry(ctx, water, polar) != null;
}

fn kindRank(k: Kind) u8 {
    return @backingInt(k);
}

fn lessThan(_: void, a: Record, b: Record) bool {
    if (a.kind != b.kind) return kindRank(a.kind) < kindRank(b.kind);
    if (a.atoms1[0] != b.atoms1[0]) return a.atoms1[0] < b.atoms1[0];
    if (a.atoms2[0] != b.atoms2[0]) return a.atoms2[0] < b.atoms2[0];
    const wa = a.water orelse 0;
    const wb = b.water orelse 0;
    if (wa != wb) return wa < wb;
    return a.distance < b.distance;
}

pub fn sortRecords(records: []Record) void {
    std.mem.sort(Record, records, {}, lessThan);
}

test "params can be set by name" {
    var p = Params{};
    try p.set("hbond_max_da=3.7");
    try std.testing.expectApproxEqAbs(@as(f64, 3.7), p.hbond_max_da, 1e-12);
    try p.set("min_bond_separation=2");
    try std.testing.expectEqual(@as(u8, 2), p.min_bond_separation);
    try std.testing.expectError(error.UnknownParam, p.set("nope=1"));
}
