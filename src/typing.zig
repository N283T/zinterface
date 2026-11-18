//! Chemical feature perception: donors, acceptors, hydrophobic atoms,
//! charged groups (pH 7 rules) and aromatic rings.
//!
//! The same graph rules are applied to polymer residues and ligands so that
//! protein and ligand chemistry are typed consistently. See
//! docs/INTERACTIONS.md for the definitions.

const std = @import("std");
const model = @import("model.zig");
const topo_mod = @import("topology.zig");
const vec = @import("vec.zig");
const Element = @import("element.zig").Element;
const Topology = topo_mod.Topology;
const Vec3 = vec.Vec3;

pub const Flags = packed struct(u16) {
    donor: bool = false,
    acceptor: bool = false,
    hydrophobic: bool = false,
    halogen_donor: bool = false,
    metal: bool = false,
    weak_donor: bool = false,
    water: bool = false,
    cation: bool = false,
    anion: bool = false,
    aromatic: bool = false,
    _pad: u6 = 0,
};

pub const Group = struct {
    atoms: []const u32,
    /// +1 cation, -1 anion.
    sign: i8,
    centroid: Vec3,
    residue: u32,
};

pub const Ring = struct {
    /// Ring atoms in cyclic order.
    atoms: []const u32,
    centroid: Vec3,
    normal: Vec3,
    residue: u32,
};

pub const Features = struct {
    allocator: std.mem.Allocator,
    flags: []Flags,
    /// Hydrogen count after pH 7 adjustments.
    h_count: []u8,
    groups: []Group,
    rings: []Ring,
    storage: []u32,

    pub fn deinit(self: *Features) void {
        self.allocator.free(self.flags);
        self.allocator.free(self.h_count);
        self.allocator.free(self.groups);
        self.allocator.free(self.rings);
        self.allocator.free(self.storage);
    }
};

/// Maximum deviation from the mean plane accepted for perceived rings in
/// residues without a template.
pub const ring_planarity_tolerance: f64 = 0.15;

const Builder = struct {
    allocator: std.mem.Allocator,
    storage: std.ArrayListUnmanaged(u32) = .empty,
    groups: std.ArrayListUnmanaged(struct { start: usize, len: usize, sign: i8, residue: u32 }) = .empty,
    rings: std.ArrayListUnmanaged(struct { start: usize, len: usize, residue: u32 }) = .empty,

    fn addGroup(self: *Builder, atoms: []const u32, sign: i8, residue: u32) !void {
        const start = self.storage.items.len;
        try self.storage.appendSlice(self.allocator, atoms);
        try self.groups.append(self.allocator, .{ .start = start, .len = atoms.len, .sign = sign, .residue = residue });
    }
};

fn isWaterName(name: []const u8) bool {
    return std.mem.eql(u8, name, "HOH") or std.mem.eql(u8, name, "WAT") or std.mem.eql(u8, name, "DOD") or std.mem.eql(u8, name, "H2O");
}

fn heavyNeighbors(t: *const Topology, atom: u32, buf: []u32) []u32 {
    var n: usize = 0;
    for (t.bonded(atom)) |nb| {
        if (t.elements[nb.atom] == .H or n == buf.len) continue;
        buf[n] = nb.atom;
        n += 1;
    }
    return buf[0..n];
}

/// Terminal oxygen: an O whose only heavy neighbour is `center`.
fn terminalOxygens(t: *const Topology, center: u32, buf: []u32) []u32 {
    var n: usize = 0;
    var tmp: [8]u32 = undefined;
    for (heavyNeighbors(t, center, &tmp)) |o| {
        if (t.elements[o] != .O or n == buf.len) continue;
        var tmp2: [8]u32 = undefined;
        if (heavyNeighbors(t, o, &tmp2).len == 1) {
            buf[n] = o;
            n += 1;
        }
    }
    return buf[0..n];
}

fn hasDoubleBondTo(t: *const Topology, atom: u32, el: Element) bool {
    for (t.bonded(atom)) |nb| {
        if (nb.order >= 2 and t.elements[nb.atom] == el) return true;
    }
    return false;
}

/// Carbonyl-like carbon/sulfur/phosphorus: carries a terminal O, or a double
/// bond to O/N/S. Used to exclude amides, sulfonamides, anilines etc. from
/// the basic-amine rule.
fn isAcylLike(t: *const Topology, atom: u32) bool {
    var buf: [4]u32 = undefined;
    if (terminalOxygens(t, atom, &buf).len > 0) return true;
    for (t.bonded(atom)) |nb| {
        if (nb.order >= 2 or nb.aromatic) return true;
    }
    return false;
}

pub fn perceive(allocator: std.mem.Allocator, structure: *const model.Structure, t: *const Topology) !Features {
    const atoms = structure.atoms.items;
    const n = atoms.len;
    const flags = try allocator.alloc(Flags, n);
    errdefer allocator.free(flags);
    @memset(flags, .{});
    const h_count = try allocator.dupe(u8, t.h_count);
    errdefer allocator.free(h_count);
    var b = Builder{ .allocator = allocator };
    defer {
        b.storage.deinit(allocator);
        b.groups.deinit(allocator);
        b.rings.deinit(allocator);
    }
    const in_group = try allocator.alloc(bool, n);
    defer allocator.free(in_group);
    @memset(in_group, false);

    // --- Charged groups (pH 7) -------------------------------------------
    for (0..n) |ii| {
        const i: u32 = @intCast(ii);
        const el = t.elements[i];
        const res = t.residue_of[i];
        var buf: [8]u32 = undefined;
        switch (el) {
            .C => {
                // Carboxylate: C with two terminal oxygens (and not carbonate-like, i.e. one other heavy neighbour).
                const term = terminalOxygens(t, i, &buf);
                var nbuf: [8]u32 = undefined;
                const hn = heavyNeighbors(t, i, &nbuf);
                if (term.len == 2 and hn.len == 3) {
                    var other_ok = true;
                    for (hn) |x| if (x != term[0] and x != term[1] and t.elements[x] != .C) {
                        other_ok = false;
                    };
                    if (other_ok and !in_group[term[0]] and !in_group[term[1]]) {
                        try b.addGroup(term, -1, res);
                        for (term) |o| {
                            in_group[o] = true;
                            h_count[o] = 0;
                        }
                        continue;
                    }
                }
                // Amidine / guanidine: C bonded to >= 2 N, no O, not aromatic.
                if (!t.template_aromatic[i] and !isAromaticBonded(t, i)) {
                    var ns: [4]u32 = undefined;
                    var n_n: usize = 0;
                    var has_o = false;
                    for (hn) |x| {
                        if (t.elements[x] == .N and n_n < ns.len and !t.template_aromatic[x]) {
                            ns[n_n] = x;
                            n_n += 1;
                        }
                        if (t.elements[x] == .O or t.elements[x] == .S) has_o = true;
                    }
                    if (n_n >= 2 and !has_o and hasDoubleBondTo(t, i, .N) and hn.len == 3) {
                        // Every amidine N must be free of conjugating
                        // substituents (acylguanidines and ring-fused
                        // guanidines such as guanine are not basic).
                        var all_free = true;
                        for (ns[0..n_n]) |x| {
                            if (in_group[x]) all_free = false;
                            var xb: [8]u32 = undefined;
                            for (heavyNeighbors(t, x, &xb)) |y| {
                                if (y != i and (t.elements[y] != .C or isAcylLike(t, y) or t.template_aromatic[y])) all_free = false;
                            }
                        }
                        if (all_free) {
                            try b.addGroup(ns[0..n_n], 1, res);
                            for (ns[0..n_n]) |x| in_group[x] = true;
                        }
                    }
                }
            },
            .P => {
                const term = terminalOxygens(t, i, &buf);
                if (term.len >= 2) {
                    try b.addGroup(term, -1, res);
                    for (term) |o| {
                        in_group[o] = true;
                        h_count[o] = 0;
                    }
                }
            },
            .S => {
                const term = terminalOxygens(t, i, &buf);
                if (term.len >= 3) {
                    try b.addGroup(term, -1, res);
                    for (term) |o| {
                        in_group[o] = true;
                        h_count[o] = 0;
                    }
                }
            },
            else => {},
        }
    }
    for (0..n) |ii| {
        const i: u32 = @intCast(ii);
        if (t.elements[i] != .N or in_group[i]) continue;
        const res = t.residue_of[i];
        const name = atoms[i].name.slice();
        const resinfo = t.residues[res];
        // Backbone amide N of polymer residues is never basic (chain breaks
        // would otherwise create artificial N-termini).
        if (resinfo.component) |c| if (c.kind == .peptide and std.mem.eql(u8, name, "N")) continue;
        if (isHistidine(atoms[i].residue_name.slice())) continue;
        if (t.template_aromatic[i] or isAromaticBonded(t, i)) continue;
        var buf: [8]u32 = undefined;
        const hn = heavyNeighbors(t, i, &buf);
        var basic = hn.len <= 4;
        for (t.bonded(i)) |nb| {
            if (nb.order >= 2 or nb.aromatic) basic = false;
        }
        for (hn) |x| {
            switch (t.elements[x]) {
                .C => if (isAcylLike(t, x) or t.template_aromatic[x]) {
                    basic = false;
                },
                else => basic = false,
            }
        }
        if (hn.len == 4) basic = true;
        if (basic) {
            try b.addGroup(&.{i}, 1, res);
            in_group[i] = true;
            const h_total = hn.len + h_count[i];
            if (h_total < 4) h_count[i] += @intCast(4 - h_total);
        }
    }
    // Histidine: cationic only when both ring N carry explicit hydrogens.
    for (t.residues, 0..) |res, ri| {
        if (!isHistidine(atoms[res.atoms[0]].residue_name.slice()) or !res.has_hydrogens) continue;
        var nd1: ?u32 = null;
        var ne2: ?u32 = null;
        for (res.atoms) |ai| {
            if (std.mem.eql(u8, atoms[ai].name.slice(), "ND1")) nd1 = ai;
            if (std.mem.eql(u8, atoms[ai].name.slice(), "NE2")) ne2 = ai;
        }
        if (nd1 != null and ne2 != null and h_count[nd1.?] > 0 and h_count[ne2.?] > 0) {
            try b.addGroup(&.{ nd1.?, ne2.? }, 1, @intCast(ri));
            in_group[nd1.?] = true;
            in_group[ne2.?] = true;
        }
    }
    // Remaining explicit formal charges (excluding metals, nitro-like pairs).
    for (0..n) |ii| {
        const i: u32 = @intCast(ii);
        const q = t.formal_charge[i];
        if (q == 0 or in_group[i] or t.elements[i].isMetal()) continue;
        // The CCD draws HIS as the cation (ND1 +1); histidine has its own rule.
        if (isHistidine(atoms[i].residue_name.slice())) continue;
        var zwitter = false;
        for (t.bonded(i)) |nb| {
            const qn = t.formal_charge[nb.atom];
            if (qn != 0 and (qn > 0) != (q > 0)) zwitter = true;
        }
        if (zwitter) continue;
        try b.addGroup(&.{i}, if (q > 0) 1 else -1, t.residue_of[i]);
        in_group[i] = true;
    }

    // --- Atom flags -------------------------------------------------------
    const cationic = try allocator.alloc(bool, n);
    defer allocator.free(cationic);
    @memset(cationic, false);
    for (b.groups.items) |g| {
        if (g.sign > 0) for (b.storage.items[g.start .. g.start + g.len]) |ai| {
            cationic[ai] = true;
        };
    }
    for (0..n) |ii| {
        const i: u32 = @intCast(ii);
        const el = t.elements[i];
        const resname = atoms[i].residue_name.slice();
        var f = Flags{};
        f.water = isWaterName(resname);
        f.metal = el.isMetal();
        f.aromatic = t.template_aromatic[i];
        var buf: [8]u32 = undefined;
        const hn = heavyNeighbors(t, i, &buf);
        switch (el) {
            .O => {
                f.donor = h_count[i] > 0;
                f.acceptor = t.formal_charge[i] <= 0;
            },
            .N => {
                f.donor = h_count[i] > 0;
                f.acceptor = h_count[i] == 0 and t.formal_charge[i] <= 0 and hn.len <= 2 and !cationic[i];
                if (isHistidine(resname) and !t.residues[t.residue_of[i]].has_hydrogens and
                    (std.mem.eql(u8, atoms[i].name.slice(), "ND1") or std.mem.eql(u8, atoms[i].name.slice(), "NE2")))
                {
                    // Tautomer unknown without hydrogens: allow both roles.
                    f.donor = true;
                    f.acceptor = true;
                }
            },
            .S => {
                f.donor = h_count[i] > 0;
                var all_c = hn.len > 0;
                for (hn) |x| if (t.elements[x] != .C) {
                    all_c = false;
                };
                f.hydrophobic = all_c and h_count[i] == 0;
            },
            .C => {
                var only_c = true;
                for (hn) |x| switch (t.elements[x]) {
                    .C, .S, .Cl, .Br, .I => {},
                    else => only_c = false,
                };
                // Carbon attached only to carbon/hydrogen (S and heavy
                // halogens tolerated) is hydrophobic.
                f.hydrophobic = only_c;
                f.weak_donor = h_count[i] > 0;
            },
            .Cl, .Br, .I => {
                // Only organohalogens: a free halide ion is an anion.
                const on_carbon = hn.len == 1 and t.elements[hn[0]] == .C;
                f.hydrophobic = on_carbon;
                f.halogen_donor = on_carbon;
            },
            else => {},
        }
        flags[i] = f;
    }

    // --- Aromatic rings ---------------------------------------------------
    try findRings(allocator, &b, t);
    for (b.rings.items) |r| for (b.storage.items[r.start .. r.start + r.len]) |ai| {
        flags[ai].aromatic = true;
    };

    // --- Materialize ------------------------------------------------------
    const storage = try b.storage.toOwnedSlice(allocator);
    errdefer allocator.free(storage);
    const groups = try allocator.alloc(Group, b.groups.items.len);
    errdefer allocator.free(groups);
    for (b.groups.items, groups) |g, *out| {
        const list = storage[g.start .. g.start + g.len];
        out.* = .{ .atoms = list, .sign = g.sign, .residue = g.residue, .centroid = centroidOf(t, list) };
        for (list) |ai| {
            if (g.sign > 0) flags[ai].cation = true else flags[ai].anion = true;
        }
    }
    const rings = try allocator.alloc(Ring, b.rings.items.len);
    errdefer allocator.free(rings);
    for (b.rings.items, rings) |r, *out| {
        const list = storage[r.start .. r.start + r.len];
        var pts: [6]Vec3 = undefined;
        for (list, 0..) |ai, k| pts[k] = t.positions[ai];
        out.* = .{ .atoms = list, .residue = r.residue, .centroid = vec.centroid(pts[0..list.len]), .normal = vec.polygonNormal(pts[0..list.len]) };
    }
    return .{ .allocator = allocator, .flags = flags, .h_count = h_count, .groups = groups, .rings = rings, .storage = storage };
}

fn isHistidine(name: []const u8) bool {
    return std.mem.eql(u8, name, "HIS") or std.mem.eql(u8, name, "HID") or std.mem.eql(u8, name, "HIE") or std.mem.eql(u8, name, "HIP");
}

fn isAromaticBonded(t: *const Topology, atom: u32) bool {
    for (t.bonded(atom)) |nb| if (nb.aromatic) return true;
    return false;
}

fn centroidOf(t: *const Topology, list: []const u32) Vec3 {
    var c: Vec3 = .{ 0, 0, 0 };
    for (list) |ai| c = vec.add(c, t.positions[ai]);
    return vec.scale(c, 1.0 / @as(f64, @floatFromInt(list.len)));
}

/// Ring candidates: template-aromatic atoms in templated residues; any heavy
/// C/N/O/S atom with <= 3 heavy neighbours in residues without a template
/// (accepted only if planar).
fn ringCandidate(t: *const Topology, atom: u32) bool {
    const res = t.residues[t.residue_of[atom]];
    if (res.component != null and t.template_atom[atom] != null) return t.template_aromatic[atom];
    return switch (t.elements[atom]) {
        .C, .N, .O, .S => t.heavyDegree(atom) <= 3,
        else => false,
    };
}

fn findRings(allocator: std.mem.Allocator, b: *Builder, t: *const Topology) !void {
    const n = t.positions.len;
    var seen = std.AutoHashMapUnmanaged([6]u32, void).empty;
    defer seen.deinit(allocator);
    var parent = try allocator.alloc(u32, n);
    defer allocator.free(parent);
    var depth = try allocator.alloc(u8, n);
    defer allocator.free(depth);
    @memset(depth, 255);
    var touched = std.ArrayListUnmanaged(u32).empty;
    defer touched.deinit(allocator);
    var queue = std.ArrayListUnmanaged(u32).empty;
    defer queue.deinit(allocator);

    for (0..n) |uu| {
        const u: u32 = @intCast(uu);
        if (!ringCandidate(t, u)) continue;
        for (t.bonded(u)) |edge| {
            const v = edge.atom;
            if (v <= u or t.residue_of[v] != t.residue_of[u] or !ringCandidate(t, v)) continue;
            // BFS from u to v without using edge (u, v); ring size <= 6.
            for (touched.items) |x| depth[x] = 255;
            touched.clearRetainingCapacity();
            queue.clearRetainingCapacity();
            depth[u] = 0;
            parent[u] = u;
            try touched.append(allocator, u);
            try queue.append(allocator, u);
            var head: usize = 0;
            var found = false;
            while (head < queue.items.len and !found) : (head += 1) {
                const x = queue.items[head];
                if (depth[x] >= 5) continue;
                for (t.bonded(x)) |nb| {
                    const y = nb.atom;
                    if (x == u and y == v) continue;
                    if (depth[y] != 255 or t.residue_of[y] != t.residue_of[u] or !ringCandidate(t, y)) continue;
                    depth[y] = depth[x] + 1;
                    parent[y] = x;
                    try touched.append(allocator, y);
                    if (y == v) {
                        found = true;
                        break;
                    }
                    try queue.append(allocator, y);
                }
            }
            if (!found) continue;
            const size: usize = @as(usize, depth[v]) + 1;
            if (size < 5 or size > 6) continue;
            var cycle: [6]u32 = undefined;
            var k: usize = 0;
            var x = v;
            while (true) {
                cycle[k] = x;
                k += 1;
                if (x == u) break;
                x = parent[x];
            }
            var key: [6]u32 = .{std.math.maxInt(u32)} ** 6;
            @memcpy(key[0..size], cycle[0..size]);
            std.mem.sort(u32, key[0..size], {}, std.sort.asc(u32));
            if (seen.contains(key)) continue;
            try seen.put(allocator, key, {});
            const res = t.residues[t.residue_of[u]];
            if (res.component == null or t.template_atom[u] == null) {
                if (!isPlanar(t, cycle[0..size])) continue;
            }
            const start = b.storage.items.len;
            try b.storage.appendSlice(allocator, cycle[0..size]);
            try b.rings.append(allocator, .{ .start = start, .len = size, .residue = t.residue_of[u] });
        }
    }
}

fn isPlanar(t: *const Topology, ring: []const u32) bool {
    var pts: [6]Vec3 = undefined;
    for (ring, 0..) |ai, k| pts[k] = t.positions[ai];
    const c = vec.centroid(pts[0..ring.len]);
    const nrm = vec.polygonNormal(pts[0..ring.len]);
    for (pts[0..ring.len]) |p| {
        if (vec.planeDistance(p, c, nrm) > ring_planarity_tolerance) return false;
    }
    return true;
}
