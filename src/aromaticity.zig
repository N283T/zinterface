//! Ring aromaticity perception for templates given as Kekulé structures
//! (SDF files, and CCD components whose aromatic flags are incomplete).

const std = @import("std");
const model = @import("model.zig");
const ccd = @import("ccd.zig");
const Element = @import("element.zig").Element;

/// Hückel-style aromaticity on 5- and 6-membered rings of a Kekulé
/// structure (see `ringIsAromatic`). Existing aromatic flags are kept and
/// results are OR-ed in. Rings are re-examined until nothing changes, so a
/// ring fused to an already aromatic ring can use the shared aromatic bond.
pub fn perceive(a: std.mem.Allocator, atoms: []ccd.Atom, bonds: []ccd.Bond) !void {
    const n = atoms.len;
    var adj = try a.alloc(std.ArrayListUnmanaged(u16), n);
    for (adj) |*l| l.* = .empty;
    for (bonds, 0..) |b, k| {
        try adj[b.a].append(a, @intCast(k));
        try adj[b.b].append(a, @intCast(k));
    }
    var rings = std.ArrayListUnmanaged([]u16).empty;
    var seen = std.AutoHashMapUnmanaged([6]u16, void).empty;
    // Shortest cycle through each bond, size 5 or 6.
    var parent = try a.alloc(u16, n);
    var depth = try a.alloc(u8, n);
    for (bonds) |edge| {
        @memset(depth, 255);
        depth[edge.a] = 0;
        parent[edge.a] = edge.a;
        var queue = std.ArrayListUnmanaged(u16).empty;
        try queue.append(a, edge.a);
        var head: usize = 0;
        var found = false;
        while (head < queue.items.len and !found) : (head += 1) {
            const x = queue.items[head];
            if (depth[x] >= 5) continue;
            for (adj[x].items) |bk| {
                const b = bonds[bk];
                const y = if (b.a == x) b.b else b.a;
                if (x == edge.a and y == edge.b) continue;
                if (depth[y] != 255) continue;
                depth[y] = depth[x] + 1;
                parent[y] = x;
                if (y == edge.b) {
                    found = true;
                    break;
                }
                try queue.append(a, y);
            }
        }
        if (!found) continue;
        const size = @as(usize, depth[edge.b]) + 1;
        if (size < 5 or size > 6) continue;
        const ring = try a.alloc(u16, size);
        var x = edge.b;
        var k: usize = 0;
        while (true) : (k += 1) {
            ring[k] = x;
            if (x == edge.a) break;
            x = parent[x];
        }
        var key: [6]u16 = @splat(std.math.maxInt(u16));
        @memcpy(key[0..size], ring);
        std.mem.sort(u16, key[0..size], {}, std.sort.asc(u16));
        if (seen.contains(key)) continue;
        try seen.put(a, key, {});
        try rings.append(a, ring);
    }
    const aromatic_bond = try a.alloc(bool, bonds.len);
    for (bonds, aromatic_bond) |b, *ab| ab.* = b.aromatic;
    var changed = true;
    while (changed) {
        changed = false;
        for (rings.items) |ring| {
            if (ringIsAromatic(ring, atoms, bonds, adj, aromatic_bond)) {
                for (ring, 0..) |u, k| {
                    const v = ring[(k + 1) % ring.len];
                    const bk = bondBetween(bonds, adj, u, v).?;
                    if (!aromatic_bond[bk]) {
                        aromatic_bond[bk] = true;
                        changed = true;
                    }
                    atoms[u].aromatic = true;
                }
            }
        }
    }
    for (bonds, aromatic_bond) |*b, ar| b.aromatic = b.aromatic or ar;
}

fn bondBetween(bonds: []const ccd.Bond, adj: []const std.ArrayListUnmanaged(u16), u: u16, v: u16) ?u16 {
    for (adj[u].items) |bk| {
        const b = bonds[bk];
        if ((b.a == u and b.b == v) or (b.a == v and b.b == u)) return bk;
    }
    return null;
}

/// Hückel test on one ring: every atom must be sp2-like, and the ring's
/// π-electron count must be 6. An atom with an in-ring double (or already
/// aromatic) bond gives 1 electron, a ring carbon with an exocyclic double
/// bond (C=O in uracil or pyridone) gives 0, and a saturated N/O/S gives its
/// lone pair (2). Any other atom (sp3 carbon) makes the ring non-aromatic.
fn ringIsAromatic(ring: []const u16, atoms: []const ccd.Atom, bonds: []const ccd.Bond, adj: []const std.ArrayListUnmanaged(u16), aromatic_bond: []const bool) bool {
    var electrons: usize = 0;
    for (ring, 0..) |u, k| {
        const prev = ring[(k + ring.len - 1) % ring.len];
        const next = ring[(k + 1) % ring.len];
        const k1 = bondBetween(bonds, adj, u, prev).?;
        const k2 = bondBetween(bonds, adj, u, next).?;
        if (bonds[k1].order == 2 or bonds[k2].order == 2 or aromatic_bond[k1] or aromatic_bond[k2]) {
            electrons += 1;
            continue;
        }
        const el = Element.parse(atoms[u].element.slice());
        var exo_double = false;
        for (adj[u].items) |bk| {
            if (bonds[bk].order == 2) exo_double = true;
        }
        if (el == .C and exo_double) continue;
        if (el == .N or el == .O or el == .S) electrons += 2 else return false;
    }
    return electrons == 6;
}

test "pyrrole five-membered ring is aromatic" {
    var atoms = [_]ccd.Atom{
        .{ .name = try model.Field.init("N1"), .element = try model.Field.init("N") },
        .{ .name = try model.Field.init("C1"), .element = try model.Field.init("C") },
        .{ .name = try model.Field.init("C2"), .element = try model.Field.init("C") },
        .{ .name = try model.Field.init("C3"), .element = try model.Field.init("C") },
        .{ .name = try model.Field.init("C4"), .element = try model.Field.init("C") },
    };
    var bonds = [_]ccd.Bond{
        .{ .a = 0, .b = 1, .order = 1, .aromatic = false },
        .{ .a = 1, .b = 2, .order = 2, .aromatic = false },
        .{ .a = 2, .b = 3, .order = 1, .aromatic = false },
        .{ .a = 3, .b = 4, .order = 2, .aromatic = false },
        .{ .a = 4, .b = 0, .order = 1, .aromatic = false },
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    try perceive(arena.allocator(), &atoms, &bonds);
    for (atoms) |at| try std.testing.expect(at.aromatic);
}

test "cyclohexene is not aromatic" {
    var atoms: [6]ccd.Atom = undefined;
    for (&atoms) |*at| at.* = .{ .name = try model.Field.init("C"), .element = try model.Field.init("C") };
    var bonds: [6]ccd.Bond = undefined;
    for (0..6) |k| bonds[k] = .{ .a = @intCast(k), .b = @intCast((k + 1) % 6), .order = if (k == 0) 2 else 1, .aromatic = false };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    try perceive(arena.allocator(), &atoms, &bonds);
    for (atoms) |at| try std.testing.expect(!at.aromatic);
}

test "uracil is aromatic, benzoquinone is not" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const a = arena.allocator();
    // Uracil ring N1 C2(=O) N3 C4(=O) C5=C6 plus the two exocyclic oxygens.
    const el = [_][]const u8{ "N", "C", "N", "C", "C", "C", "O", "O" };
    var atoms: [8]ccd.Atom = undefined;
    for (&atoms, el) |*at, e| at.* = .{ .name = try model.Field.init(e), .element = try model.Field.init(e) };
    var bonds = [_]ccd.Bond{
        .{ .a = 0, .b = 1, .order = 1, .aromatic = false }, .{ .a = 1, .b = 2, .order = 1, .aromatic = false },
        .{ .a = 2, .b = 3, .order = 1, .aromatic = false }, .{ .a = 3, .b = 4, .order = 1, .aromatic = false },
        .{ .a = 4, .b = 5, .order = 2, .aromatic = false }, .{ .a = 5, .b = 0, .order = 1, .aromatic = false },
        .{ .a = 1, .b = 6, .order = 2, .aromatic = false }, .{ .a = 3, .b = 7, .order = 2, .aromatic = false },
    };
    try perceive(a, &atoms, &bonds);
    for (atoms[0..6]) |at| try std.testing.expect(at.aromatic);
    // p-Benzoquinone: C1(=O) C2=C3 C4(=O) C5=C6 -> 4 pi electrons.
    var q: [8]ccd.Atom = undefined;
    for (&q, [_][]const u8{ "C", "C", "C", "C", "C", "C", "O", "O" }) |*at, e| at.* = .{ .name = try model.Field.init(e), .element = try model.Field.init(e) };
    var qb = [_]ccd.Bond{
        .{ .a = 0, .b = 1, .order = 1, .aromatic = false }, .{ .a = 1, .b = 2, .order = 2, .aromatic = false },
        .{ .a = 2, .b = 3, .order = 1, .aromatic = false }, .{ .a = 3, .b = 4, .order = 1, .aromatic = false },
        .{ .a = 4, .b = 5, .order = 2, .aromatic = false }, .{ .a = 5, .b = 0, .order = 1, .aromatic = false },
        .{ .a = 0, .b = 6, .order = 2, .aromatic = false }, .{ .a = 3, .b = 7, .order = 2, .aromatic = false },
    };
    try perceive(a, &q, &qb);
    for (q) |at| try std.testing.expect(!at.aromatic);
}
