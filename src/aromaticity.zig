//! Ring aromaticity perception for templates given as Kekulé structures
//! (SDF files, and CCD components whose aromatic flags are incomplete).

const std = @import("std");
const model = @import("model.zig");
const ccd = @import("ccd.zig");
const Element = @import("element.zig").Element;

/// Hückel-style aromaticity on 5- and 6-membered rings of a Kekulé
/// structure. Existing aromatic flags are kept (results are OR-ed in). A 6-ring is aromatic when every atom has a double bond inside
/// the ring. A 5-ring is aromatic when four atoms have an in-ring double bond
/// and the fifth is N, O or S (a lone-pair donor). Rings fused to an
/// aromatic ring are re-examined until nothing changes, which covers
/// pyridone-like and fused systems drawn with exocyclic double bonds only
/// partially.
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
        var key: [6]u16 = .{std.math.maxInt(u16)} ** 6;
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

fn ringIsAromatic(ring: []const u16, atoms: []const ccd.Atom, bonds: []const ccd.Bond, adj: []const std.ArrayListUnmanaged(u16), aromatic_bond: []const bool) bool {
    var pi_atoms: usize = 0;
    var donor: usize = 0;
    for (ring, 0..) |u, k| {
        const prev = ring[(k + ring.len - 1) % ring.len];
        const next = ring[(k + 1) % ring.len];
        const b1 = bonds[bondBetween(bonds, adj, u, prev).?];
        const b2 = bonds[bondBetween(bonds, adj, u, next).?];
        const in_ring_pi = b1.order == 2 or b2.order == 2 or aromatic_bond[bondBetween(bonds, adj, u, prev).?] or aromatic_bond[bondBetween(bonds, adj, u, next).?];
        if (in_ring_pi) {
            pi_atoms += 1;
            continue;
        }
        // Exocyclic C=O on a ring carbon (pyridone) also contributes.
        const el = Element.parse(atoms[u].element.slice());
        var exo_double = false;
        for (adj[u].items) |bk| {
            if (bonds[bk].order == 2) exo_double = true;
        }
        if (el == .C and exo_double) {
            pi_atoms += 1;
            continue;
        }
        if (el == .N or el == .O or el == .S) donor += 1 else return false;
    }
    return if (ring.len == 6) pi_atoms == 6 or (pi_atoms == 5 and donor == 1) else pi_atoms == 4 and donor == 1;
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
