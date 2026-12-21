//! Synthetic-geometry tests: each case places a few template residues so
//! that exactly one interaction type is expected.

const std = @import("std");
const zi = @import("zinterface");
const Kind = zi.interactions.Kind;

const A = struct {
    name: []const u8,
    res: []const u8,
    chain: u8,
    seq: i32,
    x: f64,
    y: f64,
    z: f64,
    el: []const u8,
    het: bool = false,
};

fn pdb(allocator: std.mem.Allocator, atoms: []const A) ![]u8 {
    var out: std.Io.Writer.Allocating = .init(allocator);
    errdefer out.deinit();
    for (atoms, 1..) |a, serial| {
        var name_buf: [4]u8 = .{ ' ', ' ', ' ', ' ' };
        if (a.name.len >= 4 or a.el.len == 2) @memcpy(name_buf[0..a.name.len], a.name) else @memcpy(name_buf[1 .. 1 + a.name.len], a.name);
        try out.writer.print("{s}{d:>5} {s} {s:>3} {c}{d:>4}    {d:>8.3}{d:>8.3}{d:>8.3}  1.00  0.00          {s:>2}\n", .{
            if (a.het) "HETATM" else "ATOM  ", serial, name_buf, a.res, a.chain, @as(u32, @intCast(a.seq)), a.x, a.y, a.z, a.el,
        });
    }
    return out.toOwnedSlice();
}

fn analyze(atoms: []const A) !zi.analysis.Analysis {
    const text = try pdb(std.testing.allocator, atoms);
    defer std.testing.allocator.free(text);
    return zi.analysis.fromSource(std.testing.allocator, text, .pdb, .{}, &.{});
}

fn count(records: []const zi.interactions.Record, kind: Kind) usize {
    var n: usize = 0;
    for (records) |r| {
        if (r.kind == kind) n += 1;
    }
    return n;
}

fn find(records: []const zi.interactions.Record, kind: Kind) ?zi.interactions.Record {
    for (records) |r| if (r.kind == kind) return r;
    return null;
}

fn hexagon(names: [6][]const u8, res: []const u8, chain: u8, seq: i32, center: [3]f64, u: [3]f64, v: [3]f64, out: []A) void {
    for (0..6) |k| {
        const t = @as(f64, @floatFromInt(k)) * std.math.pi / 3.0;
        const c = 1.39 * @cos(t);
        const s = 1.39 * @sin(t);
        out[k] = .{ .name = names[k], .res = res, .chain = chain, .seq = seq, .x = center[0] + c * u[0] + s * v[0], .y = center[1] + c * u[1] + s * v[1], .z = center[2] + c * u[2] + s * v[2], .el = "C" };
    }
}

const phe_ring = [6][]const u8{ "CG", "CD1", "CE1", "CZ", "CE2", "CD2" };

fn all() zi.interactions.KindSet {
    return zi.interactions.KindSet.full;
}

test "salt bridge between lysine and aspartate" {
    const atoms = [_]A{
        .{ .name = "CE", .res = "LYS", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "C" },
        .{ .name = "NZ", .res = "LYS", .chain = 'A', .seq = 1, .x = 1.5, .y = 0, .z = 0, .el = "N" },
        .{ .name = "CB", .res = "ASP", .chain = 'B', .seq = 1, .x = 8.0, .y = 0, .z = 0, .el = "C" },
        .{ .name = "CG", .res = "ASP", .chain = 'B', .seq = 1, .x = 6.5, .y = 0, .z = 0, .el = "C" },
        .{ .name = "OD1", .res = "ASP", .chain = 'B', .seq = 1, .x = 5.8, .y = 1.0, .z = 0, .el = "O" },
        .{ .name = "OD2", .res = "ASP", .chain = 'B', .seq = 1, .x = 5.8, .y = -1.0, .z = 0, .el = "O" },
    };
    var an = try analyze(&atoms);
    defer an.deinit();
    var recs = try an.detect("chain:A", "chain:B", .{}, all());
    defer recs.deinit(std.testing.allocator);
    const r = find(recs.items, .ionic) orelse return error.TestExpectedIonic;
    try std.testing.expectEqual(zi.interactions.Detail.cation1, r.detail);
    try std.testing.expectApproxEqAbs(@as(f64, 4.3), r.distance, 1e-6);
    try std.testing.expectEqual(@as(usize, 0), count(recs.items, .hbond));
    // The aspartate oxygens are deprotonated acceptors, not donors.
    const od2 = 5;
    try std.testing.expect(!an.features.flags[od2].donor);
    try std.testing.expect(an.features.flags[od2].anion);
}

test "parallel and T-shaped pi stacking" {
    var atoms: [14]A = undefined;
    hexagon(phe_ring, "PHE", 'A', 1, .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, atoms[0..6]);
    atoms[6] = .{ .name = "CB", .res = "PHE", .chain = 'A', .seq = 1, .x = -2.9, .y = 0, .z = 0, .el = "C" };
    hexagon(phe_ring, "PHE", 'B', 1, .{ 0.5, 0, 3.7 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, atoms[7..13]);
    atoms[13] = .{ .name = "CB", .res = "PHE", .chain = 'B', .seq = 1, .x = -2.4, .y = 0, .z = 3.7, .el = "C" };
    {
        var an = try analyze(&atoms);
        defer an.deinit();
        try std.testing.expectEqual(@as(usize, 2), an.features.rings.len);
        var recs = try an.detect("chain:A", "chain:B", .{}, all());
        defer recs.deinit(std.testing.allocator);
        const r = find(recs.items, .pi_stacking) orelse return error.TestExpectedStacking;
        try std.testing.expectEqual(zi.interactions.Detail.parallel, r.detail);
        try std.testing.expectApproxEqAbs(@as(f64, 0.5), r.offset.?, 1e-6);
    }
    // Rotate ring B into the xz plane above ring A: edge-to-face.
    hexagon(phe_ring, "PHE", 'B', 1, .{ 0, 0, 5.0 }, .{ 1, 0, 0 }, .{ 0, 0, 1 }, atoms[7..13]);
    atoms[13] = .{ .name = "CB", .res = "PHE", .chain = 'B', .seq = 1, .x = -2.9, .y = 0, .z = 5.0, .el = "C" };
    {
        var an = try analyze(&atoms);
        defer an.deinit();
        var recs = try an.detect("chain:A", "chain:B", .{}, all());
        defer recs.deinit(std.testing.allocator);
        const r = find(recs.items, .pi_stacking) orelse return error.TestExpectedStacking;
        try std.testing.expectEqual(zi.interactions.Detail.tshaped, r.detail);
        try std.testing.expectApproxEqAbs(@as(f64, 90), r.angle.?, 1e-6);
    }
}

test "cation-pi from lysine above a phenylalanine ring" {
    var atoms: [9]A = undefined;
    hexagon(phe_ring, "PHE", 'A', 1, .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, atoms[0..6]);
    atoms[6] = .{ .name = "CB", .res = "PHE", .chain = 'A', .seq = 1, .x = -2.9, .y = 0, .z = 0, .el = "C" };
    atoms[7] = .{ .name = "NZ", .res = "LYS", .chain = 'B', .seq = 1, .x = 0.3, .y = 0, .z = 4.0, .el = "N" };
    atoms[8] = .{ .name = "CE", .res = "LYS", .chain = 'B', .seq = 1, .x = 0.3, .y = 0, .z = 5.5, .el = "C" };
    var an = try analyze(&atoms);
    defer an.deinit();
    var recs = try an.detect("chain:A", "chain:B", .{}, all());
    defer recs.deinit(std.testing.allocator);
    const r = find(recs.items, .cation_pi) orelse return error.TestExpectedCationPi;
    try std.testing.expectEqual(zi.interactions.Detail.cation2, r.detail);
    try std.testing.expectApproxEqAbs(@as(f64, 0.3), r.offset.?, 1e-6);
}

test "hydrogen bond with and without explicit hydrogen" {
    var atoms = [_]A{
        .{ .name = "CB", .res = "SER", .chain = 'A', .seq = 1, .x = -0.5, .y = 1.35, .z = 0, .el = "C" },
        .{ .name = "OG", .res = "SER", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "O" },
        .{ .name = "HG", .res = "SER", .chain = 'A', .seq = 1, .x = 0.96, .y = 0, .z = 0, .el = "H" },
        .{ .name = "OD1", .res = "ASN", .chain = 'B', .seq = 1, .x = 2.8, .y = 0, .z = 0, .el = "O" },
        .{ .name = "CG", .res = "ASN", .chain = 'B', .seq = 1, .x = 4.0, .y = 0.3, .z = 0, .el = "C" },
        .{ .name = "ND2", .res = "ASN", .chain = 'B', .seq = 1, .x = 4.6, .y = 1.4, .z = 0, .el = "N" },
        .{ .name = "CB", .res = "ASN", .chain = 'B', .seq = 1, .x = 4.9, .y = -0.9, .z = 0, .el = "C" },
    };
    {
        var an = try analyze(&atoms);
        defer an.deinit();
        var recs = try an.detect("chain:A", "chain:B", .{}, all());
        defer recs.deinit(std.testing.allocator);
        try std.testing.expectEqual(@as(usize, 1), count(recs.items, .hbond));
        const r = find(recs.items, .hbond).?;
        try std.testing.expectEqual(zi.interactions.Detail.donor1, r.detail);
        try std.testing.expectApproxEqAbs(@as(f64, 180), r.angle.?, 1e-6);
    }
    // Hydrogen bent away: D-H...A below 120 degrees rejects the bond.
    atoms[2].x = 0;
    atoms[2].y = -0.96;
    {
        var an = try analyze(&atoms);
        defer an.deinit();
        var recs = try an.detect("chain:A", "chain:B", .{}, all());
        defer recs.deinit(std.testing.allocator);
        try std.testing.expectEqual(@as(usize, 0), count(recs.items, .hbond));
    }
    // No hydrogens in the residue: distance plus antecedent-angle criterion.
    {
        var an = try analyze(&.{ atoms[0], atoms[1], atoms[3], atoms[4], atoms[5], atoms[6] });
        defer an.deinit();
        var recs = try an.detect("chain:A", "chain:B", .{}, all());
        defer recs.deinit(std.testing.allocator);
        const r = find(recs.items, .hbond) orelse return error.TestExpectedHbond;
        try std.testing.expect(r.angle == null);
    }
}

test "zinc coordination by cysteine" {
    const atoms = [_]A{
        .{ .name = "CB", .res = "CYS", .chain = 'A', .seq = 1, .x = -1.8, .y = 0, .z = 0, .el = "C" },
        .{ .name = "SG", .res = "CYS", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "S" },
        .{ .name = "ZN", .res = "ZN", .chain = 'B', .seq = 1, .x = 2.3, .y = 0, .z = 0, .el = "ZN", .het = true },
    };
    var an = try analyze(&atoms);
    defer an.deinit();
    var recs = try an.detect("ligand", "polymer", .{}, all());
    defer recs.deinit(std.testing.allocator);
    const r = find(recs.items, .metal) orelse return error.TestExpectedMetal;
    try std.testing.expectEqual(zi.interactions.Detail.metal1, r.detail);
    try std.testing.expectEqual(@as(usize, 0), count(recs.items, .clash));
}

test "halogen bond from an untemplated chlorinated ligand" {
    const atoms = [_]A{
        .{ .name = "C1", .res = "LIG", .chain = 'L', .seq = 1, .x = -1.75, .y = 0, .z = 0, .el = "C", .het = true },
        .{ .name = "CL1", .res = "LIG", .chain = 'L', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "CL", .het = true },
        .{ .name = "O", .res = "GLY", .chain = 'A', .seq = 1, .x = 3.1, .y = 0, .z = 0, .el = "O" },
        .{ .name = "C", .res = "GLY", .chain = 'A', .seq = 1, .x = 3.715, .y = 1.065, .z = 0, .el = "C" },
    };
    var an = try analyze(&atoms);
    defer an.deinit();
    try std.testing.expectEqual(@as(usize, 1), an.untemplated.len);
    var recs = try an.detect("ligand", "polymer", .{}, all());
    defer recs.deinit(std.testing.allocator);
    const r = find(recs.items, .halogen_bond) orelse return error.TestExpectedHalogen;
    try std.testing.expectEqual(zi.interactions.Detail.donor1, r.detail);
    try std.testing.expectApproxEqAbs(@as(f64, 180), r.angle.?, 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 120), r.angle2.?, 0.5);
}

test "water bridge between two chains" {
    const atoms = [_]A{
        .{ .name = "CB", .res = "SER", .chain = 'A', .seq = 1, .x = -1.4, .y = -0.3, .z = 0, .el = "C" },
        .{ .name = "OG", .res = "SER", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "O" },
        .{ .name = "O", .res = "HOH", .chain = 'W', .seq = 1, .x = 1.8, .y = 2.1, .z = 0, .el = "O", .het = true },
        .{ .name = "OG", .res = "SER", .chain = 'B', .seq = 1, .x = 4.4, .y = 1.6, .z = 0, .el = "O" },
        .{ .name = "CB", .res = "SER", .chain = 'B', .seq = 1, .x = 5.7, .y = 2.3, .z = 0, .el = "C" },
    };
    var an = try analyze(&atoms);
    defer an.deinit();
    var recs = try an.detect("chain:A", "chain:B", .{}, all());
    defer recs.deinit(std.testing.allocator);
    const r = find(recs.items, .water_bridge) orelse return error.TestExpectedWaterBridge;
    try std.testing.expectEqual(@as(?u32, 2), r.water);
    try std.testing.expectEqual(@as(usize, 0), count(recs.items, .hbond));
}

test "peptide bond perception and covalent exclusion" {
    const atoms = [_]A{
        .{ .name = "N", .res = "ALA", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "N" },
        .{ .name = "CA", .res = "ALA", .chain = 'A', .seq = 1, .x = 1.46, .y = 0, .z = 0, .el = "C" },
        .{ .name = "C", .res = "ALA", .chain = 'A', .seq = 1, .x = 2.0, .y = 1.42, .z = 0, .el = "C" },
        .{ .name = "O", .res = "ALA", .chain = 'A', .seq = 1, .x = 1.25, .y = 2.4, .z = 0, .el = "O" },
        .{ .name = "N", .res = "GLY", .chain = 'A', .seq = 2, .x = 3.33, .y = 1.55, .z = 0, .el = "N" },
        .{ .name = "CA", .res = "GLY", .chain = 'A', .seq = 2, .x = 3.95, .y = 2.86, .z = 0, .el = "C" },
    };
    var an = try analyze(&atoms);
    defer an.deinit();
    try std.testing.expect(an.topo.isBonded(2, 4));
    try std.testing.expect(an.topo.withinBonds(3, 5, 3));
    // The amide N of the second residue is not basic and has one hydrogen.
    try std.testing.expect(!an.features.flags[4].cation);
    try std.testing.expectEqual(@as(u8, 1), an.features.h_count[4]);
    var recs = try an.detect("all", "all", .{}, all());
    defer recs.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 0), recs.items.len);
}

test "SDF poses: hydrogen-free acetate pose forms a salt bridge with lysine" {
    const allocator = std.testing.allocator;
    const receptor = [_]A{
        .{ .name = "CE", .res = "LYS", .chain = 'A', .seq = 1, .x = -1.5, .y = 0, .z = 0, .el = "C" },
        .{ .name = "NZ", .res = "LYS", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "N" },
    };
    const text = try pdb(allocator, &receptor);
    defer allocator.free(text);
    var base = try zi.analysis.loadStructure(allocator, text, .pdb, .{});
    defer base.deinit(allocator);
    // Acetate drawn neutral (no charges, no H); pose 2 is far away.
    const mol =
        \\acetate
        \\
        \\
        \\  4  3  0  0  0  0  0  0  0  0999 V2000
        \\    4.5000    0.0000    0.0000 C   0  0
        \\    3.0000    0.0000    0.0000 C   0  0
        \\    2.4000    1.0500    0.0000 O   0  0
        \\    2.4000   -1.0500    0.0000 O   0  0
        \\  1  2  1  0
        \\  2  3  2  0
        \\  2  4  1  0
        \\M  END
        \\$$$$
    ;
    const two = mol ++ "\n" ++ mol;
    var poses = try zi.sdf.parse(allocator, two);
    defer poses.deinit();
    try std.testing.expectEqual(@as(usize, 2), poses.molecules.len);
    // Shift the second pose far away.
    for (poses.molecules[1].coords) |*c| c[2] += 30;
    var dict = try zi.analysis.prepareDictionary(allocator, &base, &.{});
    defer dict.deinit();
    var found = [_]bool{ false, false };
    for (poses.molecules, 1..) |*m, pose| {
        try dict.map.put(dict.arena.allocator(), zi.sdf.residue_name, m.component);
        const s = try zi.analysis.withMolecule(allocator, &base, m, @intCast(pose), false);
        var an = try zi.analysis.Analysis.init(allocator, s, &dict);
        defer an.deinit();
        var recs = try an.detect("resname:UNL", "polymer", .{}, all());
        defer recs.deinit(allocator);
        if (find(recs.items, .ionic)) |r| {
            found[pose - 1] = true;
            try std.testing.expectEqual(zi.interactions.Detail.cation2, r.detail);
            try std.testing.expectEqual(@as(u32, @intCast(pose)), an.structure.atoms.items[r.atoms1[0]].model);
        }
    }
    try std.testing.expect(found[0]);
    try std.testing.expect(!found[1]);
}

test "guanine is aromatic and not cationic" {
    // Template bonds are matched by name, so only distinct positions matter.
    const names = [_][]const u8{ "N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4" };
    const elements = [_][]const u8{ "N", "C", "N", "C", "C", "O", "N", "C", "N", "N", "C" };
    var atoms: [names.len]A = undefined;
    for (names, elements, 0..) |n, e, k| atoms[k] = .{ .name = n, .res = "G", .chain = 'A', .seq = 1, .x = @as(f64, @floatFromInt(k)) * 10, .y = 0, .z = 0, .el = e };
    var an = try analyze(&atoms);
    defer an.deinit();
    try std.testing.expectEqual(@as(usize, 2), an.features.rings.len);
    for (an.features.flags) |f| try std.testing.expect(!f.cation);
    try std.testing.expect(an.features.flags[6].donor); // N1-H
    try std.testing.expect(an.features.flags[8].donor); // N2-H2
    try std.testing.expect(an.features.flags[9].acceptor); // N3
    try std.testing.expect(an.features.flags[2].acceptor); // N7
}

test "HIE tautomer: ND1 without hydrogen is an acceptor" {
    const names = [_][]const u8{ "CG", "ND1", "CD2", "CE1", "NE2", "HE2", "CB" };
    const els = [_][]const u8{ "C", "N", "C", "C", "N", "H", "C" };
    const xyz = [_][3]f64{ .{ 0, 0, 0 }, .{ 1.1, 0.8, 0 }, .{ -0.3, -1.3, 0 }, .{ 2.1, 0, 0 }, .{ 0.9, -1.3, 0 }, .{ 1.2, -2.2, 0 }, .{ -1.0, 1.0, 0 } };
    var atoms: [names.len]A = undefined;
    for (names, els, xyz, 0..) |n, e, p, k| atoms[k] = .{ .name = n, .res = "HIS", .chain = 'A', .seq = 1, .x = p[0], .y = p[1], .z = p[2], .el = e };
    var an = try analyze(&atoms);
    defer an.deinit();
    try std.testing.expect(an.features.flags[1].acceptor and !an.features.flags[1].donor);
    try std.testing.expect(an.features.flags[4].donor and !an.features.flags[4].acceptor);
    for (an.features.flags) |f| try std.testing.expect(!f.cation);
}

test "free chloride is neither hydrophobic nor a halogen-bond donor" {
    const atoms = [_]A{
        .{ .name = "CL", .res = "CL", .chain = 'B', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "CL", .het = true },
        .{ .name = "CB", .res = "ALA", .chain = 'A', .seq = 1, .x = 3.6, .y = 0, .z = 0, .el = "C" },
    };
    var an = try analyze(&atoms);
    defer an.deinit();
    try std.testing.expect(!an.features.flags[0].hydrophobic and !an.features.flags[0].halogen_donor);
}

fn poseAnalysis(allocator: std.mem.Allocator, receptor: []const A, molfile: []const u8) !struct { an: zi.analysis.Analysis, base: zi.model.Structure, dict: *zi.ccd.Dictionary, poses: zi.sdf.File } {
    const text = try pdb(allocator, receptor);
    defer allocator.free(text);
    var base = try zi.analysis.loadStructure(allocator, text, .pdb, .{});
    errdefer base.deinit(allocator);
    var poses = try zi.sdf.parse(allocator, molfile);
    errdefer poses.deinit();
    const dict = try allocator.create(zi.ccd.Dictionary);
    errdefer allocator.destroy(dict);
    dict.* = try zi.analysis.prepareDictionary(allocator, &base, &.{});
    errdefer dict.deinit();
    try dict.map.put(dict.arena.allocator(), zi.sdf.residue_name, poses.molecules[0].component);
    const s = try zi.analysis.withMolecule(allocator, &base, &poses.molecules[0], 1, false);
    const an = try zi.analysis.Analysis.init(allocator, s, dict);
    return .{ .an = an, .base = base, .dict = dict, .poses = poses };
}

test "Kekule pyrrole pose without H: NH is a donor; clashes with the receptor are not bonds" {
    const allocator = std.testing.allocator;
    // Pyrrole drawn Kekule, no hydrogens; ring carbon C1 sits 1.8 A from ALA CB.
    const mol =
        \\pyrrole
        \\
        \\
        \\  5  5  0  0  0  0  0  0  0  0999 V2000
        \\    0.0000    1.1400    0.0000 N   0  0
        \\    1.0900    0.3500    0.0000 C   0  0
        \\    0.6700   -0.9200    0.0000 C   0  0
        \\   -0.6700   -0.9200    0.0000 C   0  0
        \\   -1.0900    0.3500    0.0000 C   0  0
        \\  1  2  1  0
        \\  2  3  2  0
        \\  3  4  1  0
        \\  4  5  2  0
        \\  5  1  1  0
        \\M  END
        \\$$$$
    ;
    const receptor = [_]A{
        .{ .name = "CA", .res = "ALA", .chain = 'A', .seq = 1, .x = 4.4, .y = 0.35, .z = 0, .el = "C" },
        .{ .name = "CB", .res = "ALA", .chain = 'A', .seq = 1, .x = 2.89, .y = 0.35, .z = 0, .el = "C" },
    };
    var r = try poseAnalysis(allocator, &receptor, mol);
    defer {
        r.an.deinit();
        r.dict.deinit();
        allocator.destroy(r.dict);
        r.poses.deinit();
        r.base.deinit(allocator);
    }
    const n_index = 2; // receptor atoms come first
    try std.testing.expectEqual(@as(u8, 1), r.an.features.h_count[n_index]);
    try std.testing.expect(r.an.features.flags[n_index].donor and !r.an.features.flags[n_index].acceptor);
    try std.testing.expectEqual(@as(u8, 1), r.an.features.h_count[n_index + 1]); // ring CH
    try std.testing.expectEqual(@as(usize, 1), r.an.features.rings.len);
    try std.testing.expect(!r.an.topo.isBonded(1, n_index + 1));
    var recs = try r.an.detect("resname:UNL", "polymer", .{}, all());
    defer recs.deinit(allocator);
    try std.testing.expect(count(recs.items, .clash) >= 1);
}

test "all models: split per model and aggregate occupancy" {
    const allocator = std.testing.allocator;
    // Model 1: LYS NZ 4.3 A from the ASP carboxylate centroid (salt bridge);
    // model 2: the aspartate has moved away.
    const m1 = [_]A{
        .{ .name = "CE", .res = "LYS", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "C" },
        .{ .name = "NZ", .res = "LYS", .chain = 'A', .seq = 1, .x = 1.5, .y = 0, .z = 0, .el = "N" },
        .{ .name = "CB", .res = "ASP", .chain = 'B', .seq = 1, .x = 8.0, .y = 0, .z = 0, .el = "C" },
        .{ .name = "CG", .res = "ASP", .chain = 'B', .seq = 1, .x = 6.5, .y = 0, .z = 0, .el = "C" },
        .{ .name = "OD1", .res = "ASP", .chain = 'B', .seq = 1, .x = 5.8, .y = 1.0, .z = 0, .el = "O" },
        .{ .name = "OD2", .res = "ASP", .chain = 'B', .seq = 1, .x = 5.8, .y = -1.0, .z = 0, .el = "O" },
    };
    var m2 = m1;
    for (m2[2..]) |*a| a.x += 10;
    const t1 = try pdb(allocator, &m1);
    defer allocator.free(t1);
    const t2 = try pdb(allocator, &m2);
    defer allocator.free(t2);
    const text = try std.mem.concat(allocator, u8, &.{ "MODEL        1\n", t1, "ENDMDL\nMODEL        2\n", t2, "ENDMDL\n" });
    defer allocator.free(text);

    var ensemble = try zi.analysis.loadStructure(allocator, text, .pdb, .{ .model = 0 });
    defer ensemble.deinit(allocator);
    try std.testing.expectEqual(@as(usize, 12), ensemble.atoms.items.len);
    var dict = try zi.analysis.prepareDictionary(allocator, &ensemble, &.{});
    defer dict.deinit();
    const models = try zi.analysis.splitModels(allocator, &ensemble);
    defer allocator.free(models);
    try std.testing.expectEqual(@as(usize, 2), models.len);
    var occ = zi.output.Occupancy{};
    defer occ.deinit(allocator);
    for (models) |s| {
        var an = try zi.analysis.Analysis.init(allocator, s, &dict);
        defer an.deinit();
        var recs = try an.detect("chain:A", "chain:B", .{}, all());
        defer recs.deinit(allocator);
        try occ.add(allocator, &an.structure, recs.items);
    }
    try std.testing.expectEqual(@as(u32, 2), occ.frames);
    var buf: [1024]u8 = undefined;
    var w: std.Io.Writer = .fixed(&buf);
    var table = zi.output.Table{ .writer = &w, .encoding = .tsv, .columns = &zi.output.occupancy_columns };
    try occ.write(&table);
    try std.testing.expectEqualStrings("ionic\tA\t1\t.\tLYS\tB\t1\t.\tASP\t1\t2\t0.500\t4.30\n", w.buffered());
}

test "XTC trajectory frames match the topology and drive the analysis" {
    const allocator = std.testing.allocator;
    const io = std.Io.Threaded.global_single_threaded.io();
    const text = try std.Io.Dir.cwd().readFileAlloc(io, "tests/fixtures/1l2y_model1.pdb", allocator, .limited(1 << 20));
    defer allocator.free(text);
    var base = try zi.analysis.loadStructure(allocator, text, .pdb, .{});
    defer base.deinit(allocator);
    var reader = try zi.traj.Reader.open(io, allocator, "tests/fixtures/1l2y.xtc");
    defer reader.deinit();
    try std.testing.expectEqual(@as(u32, @intCast(base.atoms.items.len)), reader.nAtoms());
    var dict = try zi.analysis.prepareDictionary(allocator, &base, &.{});
    defer dict.deinit();

    var frames: u32 = 0;
    while (try reader.next()) |frame| {
        frames += 1;
        if (frames == 1) {
            // The first frame is model 1 of the NMR ensemble (XTC precision 0.01 A).
            for (base.atoms.items, 0..) |a, i| try std.testing.expectApproxEqAbs(a.x, frame.x[i], 0.011);
        }
        const s = try zi.analysis.withFrame(allocator, &base, frame.x, frame.y, frame.z, frames, true);
        var an = try zi.analysis.Analysis.init(allocator, s, &dict);
        defer an.deinit();
        for (an.structure.atoms.items) |a| {
            try std.testing.expectEqual(frames, a.model);
            try std.testing.expect(!std.mem.eql(u8, a.element.slice(), "H"));
        }
    }
    try std.testing.expectEqual(@as(u32, 38), frames);
    try std.testing.expectError(error.TrajectoryAtomCountMismatch, zi.analysis.withFrame(allocator, &base, &.{0}, &.{0}, &.{0}, 1, false));
}

test "pocket table writes TSV and JSON with interaction kind tags" {
    const allocator = std.testing.allocator;
    const atoms = [_]A{
        .{ .name = "CE", .res = "LYS", .chain = 'A', .seq = 1, .x = 0, .y = 0, .z = 0, .el = "C" },
        .{ .name = "NZ", .res = "LYS", .chain = 'A', .seq = 1, .x = 1.5, .y = 0, .z = 0, .el = "N" },
        .{ .name = "CB", .res = "ASP", .chain = 'B', .seq = 1, .x = 8.0, .y = 0, .z = 0, .el = "C" },
        .{ .name = "CG", .res = "ASP", .chain = 'B', .seq = 1, .x = 6.5, .y = 0, .z = 0, .el = "C" },
        .{ .name = "OD1", .res = "ASP", .chain = 'B', .seq = 1, .x = 5.8, .y = 1.0, .z = 0, .el = "O" },
        .{ .name = "OD2", .res = "ASP", .chain = 'B', .seq = 1, .x = 5.8, .y = -1.0, .z = 0, .el = "O" },
        .{ .name = "CA", .res = "GLY", .chain = 'B', .seq = 9, .x = 30.0, .y = 0, .z = 0, .el = "C" },
    };
    const text = try pdb(allocator, &atoms);
    defer allocator.free(text);

    var an = try zi.analysis.fromSource(allocator, text, .pdb, .{}, &.{});
    defer an.deinit();
    var recs = try an.detect("chain:A", "chain:B", .{}, all());
    defer recs.deinit(allocator);
    var pocket_res = try an.extractPocket("chain:A", "chain:B", 5.0, recs.items);
    defer pocket_res.deinit(allocator);

    try std.testing.expectEqual(@as(usize, 1), pocket_res.items.len);

    var tsv_buf: [1024]u8 = undefined;
    var tw: std.Io.Writer = .fixed(&tsv_buf);
    var tsv = zi.output.Table{ .writer = &tw, .encoding = .tsv, .columns = &zi.output.pocket_columns };
    try tsv.header();
    try zi.output.writePocket(&tsv, &an.structure, pocket_res.items);
    try std.testing.expect(std.mem.indexOf(u8, tw.buffered(), "\tB\t1\t.\tASP\t1\t") != null);
    try std.testing.expect(std.mem.indexOf(u8, tw.buffered(), "\tionic\n") != null);

    var json_buf: [2048]u8 = undefined;
    var jw: std.Io.Writer = .fixed(&json_buf);
    try zi.output.beginJson(&jw, "0.1.0", "test.pdb", "pocket", &zi.output.pocket_columns);
    var js = zi.output.Table{ .writer = &jw, .encoding = .json, .columns = &zi.output.pocket_columns };
    try zi.output.writePocket(&js, &an.structure, pocket_res.items);
    try zi.output.endJson(&jw, js.rows);
    var parsed = try std.json.parseFromSlice(std.json.Value, allocator, jw.buffered(), .{});
    defer parsed.deinit();
    const row = parsed.value.object.get("rows").?.array.items[0].object;
    try std.testing.expectEqualStrings("ASP", row.get("resname").?.string);
    try std.testing.expect(row.get("is_protein").?.bool);
    try std.testing.expectEqualStrings("ionic", row.get("interactions").?.array.items[0].string);
}
