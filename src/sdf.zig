//! MDL SDF / MOL (V2000 and V3000) reader for ligand poses.
//!
//! Each record becomes a CCD-like component (atoms named by element and
//! index, bonds with orders) plus coordinates. Aromaticity is taken from
//! aromatic bond types (4) when present, otherwise perceived from Kekulé
//! structures (see `perceiveAromaticity`).

const std = @import("std");
const model = @import("model.zig");
const ccd = @import("ccd.zig");
const vec = @import("vec.zig");
const Element = @import("element.zig").Element;
const aromaticity = @import("aromaticity.zig");

pub const residue_name = "UNL";

pub const Molecule = struct {
    title: []const u8,
    component: ccd.Component,
    coords: []vec.Vec3,
};

pub const File = struct {
    arena: std.heap.ArenaAllocator,
    molecules: []Molecule,

    pub fn deinit(self: *File) void {
        self.arena.deinit();
    }
};

pub fn parse(gpa: std.mem.Allocator, text: []const u8) !File {
    var arena = std.heap.ArenaAllocator.init(gpa);
    errdefer arena.deinit();
    const a = arena.allocator();
    var mols = std.ArrayListUnmanaged(Molecule).empty;
    var records = std.mem.splitSequence(u8, text, "$$$$");
    var first = true;
    while (records.next()) |raw| {
        // After a "$$$$" line drop only its line break; a following blank
        // line is the (empty) title of the next record.
        var record = raw;
        if (!first) {
            if (std.mem.startsWith(u8, record, "\r\n")) record = record[2..] else if (std.mem.startsWith(u8, record, "\n")) record = record[1..];
        }
        first = false;
        if (std.mem.trim(u8, record, " \t\r\n").len == 0) continue;
        try mols.append(a, try parseRecord(a, record));
    }
    if (mols.items.len == 0) return error.NoMolecules;
    return .{ .arena = arena, .molecules = mols.items };
}

fn field(line: []const u8, start: usize, end: usize) []const u8 {
    if (line.len <= start) return "";
    return std.mem.trim(u8, line[start..@min(end, line.len)], " \t\r");
}

fn parseRecord(a: std.mem.Allocator, record: []const u8) !Molecule {
    var lines = std.mem.splitScalar(u8, record, '\n');
    const title = std.mem.trimEnd(u8, lines.next() orelse return error.TruncatedMolfile, "\r");
    _ = lines.next() orelse return error.TruncatedMolfile;
    _ = lines.next() orelse return error.TruncatedMolfile;
    const counts = std.mem.trimEnd(u8, lines.next() orelse return error.TruncatedMolfile, "\r");
    if (std.mem.indexOf(u8, counts, "V3000") != null) return parseV3000(a, title, &lines);
    const n_atoms = try std.fmt.parseInt(usize, field(counts, 0, 3), 10);
    const n_bonds = try std.fmt.parseInt(usize, field(counts, 3, 6), 10);
    const atoms = try a.alloc(ccd.Atom, n_atoms);
    const coords = try a.alloc(vec.Vec3, n_atoms);
    var element_counts = std.AutoHashMapUnmanaged(Element, u32).empty;
    for (0..n_atoms) |i| {
        const line = std.mem.trimEnd(u8, lines.next() orelse return error.TruncatedMolfile, "\r");
        coords[i] = .{
            try std.fmt.parseFloat(f64, field(line, 0, 10)),
            try std.fmt.parseFloat(f64, field(line, 10, 20)),
            try std.fmt.parseFloat(f64, field(line, 20, 30)),
        };
        const symbol = field(line, 31, 34);
        // Atom-block charge code: 1=+3 2=+2 3=+1 5=-1 6=-2 7=-3.
        const code = std.fmt.parseInt(i8, field(line, 36, 39), 10) catch 0;
        const charge: i8 = if (code >= 1 and code <= 7 and code != 4) 4 - code else 0;
        atoms[i] = .{ .name = try atomName(a, &element_counts, symbol), .element = try model.Field.init(symbol), .charge = charge };
    }
    var bonds = try a.alloc(ccd.Bond, n_bonds);
    var any_aromatic = false;
    for (0..n_bonds) |k| {
        const line = std.mem.trimEnd(u8, lines.next() orelse return error.TruncatedMolfile, "\r");
        const i = try std.fmt.parseInt(u16, field(line, 0, 3), 10);
        const j = try std.fmt.parseInt(u16, field(line, 3, 6), 10);
        const t = try std.fmt.parseInt(u8, field(line, 6, 9), 10);
        if (i == 0 or j == 0 or i > n_atoms or j > n_atoms) return error.InvalidBondAtom;
        bonds[k] = .{ .a = i - 1, .b = j - 1, .order = if (t >= 1 and t <= 3) t else 1, .aromatic = t == 4, .delocalized = t == 4 };
        any_aromatic = any_aromatic or t == 4;
    }
    // Property block: M  CHG overrides atom-block charges.
    var reset_charges = true;
    while (lines.next()) |raw| {
        const line = std.mem.trimEnd(u8, raw, "\r");
        if (std.mem.startsWith(u8, line, "M  END")) break;
        if (std.mem.startsWith(u8, line, "M  CHG")) {
            if (reset_charges) {
                for (atoms) |*at| at.charge = 0;
                reset_charges = false;
            }
            var it = std.mem.tokenizeAny(u8, line[6..], " \t");
            const n = try std.fmt.parseInt(usize, it.next() orelse "0", 10);
            for (0..n) |_| {
                const idx = try std.fmt.parseInt(usize, it.next() orelse return error.InvalidChargeLine, 10);
                const q = try std.fmt.parseInt(i8, it.next() orelse return error.InvalidChargeLine, 10);
                if (idx == 0 or idx > n_atoms) return error.InvalidChargeLine;
                atoms[idx - 1].charge = q;
            }
        }
    }
    return finish(a, title, atoms, bonds, coords, any_aromatic);
}

fn parseV3000(a: std.mem.Allocator, title: []const u8, lines: *std.mem.SplitIterator(u8, .scalar)) !Molecule {
    var atoms = std.ArrayListUnmanaged(ccd.Atom).empty;
    var coords = std.ArrayListUnmanaged(vec.Vec3).empty;
    var bonds = std.ArrayListUnmanaged(ccd.Bond).empty;
    var ids = std.AutoHashMapUnmanaged(u32, u16).empty;
    var element_counts = std.AutoHashMapUnmanaged(Element, u32).empty;
    var section: enum { none, atom, bond } = .none;
    var any_aromatic = false;
    while (lines.next()) |raw| {
        const line = std.mem.trim(u8, raw, " \t\r");
        if (!std.mem.startsWith(u8, line, "M  V30")) {
            if (std.mem.startsWith(u8, line, "M  END")) break;
            continue;
        }
        const body = std.mem.trim(u8, line[6..], " ");
        if (std.mem.startsWith(u8, body, "BEGIN ATOM")) section = .atom else if (std.mem.startsWith(u8, body, "BEGIN BOND")) section = .bond else if (std.mem.startsWith(u8, body, "END")) section = .none else switch (section) {
            .atom => {
                var it = std.mem.tokenizeScalar(u8, body, ' ');
                const id = try std.fmt.parseInt(u32, it.next() orelse return error.InvalidV3000, 10);
                const symbol = it.next() orelse return error.InvalidV3000;
                const x = try std.fmt.parseFloat(f64, it.next() orelse return error.InvalidV3000);
                const y = try std.fmt.parseFloat(f64, it.next() orelse return error.InvalidV3000);
                const z = try std.fmt.parseFloat(f64, it.next() orelse return error.InvalidV3000);
                _ = it.next(); // aamap
                var charge: i8 = 0;
                while (it.next()) |kv| {
                    if (std.mem.startsWith(u8, kv, "CHG=")) charge = try std.fmt.parseInt(i8, kv[4..], 10);
                }
                try ids.put(a, id, @intCast(atoms.items.len));
                try atoms.append(a, .{ .name = try atomName(a, &element_counts, symbol), .element = try model.Field.init(symbol), .charge = charge });
                try coords.append(a, .{ x, y, z });
            },
            .bond => {
                var it = std.mem.tokenizeScalar(u8, body, ' ');
                _ = it.next();
                const t = try std.fmt.parseInt(u8, it.next() orelse return error.InvalidV3000, 10);
                const i = ids.get(try std.fmt.parseInt(u32, it.next() orelse return error.InvalidV3000, 10)) orelse return error.InvalidBondAtom;
                const j = ids.get(try std.fmt.parseInt(u32, it.next() orelse return error.InvalidV3000, 10)) orelse return error.InvalidBondAtom;
                try bonds.append(a, .{ .a = i, .b = j, .order = if (t >= 1 and t <= 3) t else 1, .aromatic = t == 4, .delocalized = t == 4 });
                any_aromatic = any_aromatic or t == 4;
            },
            .none => {},
        }
    }
    return finish(a, title, atoms.items, bonds.items, coords.items, any_aromatic);
}

fn atomName(a: std.mem.Allocator, counts: *std.AutoHashMapUnmanaged(Element, u32), symbol: []const u8) !model.Field {
    const el = Element.parse(symbol);
    const entry = try counts.getOrPut(a, el);
    if (!entry.found_existing) entry.value_ptr.* = 0;
    entry.value_ptr.* += 1;
    var buf: [16]u8 = undefined;
    var sym: [2]u8 = undefined;
    const s = symbol[0..@min(symbol.len, 2)];
    for (s, 0..) |c, k| sym[k] = std.ascii.toUpper(c);
    return model.Field.init(try std.fmt.bufPrint(&buf, "{s}{d}", .{ sym[0..s.len], entry.value_ptr.* }));
}

fn finish(a: std.mem.Allocator, title: []const u8, atoms: []ccd.Atom, bonds: []ccd.Bond, coords: []vec.Vec3, any_aromatic: bool) !Molecule {
    if (atoms.len == 0) return error.NoAtoms;
    if (any_aromatic) {
        for (bonds) |b| if (b.aromatic) {
            atoms[b.a].aromatic = true;
            atoms[b.b].aromatic = true;
        };
    }
    try aromaticity.perceive(a, atoms, bonds);
    return .{
        .title = try a.dupe(u8, title),
        .component = .{ .id = try model.Field.init(residue_name), .kind = .other, .atoms = atoms, .bonds = bonds },
        .coords = coords,
    };
}

test "V2000 benzoic acid: aromatic ring and charges" {
    const text =
        \\benzoate
        \\  test
        \\
        \\  9  9  0  0  0  0  0  0  0  0999 V2000
        \\    1.3900    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    0.6950    1.2038    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\   -0.6950    1.2038    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\   -1.3900    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\   -0.6950   -1.2038    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    0.6950   -1.2038    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    2.8900    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    3.5000    1.0500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
        \\    3.5000   -1.0500    0.0000 O   0  5  0  0  0  0  0  0  0  0  0  0
        \\  1  2  2  0
        \\  2  3  1  0
        \\  3  4  2  0
        \\  4  5  1  0
        \\  5  6  2  0
        \\  6  1  1  0
        \\  1  7  1  0
        \\  7  8  2  0
        \\  7  9  1  0
        \\M  END
        \\$$$$
        \\
    ;
    var f = try parse(std.testing.allocator, text);
    defer f.deinit();
    try std.testing.expectEqual(@as(usize, 1), f.molecules.len);
    const m = f.molecules[0];
    try std.testing.expectEqualStrings("benzoate", m.title);
    for (m.component.atoms[0..6]) |at| try std.testing.expect(at.aromatic);
    try std.testing.expect(!m.component.atoms[6].aromatic);
    try std.testing.expectEqual(@as(i8, -1), m.component.atoms[8].charge);
    try std.testing.expectEqualStrings("O2", m.component.atoms[8].name.slice());
}

test "records with blank titles keep their header alignment" {
    const rec =
        \\
        \\     RDKit          3D
        \\
        \\  1  0  0  0  0  0  0  0  0  0999 V2000
        \\    1.0000    2.0000    3.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
        \\M  END
        \\$$$$
        \\
    ;
    var f = try parse(std.testing.allocator, rec ++ rec);
    defer f.deinit();
    try std.testing.expectEqual(@as(usize, 2), f.molecules.len);
    for (f.molecules) |m| {
        try std.testing.expectEqualStrings("", m.title);
        try std.testing.expectApproxEqAbs(@as(f64, 2), m.coords[0][1], 1e-9);
    }
}
