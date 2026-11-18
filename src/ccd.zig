//! Chemical Component Dictionary (CCD) reader.
//!
//! Reads `_chem_comp`, `_chem_comp_atom` and `_chem_comp_bond` from CCD-style
//! CIF text (the full wwPDB `components.cif`, a single-component file, or the
//! embedded standard-residue subset). Both `loop_` and key-value layouts are
//! accepted because single-atom components (ions) use the latter.

const std = @import("std");
const cif = @import("cif.zig");
const model = @import("model.zig");
const aromaticity = @import("aromaticity.zig");

pub const Kind = enum { peptide, nucleotide, other };

pub const Atom = struct {
    name: model.Field,
    element: model.Field,
    charge: i8 = 0,
    aromatic: bool = false,
    leaving: bool = false,
};

pub const Bond = struct {
    a: u16,
    b: u16,
    /// 1 = single, 2 = double, 3 = triple.
    order: u8,
    aromatic: bool,
    /// Aromatic bond given without a Kekulé order (SDF bond type 4). Only
    /// such bonds count as 1.5 when deriving implicit hydrogens.
    delocalized: bool = false,
};

pub const Component = struct {
    id: model.Field,
    kind: Kind = .other,
    atoms: []Atom,
    bonds: []Bond,

    pub fn atomIndex(self: *const Component, name: []const u8) ?u16 {
        for (self.atoms, 0..) |atom, i| {
            if (std.mem.eql(u8, atom.name.slice(), name)) return @intCast(i);
        }
        return null;
    }
};

pub const embedded_standard = @embedFile("data/std_components.cif");

pub const Dictionary = struct {
    arena: std.heap.ArenaAllocator,
    map: std.StringHashMapUnmanaged(Component) = .empty,

    pub fn init(gpa: std.mem.Allocator) Dictionary {
        return .{ .arena = std.heap.ArenaAllocator.init(gpa) };
    }

    /// Dictionary preloaded with the embedded standard residues and water.
    pub fn initStandard(gpa: std.mem.Allocator) !Dictionary {
        var dict = Dictionary.init(gpa);
        errdefer dict.deinit();
        _ = try dict.load(embedded_standard, null);
        return dict;
    }

    pub fn deinit(self: *Dictionary) void {
        self.arena.deinit();
    }

    pub fn get(self: *const Dictionary, id: []const u8) ?*const Component {
        return self.map.getPtr(id);
    }

    /// Add the components named in `wanted` that `index` contains. Returns
    /// the number added.
    pub fn loadIndexed(self: *Dictionary, index: *const Index, wanted: *const std.StringHashMapUnmanaged(void)) !usize {
        var added: usize = 0;
        var it = wanted.keyIterator();
        while (it.next()) |name| {
            const body = index.blocks.get(name.*) orelse continue;
            const component = parseBlock(self.arena.allocator(), body) catch |err| switch (err) {
                error.NoAtoms => continue,
                else => return err,
            };
            const key = try self.arena.allocator().dupe(u8, component.id.slice());
            try self.map.put(self.arena.allocator(), key, component);
            added += 1;
        }
        return added;
    }

    /// Parse CCD text and add its components. When `wanted` is non-null only
    /// blocks whose name is a key of `wanted` are parsed, which keeps loading
    /// the full CCD cheap. Later loads replace earlier entries with the same
    /// id. Returns the number of components added or replaced.
    pub fn load(self: *Dictionary, source: []const u8, wanted: ?*const std.StringHashMapUnmanaged(void)) !usize {
        var added: usize = 0;
        var pos: usize = 0;
        while (nextBlock(source, pos)) |block| {
            pos = block.end;
            if (wanted) |w| if (!w.contains(block.name)) continue;
            const component = parseBlock(self.arena.allocator(), source[block.body_start..block.end]) catch |err| switch (err) {
                error.NoAtoms => continue,
                else => return err,
            };
            const key = try self.arena.allocator().dupe(u8, component.id.slice());
            try self.map.put(self.arena.allocator(), key, component);
            added += 1;
        }
        return added;
    }
};

/// Name → block-body index over CCD text, so repeated lookups do not rescan
/// the whole dictionary. The text must outlive the index.
pub const Index = struct {
    blocks: std.StringHashMapUnmanaged([]const u8) = .empty,

    pub fn build(allocator: std.mem.Allocator, source: []const u8) !Index {
        var index = Index{};
        errdefer index.blocks.deinit(allocator);
        var pos: usize = 0;
        while (nextBlock(source, pos)) |block| {
            pos = block.end;
            try index.blocks.put(allocator, block.name, source[block.body_start..block.end]);
        }
        return index;
    }

    pub fn deinit(self: *Index, allocator: std.mem.Allocator) void {
        self.blocks.deinit(allocator);
    }
};

const Block = struct { name: []const u8, body_start: usize, end: usize };

fn nextBlock(source: []const u8, from: usize) ?Block {
    var start = from;
    while (true) {
        const idx = std.mem.indexOfPos(u8, source, start, "data_") orelse return null;
        if (idx == 0 or source[idx - 1] == '\n') {
            var name_end = idx + 5;
            while (name_end < source.len and !std.ascii.isWhitespace(source[name_end])) name_end += 1;
            const end = if (std.mem.indexOfPos(u8, source, name_end, "\ndata_")) |next| next + 1 else source.len;
            return .{ .name = source[idx + 5 .. name_end], .body_start = name_end, .end = end };
        }
        start = idx + 5;
    }
}

const Table = struct {
    tags: std.ArrayListUnmanaged([]const u8) = .empty,
    values: std.ArrayListUnmanaged([]const u8) = .empty,

    fn column(self: *const Table, tag: []const u8) ?usize {
        for (self.tags.items, 0..) |t, i| if (std.ascii.eqlIgnoreCase(t, tag)) return i;
        return null;
    }

    fn rows(self: *const Table) usize {
        if (self.tags.items.len == 0) return 0;
        return self.values.items.len / self.tags.items.len;
    }

    fn get(self: *const Table, row: usize, col: ?usize) []const u8 {
        const c = col orelse return "?";
        return self.values.items[row * self.tags.items.len + c];
    }
};

fn isNull(v: []const u8) bool {
    return v.len == 0 or std.mem.eql(u8, v, "?") or std.mem.eql(u8, v, ".");
}

fn category(tag: []const u8) []const u8 {
    const dot = std.mem.indexOfScalar(u8, tag, '.') orelse return tag;
    return tag[0..dot];
}

fn parseBlock(allocator: std.mem.Allocator, body: []const u8) !Component {
    var atoms_t = Table{};
    var bonds_t = Table{};
    var comp_t = Table{};
    var tok = cif.Tokenizer{ .source = body };
    var pending: ?[]const u8 = null;
    while (true) {
        const token = pending orelse (tok.next() orelse break);
        pending = null;
        if (std.ascii.eqlIgnoreCase(token, "loop_")) {
            var tags = std.ArrayListUnmanaged([]const u8).empty;
            var first: ?[]const u8 = null;
            while (tok.next()) |t| {
                if (t.len > 0 and t[0] == '_') try tags.append(allocator, t) else {
                    first = t;
                    break;
                }
            }
            if (tags.items.len == 0) continue;
            const cat = category(tags.items[0]);
            const target: ?*Table = if (std.ascii.eqlIgnoreCase(cat, "_chem_comp_atom")) &atoms_t else if (std.ascii.eqlIgnoreCase(cat, "_chem_comp_bond")) &bonds_t else null;
            if (target) |t| t.tags = tags;
            var item = first;
            while (item) |v| {
                if ((v.len > 0 and v[0] == '_') or std.ascii.eqlIgnoreCase(v, "loop_") or std.mem.startsWith(u8, v, "data_")) {
                    pending = v;
                    break;
                }
                if (target) |t| try t.values.append(allocator, v);
                item = tok.next();
            }
            continue;
        }
        if (token.len > 0 and token[0] == '_') {
            const v = tok.next() orelse break;
            const cat = category(token);
            const target: ?*Table = if (std.ascii.eqlIgnoreCase(cat, "_chem_comp_atom")) &atoms_t else if (std.ascii.eqlIgnoreCase(cat, "_chem_comp_bond")) &bonds_t else if (std.ascii.eqlIgnoreCase(cat, "_chem_comp")) &comp_t else null;
            if (target) |t| {
                try t.tags.append(allocator, token);
                try t.values.append(allocator, v);
            }
        }
    }

    const id_text = comp_t.get(0, comp_t.column("_chem_comp.id"));
    const n_atoms = atoms_t.rows();
    if (n_atoms == 0) return error.NoAtoms;
    const comp_id_col = atoms_t.column("_chem_comp_atom.comp_id");
    const id = try model.Field.init(if (!isNull(id_text)) id_text else atoms_t.get(0, comp_id_col));

    const type_text = comp_t.get(0, comp_t.column("_chem_comp.type"));
    var kind: Kind = .other;
    if (std.ascii.indexOfIgnoreCase(type_text, "PEPTIDE") != null and std.ascii.indexOfIgnoreCase(type_text, "LINKING") != null) kind = .peptide;
    if ((std.ascii.indexOfIgnoreCase(type_text, "RNA") != null or std.ascii.indexOfIgnoreCase(type_text, "DNA") != null) and std.ascii.indexOfIgnoreCase(type_text, "LINKING") != null) kind = .nucleotide;

    const atoms = try allocator.alloc(Atom, n_atoms);
    const name_c = atoms_t.column("_chem_comp_atom.atom_id");
    const elem_c = atoms_t.column("_chem_comp_atom.type_symbol");
    const charge_c = atoms_t.column("_chem_comp_atom.charge");
    const arom_c = atoms_t.column("_chem_comp_atom.pdbx_aromatic_flag");
    const leave_c = atoms_t.column("_chem_comp_atom.pdbx_leaving_atom_flag");
    if (name_c == null or elem_c == null) return error.MissingChemCompAtomColumn;
    for (atoms, 0..) |*a, r| {
        const charge_text = atoms_t.get(r, charge_c);
        a.* = .{
            .name = try model.Field.init(atoms_t.get(r, name_c)),
            .element = try model.Field.init(atoms_t.get(r, elem_c)),
            .charge = if (isNull(charge_text)) 0 else std.fmt.parseInt(i8, charge_text, 10) catch 0,
            .aromatic = std.ascii.eqlIgnoreCase(atoms_t.get(r, arom_c), "Y"),
            .leaving = std.ascii.eqlIgnoreCase(atoms_t.get(r, leave_c), "Y"),
        };
    }

    const n_bonds = bonds_t.rows();
    var bonds = std.ArrayListUnmanaged(Bond).empty;
    const b1 = bonds_t.column("_chem_comp_bond.atom_id_1");
    const b2 = bonds_t.column("_chem_comp_bond.atom_id_2");
    const order_c = bonds_t.column("_chem_comp_bond.value_order");
    const barom_c = bonds_t.column("_chem_comp_bond.pdbx_aromatic_flag");
    const tmp = Component{ .id = id, .kind = kind, .atoms = atoms, .bonds = &.{} };
    for (0..n_bonds) |r| {
        const ia = tmp.atomIndex(bonds_t.get(r, b1)) orelse continue;
        const ib = tmp.atomIndex(bonds_t.get(r, b2)) orelse continue;
        const order_text = bonds_t.get(r, order_c);
        const order: u8 = if (std.ascii.eqlIgnoreCase(order_text, "DOUB")) 2 else if (std.ascii.eqlIgnoreCase(order_text, "TRIP")) 3 else 1;
        try bonds.append(allocator, .{ .a = ia, .b = ib, .order = order, .aromatic = std.ascii.eqlIgnoreCase(bonds_t.get(r, barom_c), "Y") });
    }
    const bond_slice = try bonds.toOwnedSlice(allocator);
    // CCD aromatic flags follow one Kekulé assignment and can miss rings
    // (guanine's pyrimidinone, half of the porphyrin pyrroles).
    try aromaticity.perceive(allocator, atoms, bond_slice);
    return .{ .id = id, .kind = kind, .atoms = atoms, .bonds = bond_slice };
}

test "embedded standard dictionary has residues with bonds and kinds" {
    var dict = try Dictionary.initStandard(std.testing.allocator);
    defer dict.deinit();
    const phe = dict.get("PHE").?;
    try std.testing.expectEqual(Kind.peptide, phe.kind);
    const cz = phe.atomIndex("CZ").?;
    try std.testing.expect(phe.atoms[cz].aromatic);
    try std.testing.expect(phe.bonds.len >= 23);
    const da = dict.get("DA").?;
    try std.testing.expectEqual(Kind.nucleotide, da.kind);
    try std.testing.expect(da.atomIndex("C1'") != null);
    const hoh = dict.get("HOH").?;
    try std.testing.expectEqual(@as(usize, 3), hoh.atoms.len);
    const arg = dict.get("ARG").?;
    try std.testing.expectEqual(@as(i8, 1), arg.atoms[arg.atomIndex("NH2").?].charge);
}

test "key-value single-atom component and wanted filter" {
    const text =
        "data_ZN\n_chem_comp.id ZN\n_chem_comp.type NON-POLYMER\n#\n" ++
        "_chem_comp_atom.comp_id ZN\n_chem_comp_atom.atom_id ZN\n_chem_comp_atom.type_symbol ZN\n_chem_comp_atom.charge 2\n#\n" ++
        "data_XYZ\n_chem_comp.id XYZ\n#\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\nXYZ C1 C\nXYZ O1 O\n#\n" ++
        "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\nXYZ C1 O1 DOUB\n#\n";
    var dict = Dictionary.init(std.testing.allocator);
    defer dict.deinit();
    var wanted = std.StringHashMapUnmanaged(void).empty;
    defer wanted.deinit(std.testing.allocator);
    try wanted.put(std.testing.allocator, "ZN", {});
    try std.testing.expectEqual(@as(usize, 1), try dict.load(text, &wanted));
    try std.testing.expectEqual(@as(i8, 2), dict.get("ZN").?.atoms[0].charge);
    try std.testing.expect(dict.get("XYZ") == null);
    try std.testing.expectEqual(@as(usize, 2), try dict.load(text, null));
    try std.testing.expectEqual(@as(u8, 2), dict.get("XYZ").?.bonds[0].order);

    var index = try Index.build(std.testing.allocator, text);
    defer index.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(u32, 2), index.blocks.count());
    var fresh = Dictionary.init(std.testing.allocator);
    defer fresh.deinit();
    try std.testing.expectEqual(@as(usize, 1), try fresh.loadIndexed(&index, &wanted));
    try std.testing.expect(fresh.get("ZN") != null and fresh.get("XYZ") == null);
}
