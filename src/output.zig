//! Tabular output: interaction records, residue fingerprints, ensemble
//! occupancy and atom features. Every table is a list of named columns;
//! rows are encoded as TSV (header + tab-separated values, `.` for missing)
//! or as JSON objects keyed by the same column names.

const std = @import("std");
const model = @import("model.zig");
const interactions = @import("interactions.zig");
const pocket = @import("pocket.zig");
const typing = @import("typing.zig");
const Topology = @import("topology.zig").Topology;
const Record = interactions.Record;

pub const Encoding = enum { tsv, json };

pub const Value = union(enum) {
    str: []const u8,
    int: i64,
    /// Rounded to `decimals` places; NaN is written as missing.
    float: struct { v: f64, decimals: u8 = 2 },
    flag: bool,
    /// Atom names of a structure, comma-joined in TSV, an array in JSON.
    atoms: struct { structure: *const model.Structure, list: []const u32 },
    /// Set of interaction kinds, comma-joined (or `.`) in TSV, string array in JSON.
    kinds: interactions.KindSet,
    none,
};

pub const interaction_columns = [_][]const u8{ "interaction", "detail", "model", "chain1", "resseq1", "icode1", "resname1", "atoms1", "chain2", "resseq2", "icode2", "resname2", "atoms2", "distance_A", "angle_deg", "angle2_deg", "offset_A" };
pub const residue_columns = [_][]const u8{ "interaction", "model", "chain1", "resseq1", "icode1", "resname1", "chain2", "resseq2", "icode2", "resname2", "count", "min_distance_A" };
pub const occupancy_columns = [_][]const u8{ "interaction", "chain1", "resseq1", "icode1", "resname1", "chain2", "resseq2", "icode2", "resname2", "frames", "total_frames", "fraction", "min_distance_A" };
pub const feature_columns = [_][]const u8{ "index", "chain", "resseq", "icode", "resname", "atom", "element", "templated", "h_count", "donor", "acceptor", "hydrophobic", "aromatic", "cation", "anion", "halogen_donor", "metal" };
pub const pocket_columns = [_][]const u8{ "model", "chain", "resseq", "icode", "resname", "is_protein", "n_contacts", "n_residue_atoms", "n_partner_atoms", "min_distance_A", "nearest_atom", "nearest_partner_atom", "interactions" };

/// Streams rows of one table. In JSON mode the caller frames the document
/// (see `beginJson`/`endJson`); rows are emitted as comma-separated objects.
pub const Table = struct {
    writer: *std.Io.Writer,
    encoding: Encoding,
    columns: []const []const u8,
    rows: usize = 0,

    pub fn header(self: *Table) !void {
        if (self.encoding != .tsv) return;
        for (self.columns, 0..) |c, k| {
            if (k > 0) try self.writer.writeByte('\t');
            try self.writer.writeAll(c);
        }
        try self.writer.writeByte('\n');
    }

    pub fn row(self: *Table, values: []const Value) !void {
        std.debug.assert(values.len == self.columns.len);
        const w = self.writer;
        switch (self.encoding) {
            .tsv => {
                for (values, 0..) |v, k| {
                    if (k > 0) try w.writeByte('\t');
                    try writeTsvValue(w, v);
                }
                try w.writeByte('\n');
            },
            .json => {
                try w.writeAll(if (self.rows == 0) "\n    {" else ",\n    {");
                for (self.columns, values, 0..) |c, v, k| {
                    if (k > 0) try w.writeAll(", ");
                    try writeJsonString(w, c);
                    try w.writeAll(": ");
                    try writeJsonValue(w, v);
                }
                try w.writeByte('}');
            },
        }
        self.rows += 1;
    }
};

fn writeTsvValue(w: *std.Io.Writer, v: Value) !void {
    switch (v) {
        .str => |s| try w.writeAll(if (s.len == 0) "." else s),
        .int => |i| try w.print("{d}", .{i}),
        .float => |f| if (std.math.isNan(f.v)) try w.writeByte('.') else try printFloat(w, f.v, f.decimals),
        .flag => |b| try w.writeByte(if (b) '1' else '0'),
        .atoms => |a| for (a.list, 0..) |ai, k| {
            if (k > 0) try w.writeByte(',');
            try w.writeAll(a.structure.atoms.items[ai].name.slice());
        },
        .kinds => |ks| {
            var first = true;
            var it = ks.iterator();
            while (it.next()) |kind| {
                if (!first) try w.writeByte(',');
                try w.writeAll(@tagName(kind));
                first = false;
            }
            if (first) try w.writeByte('.');
        },
        .none => try w.writeByte('.'),
    }
}

fn writeJsonValue(w: *std.Io.Writer, v: Value) !void {
    switch (v) {
        .str => |s| try writeJsonString(w, s),
        .int => |i| try w.print("{d}", .{i}),
        .float => |f| if (std.math.isNan(f.v) or std.math.isInf(f.v)) try w.writeAll("null") else try printFloat(w, f.v, f.decimals),
        .flag => |b| try w.writeAll(if (b) "true" else "false"),
        .atoms => |a| {
            try w.writeByte('[');
            for (a.list, 0..) |ai, k| {
                if (k > 0) try w.writeAll(", ");
                try writeJsonString(w, a.structure.atoms.items[ai].name.slice());
            }
            try w.writeByte(']');
        },
        .kinds => |ks| {
            try w.writeByte('[');
            var first = true;
            var it = ks.iterator();
            while (it.next()) |kind| {
                if (!first) try w.writeAll(", ");
                try writeJsonString(w, @tagName(kind));
                first = false;
            }
            try w.writeByte(']');
        },
        .none => try w.writeAll("null"),
    }
}

fn printFloat(w: *std.Io.Writer, v: f64, decimals: u8) !void {
    switch (decimals) {
        2 => try w.print("{d:.2}", .{v}),
        3 => try w.print("{d:.3}", .{v}),
        4 => try w.print("{d:.4}", .{v}),
        else => try w.print("{d}", .{v}),
    }
}

pub fn writeJsonString(w: *std.Io.Writer, s: []const u8) !void {
    try w.writeByte('"');
    for (s) |c| switch (c) {
        '"' => try w.writeAll("\\\""),
        '\\' => try w.writeAll("\\\\"),
        '\n' => try w.writeAll("\\n"),
        '\r' => try w.writeAll("\\r"),
        '\t' => try w.writeAll("\\t"),
        0...8, 11, 12, 14...31 => try w.print("\\u{x:0>4}", .{c}),
        else => try w.writeByte(c),
    };
    try w.writeByte('"');
}

/// Open a JSON document: `{"tool": ..., "version": ..., "input": ..., "table": ..., "columns": [...], "rows": [`.
pub fn beginJson(w: *std.Io.Writer, version: []const u8, input: []const u8, table_name: []const u8, columns: []const []const u8) !void {
    try w.writeAll("{\n  \"tool\": \"zinterface\",\n  \"version\": ");
    try writeJsonString(w, version);
    try w.writeAll(",\n  \"input\": ");
    try writeJsonString(w, input);
    try w.writeAll(",\n  \"table\": ");
    try writeJsonString(w, table_name);
    try w.writeAll(",\n  \"columns\": [");
    for (columns, 0..) |c, k| {
        if (k > 0) try w.writeAll(", ");
        try writeJsonString(w, c);
    }
    try w.writeAll("],\n  \"rows\": [");
}

pub fn endJson(w: *std.Io.Writer, rows: usize) !void {
    try w.writeAll(if (rows == 0) "]\n}\n" else "\n  ]\n}\n");
}

fn opt(v: ?f64) Value {
    return if (v) |x| .{ .float = .{ .v = x } } else .none;
}

/// `a` must point into the structure: the values borrow its fields.
fn residueValues(a: *const model.Atom) [4]Value {
    return .{ .{ .str = a.chain.slice() }, .{ .int = a.residue_seq }, .{ .str = a.insertion.slice() }, .{ .str = a.residue_name.slice() } };
}

pub fn writeInteractions(table: *Table, structure: *const model.Structure, records: []const Record) !void {
    var detail_buf: [64]u8 = undefined;
    for (records) |r| {
        const a = &structure.atoms.items[r.atoms1[0]];
        const b = &structure.atoms.items[r.atoms2[0]];
        const detail: []const u8 = if (r.water) |w| blk: {
            const wa = structure.atoms.items[w];
            const chain = if (wa.chain.len == 0) "." else wa.chain.slice();
            break :blk try std.fmt.bufPrint(&detail_buf, "water={s}:{d}{s}", .{ chain, wa.residue_seq, wa.insertion.slice() });
        } else r.detail.text();
        const r1 = residueValues(a);
        const r2 = residueValues(b);
        try table.row(&.{
            .{ .str = @tagName(r.kind) },                                 if (std.mem.eql(u8, detail, ".")) .none else .{ .str = detail },
            .{ .int = a.model },                                          r1[0],
            r1[1],                                                        r1[2],
            r1[3],                                                        .{ .atoms = .{ .structure = structure, .list = r.side1() } },
            r2[0],                                                        r2[1],
            r2[2],                                                        r2[3],
            .{ .atoms = .{ .structure = structure, .list = r.side2() } }, .{ .float = .{ .v = r.distance } },
            opt(r.angle),                                                 opt(r.angle2),
            opt(r.offset),
        });
    }
}

const ResiduePairKey = struct { kind: interactions.Kind, r1: u32, r2: u32 };
const ResiduePairValue = struct { count: u32, min_distance: f64, atom1: u32, atom2: u32 };

/// One row per (interaction type, residue 1, residue 2) with the record count
/// and the shortest reported distance.
pub fn writeResidueFingerprint(allocator: std.mem.Allocator, table: *Table, structure: *const model.Structure, t: *const Topology, records: []const Record) !void {
    var map = std.AutoArrayHashMapUnmanaged(ResiduePairKey, ResiduePairValue).empty;
    defer map.deinit(allocator);
    for (records) |r| {
        const key = ResiduePairKey{ .kind = r.kind, .r1 = t.residue_of[r.atoms1[0]], .r2 = t.residue_of[r.atoms2[0]] };
        const entry = try map.getOrPut(allocator, key);
        if (!entry.found_existing) {
            entry.value_ptr.* = .{ .count = 0, .min_distance = r.distance, .atom1 = r.atoms1[0], .atom2 = r.atoms2[0] };
        }
        entry.value_ptr.count += 1;
        entry.value_ptr.min_distance = @min(entry.value_ptr.min_distance, r.distance);
    }
    var it = map.iterator();
    while (it.next()) |e| {
        const a = &structure.atoms.items[e.value_ptr.atom1];
        const b = &structure.atoms.items[e.value_ptr.atom2];
        const r1 = residueValues(a);
        const r2 = residueValues(b);
        try table.row(&.{
            .{ .str = @tagName(e.key_ptr.kind) }, .{ .int = a.model },
            r1[0],                                r1[1],
            r1[2],                                r1[3],
            r2[0],                                r2[1],
            r2[2],                                r2[3],
            .{ .int = e.value_ptr.count },        .{ .float = .{ .v = e.value_ptr.min_distance } },
        });
    }
}

/// Per-residue binding pocket summary around `--select1`.
pub fn writePocket(table: *Table, structure: *const model.Structure, residues: []const pocket.PocketResidue) !void {
    for (residues) |pr| {
        const rep = &structure.atoms.items[pr.rep_atom];
        const near = &structure.atoms.items[pr.nearest_atom];
        const partner = &structure.atoms.items[pr.nearest_partner_atom];
        const r = residueValues(rep);
        try table.row(&.{
            .{ .int = rep.model },
            r[0],
            r[1],
            r[2],
            r[3],
            .{ .flag = pr.is_protein },
            .{ .int = pr.n_contacts },
            .{ .int = pr.n_residue_atoms },
            .{ .int = pr.n_partner_atoms },
            .{ .float = .{ .v = pr.min_distance } },
            .{ .str = near.name.slice() },
            .{ .str = partner.name.slice() },
            .{ .kinds = pr.interactions },
        });
    }
}

/// Per-atom chemical typing, for inspection and debugging.
pub fn writeFeatures(table: *Table, structure: *const model.Structure, t: *const Topology, f: *const typing.Features) !void {
    for (structure.atoms.items, 0..) |*a, i| {
        const fl = f.flags[i];
        const res = t.residues[t.residue_of[i]];
        const r = residueValues(a);
        try table.row(&.{
            .{ .int = @intCast(i) },       r[0],
            r[1],                          r[2],
            r[3],                          .{ .str = a.name.slice() },
            .{ .str = a.element.slice() }, .{ .flag = res.component != null and t.template_atom[i] != null },
            .{ .int = f.h_count[i] },      .{ .flag = fl.donor },
            .{ .flag = fl.acceptor },      .{ .flag = fl.hydrophobic },
            .{ .flag = fl.aromatic },      .{ .flag = fl.cation },
            .{ .flag = fl.anion },         .{ .flag = fl.halogen_donor },
            .{ .flag = fl.metal },
        });
    }
}

/// Residue identity that is stable across models and poses.
pub const ResidueId = struct {
    chain: model.Field,
    resseq: i32,
    icode: model.Field,
    resname: model.Field,

    fn of(a: model.Atom) ResidueId {
        return .{ .chain = a.chain, .resseq = a.residue_seq, .icode = a.insertion, .resname = a.residue_name };
    }
};

const OccupancyKey = struct { kind: interactions.Kind, r1: ResidueId, r2: ResidueId };
const OccupancyValue = struct { frames: u32, last_frame: u32, min_distance: f64 };

/// Residue-pair interaction occupancy across frames (models or poses).
pub const Occupancy = struct {
    map: std.AutoArrayHashMapUnmanaged(OccupancyKey, OccupancyValue) = .empty,
    frames: u32 = 0,

    pub fn deinit(self: *Occupancy, allocator: std.mem.Allocator) void {
        self.map.deinit(allocator);
    }

    /// Add one frame's records; each residue pair counts once per frame.
    pub fn add(self: *Occupancy, allocator: std.mem.Allocator, structure: *const model.Structure, records: []const Record) !void {
        self.frames += 1;
        for (records) |r| {
            const key = OccupancyKey{ .kind = r.kind, .r1 = ResidueId.of(structure.atoms.items[r.atoms1[0]]), .r2 = ResidueId.of(structure.atoms.items[r.atoms2[0]]) };
            const entry = try self.map.getOrPut(allocator, key);
            if (!entry.found_existing) entry.value_ptr.* = .{ .frames = 0, .last_frame = 0, .min_distance = r.distance };
            if (entry.value_ptr.last_frame != self.frames) {
                entry.value_ptr.frames += 1;
                entry.value_ptr.last_frame = self.frames;
            }
            entry.value_ptr.min_distance = @min(entry.value_ptr.min_distance, r.distance);
        }
    }

    pub fn write(self: *Occupancy, table: *Table) !void {
        const Ctx = struct {
            keys: []const OccupancyKey,
            pub fn lessThan(c: @This(), ia: usize, ib: usize) bool {
                const a = c.keys[ia];
                const b = c.keys[ib];
                if (a.kind != b.kind) return @backingInt(a.kind) < @backingInt(b.kind);
                if (lessResidue(a.r1, b.r1)) return true;
                if (lessResidue(b.r1, a.r1)) return false;
                return lessResidue(a.r2, b.r2);
            }
        };
        self.map.sort(Ctx{ .keys = self.map.keys() });
        for (self.map.keys(), self.map.values()) |k, v| {
            const total = @max(self.frames, 1);
            try table.row(&.{
                .{ .str = @tagName(k.kind) },           .{ .str = k.r1.chain.slice() },
                .{ .int = k.r1.resseq },                .{ .str = k.r1.icode.slice() },
                .{ .str = k.r1.resname.slice() },       .{ .str = k.r2.chain.slice() },
                .{ .int = k.r2.resseq },                .{ .str = k.r2.icode.slice() },
                .{ .str = k.r2.resname.slice() },       .{ .int = v.frames },
                .{ .int = total },                      .{ .float = .{ .v = @as(f64, @floatFromInt(v.frames)) / @as(f64, @floatFromInt(total)), .decimals = 3 } },
                .{ .float = .{ .v = v.min_distance } },
            });
        }
    }
};

fn lessResidue(a: ResidueId, b: ResidueId) bool {
    const c = std.mem.order(u8, a.chain.slice(), b.chain.slice());
    if (c != .eq) return c == .lt;
    if (a.resseq != b.resseq) return a.resseq < b.resseq;
    const i = std.mem.order(u8, a.icode.slice(), b.icode.slice());
    if (i != .eq) return i == .lt;
    return std.mem.order(u8, a.resname.slice(), b.resname.slice()) == .lt;
}

test "TSV and JSON encodings of the same row" {
    var buf: [512]u8 = undefined;
    var w: std.Io.Writer = .fixed(&buf);
    const cols = [_][]const u8{ "a", "b", "c", "d" };
    var t = Table{ .writer = &w, .encoding = .tsv, .columns = &cols };
    try t.header();
    try t.row(&.{ .{ .str = "" }, .{ .int = -3 }, .{ .float = .{ .v = 1.234 } }, .none });
    try std.testing.expectEqualStrings("a\tb\tc\td\n.\t-3\t1.23\t.\n", w.buffered());
    var w2: std.Io.Writer = .fixed(&buf);
    var j = Table{ .writer = &w2, .encoding = .json, .columns = &cols };
    try j.row(&.{ .{ .str = "x\"y" }, .{ .flag = true }, .{ .float = .{ .v = std.math.nan(f64) } }, .none });
    try std.testing.expectEqualStrings("\n    {\"a\": \"x\\\"y\", \"b\": true, \"c\": null, \"d\": null}", w2.buffered());
}
