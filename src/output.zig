//! TSV writers for interaction records, residue fingerprints and atom features.

const std = @import("std");
const model = @import("model.zig");
const interactions = @import("interactions.zig");
const typing = @import("typing.zig");
const Topology = @import("topology.zig").Topology;
const Record = interactions.Record;

pub const interaction_header = "interaction\tdetail\tmodel\tchain1\tresseq1\ticode1\tresname1\tatoms1\tchain2\tresseq2\ticode2\tresname2\tatoms2\tdistance_A\tangle_deg\tangle2_deg\toffset_A\n";

fn dot(s: []const u8) []const u8 {
    return if (s.len == 0) "." else s;
}

fn writeAtomNames(writer: *std.Io.Writer, structure: *const model.Structure, list: []const u32) !void {
    for (list, 0..) |ai, k| {
        if (k > 0) try writer.writeByte(',');
        try writer.writeAll(structure.atoms.items[ai].name.slice());
    }
}

fn writeOptional(writer: *std.Io.Writer, value: ?f64) !void {
    if (value) |v| {
        if (std.math.isNan(v)) return writer.writeAll("\t.");
        try writer.print("\t{d:.2}", .{v});
    } else try writer.writeAll("\t.");
}

fn writeResidue(writer: *std.Io.Writer, a: model.Atom) !void {
    try writer.print("{s}\t{d}\t{s}\t{s}", .{ dot(a.chain.slice()), a.residue_seq, dot(a.insertion.slice()), a.residue_name.slice() });
}

pub fn writeInteractions(writer: *std.Io.Writer, structure: *const model.Structure, records: []const Record, header: bool) !void {
    if (header) try writer.writeAll(interaction_header);
    for (records) |r| {
        const a = structure.atoms.items[r.atoms1[0]];
        const b = structure.atoms.items[r.atoms2[0]];
        try writer.print("{s}\t", .{@tagName(r.kind)});
        if (r.water) |w| {
            const wa = structure.atoms.items[w];
            try writer.print("water={s}:{d}{s}", .{ dot(wa.chain.slice()), wa.residue_seq, wa.insertion.slice() });
        } else try writer.writeAll(r.detail.text());
        try writer.print("\t{d}\t", .{a.model});
        try writeResidue(writer, a);
        try writer.writeByte('\t');
        try writeAtomNames(writer, structure, r.side1());
        try writer.writeByte('\t');
        try writeResidue(writer, b);
        try writer.writeByte('\t');
        try writeAtomNames(writer, structure, r.side2());
        try writer.print("\t{d:.2}", .{r.distance});
        try writeOptional(writer, r.angle);
        try writeOptional(writer, r.angle2);
        try writeOptional(writer, r.offset);
        try writer.writeByte('\n');
    }
}

const ResiduePairKey = struct { kind: interactions.Kind, r1: u32, r2: u32 };
const ResiduePairValue = struct { count: u32, min_distance: f64, atom1: u32, atom2: u32 };

/// One row per (interaction type, residue 1, residue 2) with the record count
/// and the shortest reported distance.
pub fn writeResidueFingerprint(allocator: std.mem.Allocator, writer: *std.Io.Writer, structure: *const model.Structure, t: *const Topology, records: []const Record, header: bool) !void {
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
    if (header) try writer.writeAll("interaction\tmodel\tchain1\tresseq1\ticode1\tresname1\tchain2\tresseq2\ticode2\tresname2\tcount\tmin_distance_A\n");
    var it = map.iterator();
    while (it.next()) |e| {
        const a = structure.atoms.items[e.value_ptr.atom1];
        const b = structure.atoms.items[e.value_ptr.atom2];
        try writer.print("{s}\t{d}\t", .{ @tagName(e.key_ptr.kind), a.model });
        try writeResidue(writer, a);
        try writer.writeByte('\t');
        try writeResidue(writer, b);
        try writer.print("\t{d}\t{d:.2}\n", .{ e.value_ptr.count, e.value_ptr.min_distance });
    }
}

/// Per-atom chemical typing, for inspection and debugging.
pub fn writeFeatures(writer: *std.Io.Writer, structure: *const model.Structure, t: *const Topology, f: *const typing.Features, header: bool) !void {
    if (header) try writer.writeAll("index\tchain\tresseq\ticode\tresname\tatom\telement\ttemplated\th_count\tdonor\tacceptor\thydrophobic\taromatic\tcation\tanion\thalogen_donor\tmetal\n");
    for (structure.atoms.items, 0..) |a, i| {
        const fl = f.flags[i];
        const res = t.residues[t.residue_of[i]];
        try writer.print("{d}\t", .{i});
        try writeResidue(writer, a);
        try writer.print("\t{s}\t{s}\t{d}\t{d}\t{d}\t{d}\t{d}\t{d}\t{d}\t{d}\t{d}\t{d}\n", .{
            a.name.slice(),                                                     a.element.slice(),
            @intFromBool(res.component != null and t.template_atom[i] != null), f.h_count[i],
            @intFromBool(fl.donor),                                             @intFromBool(fl.acceptor),
            @intFromBool(fl.hydrophobic),                                       @intFromBool(fl.aromatic),
            @intFromBool(fl.cation),                                            @intFromBool(fl.anion),
            @intFromBool(fl.halogen_donor),                                     @intFromBool(fl.metal),
        });
    }
}
