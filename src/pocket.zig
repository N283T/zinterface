//! Binding-pocket residue extraction around a target selection.
//!
//! Inspired by `zexia`, this module finds every residue in `select2` that has
//! at least one heavy atom within `radius` Å (default 5.0 Å) of a heavy atom
//! in `select1`, using an O(n) cell grid (`grid.Grid`). Each pocket residue
//! records contact counts, minimum heavy-atom distance, nearest atom pair,
//! whether it is a standard protein residue, and the set of non-covalent
//! interaction types formed with `select1`.

const std = @import("std");
const model = @import("model.zig");
const vec = @import("vec.zig");
const grid_mod = @import("grid.zig");
const topo_mod = @import("topology.zig");
const selection = @import("selection.zig");
const interactions = @import("interactions.zig");

const Topology = topo_mod.Topology;
const Record = interactions.Record;

/// Default heavy-atom pocket search radius in Å (matching zexia).
pub const default_radius: f64 = 5.0;

pub const PocketResidue = struct {
    /// Index into `Topology.residues`.
    residue: u32,
    /// Representative atom index in `Structure.atoms` (first atom of the residue).
    rep_atom: u32,
    /// True when the residue is a standard polymer amino acid.
    is_protein: bool,
    /// Total heavy-atom contact pairs within `radius`.
    n_contacts: u32,
    /// Distinct heavy atoms of this residue within `radius` of `select1`.
    n_residue_atoms: u32,
    /// Distinct heavy atoms of `select1` within `radius` of this residue.
    n_partner_atoms: u32,
    /// Shortest heavy-atom distance (Å) between this residue and `select1`.
    min_distance: f64,
    /// Atom index in this residue achieving `min_distance`.
    nearest_atom: u32,
    /// Atom index in `select1` achieving `min_distance`.
    nearest_partner_atom: u32,
    /// Non-covalent interaction types formed between this residue and `select1`.
    interactions: interactions.KindSet = .empty,
};

/// Extract pocket residues of `select2` within `radius` Å of `select1`.
/// Results are returned in deterministic residue order (`0..topo.residues.len`).
pub fn extract(
    allocator: std.mem.Allocator,
    structure: *const model.Structure,
    topo: *const Topology,
    in1: []const bool,
    in2: []const bool,
    radius: f64,
    records: []const Record,
) !std.ArrayListUnmanaged(PocketResidue) {
    var out = std.ArrayListUnmanaged(PocketResidue).empty;
    errdefer out.deinit(allocator);

    const n_atoms = structure.atoms.items.len;
    if (n_atoms == 0 or !(radius > 0.0)) return out;

    // Index heavy atoms of select1 into a uniform cell grid.
    var s1_atoms = std.ArrayListUnmanaged(u32).empty;
    defer s1_atoms.deinit(allocator);
    for (0..n_atoms) |i| {
        if (in1[i] and topo.elements[i] != .H) {
            try s1_atoms.append(allocator, @intCast(i));
        }
    }
    if (s1_atoms.items.len == 0) return out;

    var grid = try grid_mod.Grid.init(allocator, topo.positions, s1_atoms.items, @max(radius, 2.0));
    defer grid.deinit(allocator);

    const partner_stamp = try allocator.alloc(u32, n_atoms);
    defer allocator.free(partner_stamp);
    @memset(partner_stamp, 0);

    const pocket_slot = try allocator.alloc(?u32, topo.residues.len);
    defer allocator.free(pocket_slot);
    @memset(pocket_slot, null);

    var hits = std.ArrayListUnmanaged(u32).empty;
    defer hits.deinit(allocator);

    for (topo.residues, 0..) |res, r_idx| {
        if (res.atoms.len == 0) continue;
        const stamp: u32 = @intCast(r_idx + 1);
        var n_contacts: u32 = 0;
        var n_residue_atoms: u32 = 0;
        var n_partner_atoms: u32 = 0;
        var min_d2: f64 = std.math.inf(f64);
        var nearest_atom: u32 = 0;
        var nearest_partner: u32 = 0;

        for (res.atoms) |a2| {
            if (!in2[a2] or topo.elements[a2] == .H) continue;
            hits.clearRetainingCapacity();
            try grid.query(allocator, topo.positions[a2], radius, &hits);
            var atom_hit = false;
            for (hits.items) |a1| {
                // Skip self-residue contacts (e.g. when --select is symmetric).
                if (topo.residue_of[a1] == r_idx) continue;
                atom_hit = true;
                n_contacts += 1;
                if (partner_stamp[a1] != stamp) {
                    partner_stamp[a1] = stamp;
                    n_partner_atoms += 1;
                }
                const d2 = vec.dist2(topo.positions[a2], topo.positions[a1]);
                if (d2 < min_d2 or (d2 == min_d2 and (a2 < nearest_atom or (a2 == nearest_atom and a1 < nearest_partner)))) {
                    min_d2 = d2;
                    nearest_atom = a2;
                    nearest_partner = a1;
                }
            }
            if (atom_hit) n_residue_atoms += 1;
        }

        if (n_contacts > 0) {
            const rep_idx = res.atoms[0];
            const rep = structure.atoms.items[rep_idx];
            const slot: u32 = @intCast(out.items.len);
            pocket_slot[r_idx] = slot;
            try out.append(allocator, .{
                .residue = @intCast(r_idx),
                .rep_atom = rep_idx,
                .is_protein = rep.record == .atom and selection.isAminoAcid(rep.residue_name.slice()),
                .n_contacts = n_contacts,
                .n_residue_atoms = n_residue_atoms,
                .n_partner_atoms = n_partner_atoms,
                .min_distance = @sqrt(min_d2),
                .nearest_atom = nearest_atom,
                .nearest_partner_atom = nearest_partner,
            });
        }
    }

    // Annotate each pocket residue with the non-covalent interaction types it forms.
    for (records) |rec| {
        const a1 = rec.atoms1[0];
        const a2 = rec.atoms2[0];
        const r2 = topo.residue_of[a2];
        if (pocket_slot[r2]) |slot| {
            out.items[slot].interactions.insert(rec.kind);
        }
        // Symmetric --select case: atoms1 may also belong to select2.
        if (in2[a1] and in1[a2]) {
            const r1 = topo.residue_of[a1];
            if (pocket_slot[r1]) |slot| {
                out.items[slot].interactions.insert(rec.kind);
            }
        }
    }

    return out;
}

test "pocket extraction finds residues within cutoff and attaches interaction kinds" {
    const analysis = @import("analysis.zig");
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ASP A  10       0.000   0.000   0.000  1.00 20.00           N
        \\ATOM      2  CA  ASP A  10       1.458   0.000   0.000  1.00 20.00           C
        \\ATOM      3  CB  ASP A  10       2.000   1.400   0.000  1.00 20.00           C
        \\ATOM      4  CG  ASP A  10       3.500   1.500   0.000  1.00 20.00           C
        \\ATOM      5  OD1 ASP A  10       4.100   0.400   0.000  1.00 20.00           O
        \\ATOM      6  OD2 ASP A  10       4.100   2.600   0.000  1.00 20.00           O
        \\ATOM      7  CA  ALA A  20      20.000   0.000   0.000  1.00 20.00           C
        \\HETATM    8  O1  LIG B   1       6.800   0.400   0.000  1.00 20.00           O
        \\HETATM    9  C1  LIG B   1       8.100   0.400   0.000  1.00 20.00           C
        \\
    ;
    var a = try analysis.fromSource(allocator, pdb, .pdb, .{}, &.{});
    defer a.deinit();

    var records = try a.detect("ligand", "polymer", .{}, interactions.defaultKinds());
    defer records.deinit(allocator);

    var pocket = try a.extractPocket("ligand", "polymer", 5.0, records.items);
    defer pocket.deinit(allocator);

    try std.testing.expectEqual(@as(usize, 1), pocket.items.len);
    const p = pocket.items[0];
    try std.testing.expectEqualStrings("ASP", a.structure.atoms.items[p.rep_atom].residue_name.slice());
    try std.testing.expect(p.is_protein);
    try std.testing.expectApproxEqAbs(@as(f64, 2.7), p.min_distance, 1e-6);
    try std.testing.expectEqualStrings("OD1", a.structure.atoms.items[p.nearest_atom].name.slice());
    try std.testing.expectEqualStrings("O1", a.structure.atoms.items[p.nearest_partner_atom].name.slice());
    try std.testing.expect(p.n_contacts >= 2);
    try std.testing.expect(p.n_partner_atoms >= 1);
    try std.testing.expect(p.interactions.contains(.hbond));

    // Tighter cutoff (2.0 A) excludes ASP 10.
    var tight = try a.extractPocket("ligand", "polymer", 2.0, records.items);
    defer tight.deinit(allocator);
    try std.testing.expectEqual(@as(usize, 0), tight.items.len);
}
