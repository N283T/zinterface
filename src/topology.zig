//! Covalent topology: bonds, bond orders, template-implied hydrogens.
//!
//! Intra-residue bonds come from the residue's CCD component when available
//! (matched by atom name); otherwise, and for atoms the template does not
//! name, they are perceived from covalent radii. Inter-residue bonds
//! (peptide, phosphodiester, disulfide, glycosidic, covalent ligands) are
//! always perceived from distance. Metals and waters never receive
//! perceived bonds: metal coordination is an interaction, not a bond here.

const std = @import("std");
const model = @import("model.zig");
const ccd = @import("ccd.zig");
const vec = @import("vec.zig");
const grid_mod = @import("grid.zig");
const Element = @import("element.zig").Element;
const Vec3 = vec.Vec3;

/// Tolerance added to the sum of covalent radii when perceiving bonds.
pub const bond_tolerance: f64 = 0.45;
/// Shortest distance still accepted as a bond (filters overlapping atoms).
pub const min_bond_distance: f64 = 0.4;

pub const Neighbor = struct { atom: u32, order: u8, aromatic: bool };

pub const Residue = struct {
    /// Indices into the structure's atom array.
    atoms: []u32,
    component: ?*const ccd.Component,
    /// True when any hydrogen is present in the input for this residue.
    has_hydrogens: bool,
    /// True when the residue is bonded into a polymer chain.
    polymer_linked: bool = false,
};

pub const Topology = struct {
    allocator: std.mem.Allocator,
    positions: []Vec3,
    elements: []Element,
    /// Residue of each atom (index into `residues`).
    residue_of: []u32,
    residues: []Residue,
    residue_atoms: []u32,
    /// CSR adjacency.
    offsets: []u32,
    neighbors: []Neighbor,
    /// Template atom index per atom, or null when unmatched.
    template_atom: []?u16,
    /// Hydrogens attached to each heavy atom: explicit count when the residue
    /// carries hydrogens, else the template-implied (or estimated) count.
    h_count: []u8,
    formal_charge: []i8,
    template_aromatic: []bool,
    /// Atoms bonded to an atom in another residue.
    inter_residue_bonded: []bool,

    pub fn deinit(self: *Topology) void {
        const a = self.allocator;
        a.free(self.positions);
        a.free(self.elements);
        a.free(self.residue_of);
        a.free(self.residues);
        a.free(self.residue_atoms);
        a.free(self.offsets);
        a.free(self.neighbors);
        a.free(self.template_atom);
        a.free(self.h_count);
        a.free(self.formal_charge);
        a.free(self.template_aromatic);
        a.free(self.inter_residue_bonded);
    }

    pub fn bonded(self: *const Topology, atom: u32) []const Neighbor {
        return self.neighbors[self.offsets[atom]..self.offsets[atom + 1]];
    }

    pub fn isBonded(self: *const Topology, a: u32, b: u32) bool {
        for (self.bonded(a)) |n| if (n.atom == b) return true;
        return false;
    }

    pub fn heavyDegree(self: *const Topology, atom: u32) usize {
        var n: usize = 0;
        for (self.bonded(atom)) |nb| {
            if (self.elements[nb.atom] != .H) n += 1;
        }
        return n;
    }

    /// True when `a` and `b` are separated by at most `max_bonds` bonds.
    /// Exploration is bounded (256 atoms); beyond that the answer is false.
    pub fn withinBonds(self: *const Topology, a: u32, b: u32, max_bonds: u8) bool {
        if (a == b) return true;
        var seen: [256]u32 = undefined;
        seen[0] = a;
        var n_seen: usize = 1;
        var level_start: usize = 0;
        var depth: u8 = 0;
        while (depth < max_bonds) : (depth += 1) {
            const level_end = n_seen;
            if (level_start == level_end) return false;
            for (seen[level_start..level_end]) |f| {
                next: for (self.bonded(f)) |nb| {
                    if (nb.atom == b) return true;
                    for (seen[0..n_seen]) |x| if (x == nb.atom) continue :next;
                    if (n_seen == seen.len) return false;
                    seen[n_seen] = nb.atom;
                    n_seen += 1;
                }
            }
            level_start = level_end;
        }
        return false;
    }
};

const PendingBond = struct { a: u32, b: u32, order: u8, aromatic: bool };

fn perceivable(el: Element) bool {
    return !el.isMetal();
}

fn bondCutoff(a: Element, b: Element) f64 {
    return a.covalentRadius() + b.covalentRadius() + bond_tolerance;
}

/// Build the topology. HETATM residues whose component is a peptide or
/// nucleotide linker and that are covalently linked into a polymer are
/// re-labelled as `ATOM` records (e.g. MSE in mmCIF) so that selections
/// treat them as polymer.
pub fn build(allocator: std.mem.Allocator, structure: *model.Structure, dict: *const ccd.Dictionary) !Topology {
    const atoms = structure.atoms.items;
    const n = atoms.len;

    const positions = try allocator.alloc(Vec3, n);
    errdefer allocator.free(positions);
    const elements = try allocator.alloc(Element, n);
    errdefer allocator.free(elements);
    for (atoms, 0..) |a, i| {
        positions[i] = .{ a.x, a.y, a.z };
        elements[i] = Element.parse(a.element.slice());
    }

    // Group atoms by residue_index (dense after compaction).
    var max_res: u32 = 0;
    for (atoms) |a| max_res = @max(max_res, a.residue_index);
    const remap = try allocator.alloc(u32, max_res + 1);
    defer allocator.free(remap);
    @memset(remap, std.math.maxInt(u32));
    var n_res: u32 = 0;
    for (atoms) |a| {
        if (remap[a.residue_index] == std.math.maxInt(u32)) {
            remap[a.residue_index] = n_res;
            n_res += 1;
        }
    }
    const residue_of = try allocator.alloc(u32, n);
    errdefer allocator.free(residue_of);
    const counts = try allocator.alloc(u32, n_res + 1);
    defer allocator.free(counts);
    @memset(counts, 0);
    for (atoms, 0..) |a, i| {
        residue_of[i] = remap[a.residue_index];
        counts[residue_of[i] + 1] += 1;
    }
    for (1..n_res + 1) |r| counts[r] += counts[r - 1];
    const residue_atoms = try allocator.alloc(u32, n);
    errdefer allocator.free(residue_atoms);
    {
        const fill = try allocator.dupe(u32, counts[0..n_res]);
        defer allocator.free(fill);
        for (0..n) |i| {
            residue_atoms[fill[residue_of[i]]] = @intCast(i);
            fill[residue_of[i]] += 1;
        }
    }
    const residues = try allocator.alloc(Residue, n_res);
    errdefer allocator.free(residues);
    for (residues, 0..) |*r, ri| {
        const list = residue_atoms[counts[ri]..counts[ri + 1]];
        var has_h = false;
        for (list) |ai| if (elements[ai] == .H) {
            has_h = true;
        };
        r.* = .{ .atoms = list, .component = dict.get(model.templateName(atoms[list[0]].residue_name.slice())), .has_hydrogens = has_h };
    }

    const template_atom = try allocator.alloc(?u16, n);
    errdefer allocator.free(template_atom);
    @memset(template_atom, null);
    const formal_charge = try allocator.alloc(i8, n);
    errdefer allocator.free(formal_charge);
    @memset(formal_charge, 0);
    const template_aromatic = try allocator.alloc(bool, n);
    errdefer allocator.free(template_aromatic);
    @memset(template_aromatic, false);

    var bonds = std.ArrayListUnmanaged(PendingBond).empty;
    defer bonds.deinit(allocator);

    // Intra-residue bonds.
    for (residues) |*res| {
        if (res.component) |comp| {
            for (res.atoms) |ai| {
                if (comp.atomIndex(atoms[ai].name.slice())) |ti| {
                    template_atom[ai] = ti;
                    // The CCD draws histidine as the ND1 cation; its charge
                    // state is decided from explicit hydrogens instead.
                    formal_charge[ai] = if (isHistidineName(comp.id.slice())) 0 else comp.atoms[ti].charge;
                    template_aromatic[ai] = comp.atoms[ti].aromatic;
                }
            }
            for (comp.bonds) |b| {
                const ia = findTemplateAtom(res.atoms, template_atom, b.a) orelse continue;
                const ib = findTemplateAtom(res.atoms, template_atom, b.b) orelse continue;
                try bonds.append(allocator, .{ .a = ia, .b = ib, .order = b.order, .aromatic = b.aromatic });
            }
        }
        // Distance perception for atoms the template did not name.
        for (res.atoms, 0..) |ai, k| {
            if (template_atom[ai] != null and res.component != null) continue;
            if (!perceivable(elements[ai])) continue;
            if (elements[ai] == .H) {
                // Attach a hydrogen to its nearest heavy atom only.
                var best: ?u32 = null;
                var best_d: f64 = 1.35;
                for (res.atoms) |bj| {
                    if (bj == ai or elements[bj] == .H or !perceivable(elements[bj])) continue;
                    const d = vec.dist(positions[ai], positions[bj]);
                    if (d < best_d) {
                        best_d = d;
                        best = bj;
                    }
                }
                if (best) |bj| try bonds.append(allocator, .{ .a = ai, .b = bj, .order = 1, .aromatic = false });
                continue;
            }
            for (res.atoms, 0..) |bj, l| {
                if (elements[bj] == .H or !perceivable(elements[bj])) continue;
                // Avoid double-counting pairs where both atoms are unmatched.
                const other_unmatched = template_atom[bj] == null or res.component == null;
                if (other_unmatched and l <= k) continue;
                const d = vec.dist(positions[ai], positions[bj]);
                if (d >= min_bond_distance and d <= bondCutoff(elements[ai], elements[bj]))
                    try bonds.append(allocator, .{ .a = ai, .b = bj, .order = 1, .aromatic = false });
            }
        }
    }

    // Inter-residue bonds by distance among heavy, non-metal, non-water atoms.
    const inter_residue_bonded = try allocator.alloc(bool, n);
    errdefer allocator.free(inter_residue_bonded);
    @memset(inter_residue_bonded, false);
    {
        var subset = std.ArrayListUnmanaged(u32).empty;
        defer subset.deinit(allocator);
        for (atoms, 0..) |a, i| {
            if (elements[i] == .H or !perceivable(elements[i]) or model.isWaterName(a.residue_name.slice())) continue;
            // Docking poses (--ligand) are non-covalent by construction: a
            // short contact to them is a clash, never a bond.
            if (std.mem.eql(u8, a.internal_chain.slice(), isolated_chain)) continue;
            try subset.append(allocator, @intCast(i));
        }
        if (subset.items.len > 0) {
            var g = try grid_mod.Grid.init(allocator, positions, subset.items, max_bond_cutoff);
            defer g.deinit(allocator);
            var found = std.ArrayListUnmanaged(u32).empty;
            defer found.deinit(allocator);
            for (subset.items) |i| {
                found.clearRetainingCapacity();
                try g.query(allocator, positions[i], max_bond_cutoff, &found);
                for (found.items) |j| {
                    if (j <= i or residue_of[i] == residue_of[j]) continue;
                    const d = vec.dist(positions[i], positions[j]);
                    if (d < min_bond_distance or d > bondCutoff(elements[i], elements[j])) continue;
                    try bonds.append(allocator, .{ .a = i, .b = j, .order = 1, .aromatic = false });
                    inter_residue_bonded[i] = true;
                    inter_residue_bonded[j] = true;
                    const ri = &residues[residue_of[i]];
                    const rj = &residues[residue_of[j]];
                    if (isPolymerLink(atoms[i].name.slice(), atoms[j].name.slice())) {
                        ri.polymer_linked = true;
                        rj.polymer_linked = true;
                    }
                }
            }
        }
    }

    // CSR adjacency (deduplicated).
    const offsets = try allocator.alloc(u32, n + 1);
    errdefer allocator.free(offsets);
    @memset(offsets, 0);
    for (bonds.items) |b| {
        offsets[b.a + 1] += 1;
        offsets[b.b + 1] += 1;
    }
    for (1..n + 1) |i| offsets[i] += offsets[i - 1];
    const neighbors = try allocator.alloc(Neighbor, offsets[n]);
    errdefer allocator.free(neighbors);
    {
        const fill = try allocator.dupe(u32, offsets[0..n]);
        defer allocator.free(fill);
        for (bonds.items) |b| {
            neighbors[fill[b.a]] = .{ .atom = b.b, .order = b.order, .aromatic = b.aromatic };
            fill[b.a] += 1;
            neighbors[fill[b.b]] = .{ .atom = b.a, .order = b.order, .aromatic = b.aromatic };
            fill[b.b] += 1;
        }
    }

    // Hydrogen counts.
    const h_count = try allocator.alloc(u8, n);
    errdefer allocator.free(h_count);
    @memset(h_count, 0);
    for (residues) |res| {
        for (res.atoms) |ai| {
            if (elements[ai] == .H) continue;
            if (res.has_hydrogens) {
                var c: u8 = 0;
                for (neighbors[offsets[ai]..offsets[ai + 1]]) |nb| {
                    if (elements[nb.atom] == .H) c += 1;
                }
                h_count[ai] = c;
            } else if (res.component != null and template_atom[ai] != null) {
                const comp = res.component.?;
                h_count[ai] = if (componentHasHydrogens(comp))
                    templateHydrogens(comp, template_atom[ai].?)
                else
                    implicitHydrogens(comp, template_atom[ai].?);
            } else {
                h_count[ai] = estimateHydrogens(elements[ai], neighbors[offsets[ai]..offsets[ai + 1]], elements);
            }
        }
    }
    // Each inter-residue bond replaces either a leaving heavy atom of the
    // template that is absent from the structure (OXT on a peptide C, O1 on
    // a glycosidic C1) or, failing that, one template hydrogen (H2 on a
    // peptide N, HG on a disulfide SG).
    for (0..n) |i| {
        if (!inter_residue_bonded[i] or h_count[i] == 0 or residues[residue_of[i]].has_hydrogens) continue;
        var links: u8 = 0;
        for (neighbors[offsets[i]..offsets[i + 1]]) |nb| {
            if (residue_of[nb.atom] != residue_of[i] and elements[nb.atom] != .H) links += 1;
        }
        const res = residues[residue_of[i]];
        if (res.component != null and template_atom[i] != null)
            links -|= absentLeavingNeighbors(res.component.?, template_atom[i].?, res.atoms, template_atom);
        h_count[i] -|= links;
    }

    // Normalize record types by connectivity so that selections behave the
    // same for deposited files and MD topologies (which write everything as
    // ATOM): linked peptide/nucleotide residues are polymer (e.g. MSE in
    // mmCIF), while unlinked residues that are not amino acids/nucleotides
    // (ligands, waters, ions) are hetero.
    for (residues) |res| {
        const comp_kind: ccd.Kind = if (res.component) |c| c.kind else .other;
        const record: @TypeOf(structure.atoms.items[0].record) = if (comp_kind != .other and res.polymer_linked)
            .atom
        else if (comp_kind == .other and !res.polymer_linked)
            .hetatm
        else
            continue;
        for (res.atoms) |ai| structure.atoms.items[ai].record = record;
    }

    return .{
        .allocator = allocator,
        .positions = positions,
        .elements = elements,
        .residue_of = residue_of,
        .residues = residues,
        .residue_atoms = residue_atoms,
        .offsets = offsets,
        .neighbors = neighbors,
        .template_atom = template_atom,
        .h_count = h_count,
        .formal_charge = formal_charge,
        .template_aromatic = template_aromatic,
        .inter_residue_bonded = inter_residue_bonded,
    };
}

/// Name of the internal chain given to `--ligand` poses (see analysis.zig).
pub const isolated_chain = "~sdf";

/// Largest covalent-bond cutoff between perceivable elements (I–I).
const max_bond_cutoff: f64 = 2 * 1.39 + bond_tolerance;

fn isHistidineName(name: []const u8) bool {
    return std.mem.eql(u8, name, "HIS");
}

/// Template heavy neighbours of `ti` flagged as leaving atoms that are not
/// present in the residue.
fn absentLeavingNeighbors(comp: *const ccd.Component, ti: u16, res_atoms: []const u32, template_atom: []const ?u16) u8 {
    var n: u8 = 0;
    for (comp.bonds) |b| {
        const other = if (b.a == ti) b.b else if (b.b == ti) b.a else continue;
        const ca = comp.atoms[other];
        if (!ca.leaving or Element.parse(ca.element.slice()) == .H) continue;
        if (findTemplateAtom(res_atoms, template_atom, other) == null) n += 1;
    }
    return n;
}

fn isPolymerLink(a: []const u8, b: []const u8) bool {
    const peptide = (std.mem.eql(u8, a, "C") and std.mem.eql(u8, b, "N")) or (std.mem.eql(u8, a, "N") and std.mem.eql(u8, b, "C"));
    const nucleic = (std.mem.eql(u8, a, "O3'") and std.mem.eql(u8, b, "P")) or (std.mem.eql(u8, a, "P") and std.mem.eql(u8, b, "O3'"));
    return peptide or nucleic;
}

fn findTemplateAtom(list: []const u32, template_atom: []const ?u16, ti: u16) ?u32 {
    for (list) |ai| if (template_atom[ai]) |t| if (t == ti) return ai;
    return null;
}

fn templateHydrogens(comp: *const ccd.Component, ti: u16) u8 {
    var c: u8 = 0;
    for (comp.bonds) |b| {
        const other = if (b.a == ti) b.b else if (b.b == ti) b.a else continue;
        if (Element.parse(comp.atoms[other].element.slice()) == .H) c += 1;
    }
    return c;
}

fn componentHasHydrogens(comp: *const ccd.Component) bool {
    for (comp.atoms) |a| if (Element.parse(a.element.slice()) == .H) return true;
    return false;
}

/// Implicit hydrogens for a hydrogen-free template (e.g. an SDF pose without
/// H): standard valence adjusted by formal charge, minus bond-order sum.
/// Bonds given only as "aromatic" (SDF type 4) count 1.5, so that aromatic
/// C and pyridine-type N get no hydrogen; Kekulé orders are used as given.
fn implicitHydrogens(comp: *const ccd.Component, ti: u16) u8 {
    const el = Element.parse(comp.atoms[ti].element.slice());
    const q: i32 = comp.atoms[ti].charge;
    const valence: i32 = switch (el) {
        .C => 4,
        .N => 3 + q,
        .O, .S => 2 + q,
        else => return 0,
    };
    var used2: i32 = 0; // twice the bond-order sum
    for (comp.bonds) |b| {
        if (b.a != ti and b.b != ti) continue;
        used2 += if (b.delocalized) 3 else 2 * @as(i32, b.order);
    }
    const used = @divFloor(used2 + 1, 2);
    return @intCast(@max(0, valence - used));
}

/// Rough implicit-hydrogen estimate for atoms without a template: standard
/// valence minus heavy-atom bond orders. Bond orders are unknown (1) for
/// perceived bonds, so unsaturated groups are over-protonated; callers treat
/// such residues as lower confidence.
fn estimateHydrogens(el: Element, nbs: []const Neighbor, elements: []const Element) u8 {
    const valence: i32 = switch (el) {
        .C => 4,
        .N => 3,
        .O, .S => 2,
        else => return 0,
    };
    var used: i32 = 0;
    for (nbs) |nb| {
        if (elements[nb.atom] != .H) used += nb.order;
    }
    return @intCast(@max(0, valence - used));
}
