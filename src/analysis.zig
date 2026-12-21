//! End-to-end pipeline: parse → templates → topology → typing → detection.

const std = @import("std");
const model = @import("model.zig");
const parser = @import("parser.zig");
const ccd = @import("ccd.zig");
const sdf = @import("sdf.zig");
const topology = @import("topology.zig");
const typing = @import("typing.zig");
const selection = @import("selection.zig");
const interactions = @import("interactions.zig");
const pocket_mod = @import("pocket.zig");

pub const Analysis = struct {
    allocator: std.mem.Allocator,
    structure: model.Structure,
    /// Dictionary owned by this analysis (null when borrowed).
    owned_dict: ?*ccd.Dictionary = null,
    topo: topology.Topology,
    features: typing.Features,
    /// Residue names that had no CCD template.
    untemplated: [][]const u8,

    pub fn deinit(self: *Analysis) void {
        self.features.deinit();
        self.topo.deinit();
        for (self.untemplated) |name| self.allocator.free(name);
        self.allocator.free(self.untemplated);
        if (self.owned_dict) |d| {
            d.deinit();
            self.allocator.destroy(d);
        }
        self.structure.deinit(self.allocator);
    }

    /// Run topology and typing on `structure` (ownership is taken) using a
    /// borrowed dictionary that must outlive the analysis.
    pub fn init(allocator: std.mem.Allocator, structure: model.Structure, dict: *const ccd.Dictionary) !Analysis {
        var s = structure;
        errdefer s.deinit(allocator);
        const missing = try untemplatedNames(allocator, &s, dict);
        errdefer {
            for (missing) |name| allocator.free(name);
            allocator.free(missing);
        }
        var topo = try topology.build(allocator, &s, dict);
        errdefer topo.deinit();
        const features = try typing.perceive(allocator, &s, &topo);
        return .{ .allocator = allocator, .structure = s, .topo = topo, .features = features, .untemplated = missing };
    }

    pub fn detect(self: *Analysis, select1: []const u8, select2: []const u8, params: interactions.Params, kinds: interactions.KindSet) !std.ArrayListUnmanaged(interactions.Record) {
        const n = self.structure.atoms.items.len;
        const in1 = try self.allocator.alloc(bool, n);
        defer self.allocator.free(in1);
        const in2 = try self.allocator.alloc(bool, n);
        defer self.allocator.free(in2);
        for (self.structure.atoms.items, 0..) |a, i| {
            in1[i] = selection.matches(a, select1);
            in2[i] = selection.matches(a, select2);
        }
        return interactions.detect(self.allocator, &self.structure, &self.topo, &self.features, .{ .in1 = in1, .in2 = in2 }, params, kinds);
    }

    pub fn extractPocket(self: *Analysis, select1: []const u8, select2: []const u8, radius: f64, records: []const interactions.Record) !std.ArrayListUnmanaged(pocket_mod.PocketResidue) {
        const n = self.structure.atoms.items.len;
        const in1 = try self.allocator.alloc(bool, n);
        defer self.allocator.free(in1);
        const in2 = try self.allocator.alloc(bool, n);
        defer self.allocator.free(in2);
        for (self.structure.atoms.items, 0..) |a, i| {
            in1[i] = selection.matches(a, select1);
            in2[i] = selection.matches(a, select2);
        }
        return pocket_mod.extract(self.allocator, &self.structure, &self.topo, in1, in2, radius, records);
    }
};

pub const Options = struct {
    model: u32 = 1,
    /// Drop hydrogen/deuterium atoms from the input before typing.
    strip_hydrogens: bool = false,
};

fn isHydrogen(a: model.Atom) bool {
    const el = a.element.slice();
    return std.ascii.eqlIgnoreCase(el, "H") or std.ascii.eqlIgnoreCase(el, "D");
}

pub fn loadStructure(allocator: std.mem.Allocator, source: []const u8, format: parser.InputFormat, options: Options) !model.Structure {
    var structure = try parser.parse(allocator, source, format, options.model);
    errdefer structure.deinit(allocator);
    if (options.strip_hydrogens) {
        var write: usize = 0;
        for (structure.atoms.items) |a| {
            if (isHydrogen(a)) continue;
            structure.atoms.items[write] = a;
            write += 1;
        }
        structure.atoms.items.len = write;
    }
    return structure;
}

/// Standard dictionary plus every component of `structure` found in the
/// CCD indexes (searched in order; later indexes override earlier ones).
pub fn prepareDictionary(allocator: std.mem.Allocator, structure: *const model.Structure, ccd_indexes: []const ccd.Index) !ccd.Dictionary {
    var dict = try ccd.Dictionary.initStandard(allocator);
    errdefer dict.deinit();
    var wanted = std.StringHashMapUnmanaged(void).empty;
    defer wanted.deinit(allocator);
    for (structure.atoms.items) |*a| {
        const name = a.residue_name.slice();
        if (dict.get(name) == null and !wanted.contains(name)) try wanted.put(allocator, name, {});
    }
    if (wanted.count() > 0) for (ccd_indexes) |*index| {
        _ = try dict.loadIndexed(index, &wanted);
    };
    return dict;
}

fn untemplatedNames(allocator: std.mem.Allocator, structure: *const model.Structure, dict: *const ccd.Dictionary) ![][]const u8 {
    var seen = std.StringHashMapUnmanaged(void).empty;
    defer seen.deinit(allocator);
    var missing = std.ArrayListUnmanaged([]const u8).empty;
    errdefer {
        for (missing.items) |name| allocator.free(name);
        missing.deinit(allocator);
    }
    for (structure.atoms.items) |*a| {
        const name = a.residue_name.slice();
        if (dict.get(name) != null or seen.contains(name)) continue;
        try seen.put(allocator, name, {});
        try missing.append(allocator, try allocator.dupe(u8, name));
    }
    std.mem.sort([]const u8, missing.items, {}, struct {
        fn lt(_: void, a: []const u8, b: []const u8) bool {
            return std.mem.lessThan(u8, a, b);
        }
    }.lt);
    return missing.toOwnedSlice(allocator);
}

/// Build an analysis from structure text. `ccd_indexes` are searched for
/// components missing from the embedded standard set.
pub fn fromSource(allocator: std.mem.Allocator, source: []const u8, format: parser.InputFormat, options: Options, ccd_indexes: []const ccd.Index) !Analysis {
    var structure = try loadStructure(allocator, source, format, options);
    const dict = allocator.create(ccd.Dictionary) catch |err| {
        structure.deinit(allocator);
        return err;
    };
    errdefer allocator.destroy(dict);
    dict.* = prepareDictionary(allocator, &structure, ccd_indexes) catch |err| {
        structure.deinit(allocator);
        return err;
    };
    errdefer dict.deinit();
    // `init` takes ownership of `structure`, including on failure.
    var analysis = try Analysis.init(allocator, structure, dict);
    analysis.owned_dict = dict;
    return analysis;
}

/// Copy of `base` with coordinates from a trajectory frame (Å) and the model
/// number set to `frame_number`. The trajectory must list atoms in the same
/// order as `base`. With `strip_hydrogens`, hydrogens are dropped after the
/// coordinates are assigned.
pub fn withFrame(allocator: std.mem.Allocator, base: *const model.Structure, x: []const f32, y: []const f32, z: []const f32, frame_number: u32, strip_hydrogens: bool) !model.Structure {
    if (x.len != base.atoms.items.len) return error.TrajectoryAtomCountMismatch;
    var s = model.Structure{};
    errdefer s.deinit(allocator);
    try s.atoms.ensureTotalCapacity(allocator, base.atoms.items.len);
    for (base.atoms.items, 0..) |a, i| {
        if (strip_hydrogens and isHydrogen(a)) continue;
        var b = a;
        b.x = x[i];
        b.y = y[i];
        b.z = z[i];
        b.model = frame_number;
        s.atoms.appendAssumeCapacity(b);
    }
    return s;
}

/// Split a multi-model structure (parsed with model 0) into one structure
/// per model, in order of first appearance. The caller owns the result.
pub fn splitModels(allocator: std.mem.Allocator, all: *const model.Structure) ![]model.Structure {
    var numbers = std.ArrayListUnmanaged(u32).empty;
    defer numbers.deinit(allocator);
    for (all.atoms.items) |a| {
        if (std.mem.indexOfScalar(u32, numbers.items, a.model) == null) try numbers.append(allocator, a.model);
    }
    const out = try allocator.alloc(model.Structure, numbers.items.len);
    for (out) |*s| s.* = .{};
    errdefer {
        for (out) |*s| s.deinit(allocator);
        allocator.free(out);
    }
    for (all.atoms.items) |a| {
        const k = std.mem.indexOfScalar(u32, numbers.items, a.model).?;
        try out[k].atoms.append(allocator, a);
    }
    return out;
}

/// Copy `base` and append an SDF molecule as one HETATM residue named
/// `sdf.residue_name` with model number `pose`. The molecule's component
/// must be registered in the dictionary used for the analysis.
pub fn withMolecule(allocator: std.mem.Allocator, base: *const model.Structure, mol: *const sdf.Molecule, pose: u32, strip_hydrogens: bool) !model.Structure {
    var s = model.Structure{};
    errdefer s.deinit(allocator);
    try s.atoms.ensureTotalCapacity(allocator, base.atoms.items.len + mol.coords.len);
    s.atoms.appendSliceAssumeCapacity(base.atoms.items);
    var max_res: u32 = 0;
    var max_serial: u32 = 0;
    for (base.atoms.items) |a| {
        max_res = @max(max_res, a.residue_index);
        max_serial = @max(max_serial, a.serial);
    }
    for (mol.component.atoms, mol.coords, 0..) |ca, xyz, k| {
        const atom = model.Atom{
            .serial = max_serial + 1 + @as(u32, @intCast(k)),
            .model = pose,
            .record = .hetatm,
            .name = ca.name,
            .residue_name = try model.Field.init(sdf.residue_name),
            .chain = try model.Field.init("L"),
            .internal_chain = try model.Field.init(topology.isolated_chain),
            .residue_seq = 1,
            .element = ca.element,
            .x = xyz[0],
            .y = xyz[1],
            .z = xyz[2],
            .residue_index = max_res + 1,
        };
        if (strip_hydrogens and isHydrogen(atom)) continue;
        s.atoms.appendAssumeCapacity(atom);
    }
    return s;
}
