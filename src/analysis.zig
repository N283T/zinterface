//! End-to-end pipeline: parse → templates → topology → typing → detection.

const std = @import("std");
const model = @import("model.zig");
const parser = @import("parser.zig");
const ccd = @import("ccd.zig");
const topology = @import("topology.zig");
const typing = @import("typing.zig");
const selection = @import("selection.zig");
const interactions = @import("interactions.zig");

pub const Analysis = struct {
    allocator: std.mem.Allocator,
    structure: model.Structure,
    dict: ccd.Dictionary,
    topo: topology.Topology,
    features: typing.Features,
    /// Residue names that had no CCD template (owned by `dict`'s arena).
    untemplated: [][]const u8,

    pub fn deinit(self: *Analysis) void {
        self.features.deinit();
        self.topo.deinit();
        self.allocator.free(self.untemplated);
        self.dict.deinit();
        self.structure.deinit(self.allocator);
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
};

pub const Options = struct {
    model: u32 = 1,
    /// Drop hydrogen/deuterium atoms from the input before typing.
    strip_hydrogens: bool = false,
};

/// Build an analysis from structure text. `ccd_sources` are CCD texts
/// (already decompressed) searched for components missing from the
/// embedded standard set.
pub fn fromSource(allocator: std.mem.Allocator, source: []const u8, format: parser.InputFormat, options: Options, ccd_sources: []const []const u8) !Analysis {
    var structure = try parser.parse(allocator, source, format, options.model);
    errdefer structure.deinit(allocator);
    if (options.strip_hydrogens) {
        var write: usize = 0;
        for (structure.atoms.items) |a| {
            const el = a.element.slice();
            if (std.ascii.eqlIgnoreCase(el, "H") or std.ascii.eqlIgnoreCase(el, "D")) continue;
            structure.atoms.items[write] = a;
            write += 1;
        }
        structure.atoms.items.len = write;
    }
    var dict = try ccd.Dictionary.initStandard(allocator);
    errdefer dict.deinit();

    var wanted = std.StringHashMapUnmanaged(void).empty;
    defer wanted.deinit(allocator);
    for (structure.atoms.items) |*a| {
        const name = a.residue_name.slice();
        if (dict.get(name) == null and !wanted.contains(name)) try wanted.put(allocator, name, {});
    }
    if (wanted.count() > 0) for (ccd_sources) |text| {
        _ = try dict.load(text, &wanted);
    };
    var missing = std.ArrayListUnmanaged([]const u8).empty;
    errdefer missing.deinit(allocator);
    var it = wanted.keyIterator();
    while (it.next()) |k| {
        if (dict.get(k.*) == null) try missing.append(allocator, try dict.arena.allocator().dupe(u8, k.*));
    }
    std.mem.sort([]const u8, missing.items, {}, struct {
        fn lt(_: void, a: []const u8, b: []const u8) bool {
            return std.mem.lessThan(u8, a, b);
        }
    }.lt);

    var topo = try topology.build(allocator, &structure, &dict);
    errdefer topo.deinit();
    const features = try typing.perceive(allocator, &structure, &topo);
    return .{
        .allocator = allocator,
        .structure = structure,
        .dict = dict,
        .topo = topo,
        .features = features,
        .untemplated = try missing.toOwnedSlice(allocator),
    };
}
