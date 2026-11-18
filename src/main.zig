const std = @import("std");
const zi = @import("zinterface");
const build_options = @import("build_options");

const max_ccd_paths = 8;
const max_params = 64;

const Format = enum { interactions, residue, features };

const Config = struct {
    input: []const u8 = "",
    output: ?[]const u8 = null,
    select1: []const u8 = "ligand",
    select2: []const u8 = "polymer",
    model: u32 = 1,
    ccd_paths: [max_ccd_paths][]const u8 = undefined,
    n_ccd: usize = 0,
    params: zi.interactions.Params = .{},
    kinds: zi.interactions.KindSet = zi.interactions.defaultKinds(),
    format: Format = .interactions,
    quiet: bool = false,
    strip_hydrogens: bool = false,
    ligand: ?[]const u8 = null,
    select1_set: bool = false,
};

fn printStdout(comptime format: []const u8, args: anytype) void {
    const io = std.Io.Threaded.global_single_threaded.io();
    var buffer: [16 * 1024]u8 = undefined;
    var writer = std.Io.File.stdout().writer(io, &buffer);
    writer.interface.print(format, args) catch std.process.exit(1);
    writer.interface.flush() catch std.process.exit(1);
}

fn usage(program: []const u8) void {
    printStdout(
        \\zinterface {s} — non-covalent interactions in PDB/mmCIF structures
        \\
        \\USAGE:
        \\  {s} [OPTIONS] <structure.pdb|structure.cif[.gz]>
        \\
        \\OPTIONS:
        \\  --ligand PATH        Ligand poses (SDF/MOL, V2000 or V3000, may be gzipped)
        \\                       placed into the structure one at a time; the
        \\                       model column then holds the pose number and
        \\                       --select1 defaults to resname:UNL
        \\  --select1 EXPR       First side (default: ligand)
        \\  --select2 EXPR       Second side (default: polymer)
        \\  --select EXPR        Same selection for both sides (all pairs within it)
        \\  --types LIST         Interaction types to report, comma separated, or "all"
        \\                       (default: hbond,halogen_bond,ionic,pi_stacking,
        \\                       cation_pi,hydrophobic,metal,water_bridge)
        \\  --add-types LIST     Add types to the current set (e.g. clash,weak_hbond)
        \\  --set NAME=VALUE     Override a threshold (see --list-params)
        \\  --list-params        Print all thresholds with their defaults
        \\  --residue            Residue-pair fingerprint instead of atom-level rows
        \\  --features           Print per-atom chemical typing instead of interactions
        \\  --ccd PATH           CCD file (components.cif[.gz] or single-component CIF)
        \\                       for ligand chemistry; repeatable. Default: $ZINTERFACE_CCD
        \\  --no-hydrogens       Ignore hydrogens in the input (heavy-atom criteria)
        \\  --model N            1-based model number (default: 1)
        \\  -o, --output PATH    Write TSV to PATH instead of stdout
        \\  -q, --quiet          Suppress warnings on stderr
        \\  -h, --help           Show help
        \\  -V, --version        Show version
        \\
        \\SELECTION:
        \\  Comma means AND; a leading ! negates a clause. Clauses: all, polymer,
        \\  protein, hetero, ligand, water, ion, artifact, heavy, backbone,
        \\  sidechain, ca, chain:ID, name:ATOM, element:EL, resname:RES,
        \\  resseq:N, icode:CODE.  Example: --select1 ligand,!artifact,!ion
        \\
        \\EXAMPLES:
        \\  {s} --ccd components.cif.gz complex.cif
        \\  {s} --select1 resname:ATP --select2 protein complex.cif
        \\  {s} --select1 chain:A --select2 chain:B --residue complex.cif
        \\  {s} --ligand poses.sdf receptor.pdb
        \\
    , .{ build_options.version, program, program, program, program, program });
}

fn fail(comptime format: []const u8, args: anytype) noreturn {
    std.debug.print("Error: " ++ format ++ "\n", args);
    std.process.exit(2);
}

fn needValue(args: []const []const u8, i: *usize, option: []const u8) []const u8 {
    i.* += 1;
    if (i.* >= args.len) fail("{s} requires a value", .{option});
    return args[i.*];
}

fn parseKinds(list: []const u8, set: *zi.interactions.KindSet) void {
    var it = std.mem.splitScalar(u8, list, ',');
    while (it.next()) |raw| {
        const name = std.mem.trim(u8, raw, " ");
        if (std.mem.eql(u8, name, "all")) {
            set.* = zi.interactions.KindSet.initFull();
            continue;
        }
        const kind = std.meta.stringToEnum(zi.interactions.Kind, name) orelse fail("unknown interaction type '{s}'", .{name});
        set.insert(kind);
    }
}

fn listParams() void {
    const defaults = zi.interactions.Params{};
    inline for (@typeInfo(zi.interactions.Params).@"struct".fields) |f| {
        printStdout("{s}\t{any}\n", .{ f.name, @field(defaults, f.name) });
    }
}

fn parseArgs(args: []const []const u8, env_ccd: ?[]const u8) ?Config {
    var config = Config{};
    var input: ?[]const u8 = null;
    var i: usize = 1;
    while (i < args.len) : (i += 1) {
        const arg = args[i];
        if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
            usage(args[0]);
            return null;
        } else if (std.mem.eql(u8, arg, "-V") or std.mem.eql(u8, arg, "--version")) {
            printStdout("zinterface {s}\n", .{build_options.version});
            return null;
        } else if (std.mem.eql(u8, arg, "--list-params")) {
            listParams();
            return null;
        } else if (std.mem.eql(u8, arg, "--select1")) {
            config.select1 = needValue(args, &i, arg);
            config.select1_set = true;
        } else if (std.mem.eql(u8, arg, "--select2")) {
            config.select2 = needValue(args, &i, arg);
        } else if (std.mem.eql(u8, arg, "--select")) {
            config.select1 = needValue(args, &i, arg);
            config.select2 = config.select1;
            config.select1_set = true;
        } else if (std.mem.eql(u8, arg, "--types")) {
            config.kinds = .initEmpty();
            parseKinds(needValue(args, &i, arg), &config.kinds);
        } else if (std.mem.eql(u8, arg, "--add-types")) {
            parseKinds(needValue(args, &i, arg), &config.kinds);
        } else if (std.mem.eql(u8, arg, "--set")) {
            const v = needValue(args, &i, arg);
            config.params.set(v) catch |err| fail("--set '{s}': {s}", .{ v, @errorName(err) });
        } else if (std.mem.eql(u8, arg, "--residue")) {
            config.format = .residue;
        } else if (std.mem.eql(u8, arg, "--features")) {
            config.format = .features;
        } else if (std.mem.eql(u8, arg, "--ccd")) {
            if (config.n_ccd == max_ccd_paths) fail("too many --ccd files", .{});
            config.ccd_paths[config.n_ccd] = needValue(args, &i, arg);
            config.n_ccd += 1;
        } else if (std.mem.eql(u8, arg, "--model")) {
            const v = needValue(args, &i, arg);
            config.model = std.fmt.parseInt(u32, v, 10) catch fail("invalid model '{s}'", .{v});
            if (config.model == 0) fail("model must be >= 1", .{});
        } else if (std.mem.eql(u8, arg, "-o") or std.mem.eql(u8, arg, "--output")) {
            config.output = needValue(args, &i, arg);
        } else if (std.mem.eql(u8, arg, "--ligand")) {
            config.ligand = needValue(args, &i, arg);
        } else if (std.mem.eql(u8, arg, "--no-hydrogens")) {
            config.strip_hydrogens = true;
        } else if (std.mem.eql(u8, arg, "-q") or std.mem.eql(u8, arg, "--quiet")) {
            config.quiet = true;
        } else if (std.mem.startsWith(u8, arg, "-")) {
            fail("unknown option '{s}'", .{arg});
        } else if (input == null) {
            input = arg;
        } else fail("only one input structure is accepted", .{});
    }
    config.input = input orelse {
        usage(args[0]);
        std.process.exit(2);
    };
    if (config.n_ccd == 0) if (env_ccd) |p| if (p.len > 0) {
        config.ccd_paths[0] = p;
        config.n_ccd = 1;
    };
    if (config.ligand != null and !config.select1_set) config.select1 = "resname:" ++ zi.sdf.residue_name;
    zi.selection.validate(config.select1) catch fail("invalid selection '{s}'", .{config.select1});
    zi.selection.validate(config.select2) catch fail("invalid selection '{s}'", .{config.select2});
    return config;
}

const Emitter = struct {
    allocator: std.mem.Allocator,
    config: *const Config,
    writer: *std.Io.Writer,
    first: bool = true,
    any1: bool = false,
    any2: bool = false,

    fn emit(self: *Emitter, analysis: *zi.analysis.Analysis) !void {
        const config = self.config;
        if (!config.quiet) for (analysis.untemplated) |name| {
            if (config.ligand != null and std.mem.eql(u8, name, zi.sdf.residue_name)) continue;
            if (!self.first) break;
            std.debug.print("Warning: no CCD template for '{s}'; bonds and chemistry perceived from geometry\n", .{name});
        };
        defer self.first = false;
        if (config.format == .features) {
            return zi.output.writeFeatures(self.writer, &analysis.structure, &analysis.topo, &analysis.features, self.first);
        }
        for (analysis.structure.atoms.items) |a| {
            self.any1 = self.any1 or zi.selection.matches(a, config.select1);
            self.any2 = self.any2 or zi.selection.matches(a, config.select2);
        }
        var records = try analysis.detect(config.select1, config.select2, config.params, config.kinds);
        defer records.deinit(self.allocator);
        switch (config.format) {
            .residue => try zi.output.writeResidueFingerprint(self.allocator, self.writer, &analysis.structure, &analysis.topo, records.items, self.first),
            else => try zi.output.writeInteractions(self.writer, &analysis.structure, records.items, self.first),
        }
    }
};

fn run(allocator: std.mem.Allocator, config: Config) !void {
    const io = std.Io.Threaded.global_single_threaded.io();
    const source = try zi.gzip.readFile(allocator, config.input, zi.gzip.default_max_size);
    defer allocator.free(source);
    const format = try zi.parser.detectFormat(config.input, source);

    var ccd_texts: [max_ccd_paths][]u8 = undefined;
    var n_texts: usize = 0;
    defer for (ccd_texts[0..n_texts]) |t| allocator.free(t);
    for (config.ccd_paths[0..config.n_ccd]) |path| {
        ccd_texts[n_texts] = try zi.gzip.readFile(allocator, path, 4 * 1024 * 1024 * 1024);
        n_texts += 1;
    }
    var ccd_views: [max_ccd_paths][]const u8 = undefined;
    for (ccd_texts[0..n_texts], 0..) |t, k| ccd_views[k] = t;
    const options = zi.analysis.Options{ .model = config.model, .strip_hydrogens = config.strip_hydrogens };

    var buffer: [64 * 1024]u8 = undefined;
    var file: ?std.Io.File = null;
    defer if (file) |f| f.close(io);
    var writer = if (config.output) |path| blk: {
        file = try std.Io.Dir.cwd().createFile(io, path, .{});
        break :blk file.?.writer(io, &buffer);
    } else std.Io.File.stdout().writer(io, &buffer);
    var emitter = Emitter{ .allocator = allocator, .config = &config, .writer = &writer.interface };

    if (config.ligand) |ligand_path| {
        var base = try zi.analysis.loadStructure(allocator, source, format, options);
        defer base.deinit(allocator);
        const sdf_text = try zi.gzip.readFile(allocator, ligand_path, zi.gzip.default_max_size);
        defer allocator.free(sdf_text);
        var poses = try zi.sdf.parse(allocator, sdf_text);
        defer poses.deinit();
        var dict = try zi.analysis.prepareDictionary(allocator, &base, ccd_views[0..n_texts]);
        defer dict.deinit();
        for (poses.molecules, 1..) |*mol, pose| {
            try dict.map.put(dict.arena.allocator(), zi.sdf.residue_name, mol.component);
            const s = try zi.analysis.withMolecule(allocator, &base, mol, @intCast(pose), config.strip_hydrogens);
            var analysis = try zi.analysis.Analysis.init(allocator, s, &dict);
            defer analysis.deinit();
            try emitter.emit(&analysis);
        }
    } else {
        var analysis = try zi.analysis.fromSource(allocator, source, format, options, ccd_views[0..n_texts]);
        defer analysis.deinit();
        try emitter.emit(&analysis);
    }
    try writer.interface.flush();
    if (!config.quiet and config.format != .features) {
        if (!emitter.any1) std.debug.print("Warning: --select1 '{s}' matched no atoms\n", .{config.select1});
        if (!emitter.any2) std.debug.print("Warning: --select2 '{s}' matched no atoms\n", .{config.select2});
    }
}

pub fn main(init: std.process.Init) void {
    const args = init.minimal.args.toSlice(init.arena.allocator()) catch {
        std.debug.print("Error: cannot read arguments\n", .{});
        std.process.exit(2);
    };
    const config = parseArgs(args, init.environ_map.get("ZINTERFACE_CCD")) orelse return;
    run(init.gpa, config) catch |err| {
        std.debug.print("Error: {s}: {s}\n", .{ config.input, @errorName(err) });
        std.process.exit(1);
    };
}
