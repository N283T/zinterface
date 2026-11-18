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
        \\  --model N            1-based model number (default: 1)
        \\  -o, --output PATH    Write TSV to PATH instead of stdout
        \\  -q, --quiet          Suppress warnings on stderr
        \\  -h, --help           Show help
        \\  -V, --version        Show version
        \\
        \\SELECTION:
        \\  Comma means AND. Clauses: all, polymer, protein, hetero, ligand, water,
        \\  heavy, backbone, sidechain, ca, chain:ID, name:ATOM, element:EL,
        \\  resname:RES, resseq:N, icode:CODE.
        \\
        \\EXAMPLES:
        \\  {s} --ccd components.cif.gz complex.cif
        \\  {s} --select1 resname:ATP --select2 protein complex.cif
        \\  {s} --select1 chain:A --select2 chain:B --residue complex.cif
        \\
    , .{ build_options.version, program, program, program, program });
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
        } else if (std.mem.eql(u8, arg, "--select2")) {
            config.select2 = needValue(args, &i, arg);
        } else if (std.mem.eql(u8, arg, "--select")) {
            config.select1 = needValue(args, &i, arg);
            config.select2 = config.select1;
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
    zi.selection.validate(config.select1) catch fail("invalid selection '{s}'", .{config.select1});
    zi.selection.validate(config.select2) catch fail("invalid selection '{s}'", .{config.select2});
    return config;
}

fn run(allocator: std.mem.Allocator, config: Config) !void {
    const io = std.Io.Threaded.global_single_threaded.io();
    const source = try zi.gzip.readFile(allocator, config.input, zi.gzip.default_max_size);
    defer allocator.free(source);
    const format = try zi.parser.detectFormat(config.input, source);
    var structure = try zi.parser.parse(allocator, source, format, config.model);
    defer structure.deinit(allocator);

    var dict = try zi.ccd.Dictionary.initStandard(allocator);
    defer dict.deinit();
    // Load only the components this structure needs from user CCD files.
    var wanted = std.StringHashMapUnmanaged(void).empty;
    defer wanted.deinit(allocator);
    for (structure.atoms.items) |*a| {
        const name = a.residue_name.slice();
        if (dict.get(name) == null and !wanted.contains(name)) try wanted.put(allocator, name, {});
    }
    if (wanted.count() > 0) {
        for (config.ccd_paths[0..config.n_ccd]) |path| {
            const text = try zi.gzip.readFile(allocator, path, 4 * 1024 * 1024 * 1024);
            defer allocator.free(text);
            _ = try dict.load(text, &wanted);
        }
    }
    if (!config.quiet) {
        var it = wanted.keyIterator();
        while (it.next()) |k| {
            if (dict.get(k.*) == null)
                std.debug.print("Warning: no CCD template for '{s}'; bonds and chemistry perceived from geometry\n", .{k.*});
        }
    }

    var topo = try zi.topology.build(allocator, &structure, &dict);
    defer topo.deinit();
    var features = try zi.typing.perceive(allocator, &structure, &topo);
    defer features.deinit();

    const n = structure.atoms.items.len;
    const in1 = try allocator.alloc(bool, n);
    defer allocator.free(in1);
    const in2 = try allocator.alloc(bool, n);
    defer allocator.free(in2);
    for (structure.atoms.items, 0..) |a, i| {
        in1[i] = zi.selection.matches(a, config.select1);
        in2[i] = zi.selection.matches(a, config.select2);
    }

    var buffer: [64 * 1024]u8 = undefined;
    var file: ?std.Io.File = null;
    defer if (file) |f| f.close(io);
    var writer = if (config.output) |path| blk: {
        file = try std.Io.Dir.cwd().createFile(io, path, .{});
        break :blk file.?.writer(io, &buffer);
    } else std.Io.File.stdout().writer(io, &buffer);

    if (config.format == .features) {
        try zi.output.writeFeatures(&writer.interface, &structure, &topo, &features);
        try writer.interface.flush();
        return;
    }

    var any1 = false;
    var any2 = false;
    for (in1, in2) |a, b| {
        any1 = any1 or a;
        any2 = any2 or b;
    }
    if (!config.quiet and !any1) std.debug.print("Warning: --select1 '{s}' matched no atoms\n", .{config.select1});
    if (!config.quiet and !any2) std.debug.print("Warning: --select2 '{s}' matched no atoms\n", .{config.select2});

    var records = try zi.interactions.detect(allocator, &structure, &topo, &features, .{ .in1 = in1, .in2 = in2 }, config.params, config.kinds);
    defer records.deinit(allocator);
    switch (config.format) {
        .residue => try zi.output.writeResidueFingerprint(allocator, &writer.interface, &structure, &topo, records.items),
        else => try zi.output.writeInteractions(&writer.interface, &structure, records.items),
    }
    try writer.interface.flush();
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
