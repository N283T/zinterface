const std = @import("std");
const zi = @import("zinterface");
const build_options = @import("build_options");

const max_ccd_paths = 8;
const max_params = 64;

const Format = enum {
    interactions,
    residue,
    occupancy,
    features,
    pocket,

    fn columns(self: Format) []const []const u8 {
        return switch (self) {
            .interactions => &zi.output.interaction_columns,
            .residue => &zi.output.residue_columns,
            .occupancy => &zi.output.occupancy_columns,
            .features => &zi.output.feature_columns,
            .pocket => &zi.output.pocket_columns,
        };
    }
};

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
    pocket_radius: f64 = zi.pocket.default_radius,
    threads: usize = 0,
    encoding: zi.output.Encoding = .tsv,
    quiet: bool = false,
    strip_hydrogens: bool = false,
    ligand: ?[]const u8 = null,
    traj: ?[]const u8 = null,
    stride: u32 = 1,
    first_frame: u32 = 1,
    last_frame: ?u32 = null,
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
        \\  {s} [OPTIONS] <structure.pdb|structure.cif|structure.bcif[.gz]>
        \\  {s} batch [OPTIONS] <input-dir> -o <output-dir>
        \\
        \\  batch writes <file>.<table>.tsv (or .json) per structure plus
        \\  manifest.tsv; the CCD is loaded once.
        \\
        \\OPTIONS:
        \\  --ligand PATH        Ligand poses (SDF/MOL, V2000 or V3000, may be gzipped)
        \\                       placed into the structure one at a time; the
        \\                       model column then holds the pose number and
        \\                       --select1 defaults to resname:UNL
        \\  --traj PATH          MD trajectory (XTC or DCD) for the topology given as
        \\                       the structure; every frame is analysed and the
        \\                       model column holds the 1-based frame number
        \\  --stride N           Analyse every Nth frame (default: 1)
        \\  --first N, --last N  1-based frame range (inclusive)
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
        \\  --occupancy          Residue-pair occupancy across models or poses
        \\                       (frames with the interaction / total frames)
        \\  --pocket             Binding-pocket residues of --select2 within
        \\                       --pocket-radius of --select1, with interaction tags
        \\  --pocket-radius R    Heavy-atom pocket cutoff in Å (default: 5.0)
        \\  --json               Write one JSON document instead of TSV
        \\  --features           Print per-atom chemical typing instead of interactions
        \\  --ccd PATH           CCD file (components.cif[.gz] or single-component CIF)
        \\                       for ligand chemistry; repeatable. Default: $ZINTERFACE_CCD
        \\  --no-hydrogens       Ignore hydrogens in the input (heavy-atom criteria)
        \\  --model N|all        1-based model number, or every model (default: 1)
        \\  -t, --threads N      Worker threads for batch mode (default: 0 = auto)
        \\  -o, --output PATH    Write output to PATH instead of stdout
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
        \\  {s} --model all --occupancy nmr_ensemble.pdb
        \\  {s} --traj md.xtc --select1 resname:LIG --select2 protein --occupancy top.pdb
        \\
    , .{ build_options.version, program, program, program, program, program, program, program, program });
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
            set.* = zi.interactions.KindSet.full;
            continue;
        }
        const kind = std.meta.stringToEnum(zi.interactions.Kind, name) orelse fail("unknown interaction type '{s}'", .{name});
        set.insert(kind);
    }
}

fn listParams() void {
    const defaults = zi.interactions.Params{};
    inline for (@typeInfo(zi.interactions.Params).@"struct".field_names) |name| {
        printStdout("{s}\t{any}\n", .{ name, @field(defaults, name) });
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
            config.kinds = .empty;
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
        } else if (std.mem.eql(u8, arg, "--occupancy")) {
            config.format = .occupancy;
        } else if (std.mem.eql(u8, arg, "--pocket")) {
            config.format = .pocket;
        } else if (std.mem.eql(u8, arg, "--pocket-radius")) {
            const v = needValue(args, &i, arg);
            config.pocket_radius = std.fmt.parseFloat(f64, v) catch fail("invalid --pocket-radius '{s}'", .{v});
            if (!(config.pocket_radius > 0.0) or !std.math.isFinite(config.pocket_radius)) fail("--pocket-radius must be > 0", .{});
        } else if (std.mem.eql(u8, arg, "-t") or std.mem.eql(u8, arg, "--threads")) {
            const v = needValue(args, &i, arg);
            config.threads = std.fmt.parseInt(usize, v, 10) catch fail("invalid {s} '{s}'", .{ arg, v });
        } else if (std.mem.eql(u8, arg, "--json")) {
            config.encoding = .json;
        } else if (std.mem.eql(u8, arg, "--ccd")) {
            if (config.n_ccd == max_ccd_paths) fail("too many --ccd files", .{});
            config.ccd_paths[config.n_ccd] = needValue(args, &i, arg);
            config.n_ccd += 1;
        } else if (std.mem.eql(u8, arg, "--model")) {
            const v = needValue(args, &i, arg);
            if (std.mem.eql(u8, v, "all")) {
                config.model = 0;
            } else {
                config.model = std.fmt.parseInt(u32, v, 10) catch fail("invalid model '{s}'", .{v});
                if (config.model == 0) fail("model must be >= 1 or 'all'", .{});
            }
        } else if (std.mem.eql(u8, arg, "-o") or std.mem.eql(u8, arg, "--output")) {
            config.output = needValue(args, &i, arg);
        } else if (std.mem.eql(u8, arg, "--ligand")) {
            config.ligand = needValue(args, &i, arg);
        } else if (std.mem.eql(u8, arg, "--traj")) {
            config.traj = needValue(args, &i, arg);
        } else if (std.mem.eql(u8, arg, "--stride") or std.mem.eql(u8, arg, "--first") or std.mem.eql(u8, arg, "--last")) {
            const v = needValue(args, &i, arg);
            const n = std.fmt.parseInt(u32, v, 10) catch fail("invalid {s} '{s}'", .{ arg, v });
            if (n == 0) fail("{s} must be >= 1", .{arg});
            if (std.mem.eql(u8, arg, "--stride")) config.stride = n else if (std.mem.eql(u8, arg, "--first")) config.first_frame = n else config.last_frame = n;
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
    if (config.ligand != null and config.model == 0) fail("--ligand cannot be combined with --model all", .{});
    if (config.traj != null and (config.ligand != null or config.model == 0)) fail("--traj cannot be combined with --ligand or --model all", .{});
    if (config.last_frame) |l| if (l < config.first_frame) fail("--last must be >= --first", .{});
    if (config.ligand != null and !config.select1_set) config.select1 = "resname:" ++ zi.sdf.residue_name;
    zi.selection.validate(config.select1) catch fail("invalid selection '{s}'", .{config.select1});
    zi.selection.validate(config.select2) catch fail("invalid selection '{s}'", .{config.select2});
    return config;
}

/// Writes the selected table for one input, possibly over several frames
/// (models or poses). Call `begin`, `emit` per frame, then `finish`.
const Emitter = struct {
    allocator: std.mem.Allocator,
    config: *const Config,
    table: zi.output.Table,
    occupancy: zi.output.Occupancy = .{},
    frames: usize = 0,
    /// Suppress per-structure warnings (batch mode).
    quiet_override: bool = false,
    any1: bool = false,
    any2: bool = false,

    fn init(allocator: std.mem.Allocator, config: *const Config, writer: *std.Io.Writer) Emitter {
        return .{ .allocator = allocator, .config = config, .table = .{ .writer = writer, .encoding = config.encoding, .columns = config.format.columns() } };
    }

    fn deinit(self: *Emitter) void {
        self.occupancy.deinit(self.allocator);
    }

    fn begin(self: *Emitter, input: []const u8) !void {
        switch (self.config.encoding) {
            .tsv => try self.table.header(),
            .json => try zi.output.beginJson(self.table.writer, build_options.version, input, @tagName(self.config.format), self.table.columns),
        }
    }

    fn finish(self: *Emitter) !void {
        if (self.config.format == .occupancy) try self.occupancy.write(&self.table);
        if (self.config.encoding == .json) try zi.output.endJson(self.table.writer, self.table.rows);
    }

    fn emit(self: *Emitter, analysis: *zi.analysis.Analysis) !void {
        const config = self.config;
        if (!config.quiet and !self.quiet_override and self.frames == 0) for (analysis.untemplated) |name| {
            if (config.ligand != null and std.mem.eql(u8, name, zi.sdf.residue_name)) continue;
            std.debug.print("Warning: no CCD template for '{s}'; bonds and chemistry perceived from geometry\n", .{name});
        };
        self.frames += 1;
        if (config.format == .features) {
            return zi.output.writeFeatures(&self.table, &analysis.structure, &analysis.topo, &analysis.features);
        }
        for (analysis.structure.atoms.items) |a| {
            self.any1 = self.any1 or zi.selection.matches(a, config.select1);
            self.any2 = self.any2 or zi.selection.matches(a, config.select2);
        }
        var records = try analysis.detect(config.select1, config.select2, config.params, config.kinds);
        defer records.deinit(self.allocator);
        switch (config.format) {
            .residue => try zi.output.writeResidueFingerprint(self.allocator, &self.table, &analysis.structure, &analysis.topo, records.items),
            .occupancy => try self.occupancy.add(self.allocator, &analysis.structure, records.items),
            .interactions => try zi.output.writeInteractions(&self.table, &analysis.structure, records.items),
            .pocket => {
                var pocket_res = try analysis.extractPocket(config.select1, config.select2, config.pocket_radius, records.items);
                defer pocket_res.deinit(self.allocator);
                try zi.output.writePocket(&self.table, &analysis.structure, pocket_res.items);
            },
            .features => unreachable,
        }
    }
};

/// CCD files read and indexed once per process.
const CcdSet = struct {
    texts: [max_ccd_paths][]u8 = undefined,
    indexes: [max_ccd_paths]zi.ccd.Index = undefined,
    n: usize = 0,

    fn load(self: *CcdSet, allocator: std.mem.Allocator, paths: []const []const u8) !void {
        for (paths) |path| {
            self.texts[self.n] = try zi.gzip.readFile(allocator, path, 4 * 1024 * 1024 * 1024);
            self.indexes[self.n] = zi.ccd.Index.build(allocator, self.texts[self.n]) catch |err| {
                allocator.free(self.texts[self.n]);
                return err;
            };
            self.n += 1;
        }
    }

    fn deinit(self: *CcdSet, allocator: std.mem.Allocator) void {
        for (self.texts[0..self.n], self.indexes[0..self.n]) |t, *idx| {
            idx.deinit(allocator);
            allocator.free(t);
        }
    }

    fn slice(self: *const CcdSet) []const zi.ccd.Index {
        return self.indexes[0..self.n];
    }
};

/// Analyse one structure file and write its rows through `emitter`.
fn processFile(allocator: std.mem.Allocator, config: *const Config, ccd: *const CcdSet, input: []const u8, emitter: *Emitter) !void {
    const source = try zi.gzip.readFile(allocator, input, zi.gzip.default_max_size);
    defer allocator.free(source);
    const format = try zi.parser.detectFormat(input, source);
    const options = zi.analysis.Options{ .model = config.model, .strip_hydrogens = config.strip_hydrogens };

    if (config.ligand) |ligand_path| {
        var base = try zi.analysis.loadStructure(allocator, source, format, options);
        defer base.deinit(allocator);
        const sdf_text = try zi.gzip.readFile(allocator, ligand_path, zi.gzip.default_max_size);
        defer allocator.free(sdf_text);
        var poses = try zi.sdf.parse(allocator, sdf_text);
        defer poses.deinit();
        var dict = try zi.analysis.prepareDictionary(allocator, &base, ccd.slice());
        defer dict.deinit();
        for (poses.molecules, 1..) |*mol, pose| {
            try dict.map.put(dict.arena.allocator(), zi.sdf.residue_name, mol.component);
            const s = try zi.analysis.withMolecule(allocator, &base, mol, @intCast(pose), config.strip_hydrogens);
            var analysis = try zi.analysis.Analysis.init(allocator, s, &dict);
            defer analysis.deinit();
            try emitter.emit(&analysis);
        }
    } else if (config.traj) |traj_path| {
        // Hydrogens are stripped per frame, after coordinates are assigned,
        // so the topology keeps the trajectory's atom order.
        var topo_options = options;
        topo_options.strip_hydrogens = false;
        var base = try zi.analysis.loadStructure(allocator, source, format, topo_options);
        defer base.deinit(allocator);
        var dict = try zi.analysis.prepareDictionary(allocator, &base, ccd.slice());
        defer dict.deinit();
        const io = std.Io.Threaded.global_single_threaded.io();
        var reader = try zi.traj.Reader.open(io, allocator, traj_path);
        defer reader.deinit();
        if (reader.nAtoms() != base.atoms.items.len) {
            std.debug.print("Error: trajectory has {d} atoms but the topology has {d} (after altloc resolution)\n", .{ reader.nAtoms(), base.atoms.items.len });
            return error.TrajectoryAtomCountMismatch;
        }
        var frame_number: u32 = 0;
        while (try reader.next()) |frame| {
            frame_number += 1;
            if (frame_number < config.first_frame) continue;
            if (config.last_frame) |l| if (frame_number > l) break;
            if ((frame_number - config.first_frame) % config.stride != 0) continue;
            const s = try zi.analysis.withFrame(allocator, &base, frame.x, frame.y, frame.z, frame_number, config.strip_hydrogens);
            var analysis = try zi.analysis.Analysis.init(allocator, s, &dict);
            defer analysis.deinit();
            try emitter.emit(&analysis);
        }
    } else if (config.model == 0) {
        var all = try zi.analysis.loadStructure(allocator, source, format, options);
        defer all.deinit(allocator);
        var dict = try zi.analysis.prepareDictionary(allocator, &all, ccd.slice());
        defer dict.deinit();
        const models = try zi.analysis.splitModels(allocator, &all);
        defer allocator.free(models);
        var next: usize = 0;
        // Ownership of each model passes to its Analysis; free the rest on error.
        errdefer for (models[next..]) |*m| m.deinit(allocator);
        while (next < models.len) {
            const s = models[next];
            next += 1;
            var analysis = try zi.analysis.Analysis.init(allocator, s, &dict);
            defer analysis.deinit();
            try emitter.emit(&analysis);
        }
    } else {
        var analysis = try zi.analysis.fromSource(allocator, source, format, options, ccd.slice());
        defer analysis.deinit();
        try emitter.emit(&analysis);
    }
}

fn run(allocator: std.mem.Allocator, config: Config) !void {
    const io = std.Io.Threaded.global_single_threaded.io();
    var ccd = CcdSet{};
    defer ccd.deinit(allocator);
    try ccd.load(allocator, config.ccd_paths[0..config.n_ccd]);

    var buffer: [64 * 1024]u8 = undefined;
    var file: ?std.Io.File = null;
    defer if (file) |f| f.close(io);
    var writer = if (config.output) |path| blk: {
        file = try std.Io.Dir.cwd().createFile(io, path, .{});
        break :blk file.?.writer(io, &buffer);
    } else std.Io.File.stdout().writer(io, &buffer);
    var emitter = Emitter.init(allocator, &config, &writer.interface);
    defer emitter.deinit();
    try emitter.begin(config.input);
    try processFile(allocator, &config, &ccd, config.input, &emitter);
    try emitter.finish();
    try writer.interface.flush();
    if (!config.quiet and config.format != .features) {
        if (!emitter.any1) std.debug.print("Warning: --select1 '{s}' matched no atoms\n", .{config.select1});
        if (!emitter.any2) std.debug.print("Warning: --select2 '{s}' matched no atoms\n", .{config.select2});
    }
}

fn isStructureFile(name: []const u8) bool {
    const suffixes = [_][]const u8{ ".pdb", ".pdb.gz", ".ent", ".ent.gz", ".cif", ".cif.gz", ".mmcif", ".mmcif.gz", ".bcif", ".bcif.gz" };
    for (suffixes) |suffix| if (std.mem.endsWith(u8, name, suffix)) return true;
    return false;
}

const BatchOutcome = struct {
    ok: bool = false,
    out_name: []u8 = "",
    err_name: []const u8 = "",
};

fn processBatchItem(
    allocator: std.mem.Allocator,
    config: *const Config,
    ccd: *const CcdSet,
    out_dir_path: []const u8,
    name: []const u8,
    suffix: []const u8,
) BatchOutcome {
    var threaded: std.Io.Threaded = .init_single_threaded;
    const io = threaded.io();

    const in_path = std.fs.path.join(allocator, &.{ config.input, name }) catch |err|
        return .{ .ok = false, .err_name = @errorName(err) };
    defer allocator.free(in_path);

    const out_name = allocator.print("{s}.{s}", .{ name, suffix }) catch |err|
        return .{ .ok = false, .err_name = @errorName(err) };
    const out_path = std.fs.path.join(allocator, &.{ out_dir_path, out_name }) catch |err| {
        allocator.free(out_name);
        return .{ .ok = false, .err_name = @errorName(err) };
    };
    defer allocator.free(out_path);

    const out_file = std.Io.Dir.cwd().createFile(io, out_path, .{}) catch |err| {
        allocator.free(out_name);
        return .{ .ok = false, .err_name = @errorName(err) };
    };
    var buffer: [64 * 1024]u8 = undefined;
    var writer = out_file.writer(io, &buffer);
    var emitter = Emitter.init(allocator, config, &writer.interface);
    defer emitter.deinit();
    emitter.quiet_override = true;

    const result = blk: {
        emitter.begin(name) catch |err| break :blk err;
        processFile(allocator, config, ccd, in_path, &emitter) catch |err| break :blk err;
        break :blk emitter.finish();
    };
    const flushed = writer.interface.flush();
    out_file.close(io);

    if (result) |_| {
        if (flushed) |_| {
            return .{ .ok = true, .out_name = out_name };
        } else |err| {
            std.Io.Dir.cwd().deleteFile(io, out_path) catch {};
            allocator.free(out_name);
            return .{ .ok = false, .err_name = @errorName(err) };
        }
    } else |err| {
        std.Io.Dir.cwd().deleteFile(io, out_path) catch {};
        allocator.free(out_name);
        return .{ .ok = false, .err_name = @errorName(err) };
    }
}

/// Process every structure file in `config.input` (a directory), writing
/// `<name>.<table>.<tsv|json>` per file into `config.output` plus `manifest.tsv`.
/// Failures are recorded in the manifest and do not stop the batch.
/// Output files and `manifest.tsv` are byte-for-byte deterministic regardless of `--threads`.
fn runBatch(allocator: std.mem.Allocator, config: Config) !bool {
    const io = std.Io.Threaded.global_single_threaded.io();
    const out_dir_path = config.output orelse return error.MissingOutputDirectory;
    var ccd = CcdSet{};
    defer ccd.deinit(allocator);
    try ccd.load(allocator, config.ccd_paths[0..config.n_ccd]);

    var in_dir = try std.Io.Dir.cwd().openDir(io, config.input, .{ .iterate = true });
    defer in_dir.close(io);
    var names = std.ArrayListUnmanaged([]u8).empty;
    defer {
        for (names.items) |n| allocator.free(n);
        names.deinit(allocator);
    }
    var iterator = in_dir.iterate();
    while (try iterator.next(io)) |entry| {
        if (entry.kind != .file or entry.name.len == 0 or entry.name[0] == '.' or !isStructureFile(entry.name)) continue;
        try names.append(allocator, try allocator.dupe(u8, entry.name));
    }
    std.mem.sort([]u8, names.items, {}, struct {
        fn lt(_: void, a: []u8, b: []u8) bool {
            return std.mem.lessThan(u8, a, b);
        }
    }.lt);

    try std.Io.Dir.cwd().createDirPath(io, out_dir_path);

    const suffix = try allocator.print("{s}.{s}", .{ @tagName(config.format), @tagName(config.encoding) });
    defer allocator.free(suffix);

    const outcomes = try allocator.alloc(BatchOutcome, names.items.len);
    defer {
        for (outcomes) |o| {
            if (o.out_name.len > 0) allocator.free(o.out_name);
        }
        allocator.free(outcomes);
    }
    @memset(outcomes, .{});

    const n_items = names.items.len;
    const requested_threads: usize = if (config.threads == 0)
        (if (n_items >= 2) (std.Thread.getCpuCount() catch 1) else 1)
    else
        config.threads;
    const n_workers: usize = @max(@as(usize, 1), @min(requested_threads, @max(@as(usize, 1), n_items)));

    if (n_workers <= 1) {
        for (names.items, 0..) |name, k| {
            outcomes[k] = processBatchItem(allocator, &config, &ccd, out_dir_path, name, suffix);
            if (!config.quiet and (k + 1) % 100 == 0) std.debug.print("{d}/{d} structures\n", .{ k + 1, n_items });
        }
    } else {
        var next_idx = std.atomic.Value(usize).init(0);
        var done_count = std.atomic.Value(usize).init(0);
        const Shared = struct {
            allocator: std.mem.Allocator,
            config: *const Config,
            ccd: *const CcdSet,
            out_dir_path: []const u8,
            names: []const []u8,
            suffix: []const u8,
            outcomes: []BatchOutcome,
            next_idx: *std.atomic.Value(usize),
            done_count: *std.atomic.Value(usize),

            fn run(s: *const @This()) void {
                while (true) {
                    const idx = s.next_idx.fetchAdd(1, .monotonic);
                    if (idx >= s.names.len) break;
                    s.outcomes[idx] = processBatchItem(s.allocator, s.config, s.ccd, s.out_dir_path, s.names[idx], s.suffix);
                    const done = s.done_count.fetchAdd(1, .monotonic) + 1;
                    if (!s.config.quiet and done % 100 == 0) std.debug.print("{d}/{d} structures\n", .{ done, s.names.len });
                }
            }
        };
        const shared: Shared = .{
            .allocator = allocator,
            .config = &config,
            .ccd = &ccd,
            .out_dir_path = out_dir_path,
            .names = names.items,
            .suffix = suffix,
            .outcomes = outcomes,
            .next_idx = &next_idx,
            .done_count = &done_count,
        };
        const spawned = try allocator.alloc(std.Thread, n_workers - 1);
        defer allocator.free(spawned);
        var n_spawned: usize = 0;
        defer for (spawned[0..n_spawned]) |t| t.join();
        for (spawned) |*slot| {
            slot.* = std.Thread.spawn(.{}, Shared.run, .{&shared}) catch break;
            n_spawned += 1;
        }
        shared.run();
        for (spawned[0..n_spawned]) |t| t.join();
        n_spawned = 0;
    }

    var out_dir = try std.Io.Dir.cwd().openDir(io, out_dir_path, .{});
    defer out_dir.close(io);
    var manifest_buffer: [16 * 1024]u8 = undefined;
    const manifest_file = try out_dir.createFile(io, "manifest.tsv", .{});
    defer manifest_file.close(io);
    var manifest = manifest_file.writer(io, &manifest_buffer);
    try manifest.interface.writeAll("input\toutput\tstatus\terror\n");

    var failed: usize = 0;
    for (names.items, outcomes) |name, o| {
        if (o.ok) {
            try manifest.interface.print("{s}\t{s}\tok\t.\n", .{ name, o.out_name });
        } else {
            failed += 1;
            try manifest.interface.print("{s}\t.\tfailed\t{s}\n", .{ name, o.err_name });
        }
    }
    try manifest.interface.flush();
    if (!config.quiet) std.debug.print("Batch: {d} structures, {d} failed\n", .{ names.items.len, failed });
    return failed == 0;
}

pub fn main(init: std.process.Init) void {
    const args = init.minimal.args.toSlice(init.arena.allocator()) catch {
        std.debug.print("Error: cannot read arguments\n", .{});
        std.process.exit(2);
    };
    const batch = args.len > 1 and std.mem.eql(u8, args[1], "batch");
    const config = parseArgs(if (batch) args[1..] else args, init.environ_map.get("ZINTERFACE_CCD")) orelse return;
    if (batch) {
        const ok = runBatch(init.gpa, config) catch |err| {
            std.debug.print("Error: batch {s}: {s}\n", .{ config.input, @errorName(err) });
            std.process.exit(1);
        };
        if (!ok) std.process.exit(1);
        return;
    }
    run(init.gpa, config) catch |err| {
        std.debug.print("Error: {s}: {s}\n", .{ config.input, @errorName(err) });
        std.process.exit(1);
    };
}
