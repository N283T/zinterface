const std = @import("std");
const zbiokit_bcif = @import("zbiokit_bcif");
const bcif_col = zbiokit_bcif.column;
const model = @import("model.zig");

pub const InputFormat = enum { pdb, mmcif, bcif };

pub const Profile = struct {
    raw_parse_ns: u64 = 0,
    altloc_ns: u64 = 0,
    residue_assignment_ns: u64 = 0,
};

pub fn detectFormat(path: []const u8, source: []const u8) !InputFormat {
    if (std.mem.endsWith(u8, path, ".pdb") or std.mem.endsWith(u8, path, ".ent") or std.mem.endsWith(u8, path, ".pdb.gz") or std.mem.endsWith(u8, path, ".ent.gz")) return .pdb;
    if (std.mem.endsWith(u8, path, ".bcif") or std.mem.endsWith(u8, path, ".bcif.gz")) return .bcif;
    if (std.mem.endsWith(u8, path, ".cif") or std.mem.endsWith(u8, path, ".mmcif") or std.mem.endsWith(u8, path, ".cif.gz") or std.mem.endsWith(u8, path, ".mmcif.gz")) return .mmcif;
    if (bcif_col.looksLike(source)) return .bcif;
    const trimmed = std.mem.trimStart(u8, source, " \t\r\n");
    if (std.mem.startsWith(u8, trimmed, "data_") or std.mem.indexOf(u8, trimmed, "_atom_site.") != null) return .mmcif;
    if (std.mem.startsWith(u8, trimmed, "ATOM  ") or std.mem.startsWith(u8, trimmed, "HETATM") or std.mem.indexOf(u8, trimmed, "\nATOM  ") != null or std.mem.indexOf(u8, trimmed, "\nHETATM") != null) return .pdb;
    return error.UnknownInputFormat;
}

/// Parse one model (`wanted_model` >= 1) or, with `wanted_model == 0`, every
/// model; residue identity always includes the model number.
pub fn parse(allocator: std.mem.Allocator, source: []const u8, format: InputFormat, wanted_model: u32) !model.Structure {
    return parseImpl(allocator, source, format, wanted_model, null);
}

pub fn parseProfiled(allocator: std.mem.Allocator, source: []const u8, format: InputFormat, wanted_model: u32, profile: *Profile) !model.Structure {
    profile.* = .{};
    return parseImpl(allocator, source, format, wanted_model, profile);
}

fn parseImpl(allocator: std.mem.Allocator, source: []const u8, format: InputFormat, wanted_model: u32, profile: ?*Profile) !model.Structure {
    const io = std.Io.Threaded.global_single_threaded.io();
    var stage_start: std.Io.Timestamp = undefined;
    if (profile != null) stage_start = std.Io.Timestamp.now(io, .awake);
    var structure = switch (format) {
        .pdb => try parsePdb(allocator, source, wanted_model),
        .mmcif => try parseMmcif(allocator, source, wanted_model),
        .bcif => try parseBcif(allocator, source, wanted_model),
    };
    errdefer structure.deinit(allocator);
    if (structure.atoms.items.len == 0) return error.NoAtomsForModel;
    if (profile) |p| {
        p.raw_parse_ns = elapsedNs(stage_start, io);
        stage_start = std.Io.Timestamp.now(io, .awake);
    }
    // Assign the exact model/chain/sequence/insertion identity first so
    // conformer resolution can use compact residue-index keys.
    try assignResidues(allocator, &structure);
    if (profile) |p| {
        p.residue_assignment_ns = elapsedNs(stage_start, io);
        stage_start = std.Io.Timestamp.now(io, .awake);
    }
    try resolveAltlocs(allocator, &structure);
    if (profile) |p| p.altloc_ns = elapsedNs(stage_start, io);
    return structure;
}

fn elapsedNs(start: std.Io.Timestamp, io: std.Io) u64 {
    return @intCast(start.untilNow(io, .awake).nanoseconds);
}

fn field(line: []const u8, start: usize, end: usize) []const u8 {
    if (line.len <= start) return "";
    return std.mem.trim(u8, line[start..@min(end, line.len)], " ");
}

fn parseHybrid36(text: []const u8) !i64 {
    const trimmed = std.mem.trim(u8, text, " ");
    if (trimmed.len == 0) return error.InvalidHybrid36;
    if (trimmed[0] == '-' or std.ascii.isDigit(trimmed[0])) return std.fmt.parseInt(i64, trimmed, 10);
    const width: u32 = @intCast(text.len);
    var base_value: i64 = 0;
    const lowercase = std.ascii.isLower(trimmed[0]);
    for (trimmed) |character| {
        const digit: i64 = if (std.ascii.isDigit(character))
            character - '0'
        else if (std.ascii.isUpper(character))
            character - 'A' + 10
        else if (std.ascii.isLower(character))
            character - 'a' + 10
        else
            return error.InvalidHybrid36;
        base_value = base_value * 36 + digit;
    }
    const block: i64 = std.math.pow(i64, 36, width - 1);
    const decimal_limit: i64 = std.math.pow(i64, 10, width);
    return if (lowercase)
        base_value + 16 * block + decimal_limit
    else
        base_value - 10 * block + decimal_limit;
}

fn parsePdb(allocator: std.mem.Allocator, source: []const u8, wanted_model: u32) !model.Structure {
    var result = model.Structure{};
    errdefer result.deinit(allocator);
    var current_model: u32 = 1;
    var segment: u32 = 0;
    var has_models = false;
    var in_model = true;
    var lines = std.mem.splitScalar(u8, source, '\n');
    while (lines.next()) |raw| {
        const line = std.mem.trimEnd(u8, raw, "\r");
        if (std.mem.startsWith(u8, line, "MODEL ")) {
            has_models = true;
            in_model = true;
            current_model = try std.fmt.parseInt(u32, std.mem.trim(u8, field(line, 10, 14), " "), 10);
            segment = 0;
            continue;
        }
        if (std.mem.startsWith(u8, line, "ENDMDL")) {
            in_model = false;
            continue;
        }
        if (std.mem.startsWith(u8, line, "TER   ")) {
            segment += 1;
            continue;
        }
        const is_atom = std.mem.startsWith(u8, line, "ATOM  ");
        const is_het = std.mem.startsWith(u8, line, "HETATM");
        if ((!is_atom and !is_het) or (has_models and !in_model) or (wanted_model != 0 and current_model != wanted_model) or line.len < 54) continue;
        const raw_name = line[12..16];
        const name = try model.Field.init(field(line, 12, 16));
        const element_text = field(line, 76, 78);
        const chain_text = field(line, 21, 22);
        var internal_buffer: [32]u8 = undefined;
        const internal_text = try std.fmt.bufPrint(&internal_buffer, "{s}#{d}", .{ chain_text, segment });
        const x = try std.fmt.parseFloat(f64, field(line, 30, 38));
        const y = try std.fmt.parseFloat(f64, field(line, 38, 46));
        const z = try std.fmt.parseFloat(f64, field(line, 46, 54));
        if (!std.math.isFinite(x) or !std.math.isFinite(y) or !std.math.isFinite(z)) return error.NonFiniteCoordinate;
        const occupancy = if (field(line, 54, 60).len == 0) 1.0 else try std.fmt.parseFloat(f64, field(line, 54, 60));
        if (!std.math.isFinite(occupancy) or occupancy < 0) return error.InvalidOccupancy;
        const parsed_serial = try parseHybrid36(line[6..11]);
        if (parsed_serial < 0 or parsed_serial > std.math.maxInt(u32)) return error.InvalidAtomSerial;
        const parsed_residue = try parseHybrid36(line[22..26]);
        if (parsed_residue < std.math.minInt(i32) or parsed_residue > std.math.maxInt(i32)) return error.InvalidResidueSequence;
        try result.atoms.append(allocator, .{
            .serial = @intCast(parsed_serial),
            .model = current_model,
            .record = if (is_atom) .atom else .hetatm,
            .name = name,
            .altloc = try model.Field.init(field(line, 16, 17)),
            .residue_name = try model.Field.init(field(line, 17, 20)),
            .chain = try model.Field.init(chain_text),
            .internal_chain = try model.Field.init(internal_text),
            .residue_seq = @intCast(parsed_residue),
            .insertion = try model.Field.init(field(line, 26, 27)),
            .element = if (element_text.len > 0) try model.Field.init(element_text) else try model.inferPdbElement(raw_name, is_het),
            .x = x,
            .y = y,
            .z = z,
            .occupancy = occupancy,
        });
    }
    return result;
}

const Tokenizer = @import("cif.zig").Tokenizer;

fn atomSiteLoopHint(source: []const u8) usize {
    const atom_site = std.mem.indexOf(u8, source, "_atom_site.") orelse return 0;
    var prefix = source[0..atom_site];
    while (std.mem.lastIndexOf(u8, prefix, "loop_")) |loop_start| {
        const before_ok = loop_start == 0 or std.ascii.isWhitespace(source[loop_start - 1]);
        const loop_end = loop_start + "loop_".len;
        const after_ok = loop_end == source.len or std.ascii.isWhitespace(source[loop_end]);
        if (before_ok and after_ok) return loop_start;
        prefix = prefix[0..loop_start];
    }
    return 0;
}

fn findColumn(tags: []const []const u8, names: []const []const u8) ?usize {
    for (names) |name| for (tags, 0..) |tag, i| if (std.ascii.eqlIgnoreCase(tag, name)) return i;
    return null;
}

fn value(row: []const []const u8, col: ?usize, fallback: []const u8) []const u8 {
    return if (col) |i| if (i < row.len) row[i] else fallback else fallback;
}

fn preferredValue(row: []const []const u8, preferred: ?usize, fallback_col: ?usize, default: []const u8) []const u8 {
    const preferred_value = value(row, preferred, "");
    if (preferred_value.len != 0 and !std.mem.eql(u8, preferred_value, ".") and !std.mem.eql(u8, preferred_value, "?")) return preferred_value;
    return value(row, fallback_col, default);
}

fn parseMmcif(allocator: std.mem.Allocator, source: []const u8, wanted_model: u32) !model.Structure {
    var result = model.Structure{};
    errdefer result.deinit(allocator);
    // Most deposited mmCIF files contain substantial metadata before the
    // atom-site loop. Start at the nearest lexical loop hint when the standard
    // spelling is present; the normal token parser still validates the loop,
    // and position zero remains the grammar-complete fallback.
    var tok = Tokenizer{ .source = source, .pos = atomSiteLoopHint(source) };
    while (tok.next()) |token| {
        if (!std.ascii.eqlIgnoreCase(token, "loop_")) continue;
        var tags = std.ArrayListUnmanaged([]const u8).empty;
        defer tags.deinit(allocator);
        var first_value: ?[]const u8 = null;
        while (tok.next()) |item| {
            if (std.mem.startsWith(u8, item, "_")) try tags.append(allocator, item) else {
                first_value = item;
                break;
            }
        }
        if (tags.items.len == 0 or !std.mem.startsWith(u8, tags.items[0], "_atom_site.")) continue;
        const group_c = findColumn(tags.items, &.{"_atom_site.group_PDB"});
        const id_c = findColumn(tags.items, &.{"_atom_site.id"});
        const elem_c = findColumn(tags.items, &.{"_atom_site.type_symbol"});
        const auth_name_c = findColumn(tags.items, &.{"_atom_site.auth_atom_id"});
        const label_name_c = findColumn(tags.items, &.{"_atom_site.label_atom_id"});
        const alt_c = findColumn(tags.items, &.{"_atom_site.label_alt_id"});
        const auth_resn_c = findColumn(tags.items, &.{"_atom_site.auth_comp_id"});
        const label_resn_c = findColumn(tags.items, &.{"_atom_site.label_comp_id"});
        const auth_chain_c = findColumn(tags.items, &.{"_atom_site.auth_asym_id"});
        const label_chain_c = findColumn(tags.items, &.{"_atom_site.label_asym_id"});
        const auth_seq_c = findColumn(tags.items, &.{"_atom_site.auth_seq_id"});
        const label_seq_c = findColumn(tags.items, &.{"_atom_site.label_seq_id"});
        const ins_c = findColumn(tags.items, &.{"_atom_site.pdbx_PDB_ins_code"});
        const x_c = findColumn(tags.items, &.{"_atom_site.Cartn_x"});
        const y_c = findColumn(tags.items, &.{"_atom_site.Cartn_y"});
        const z_c = findColumn(tags.items, &.{"_atom_site.Cartn_z"});
        const occ_c = findColumn(tags.items, &.{"_atom_site.occupancy"});
        const model_c = findColumn(tags.items, &.{"_atom_site.pdbx_PDB_model_num"});
        if ((auth_name_c == null and label_name_c == null) or (auth_resn_c == null and label_resn_c == null) or
            (auth_chain_c == null and label_chain_c == null) or (auth_seq_c == null and label_seq_c == null) or
            x_c == null or y_c == null or z_c == null) return error.MissingAtomSiteColumn;

        const row = try allocator.alloc([]const u8, tags.items.len);
        defer allocator.free(row);
        var row_len: usize = 0;
        var item = first_value;
        while (item) |v| {
            if (std.mem.startsWith(u8, v, "_") or std.ascii.eqlIgnoreCase(v, "loop_") or std.ascii.eqlIgnoreCase(v, "stop_") or std.mem.startsWith(u8, v, "data_")) break;
            row[row_len] = v;
            row_len += 1;
            if (row_len == tags.items.len) {
                const row_model = try std.fmt.parseInt(u32, value(row, model_c, "1"), 10);
                if (wanted_model == 0 or row_model == wanted_model) {
                    const atom_name = try model.Field.init(preferredValue(row, auth_name_c, label_name_c, ""));
                    const group = value(row, group_c, "ATOM");
                    const is_atom_group = std.ascii.eqlIgnoreCase(group, "ATOM");
                    if (!is_atom_group and !std.ascii.eqlIgnoreCase(group, "HETATM")) return error.InvalidAtomSiteGroup;
                    const label_chain = preferredValue(row, label_chain_c, auth_chain_c, "");
                    const x = try std.fmt.parseFloat(f64, value(row, x_c, ""));
                    const y = try std.fmt.parseFloat(f64, value(row, y_c, ""));
                    const z = try std.fmt.parseFloat(f64, value(row, z_c, ""));
                    if (!std.math.isFinite(x) or !std.math.isFinite(y) or !std.math.isFinite(z)) return error.NonFiniteCoordinate;
                    const occupancy_text = value(row, occ_c, "1");
                    const occupancy = if (std.mem.eql(u8, occupancy_text, ".") or std.mem.eql(u8, occupancy_text, "?")) 1.0 else try std.fmt.parseFloat(f64, occupancy_text);
                    if (!std.math.isFinite(occupancy) or occupancy < 0) return error.InvalidOccupancy;
                    try result.atoms.append(allocator, .{
                        .serial = std.fmt.parseInt(u32, value(row, id_c, "0"), 10) catch @intCast(result.atoms.items.len + 1),
                        .model = row_model,
                        .record = if (is_atom_group) .atom else .hetatm,
                        .name = atom_name,
                        .altloc = try model.Field.init(value(row, alt_c, "")),
                        .residue_name = try model.Field.init(preferredValue(row, auth_resn_c, label_resn_c, "")),
                        .chain = try model.Field.init(preferredValue(row, auth_chain_c, label_chain_c, "")),
                        .internal_chain = try model.Field.init(label_chain),
                        .residue_seq = try std.fmt.parseInt(i32, preferredValue(row, auth_seq_c, label_seq_c, ""), 10),
                        .insertion = try model.Field.init(value(row, ins_c, "")),
                        .element = if (elem_c != null) try model.Field.init(value(row, elem_c, "")) else try model.inferElement(atom_name.slice()),
                        .x = x,
                        .y = y,
                        .z = z,
                        .occupancy = occupancy,
                    });
                }
                row_len = 0;
            }
            item = tok.next();
        }
        if (row_len != 0) return error.IncompleteAtomSiteRow;
        return result;
    }
    return error.NoAtomSiteLoop;
}

fn bcifColumnPresent(col: bcif_col.Column) bool {
    return col.data != .bytes;
}

fn bcifPreferredStr(primary: *const bcif_col.Column, fallback: *const bcif_col.Column, row: usize, default: []const u8) ![]const u8 {
    if (try primary.str(row)) |v| {
        if (v.len != 0 and !std.mem.eql(u8, v, ".") and !std.mem.eql(u8, v, "?")) return v;
    }
    if (try fallback.str(row)) |v| {
        if (v.len != 0 and !std.mem.eql(u8, v, ".") and !std.mem.eql(u8, v, "?")) return v;
    }
    return default;
}

fn parseBcif(allocator: std.mem.Allocator, source: []const u8, wanted_model: u32) !model.Structure {
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const scratch = arena.allocator();

    const container = try bcif_col.Container.open(scratch, allocator, source);
    const block = container.firstBlock();
    const cat = (try block.category("atom_site")) orelse return error.NoAtomSiteLoop;

    const group_c = try cat.column("group_PDB");
    const id_c = try cat.column("id");
    const elem_c = try cat.column("type_symbol");
    const auth_name_c = try cat.column("auth_atom_id");
    const label_name_c = try cat.column("label_atom_id");
    const alt_c = try cat.column("label_alt_id");
    const auth_resn_c = try cat.column("auth_comp_id");
    const label_resn_c = try cat.column("label_comp_id");
    const auth_chain_c = try cat.column("auth_asym_id");
    const label_chain_c = try cat.column("label_asym_id");
    const auth_seq_c = try cat.column("auth_seq_id");
    const label_seq_c = try cat.column("label_seq_id");
    const ins_c = try cat.column("pdbx_PDB_ins_code");
    const x_c = try cat.column("Cartn_x");
    const y_c = try cat.column("Cartn_y");
    const z_c = try cat.column("Cartn_z");
    const occ_c = try cat.column("occupancy");
    const model_c = try cat.column("pdbx_PDB_model_num");

    if ((!bcifColumnPresent(auth_name_c) and !bcifColumnPresent(label_name_c)) or
        (!bcifColumnPresent(auth_resn_c) and !bcifColumnPresent(label_resn_c)) or
        (!bcifColumnPresent(auth_chain_c) and !bcifColumnPresent(label_chain_c)) or
        (!bcifColumnPresent(auth_seq_c) and !bcifColumnPresent(label_seq_c)) or
        !bcifColumnPresent(x_c) or !bcifColumnPresent(y_c) or !bcifColumnPresent(z_c))
        return error.MissingAtomSiteColumn;

    var result = model.Structure{};
    errdefer result.deinit(allocator);
    const has_elem = bcifColumnPresent(elem_c);

    for (0..cat.rows) |row| {
        const row_model_i = model_c.int(row) orelse 1;
        if (row_model_i < 0) return error.InvalidModelNumber;
        const row_model: u32 = @intCast(row_model_i);
        if (wanted_model != 0 and row_model != wanted_model) continue;

        const atom_name = try model.Field.init(try bcifPreferredStr(&auth_name_c, &label_name_c, row, ""));
        const group = (try group_c.str(row)) orelse "ATOM";
        const is_atom_group = std.ascii.eqlIgnoreCase(group, "ATOM");
        if (!is_atom_group and !std.ascii.eqlIgnoreCase(group, "HETATM")) return error.InvalidAtomSiteGroup;

        const x = x_c.float64(row) orelse return error.NonFiniteCoordinate;
        const y = y_c.float64(row) orelse return error.NonFiniteCoordinate;
        const z = z_c.float64(row) orelse return error.NonFiniteCoordinate;
        if (!std.math.isFinite(x) or !std.math.isFinite(y) or !std.math.isFinite(z)) return error.NonFiniteCoordinate;

        const occupancy = occ_c.float64(row) orelse 1.0;
        if (!std.math.isFinite(occupancy) or occupancy < 0) return error.InvalidOccupancy;

        const seq = auth_seq_c.int(row) orelse label_seq_c.int(row) orelse return error.InvalidResidueSequence;
        const serial: u32 = if (id_c.int(row)) |v|
            (if (v >= 0) @intCast(v) else @intCast(result.atoms.items.len + 1))
        else
            @intCast(result.atoms.items.len + 1);

        const label_chain = try bcifPreferredStr(&label_chain_c, &auth_chain_c, row, "");
        const alt_text = (try alt_c.str(row)) orelse "";
        const ins_text = (try ins_c.str(row)) orelse "";
        const elem_field = if (has_elem)
            try model.Field.init((try elem_c.str(row)) orelse "")
        else
            try model.inferElement(atom_name.slice());

        try result.atoms.append(allocator, .{
            .serial = serial,
            .model = row_model,
            .record = if (is_atom_group) .atom else .hetatm,
            .name = atom_name,
            .altloc = try model.Field.init(if (std.mem.eql(u8, alt_text, ".") or std.mem.eql(u8, alt_text, "?")) "" else alt_text),
            .residue_name = try model.Field.init(try bcifPreferredStr(&auth_resn_c, &label_resn_c, row, "")),
            .chain = try model.Field.init(try bcifPreferredStr(&auth_chain_c, &label_chain_c, row, "")),
            .internal_chain = try model.Field.init(label_chain),
            .residue_seq = seq,
            .insertion = try model.Field.init(if (std.mem.eql(u8, ins_text, ".") or std.mem.eql(u8, ins_text, "?")) "" else ins_text),
            .element = elem_field,
            .x = x,
            .y = y,
            .z = z,
            .occupancy = occupancy,
        });
    }
    return result;
}

fn altBetter(candidate: model.Atom, incumbent: model.Atom) bool {
    const ca = candidate.altloc.slice();
    const ia = incumbent.altloc.slice();
    if (ca.len == 0 and ia.len != 0) return true;
    if (ca.len != 0 and ia.len == 0) return false;
    if (candidate.occupancy != incumbent.occupancy) return candidate.occupancy > incumbent.occupancy;
    if (ca.len == 0) return false;
    if (std.mem.eql(u8, ca, "A") or std.mem.eql(u8, ia, "A")) return std.mem.eql(u8, ca, "A");
    return std.mem.lessThan(u8, ca, ia);
}

const AtomSiteKey = struct {
    residue_index: u32,
    name: model.Field,
};

const ResidueKey = struct {
    model_num: u32,
    internal_chain: model.Field,
    seq: i32,
    insertion: model.Field,
};

const ConformerKey = struct { residue_index: u32, label: model.Field };
const ConformerChoice = struct { label: model.Field, score: f64 };

fn residueKey(atom: model.Atom) ResidueKey {
    return .{ .model_num = atom.model, .internal_chain = model.Atom.internalId(atom), .seq = atom.residue_seq, .insertion = atom.insertion };
}

fn labelPreferred(candidate: model.Field, incumbent: model.Field) bool {
    const c = candidate.slice();
    const i = incumbent.slice();
    if (std.mem.eql(u8, c, "A") or std.mem.eql(u8, i, "A")) return std.mem.eql(u8, c, "A");
    return std.mem.lessThan(u8, c, i);
}

fn atomSiteKey(atom: model.Atom) AtomSiteKey {
    return .{
        .residue_index = atom.residue_index,
        .name = atom.name,
    };
}

fn resolveBlankSites(allocator: std.mem.Allocator, structure: *model.Structure) !void {
    var selected_sites = std.AutoHashMapUnmanaged(AtomSiteKey, usize).empty;
    defer selected_sites.deinit(allocator);
    var write: usize = 0;
    for (structure.atoms.items) |atom| {
        const key = atomSiteKey(atom);
        if (selected_sites.get(key)) |idx| {
            if (altBetter(atom, structure.atoms.items[idx])) structure.atoms.items[idx] = atom;
        } else {
            try selected_sites.put(allocator, key, write);
            structure.atoms.items[write] = atom;
            write += 1;
        }
    }
    structure.atoms.items.len = write;
}

fn resolveAltlocs(allocator: std.mem.Allocator, structure: *model.Structure) !void {
    var has_altloc = false;
    for (structure.atoms.items) |atom| {
        if (atom.altloc.len != 0) {
            has_altloc = true;
            break;
        }
    }
    if (!has_altloc) return resolveBlankSites(allocator, structure);

    // Choose one coherent non-blank conformer label per residue position using
    // summed occupancy evidence. Blank atoms are shared by every conformer.
    var scores = std.AutoHashMapUnmanaged(ConformerKey, f64).empty;
    defer scores.deinit(allocator);
    for (structure.atoms.items) |atom| {
        if (atom.altloc.len == 0) continue;
        const entry = try scores.getOrPut(allocator, .{ .residue_index = atom.residue_index, .label = atom.altloc });
        if (!entry.found_existing) entry.value_ptr.* = 0;
        entry.value_ptr.* += atom.occupancy;
    }
    var choices = std.AutoHashMapUnmanaged(u32, ConformerChoice).empty;
    defer choices.deinit(allocator);
    var score_iterator = scores.iterator();
    while (score_iterator.next()) |entry| {
        const choice = try choices.getOrPut(allocator, entry.key_ptr.residue_index);
        if (!choice.found_existing or entry.value_ptr.* > choice.value_ptr.score or
            (entry.value_ptr.* == choice.value_ptr.score and labelPreferred(entry.key_ptr.label, choice.value_ptr.label)))
            choice.value_ptr.* = .{ .label = entry.key_ptr.label, .score = entry.value_ptr.* };
    }

    const OrderedAtom = struct { atom: model.Atom, selected: bool };
    var ordered = std.ArrayListUnmanaged(OrderedAtom).empty;
    defer ordered.deinit(allocator);
    var selected_sites = std.AutoHashMapUnmanaged(AtomSiteKey, usize).empty;
    defer selected_sites.deinit(allocator);
    for (structure.atoms.items) |atom| {
        const key = atomSiteKey(atom);
        const entry = try selected_sites.getOrPut(allocator, key);
        if (!entry.found_existing) {
            entry.value_ptr.* = ordered.items.len;
            try ordered.append(allocator, .{ .atom = atom, .selected = false });
        }
        const selected = if (atom.altloc.len != 0) selected: {
            const choice = choices.get(atom.residue_index) orelse continue;
            break :selected model.Field.eql(atom.altloc, choice.label);
        } else true;
        if (!selected) continue;
        const chosen = &ordered.items[entry.value_ptr.*];
        if (!chosen.selected or altBetter(atom, chosen.atom)) chosen.atom = atom;
        chosen.selected = true;
    }
    var chosen = std.ArrayListUnmanaged(model.Atom).empty;
    errdefer chosen.deinit(allocator);
    try chosen.ensureTotalCapacity(allocator, ordered.items.len);
    for (ordered.items) |entry| {
        if (entry.selected) chosen.appendAssumeCapacity(entry.atom);
    }
    structure.atoms.deinit(allocator);
    structure.atoms = chosen;
}

fn assignResidues(allocator: std.mem.Allocator, structure: *model.Structure) !void {
    var residues = std.AutoHashMapUnmanaged(ResidueKey, u32).empty;
    defer residues.deinit(allocator);
    for (structure.atoms.items) |*atom| {
        const key = residueKey(atom.*);
        const entry = try residues.getOrPut(allocator, key);
        if (!entry.found_existing) entry.value_ptr.* = @intCast(residues.count() - 1);
        atom.residue_index = entry.value_ptr.*;
    }
}

test "PDB model and occupancy altloc selection" {
    const source =
        "MODEL        1\n" ++
        "ATOM      1  CA AALA A   1       0.000   0.000   0.000  0.40 10.00           C  \n" ++
        "ATOM      2  CA BALA A   1       1.000   0.000   0.000  0.60 10.00           C  \n" ++
        "ENDMDL\nMODEL        2\n" ++
        "ATOM      3  CA  ALA A   1       9.000   0.000   0.000  1.00 10.00           C  \nENDMDL\n";
    var s = try parse(std.testing.allocator, source, .pdb, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 1), s.atoms.items.len);
    try std.testing.expectApproxEqAbs(@as(f64, 1), s.atoms.items[0].x, 1e-9);
    var second = try parse(std.testing.allocator, source, .pdb, 2);
    defer second.deinit(std.testing.allocator);
    try std.testing.expectApproxEqAbs(@as(f64, 9), second.atoms.items[0].x, 1e-9);
}

test "non-contiguous alternate records resolve to their first site position" {
    const source =
        "ATOM      1  CA AALA A   1       0.000   0.000   0.000  0.40 10.00           C  \n" ++
        "ATOM      2  CA  GLY A   2       5.000   0.000   0.000  1.00 10.00           C  \n" ++
        "ATOM      3  CA BALA A   1       1.000   0.000   0.000  0.60 10.00           C  \n";
    var s = try parse(std.testing.allocator, source, .pdb, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 2), s.atoms.items.len);
    try std.testing.expectApproxEqAbs(@as(f64, 1), s.atoms.items[0].x, 1e-9);
    try std.testing.expectEqualStrings("B", s.atoms.items[0].altloc.slice());
}

test "alternate selection is residue-coherent rather than per-atom chimera" {
    const source =
        "ATOM      1  N  AALA A   1       1.000   0.000   0.000  0.40 10.00           N  \n" ++
        "ATOM      2  N  BALA A   1       2.000   0.000   0.000  0.60 10.00           N  \n" ++
        "ATOM      3  CB AALA A   1       3.000   0.000   0.000  0.90 10.00           C  \n" ++
        "ATOM      4  CB BALA A   1       4.000   0.000   0.000  0.10 10.00           C  \n";
    var s = try parse(std.testing.allocator, source, .pdb, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 2), s.atoms.items.len);
    try std.testing.expectEqualStrings("A", s.atoms.items[0].altloc.slice());
    try std.testing.expectEqualStrings("A", s.atoms.items[1].altloc.slice());
    try std.testing.expectApproxEqAbs(@as(f64, 1), s.atoms.items[0].x, 1e-9);
}

test "duplicate blank atom sites keep highest occupancy" {
    const source =
        "ATOM      1  CA  ALA A   1       1.000   0.000   0.000  0.60 10.00           C  \n" ++
        "ATOM      2  CA  ALA A   1       0.000   0.000   0.000  0.40 10.00           C  \n";
    var s = try parse(std.testing.allocator, source, .pdb, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 1), s.atoms.items.len);
    try std.testing.expectApproxEqAbs(@as(f64, 1), s.atoms.items[0].x, 1e-9);
}

test "TER separates repeated blank-chain residue identifiers" {
    const source =
        "ATOM      1  CA  ALA     1       0.000   0.000   0.000  1.00 10.00           C  \n" ++
        "TER       2      ALA     1                                                      \n" ++
        "ATOM      3  CA  GLY     1       3.000   0.000   0.000  1.00 10.00           C  \n";
    var s = try parse(std.testing.allocator, source, .pdb, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 2), s.atoms.items.len);
    try std.testing.expect(s.atoms.items[0].residue_index != s.atoms.items[1].residue_index);
}

test "mmCIF prefers author identifiers and keeps insertion codes distinct" {
    const source =
        "data_test\nloop_\n" ++
        "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n" ++
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n" ++
        "_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n" ++
        "_atom_site.auth_atom_id\n_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n" ++
        "ATOM 1 C CA ALA X 1 A 0 0 0 CA ALA A 10\n" ++
        "ATOM 2 C CA GLY X 2 B 2 0 0 CA GLY A 10\n#\n";
    var s = try parse(std.testing.allocator, source, .mmcif, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 2), s.atoms.items.len);
    try std.testing.expectEqualStrings("A", s.atoms.items[0].chain.slice());
    try std.testing.expectEqual(@as(i32, 10), s.atoms.items[0].residue_seq);
    try std.testing.expect(s.atoms.items[0].residue_index != s.atoms.items[1].residue_index);
}

test "mmCIF falls back from null author identifiers row by row" {
    const source =
        "data_test\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n" ++
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n" ++
        "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n" ++
        "_atom_site.auth_atom_id\n_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n" ++
        "HETATM 1 O O HOH W 7 0 0 0 ? ? ? ?\n#\n";
    var s = try parse(std.testing.allocator, source, .mmcif, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqualStrings("W", s.atoms.items[0].chain.slice());
    try std.testing.expectEqual(@as(i32, 7), s.atoms.items[0].residue_seq);
    try std.testing.expectEqualStrings("HOH", s.atoms.items[0].residue_name.slice());
}

test "mmCIF atom loop hint preserves quoted tokens after unrelated metadata loops" {
    const source =
        "data_test\nloop_\n_demo.id\n_demo.text\n1 'metadata value'\n#\n" ++
        "loop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n" ++
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n" ++
        "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n" ++
        "ATOM 1 C 'CA' ALA A 1 1.25 -2.5 3.75\n#\n";
    var s = try parse(std.testing.allocator, source, .mmcif, 1);
    defer s.deinit(std.testing.allocator);
    try std.testing.expectEqual(@as(usize, 1), s.atoms.items.len);
    try std.testing.expectEqualStrings("CA", s.atoms.items[0].name.slice());
    try std.testing.expectApproxEqAbs(@as(f64, -2.5), s.atoms.items[0].y, 1e-12);
}

test "mmCIF rejects malformed atom-site values" {
    const prefix =
        "data_test\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n" ++
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n" ++
        "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n";
    try std.testing.expectError(error.NonFiniteCoordinate, parse(std.testing.allocator, prefix ++ "ATOM 1 C CA ALA A 1 nan 0 0 1\n#\n", .mmcif, 1));
    try std.testing.expectError(error.InvalidOccupancy, parse(std.testing.allocator, prefix ++ "ATOM 1 C CA ALA A 1 0 0 0 -0.1\n#\n", .mmcif, 1));
    try std.testing.expectError(error.IncompleteAtomSiteRow, parse(std.testing.allocator, prefix ++ "ATOM 1 C CA ALA A 1 0 0\n#\n", .mmcif, 1));
    try std.testing.expectError(error.FieldTooLong, parse(std.testing.allocator, prefix ++ "ATOM 1 C THIS_ATOM_IDENTIFIER_IS_LONGER_THAN_THIRTY_TWO ALA A 1 0 0 0 1\n#\n", .mmcif, 1));
}

test "mmCIF rejects missing required atom-site columns" {
    const source =
        "data_test\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n" ++
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n" ++
        "_atom_site.Cartn_x\n_atom_site.Cartn_y\nATOM 1 C CA ALA A 1 0 0\n#\n";
    try std.testing.expectError(error.MissingAtomSiteColumn, parse(std.testing.allocator, source, .mmcif, 1));
}

test "gzip-style suffix and HETATM content detection" {
    try std.testing.expectEqual(InputFormat.pdb, try detectFormat("ligand.pdb.gz", ""));
    try std.testing.expectEqual(InputFormat.mmcif, try detectFormat("structure.cif.gz", ""));
    try std.testing.expectEqual(InputFormat.bcif, try detectFormat("structure.bcif", ""));
    try std.testing.expectEqual(InputFormat.bcif, try detectFormat("structure.bcif.gz", ""));
    try std.testing.expectEqual(InputFormat.pdb, try detectFormat("unknown", "HETATM    1"));
}

test "BinaryCIF parsing matches mmCIF atoms, altlocs, and models" {
    const allocator = std.testing.allocator;
    const Doc = zbiokit_bcif.Document;
    const Val = zbiokit_bcif.Value;
    const Col = zbiokit_bcif.Column;
    const Cat = zbiokit_bcif.Category;
    const Block = zbiokit_bcif.DataBlock;

    const groups = [_]Val{ .{ .text = "ATOM" }, .{ .text = "ATOM" }, .{ .text = "HETATM" } };
    const ids = [_]Val{ .{ .text = "1" }, .{ .text = "2" }, .{ .text = "3" } };
    const elems = [_]Val{ .{ .text = "C" }, .{ .text = "C" }, .{ .text = "O" } };
    const names = [_]Val{ .{ .text = "CA" }, .{ .text = "CA" }, .{ .text = "O1" } };
    const alts = [_]Val{ .{ .text = "A" }, .{ .text = "B" }, .{ .text = "", .kind = .not_applicable } };
    const comps = [_]Val{ .{ .text = "ALA" }, .{ .text = "ALA" }, .{ .text = "LIG" } };
    const chains = [_]Val{ .{ .text = "A" }, .{ .text = "A" }, .{ .text = "B" } };
    const seqs = [_]Val{ .{ .text = "1" }, .{ .text = "1" }, .{ .text = "301" } };
    const xs = [_]Val{ .{ .text = "1.25" }, .{ .text = "2.50" }, .{ .text = "4.00" } };
    const ys = [_]Val{ .{ .text = "-0.50" }, .{ .text = "0.00" }, .{ .text = "1.00" } };
    const zs = [_]Val{ .{ .text = "3.00" }, .{ .text = "3.00" }, .{ .text = "3.00" } };
    const occs = [_]Val{ .{ .text = "0.30" }, .{ .text = "0.70" }, .{ .text = "1.00" } };
    const models = [_]Val{ .{ .text = "1" }, .{ .text = "1" }, .{ .text = "1" } };

    const cols = [_]Col{
        .{ .name = "group_PDB", .values = &groups },
        .{ .name = "id", .values = &ids },
        .{ .name = "type_symbol", .values = &elems },
        .{ .name = "label_atom_id", .values = &names },
        .{ .name = "label_alt_id", .values = &alts },
        .{ .name = "label_comp_id", .values = &comps },
        .{ .name = "label_asym_id", .values = &chains },
        .{ .name = "label_seq_id", .values = &seqs },
        .{ .name = "Cartn_x", .values = &xs },
        .{ .name = "Cartn_y", .values = &ys },
        .{ .name = "Cartn_z", .values = &zs },
        .{ .name = "occupancy", .values = &occs },
        .{ .name = "pdbx_PDB_model_num", .values = &models },
    };
    const cats = [_]Cat{.{ .name = "atom_site", .columns = &cols }};
    const blocks = [_]Block{.{ .name = "demo", .categories = &cats }};
    var doc = Doc{
        .arena = std.heap.ArenaAllocator.init(allocator),
        .blocks = &blocks,
    };
    defer doc.deinit();

    const bcif_bytes = try zbiokit_bcif.encode(allocator, doc);
    defer allocator.free(bcif_bytes);

    // Content sniffing recognizes BinaryCIF without a file extension.
    try std.testing.expectEqual(InputFormat.bcif, try detectFormat("unknown", bcif_bytes));

    var s_bcif = try parse(allocator, bcif_bytes, .bcif, 1);
    defer s_bcif.deinit(allocator);

    const mmcif_src =
        \\data_demo
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM 1 C CA A ALA A 1 1.25 -0.50 3.00 0.30 1
        \\ATOM 2 C CA B ALA A 1 2.50 0.00 3.00 0.70 1
        \\HETATM 3 O O1 . LIG B 301 4.00 1.00 3.00 1.00 1
        \\#
    ;
    var s_cif = try parse(allocator, mmcif_src, .mmcif, 1);
    defer s_cif.deinit(allocator);

    try std.testing.expectEqual(s_cif.atoms.items.len, s_bcif.atoms.items.len);
    for (s_cif.atoms.items, s_bcif.atoms.items) |a, b| {
        try std.testing.expectEqual(a.serial, b.serial);
        try std.testing.expectEqual(a.record, b.record);
        try std.testing.expectEqualStrings(a.name.slice(), b.name.slice());
        try std.testing.expectEqualStrings(a.residue_name.slice(), b.residue_name.slice());
        try std.testing.expectEqualStrings(a.chain.slice(), b.chain.slice());
        try std.testing.expectEqual(a.residue_seq, b.residue_seq);
        try std.testing.expectEqualStrings(a.element.slice(), b.element.slice());
        try std.testing.expectApproxEqAbs(a.x, b.x, 1e-9);
        try std.testing.expectApproxEqAbs(a.y, b.y, 1e-9);
        try std.testing.expectApproxEqAbs(a.z, b.z, 1e-9);
        try std.testing.expectApproxEqAbs(a.occupancy, b.occupancy, 1e-9);
    }
}

test "PDB hybrid-36 identifiers" {
    try std.testing.expectEqual(@as(i64, 9999), try parseHybrid36("9999"));
    try std.testing.expectEqual(@as(i64, 10000), try parseHybrid36("A000"));
    try std.testing.expectEqual(@as(i64, 1223055), try parseHybrid36("ZZZZ"));
    try std.testing.expectEqual(@as(i64, 1223056), try parseHybrid36("a000"));
}
