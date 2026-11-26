//! Element properties used for bond perception and contact classification.

const std = @import("std");

pub const Element = enum(u8) {
    H,
    C,
    N,
    O,
    F,
    P,
    S,
    Cl,
    Br,
    I,
    Se,
    B,
    Si,
    Na,
    K,
    Mg,
    Ca,
    Mn,
    Fe,
    Co,
    Ni,
    Cu,
    Zn,
    Cd,
    Hg,
    Other_metal,
    Other,

    pub fn parse(symbol: []const u8) Element {
        var buf: [3]u8 = undefined;
        if (symbol.len == 0 or symbol.len > 2) return .Other;
        buf[0] = std.ascii.toUpper(symbol[0]);
        var len: usize = 1;
        if (symbol.len == 2) {
            buf[1] = std.ascii.toLower(symbol[1]);
            len = 2;
        }
        const s = buf[0..len];
        if (std.mem.eql(u8, s, "D")) return .H;
        const info = @typeInfo(Element).@"enum";
        inline for (info.field_names, info.field_values) |name, value| {
            if (std.mem.eql(u8, s, name)) return @fromBackingInt(@intCast(value));
        }
        for (other_metals) |m| if (std.mem.eql(u8, s, m)) return .Other_metal;
        return .Other;
    }

    pub fn isMetal(self: Element) bool {
        return switch (self) {
            .Na, .K, .Mg, .Ca, .Mn, .Fe, .Co, .Ni, .Cu, .Zn, .Cd, .Hg, .Other_metal => true,
            else => false,
        };
    }

    pub fn isHalogen(self: Element) bool {
        return switch (self) {
            .F, .Cl, .Br, .I => true,
            else => false,
        };
    }

    /// Single-bond covalent radius in Å (Cordero et al. 2008, rounded).
    pub fn covalentRadius(self: Element) f64 {
        return switch (self) {
            .H => 0.31,
            .C => 0.76,
            .N => 0.71,
            .O => 0.66,
            .F => 0.57,
            .P => 1.07,
            .S => 1.05,
            .Cl => 1.02,
            .Br => 1.20,
            .I => 1.39,
            .Se => 1.20,
            .B => 0.84,
            .Si => 1.11,
            .Na => 1.66,
            .K => 2.03,
            .Mg => 1.41,
            .Ca => 1.76,
            .Mn => 1.39,
            .Fe => 1.32,
            .Co => 1.26,
            .Ni => 1.24,
            .Cu => 1.32,
            .Zn => 1.22,
            .Cd => 1.44,
            .Hg => 1.32,
            .Other_metal => 1.40,
            .Other => 0.80,
        };
    }

    /// Van der Waals radius in Å (Bondi 1964; Mantina et al. 2009 for metals).
    pub fn vdwRadius(self: Element) f64 {
        return switch (self) {
            .H => 1.10,
            .C => 1.70,
            .N => 1.55,
            .O => 1.52,
            .F => 1.47,
            .P => 1.80,
            .S => 1.80,
            .Cl => 1.75,
            .Br => 1.85,
            .I => 1.98,
            .Se => 1.90,
            .B => 1.92,
            .Si => 2.10,
            .Na => 2.27,
            .K => 2.75,
            .Mg => 1.73,
            .Ca => 2.31,
            .Mn, .Fe, .Co => 2.00,
            .Ni => 1.63,
            .Cu => 1.40,
            .Zn => 1.39,
            .Cd => 1.58,
            .Hg => 1.55,
            .Other_metal => 2.00,
            .Other => 1.80,
        };
    }
};

const other_metals = [_][]const u8{ "Li", "Rb", "Cs", "Sr", "Ba", "Al", "Ga", "V", "Cr", "Mo", "W", "Pt", "Pd", "Au", "Ag", "Ru", "Rh", "Ir", "Os", "Re", "Tl", "Pb", "Sn", "Sb", "Gd", "Tb", "Eu", "Yb", "Lu", "La", "Ce", "Sm", "Ho", "Er", "Pr", "Nd", "Ti", "Sc", "Y", "Zr", "Hf", "Ta", "Bi", "Be" };

test "element parsing is case-insensitive and maps deuterium to H" {
    try std.testing.expectEqual(Element.Zn, Element.parse("ZN"));
    try std.testing.expectEqual(Element.Cl, Element.parse("CL"));
    try std.testing.expectEqual(Element.H, Element.parse("D"));
    try std.testing.expectEqual(Element.C, Element.parse("c"));
    try std.testing.expectEqual(Element.Other_metal, Element.parse("PT"));
    try std.testing.expect(Element.parse("MG").isMetal());
    try std.testing.expect(!Element.parse("SE").isMetal());
}
