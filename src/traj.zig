//! Trajectory input (XTC, DCD) through ztraj's `ztraj-io` module. The XDR/XTC
//! decoder there is derived from xdrfile/mdtraj (BSD 2-Clause), see
//! THIRD_PARTY_NOTICES.md. Coordinates are returned in Å.

const std = @import("std");
const zio = @import("zbiokit_traj");

pub const types = zio.types;
pub const xtc = zio.xtc;
pub const dcd = zio.dcd;

/// XTC or DCD reader chosen by file extension.
pub const Reader = union(enum) {
    xtc: xtc.XtcReader,
    dcd: dcd.DcdReader,

    pub fn open(io: std.Io, allocator: std.mem.Allocator, path: []const u8) !Reader {
        if (std.ascii.endsWithIgnoreCase(path, ".xtc")) return .{ .xtc = try xtc.XtcReader.open(io, allocator, path) };
        if (std.ascii.endsWithIgnoreCase(path, ".dcd")) return .{ .dcd = try dcd.DcdReader.open(io, allocator, path) };
        return error.UnknownTrajectoryFormat;
    }

    pub fn deinit(self: *Reader) void {
        switch (self.*) {
            inline else => |*r| r.deinit(),
        }
    }

    pub fn nAtoms(self: *const Reader) u32 {
        return switch (self.*) {
            inline else => |*r| r.nAtoms(),
        };
    }

    /// Next frame (coordinates in Å), valid until the next call.
    pub fn next(self: *Reader) !?*const types.Frame {
        return switch (self.*) {
            inline else => |*r| r.next(),
        };
    }
};
