//! Trajectory frame type (copied from ztraj, MIT, same author).

const std = @import("std");

pub const Frame = struct {
    /// x coordinates, one per atom (Angstroms).
    x: []f32,
    /// y coordinates, one per atom (Angstroms).
    y: []f32,
    /// z coordinates, one per atom (Angstroms).
    z: []f32,
    /// Periodic boundary condition box vectors (rows are a, b, c vectors).
    /// null for non-periodic simulations.
    box_vectors: ?[3][3]f32,
    /// Simulation time in picoseconds. 0.0 if not stored in the file.
    time: f32,
    /// Integer step counter. 0 if not stored in the file.
    step: i32,
    allocator: std.mem.Allocator,
    /// Whether this Frame owns its coordinate memory.
    owns: bool = true,

    /// Allocate x/y/z arrays for n_atoms atoms.
    /// Arrays are zeroed to avoid spurious values if partially written.
    pub fn init(allocator: std.mem.Allocator, n_atoms: usize) !Frame {
        const x = try allocator.alloc(f32, n_atoms);
        errdefer allocator.free(x);

        const y = try allocator.alloc(f32, n_atoms);
        errdefer allocator.free(y);

        const z = try allocator.alloc(f32, n_atoms);
        errdefer allocator.free(z);

        @memset(x, 0.0);
        @memset(y, 0.0);
        @memset(z, 0.0);

        return Frame{
            .x = x,
            .y = y,
            .z = z,
            .box_vectors = null,
            .time = 0.0,
            .step = 0,
            .allocator = allocator,
            .owns = true,
        };
    }

    /// Create a non-owning Frame view over const coordinate slices.
    /// The resulting Frame does NOT own its coordinate memory —
    /// calling deinit() on it is a no-op.
    /// Use this for C API functions that receive raw const pointers.
    pub fn initView(
        x: []const f32,
        y: []const f32,
        z: []const f32,
    ) Frame {
        std.debug.assert(x.len == y.len and y.len == z.len);
        return .{
            // SAFETY: The coordinate slices are treated as read-only by all
            // analysis functions. @constCast is needed because Frame.x is []f32
            // (required by I/O writers that fill frame buffers). The 'owns'
            // flag ensures deinit() does not attempt to free this memory.
            .x = @constCast(x),
            .y = @constCast(y),
            .z = @constCast(z),
            .box_vectors = null,
            .time = 0.0,
            .step = 0,
            .allocator = undefined,
            .owns = false,
        };
    }

    /// Free all coordinate arrays (only if this Frame owns them).
    pub fn deinit(self: *Frame) void {
        if (!self.owns) return;
        self.allocator.free(self.x);
        self.allocator.free(self.y);
        self.allocator.free(self.z);
    }

    /// Number of atoms in this frame.
    pub fn nAtoms(self: Frame) usize {
        std.debug.assert(self.x.len == self.y.len and self.y.len == self.z.len);
        return self.x.len;
    }
};
