const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    // Only ztraj's I/O module (XTC/DCD readers); `io_only` keeps ztraj from
    // requesting its lazy zsasa dependency.
    const ztraj = b.dependency("ztraj", .{
        .target = target,
        .optimize = optimize,
        .io_only = true,
    });

    const mod = b.addModule("zinterface", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
        .imports = &.{.{ .name = "ztraj-io", .module = ztraj.module("ztraj-io") }},
    });
    const options = b.addOptions();
    options.addOption([]const u8, "version", "0.1.0");
    const exe = b.addExecutable(.{
        .name = "zinterface",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/main.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{
                .{ .name = "zinterface", .module = mod },
                .{ .name = "build_options", .module = options.createModule() },
            },
        }),
    });
    b.installArtifact(exe);

    const run_step = b.step("run", "Run zinterface");
    const run_cmd = b.addRunArtifact(exe);
    run_cmd.step.dependOn(b.getInstallStep());
    run_cmd.addPassthruArgs();
    run_step.dependOn(&run_cmd.step);

    const tests = b.addTest(.{ .root_module = mod });
    const integration_tests = b.addTest(.{
        .root_module = b.createModule(.{
            .root_source_file = b.path("tests/integration.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{.{ .name = "zinterface", .module = mod }},
        }),
    });
    const test_step = b.step("test", "Run unit and integration tests");
    test_step.dependOn(&b.addRunArtifact(tests).step);
    test_step.dependOn(&b.addRunArtifact(integration_tests).step);
    // Also compile the CLI so `zig build test` catches errors in src/main.zig.
    test_step.dependOn(&exe.step);
}
