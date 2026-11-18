//! Minimal STAR/CIF tokenizer (copied from zcontact's mmCIF parser).

const std = @import("std");

pub const Tokenizer = struct {
    source: []const u8,
    pos: usize = 0,

    pub fn next(self: *Tokenizer) ?[]const u8 {
        while (self.pos < self.source.len) {
            while (self.pos < self.source.len and std.ascii.isWhitespace(self.source[self.pos])) self.pos += 1;
            if (self.pos >= self.source.len) return null;
            if (self.source[self.pos] == '#') {
                while (self.pos < self.source.len and self.source[self.pos] != '\n') self.pos += 1;
                continue;
            }
            const start = self.pos;
            if (self.source[self.pos] == ';' and (self.pos == 0 or self.source[self.pos - 1] == '\n')) {
                self.pos += 1;
                if (self.pos < self.source.len and self.source[self.pos] == '\r') self.pos += 1;
                if (self.pos < self.source.len and self.source[self.pos] == '\n') self.pos += 1;
                const content = self.pos;
                while (self.pos < self.source.len) : (self.pos += 1) {
                    if (self.source[self.pos] == ';' and (self.pos == 0 or self.source[self.pos - 1] == '\n')) {
                        var end = self.pos;
                        if (end > content and self.source[end - 1] == '\n') end -= 1;
                        if (end > content and self.source[end - 1] == '\r') end -= 1;
                        self.pos += 1;
                        return self.source[content..end];
                    }
                }
                return self.source[content..self.pos];
            }
            if (self.source[self.pos] == '\'' or self.source[self.pos] == '"') {
                const quote = self.source[self.pos];
                self.pos += 1;
                const content = self.pos;
                while (self.pos < self.source.len) : (self.pos += 1) {
                    if (self.source[self.pos] == quote and (self.pos + 1 == self.source.len or std.ascii.isWhitespace(self.source[self.pos + 1]))) break;
                }
                const quoted_value = self.source[content..self.pos];
                if (self.pos < self.source.len) self.pos += 1;
                return quoted_value;
            }
            while (self.pos < self.source.len and !std.ascii.isWhitespace(self.source[self.pos])) self.pos += 1;
            return self.source[start..self.pos];
        }
        return null;
    }
};
