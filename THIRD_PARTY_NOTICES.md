# Third-Party Notices

## XDR/XTC trajectory code (xdrfile / mdtraj)

The XTC reader is linked from the `ztraj-io` module of
[ztraj](https://github.com/N283T/ztraj) (MIT), a build dependency. Its
`src/io/xdr.zig` and `src/io/xtc_format.zig` were integrated from zxdrfile
v0.4.0, a Zig port of the xdrfile implementation in mdtraj, and are
distributed under the BSD 2-Clause License:

BSD 2-Clause License

Copyright (c) 2009-2014, Erik Lindahl & David van der Spoel
Copyright (c) 2014, Robert T. McGibbon (mdtraj modifications)
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.

## wwPDB Chemical Component Dictionary

`src/data/std_components.cif` is a subset of the wwPDB Chemical Component
Dictionary, distributed under CC0 1.0.

## Test fixtures

`tests/fixtures/1l2y.xtc` and `tests/fixtures/1l2y_model1.pdb` are derived
from PDB entry 1L2Y (Trp-cage; Neidigh, Fesinmeyer & Andersen, 2002), via the
ztraj test data. PDB data are CC0.
