# Third-Party Notice: zlib-ng 2.3.3

LITTORAL bundles a minimal subset of `zlib-ng` version `2.3.3` under
`src/littoral/_native/zlib_ng/` for SIMD-accelerated gzip decompression,
compression, and CRC32 hashing when a system `libz-ng` library is not installed.

- Upstream repository: https://github.com/zlib-ng/zlib-ng
- Release tag: `2.3.3`
- Source archive SHA-256: `f9c65aa9c852eb8255b636fd9f07ce1c406f061ec19a2e7d508b318ca0c907d1`
- License: zlib License (below)

```text
(C) 1995-2024 Jean-loup Gailly and Mark Adler

This software is provided 'as-is', without any express or implied
warranty. In no event will the authors be held liable for any damages
arising from the use of this software.

Permission is granted to anyone to use this software for any purpose,
including commercial applications, and to alter it and redistribute it
freely, subject to the following restrictions:

1. The origin of this software must not be misrepresented; you must not
   claim that you wrote the original software. If you use this software
   in a product, an acknowledgment in the product documentation would be
   appreciated but is not required.

2. Altered source versions must be plainly marked as such, and must not be
   misrepresented as being the original software.

3. This notice may not be removed or altered from any source distribution.
```

## Modifications Notice (zlib License Clause 2)
This vendored subset of zlib-ng 2.3.3 omits unused 128-bit ARM SIMD source files and retains x86_64 SIMD, ARMv8 CRC32, and generic C fallbacks (`WITH_ALL_FALLBACKS`). The following six upstream files were modified accordingly and carry alteration headers:
- `src/littoral/_native/zlib_ng/functable.c`
- `src/littoral/_native/zlib_ng/arch/arm/arm_features.c`
- `src/littoral/_native/zlib_ng/arch/arm/arm_features.h`
- `src/littoral/_native/zlib_ng/arch/arm/arm_functions.h`
- `src/littoral/_native/zlib_ng/arch/generic/chunk_128bit_perm_idx_lut.h`
- `src/littoral/_native/zlib_ng/zconf-ng.h`
