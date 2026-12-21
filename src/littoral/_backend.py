"""Native C++20 backend locator and portable just-in-time compiler."""
from __future__ import annotations

import hashlib
import os
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List, Optional, Tuple

NATIVE_DIR = Path(__file__).resolve().parent / "_native"
SOURCE_FILES = (
    "io_util.hpp",
    "types.hpp",
    "stats.hpp",
    "chainer.hpp",
    "index_io.hpp",
    "stream_index.hpp",
    "profiler.hpp",
    "main.cpp",
)

_SYSTEM_LIB_DIRS = frozenset({
    "/lib",
    "/lib64",
    "/usr/lib",
    "/usr/lib64",
    "/usr/lib/x86_64-linux-gnu",
    "/usr/lib/aarch64-linux-gnu",
})

_ZLIB_NG_PROBE_CODE = (
    "#include <cstdint>\n"
    "#include <cstring>\n"
    "#include <zlib-ng.h>\n"
    "int main(){\n"
    "  const uint8_t in[4] = {'A', 'C', 'G', 'T'};\n"
    "  uint8_t gz[128]{}, out[16]{};\n"
    "  zng_stream ds{};\n"
    "  if (zng_deflateInit2(&ds, 1, Z_DEFLATED, 16 + MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK) return 1;\n"
    "  ds.next_in = const_cast<uint8_t*>(in); ds.avail_in = 4;\n"
    "  ds.next_out = gz; ds.avail_out = sizeof(gz);\n"
    "  int dr = zng_deflate(&ds, Z_FINISH);\n"
    "  uint32_t gz_len = static_cast<uint32_t>(sizeof(gz) - ds.avail_out);\n"
    "  zng_deflateEnd(&ds);\n"
    "  if (dr != Z_STREAM_END || gz_len == 0) return 2;\n"
    "  zng_stream is{};\n"
    "  if (zng_inflateInit2(&is, 16 + MAX_WBITS) != Z_OK) return 3;\n"
    "  is.next_in = gz; is.avail_in = gz_len;\n"
    "  is.next_out = out; is.avail_out = sizeof(out);\n"
    "  int ir = zng_inflate(&is, Z_FINISH);\n"
    "  int rr = zng_inflateReset(&is);\n"
    "  zng_inflateEnd(&is);\n"
    "  return (ir == Z_STREAM_END && rr == Z_OK && std::memcmp(in, out, 4) == 0) ? 0 : 4;\n"
    "}\n"
)


def _source_digest() -> str:
    h = hashlib.sha256()
    for name in SOURCE_FILES:
        h.update(name.encode("ascii"))
        h.update(b"\0")
        h.update((NATIVE_DIR / name).read_bytes())
    return h.hexdigest()[:16]


def _pick_compiler() -> str:
    env_cxx = os.environ.get("CXX")
    if env_cxx:
        found = shutil.which(env_cxx)
        if found:
            return found
    for cand in ("c++", "g++", "clang++"):
        found = shutil.which(cand)
        if found:
            return found
    raise RuntimeError(
        "No C++20 compiler found (tried $CXX, c++, g++, clang++). "
        "Install GCC >= 10 or Clang >= 12 (or Xcode Command Line Tools on macOS)."
    )


def _probe_openmp(cxx: str) -> bool:
    """Return True if the selected compiler supports OpenMP compile + link."""
    if sys.platform == "darwin" or os.environ.get("LITTORAL_NO_OPENMP") == "1":
        return False
    code = "#include <omp.h>\nint main(){ return omp_get_max_threads() > 0 ? 0 : 1; }\n"
    with tempfile.TemporaryDirectory(prefix="littoral_omp_") as td:
        src = Path(td) / "t.cpp"
        out = Path(td) / "t"
        src.write_text(code, encoding="utf-8")
        proc = subprocess.run(
            [cxx, "-std=c++20", "-fopenmp", str(src), "-o", str(out)],
            capture_output=True,
            text=True,
        )
        return proc.returncode == 0


def _is_system_lib_dir(d: Path) -> bool:
    try:
        resolved = str(d.resolve())
    except OSError:
        resolved = str(d)
    return str(d) in _SYSTEM_LIB_DIRS or resolved in _SYSTEM_LIB_DIRS


def _has_lib(lib_dir: Path, stem: str) -> bool:
    return (
        lib_dir.is_dir()
        and any(
            (lib_dir / f"lib{stem}{ext}").exists()
            for ext in (".so", ".dylib", ".a")
        )
    )


def _has_shared_lib(lib_dir: Path, stem: str) -> bool:
    return (
        lib_dir.is_dir()
        and any(
            (lib_dir / f"lib{stem}{ext}").exists()
            for ext in (".so", ".dylib")
        )
    )


def _pkg_config_dirs(pkg: str) -> Tuple[List[Path], List[Path]]:
    """Query pkg-config for include and library directories of `pkg`."""
    pc = shutil.which("pkg-config")
    if not pc:
        return [], []
    inc_dirs: List[Path] = []
    lib_dirs: List[Path] = []
    for flag, dst, prefix in (("--cflags-only-I", inc_dirs, "-I"), ("--libs-only-L", lib_dirs, "-L")):
        proc = subprocess.run([pc, flag, pkg], capture_output=True, text=True)
        if proc.returncode != 0:
            return [], []
        for tok in shlex.split(proc.stdout):
            if tok.startswith(prefix) and len(tok) > len(prefix):
                p = Path(tok[len(prefix):])
                if p.is_dir() and p not in dst:
                    dst.append(p)
    return inc_dirs, lib_dirs


def _candidate_prefixes() -> List[Path]:
    raw = [
        os.environ.get("CONDA_PREFIX"),
        os.environ.get("PREFIX"),
        sys.prefix,
        getattr(sys, "base_prefix", None),
        "/opt/homebrew",
        "/usr/local",
        "/usr",
    ]
    out: List[Path] = []
    seen: set[str] = set()
    for item in raw:
        if not item:
            continue
        p = Path(item)
        key = str(p)
        if key not in seen and p.is_dir():
            seen.add(key)
            out.append(p)
    return out


def _lib_subdirs(prefix: Path) -> List[Path]:
    cands = [
        prefix / "lib",
        prefix / "lib64",
        prefix / "lib" / "x86_64-linux-gnu",
        prefix / "lib" / "aarch64-linux-gnu",
    ]
    return [d for d in cands if d.is_dir()]


def _try_compile_and_run_zng(
    cxx: str,
    inc_dirs: List[Path],
    lib_dirs: List[Path],
) -> Optional[Tuple[List[str], List[str]]]:
    cflags: List[str] = []
    ldflags: List[str] = []
    for d in inc_dirs:
        cflags += ["-I", str(d)]
    for d in lib_dirs:
        ldflags += ["-L", str(d)]
        if _has_shared_lib(d, "z-ng") and not _is_system_lib_dir(d):
            ldflags.append(f"-Wl,-rpath,{d}")
    ldflags.append("-lz-ng")

    with tempfile.TemporaryDirectory(prefix="littoral_zng_") as td:
        src = Path(td) / "t.cpp"
        out = Path(td) / "t"
        src.write_text(_ZLIB_NG_PROBE_CODE, encoding="utf-8")
        cmd = [cxx, "-std=c++20", *cflags, str(src), *ldflags, "-o", str(out)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            return None
        run_proc = subprocess.run([str(out)], capture_output=True, text=True)
        if run_proc.returncode != 0:
            return None
    return cflags, ldflags


def _probe_zlib_ng(cxx: str, inc_dir: Optional[Path] = None, lib_dir: Optional[Path] = None) -> bool:
    """Return True if zlib-ng headers and library compile, link, and execute cleanly."""
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        return False
    inc_list = [inc_dir] if (inc_dir is not None and inc_dir.is_dir()) else []
    lib_list = [lib_dir] if (lib_dir is not None and _has_lib(lib_dir, "z-ng")) else []
    return _try_compile_and_run_zng(cxx, inc_list, lib_list) is not None


def _detect_zlib_ng(cxx: str) -> Optional[Tuple[List[str], List[str]]]:
    """Auto-detect zlib-ng across pkg-config, conda/venv/prefix, and system paths."""
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        return None
    candidates: List[Tuple[List[Path], List[Path]]] = []
    pc_inc, pc_lib = _pkg_config_dirs("zlib-ng")
    if pc_inc or pc_lib:
        candidates.append((pc_inc, pc_lib))
    for prefix in _candidate_prefixes():
        inc = prefix / "include"
        if not (inc / "zlib-ng.h").is_file():
            continue
        libs = [d for d in _lib_subdirs(prefix) if _has_lib(d, "z-ng")]
        if libs:
            candidates.append(([inc], libs[:1]))
        else:
            candidates.append(([inc], []))
    # Final fallback: compiler default include/library search paths.
    candidates.append(([], []))

    seen_keys: set[Tuple[Tuple[str, ...], Tuple[str, ...]]] = set()
    for inc_dirs, lib_dirs in candidates:
        key = (tuple(str(p) for p in inc_dirs), tuple(str(p) for p in lib_dirs))
        if key in seen_keys:
            continue
        seen_keys.add(key)
        flags = _try_compile_and_run_zng(cxx, inc_dirs, lib_dirs)
        if flags is not None:
            return flags
    return None


def _detect_zlib_fallback() -> Tuple[List[str], List[str]]:
    """Return include/link flags for standard system or prefix zlib (-lz)."""
    cflags: List[str] = []
    ldflags: List[str] = []
    prefix = os.environ.get("CONDA_PREFIX") or os.environ.get("PREFIX") or sys.prefix
    inc_dir = Path(prefix) / "include"
    lib_dir = Path(prefix) / "lib"
    if (inc_dir / "zlib.h").is_file():
        cflags += ["-I", str(inc_dir)]
    if _has_lib(lib_dir, "z"):
        ldflags += ["-L", str(lib_dir)]
        if _has_shared_lib(lib_dir, "z") and not _is_system_lib_dir(lib_dir):
            ldflags.append(f"-Wl,-rpath,{lib_dir}")
    ldflags.append("-lz")
    return cflags, ldflags


def _env_variant_tag() -> str:
    parts: List[str] = []
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        parts.append("nozng")
    if os.environ.get("LITTORAL_NO_OPENMP") == "1":
        parts.append("noomp")
    return ("-" + "-".join(parts)) if parts else ""


def _cache_binary_path(digest: str) -> Path:
    xdg = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg) if xdg else (Path.home() / ".cache")
    tag = f"{sys.platform}-{platform.machine()}-{digest}{_env_variant_tag()}"
    return base / "littoral" / tag / "littoral"


def build_native(force: bool = False, output_path: Optional[Path] = None) -> Path:
    """Compile the native C++20 LITTORAL binary portably and return its path."""
    digest = _source_digest()
    dst = Path(output_path) if output_path is not None else _cache_binary_path(digest)
    if dst.is_file() and os.access(dst, os.X_OK) and not force:
        return dst
    cxx = _pick_compiler()
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(f".tmp.{os.getpid()}")
    cmd: List[str] = [cxx, "-std=c++20", "-O3", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-pthread"]
    if sys.platform.startswith("linux"):
        cmd += ["-fPIE", "-pie"]
    if _probe_openmp(cxx):
        cmd.append("-fopenmp")
    zng_flags = _detect_zlib_ng(cxx)
    if zng_flags is not None:
        z_cflags, z_ldflags = zng_flags
        cmd.append("-DLITTORAL_USE_ZLIB_NG")
    else:
        z_cflags, z_ldflags = _detect_zlib_fallback()
    cmd += ["-I", str(NATIVE_DIR), *z_cflags, str(NATIVE_DIR / "main.cpp"), *z_ldflags, "-o", str(tmp)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"Failed to compile LITTORAL native engine:\n{proc.stderr}")
    os.chmod(tmp, 0o755)
    os.replace(tmp, dst)
    if output_path is not None and dst.name == "_littoral":
        dst.with_suffix(".digest").write_text(digest + "\n", encoding="ascii")
    return dst


def get_binary() -> Path:
    """Return path to a ready-to-run LITTORAL binary, compiling on first use."""
    override = os.environ.get("LITTORAL_BIN")
    if override:
        p = Path(override)
        if not (p.is_file() and os.access(p, os.X_OK)):
            raise FileNotFoundError(f"LITTORAL_BIN is not executable: {p}")
        return p
    bundled = Path(__file__).resolve().parent / "_littoral"
    sig_file = bundled.with_suffix(".digest")
    if bundled.is_file() and os.access(bundled, os.X_OK) and sig_file.is_file():
        if sig_file.read_text(encoding="ascii").strip() == _source_digest():
            return bundled
    return build_native(force=False)
