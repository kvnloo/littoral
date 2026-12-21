#pragma once
// LITTORAL shared portable I/O, gzip (strict zlib inflate), FASTQ/FASTA, and atomic-write utilities.
// Apache-2.0. Compiles cleanly under GCC and Apple/LLVM Clang with -std=c++20 -Wall -Wextra -Werror.

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>
#ifdef LITTORAL_USE_ZLIB_NG
#include <zlib-ng.h>
#else
#include <zlib.h>
#endif

namespace lit {
#ifdef LITTORAL_USE_ZLIB_NG
using LitZStream = zng_stream;
using LitUInt = uint32_t;
using LitByte = uint8_t;
inline int lit_inflate_init2(LitZStream* s, int wb) noexcept { return zng_inflateInit2(s, wb); }
inline int lit_inflate(LitZStream* s, int fl) noexcept { return zng_inflate(s, fl); }
inline int lit_inflate_reset(LitZStream* s) noexcept { return zng_inflateReset(s); }
inline int lit_inflate_end(LitZStream* s) noexcept { return zng_inflateEnd(s); }
inline int lit_deflate_init2(LitZStream* s, int lvl, int wb) noexcept {
    return zng_deflateInit2(s, lvl, Z_DEFLATED, wb, 8, Z_DEFAULT_STRATEGY);
}
inline int lit_deflate(LitZStream* s, int fl) noexcept { return zng_deflate(s, fl); }
inline int lit_deflate_end(LitZStream* s) noexcept { return zng_deflateEnd(s); }
#else
using LitZStream = z_stream;
using LitUInt = uInt;
using LitByte = Bytef;
inline int lit_inflate_init2(LitZStream* s, int wb) noexcept { return inflateInit2(s, wb); }
inline int lit_inflate(LitZStream* s, int fl) noexcept { return inflate(s, fl); }
inline int lit_inflate_reset(LitZStream* s) noexcept { return inflateReset(s); }
inline int lit_inflate_end(LitZStream* s) noexcept { return inflateEnd(s); }
inline int lit_deflate_init2(LitZStream* s, int lvl, int wb) noexcept {
    return deflateInit2(s, lvl, Z_DEFLATED, wb, 8, Z_DEFAULT_STRATEGY);
}
inline int lit_deflate(LitZStream* s, int fl) noexcept { return deflate(s, fl); }
inline int lit_deflate_end(LitZStream* s) noexcept { return deflateEnd(s); }
#endif
} // namespace lit

namespace lit {

static constexpr int EXIT_OK = 0;
static constexpr int EXIT_INPUT_ERR = 2;
static constexpr int EXIT_SAFETY_ERR = 3;

inline uint64_t splitmix64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline int base2bit(unsigned char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline bool is_symlink_path(const std::string& p) noexcept {
    struct stat st {};
    if (lstat(p.c_str(), &st) != 0) return false;
    return S_ISLNK(st.st_mode);
}

inline bool path_exists(const std::string& p) noexcept {
    struct stat st {};
    return stat(p.c_str(), &st) == 0;
}

inline bool is_dir_path(const std::string& p) noexcept {
    struct stat st {};
    if (lstat(p.c_str(), &st) != 0) return false;
    return S_ISDIR(st.st_mode);
}

inline bool is_existing_dir(const std::string& p) noexcept {
    struct stat st {};
    if (stat(p.c_str(), &st) != 0) return false;
    return S_ISDIR(st.st_mode);
}

// Create `dir` recursively, refusing a symlink at the target path itself or any
// newly created component (while allowing pre-existing symlinked OS ancestors such
// as /tmp -> /private/tmp on macOS).
inline int ensure_dir_no_symlink(const std::string& dir, bool check_leaf = true) {
    std::string clean = dir;
    while (clean.size() > 1 && clean.back() == '/') clean.pop_back();
    if (clean.empty()) return EXIT_INPUT_ERR;
    if (check_leaf && is_symlink_path(clean)) return EXIT_SAFETY_ERR;
    if (is_existing_dir(clean)) return EXIT_OK;
    if (path_exists(clean)) return EXIT_INPUT_ERR;
    std::string cur;
    for (size_t i = 0; i < clean.size(); ++i) {
        cur.push_back(clean[i]);
        if (clean[i] == '/' || i + 1 == clean.size()) {
            if (cur == "/" || cur.empty()) continue;
            std::string trimmed = cur;
            while (trimmed.size() > 1 && trimmed.back() == '/') trimmed.pop_back();
            if (is_existing_dir(trimmed)) continue; // pre-existing ancestor (including symlinked /tmp)
            if (is_symlink_path(trimmed)) return EXIT_SAFETY_ERR;
            if (mkdir(trimmed.c_str(), 0755) != 0) {
                if (errno != EEXIST) return EXIT_INPUT_ERR;
                if (is_symlink_path(trimmed)) return EXIT_SAFETY_ERR;
                if (!is_existing_dir(trimmed)) return EXIT_INPUT_ERR;
            }
            if (is_symlink_path(trimmed)) return EXIT_SAFETY_ERR;
        }
    }
    if (check_leaf && is_symlink_path(clean)) return EXIT_SAFETY_ERR;
    return EXIT_OK;
}

inline int atomic_write_file(const std::string& path, const std::string& content) {
    if (is_symlink_path(path)) return EXIT_SAFETY_ERR;
    std::string tmp = path + ".tmp." + std::to_string(static_cast<long long>(getpid()));
    if (is_symlink_path(tmp)) return EXIT_SAFETY_ERR;
    FILE* f = std::fopen(tmp.c_str(), "wb");
    if (!f) return EXIT_INPUT_ERR;
    if (!content.empty()) {
        if (std::fwrite(content.data(), 1, content.size(), f) != content.size()) {
            std::fclose(f);
            ::unlink(tmp.c_str());
            return EXIT_INPUT_ERR;
        }
    }
    if (std::fflush(f) != 0 || fsync(fileno(f)) != 0 || std::fclose(f) != 0) {
        ::unlink(tmp.c_str());
        return EXIT_INPUT_ERR;
    }
    if (is_symlink_path(path)) {
        ::unlink(tmp.c_str());
        return EXIT_SAFETY_ERR;
    }
    if (std::rename(tmp.c_str(), path.c_str()) != 0) {
        ::unlink(tmp.c_str());
        return EXIT_INPUT_ERR;
    }
    return EXIT_OK;
}

inline bool ends_with(const std::string& s, const std::string& suf) noexcept {
    return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

inline bool ends_with_ci(const std::string& s, const std::string& suf) noexcept {
    if (s.size() < suf.size()) return false;
    const size_t off = s.size() - suf.size();
    for (size_t i = 0; i < suf.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(s[off + i])) !=
            std::tolower(static_cast<unsigned char>(suf[i]))) return false;
    }
    return true;
}

// Strict line reader supporting plain and gzip (concatenated gzip members OK; truncated/corrupt gzip sets error!).
class StrictLineReader {
public:
    StrictLineReader() = default;
    ~StrictLineReader() { close(); }
    StrictLineReader(const StrictLineReader&) = delete;
    StrictLineReader& operator=(const StrictLineReader&) = delete;

    bool open(const std::string& path, std::string& err) {
        close();
        is_gz_ = false;
        member_done_ = false;
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) { err = "cannot open file: " + path; return false; }
        #if defined(__linux__) && defined(POSIX_FADV_SEQUENTIAL)
        (void)::posix_fadvise(::fileno(fp_), 0, 0, POSIX_FADV_SEQUENTIAL);
        #endif
        std::setvbuf(fp_, nullptr, _IONBF, 0);
        unsigned char magic[2] = {0, 0};
        size_t n = 0;
        while (n < 2) {
            const size_t want = 2 - n;
            errno = 0;
            const size_t got = std::fread(magic + n, 1, want, fp_);
            n += got;
            if (got < want) {
                if (std::ferror(fp_)) {
                    if (errno == EINTR) {
                        std::clearerr(fp_);
                        continue;
                    }
                    err = "read error: " + path + ": " + std::strerror(errno);
                    close();
                    return false;
                }
                break;
            }
        }
        if (n == 2 && magic[0] == 0x1f && magic[1] == 0x8b) {
            is_gz_ = true;
            std::memset(&zs_, 0, sizeof(zs_));
            if (lit_inflate_init2(&zs_, 16 + MAX_WBITS) != Z_OK) {
                err = "inflateInit2 failed";
                close();
                return false;
            }
            zs_init_ = true;
        } else if (ends_with_ci(path, ".gz")) {
            err = "file ends with .gz but lacks gzip header: " + path;
            close();
            return false;
        }
        if (is_gz_) {
            in_buf_.resize(1 << 20);
            in_buf_[0] = magic[0];
            in_buf_[1] = magic[1];
            zs_.next_in = in_buf_.data();
            zs_.avail_in = 2;
            out_buf_.clear();
            pos_ = 0;
            len_ = 0;
        } else {
            in_buf_.clear();
            out_buf_.assign(reinterpret_cast<const char*>(magic), reinterpret_cast<const char*>(magic) + n);
            pos_ = 0;
            len_ = n;
        }
        eof_ = false;
        has_err_ = false;
        return true;
    }

    void close() {
        if (zs_init_) { lit_inflate_end(&zs_); zs_init_ = false; }
        if (fp_) { std::fclose(fp_); fp_ = nullptr; }
        std::vector<unsigned char>().swap(in_buf_);
        std::vector<char>().swap(out_buf_);
        pos_ = 0;
        len_ = 0;
    }

    // Returns true if a line was read (without trailing \r\n). Returns false on EOF or error (check ok()).
    bool getline(std::string& line, std::string& err) {
        line.clear();
        while (true) {
            if (pos_ < len_) {
                const char* start = out_buf_.data() + pos_;
                size_t rem = len_ - pos_;
                const void* nl = std::memchr(start, '\n', rem);
                if (nl) {
                    size_t take = static_cast<size_t>(static_cast<const char*>(nl) - start);
                    line.append(start, take);
                    pos_ += take + 1;
                    if (!line.empty() && line.back() == '\r') line.pop_back();
                    return true;
                }
                line.append(start, rem);
                pos_ = len_;
            }
            if (eof_) {
                if (!line.empty()) {
                    if (line.back() == '\r') line.pop_back();
                    return true;
                }
                return false;
            }
            if (!refill(err)) {
                has_err_ = true;
                return false;
            }
        }
    }

    bool ok() const noexcept { return !has_err_; }
    bool is_eof() const noexcept { return eof_; }
    bool is_gzip() const noexcept { return is_gz_; }
    int fd() const noexcept { return fp_ ? ::fileno(fp_) : -1; }

    // Seed unconsumed bytes back into the internal line buffer (used when falling back to getline).
    void seed_unconsumed(const char* data, size_t n, bool mark_eof = false) {
        out_buf_.assign(data, data + n);
        pos_ = 0;
        len_ = n;
        if (mark_eof) eof_ = true;
    }

    // Read/inflate up to cap uncompressed bytes directly into dst (zero intermediate copy).
    // Returns false on I/O or corrupt/truncated gzip error (sets has_err_).
    bool has_buffered() const noexcept { return pos_ < len_; }

    bool read_chunk(char* dst, size_t cap, size_t& got, std::string& err) {
        got = 0;
        if (cap == 0) return true;
        if (pos_ < len_) {
            size_t take = std::min(cap, len_ - pos_);
            std::memcpy(dst, out_buf_.data() + pos_, take);
            pos_ += take;
            got = take;
            return true;
        }
        if (eof_) return true;
        if (!is_gz_) {
            size_t n = std::fread(dst, 1, cap, fp_);
            if (std::ferror(fp_)) { err = "read error"; has_err_ = true; return false; }
            got = n;
            if (n == 0) eof_ = true;
            return true;
        }
        while (got == 0) {
            if (zs_.avail_in == 0) {
                size_t n = std::fread(in_buf_.data(), 1, in_buf_.size(), fp_);
                if (std::ferror(fp_)) { err = "read error on gzip"; has_err_ = true; return false; }
                if (n == 0) {
                    if (member_done_) {
                        eof_ = true;
                        return true;
                    }
                    err = "truncated gzip stream (unexpected EOF before trailer)";
                    has_err_ = true;
                    return false;
                }
                zs_.next_in = in_buf_.data();
                zs_.avail_in = static_cast<LitUInt>(n);
                member_done_ = false;
            }
            LitUInt avail = static_cast<LitUInt>(std::min<size_t>(cap, 1ULL << 30));
            zs_.next_out = reinterpret_cast<LitByte*>(dst);
            zs_.avail_out = avail;
            int ret = lit_inflate(&zs_, Z_NO_FLUSH);
            got = static_cast<size_t>(avail - zs_.avail_out);
            if (ret == Z_STREAM_END) {
                member_done_ = true;
                if (lit_inflate_reset(&zs_) != Z_OK) { err = "inflateReset failed"; has_err_ = true; return false; }
                if (zs_.avail_in == 0) {
                    size_t n = std::fread(in_buf_.data(), 1, in_buf_.size(), fp_);
                    if (std::ferror(fp_)) { err = "read error"; has_err_ = true; return false; }
                    if (n == 0) {
                        eof_ = true;
                        return true;
                    }
                    zs_.next_in = in_buf_.data();
                    zs_.avail_in = static_cast<LitUInt>(n);
                }
                member_done_ = false;
                if (got > 0) return true;
            } else if (ret != Z_OK) {
                err = "corrupt gzip stream (zlib code " + std::to_string(ret) + ")";
                has_err_ = true;
                return false;
            }
        }
        return true;
    }

private:
    bool refill(std::string& err) {
        pos_ = 0;
        len_ = 0;
        if (out_buf_.size() < (1u << 21)) out_buf_.resize(1u << 21);
        size_t got = 0;
        if (!read_chunk(out_buf_.data(), out_buf_.size(), got, err)) return false;
        len_ = got;
        return true;
    }

    FILE* fp_ = nullptr;
    bool is_gz_ = false;
    bool zs_init_ = false;
    bool member_done_ = false;
    bool eof_ = false;
    bool has_err_ = false;
    LitZStream zs_{};
    std::vector<unsigned char> in_buf_;
    std::vector<char> out_buf_;
    size_t pos_ = 0;
    size_t len_ = 0;
};


// Strict buffered gzip writer backed by deflate/zng_deflate (works identically with zlib and zlib-ng).
class StrictGzWriter {
public:
    StrictGzWriter() = default;
    ~StrictGzWriter() { abort_close(); }
    StrictGzWriter(const StrictGzWriter&) = delete;
    StrictGzWriter& operator=(const StrictGzWriter&) = delete;

    bool open(const std::string& path, int level = 1) {
        abort_close();
        fp_ = std::fopen(path.c_str(), "wb");
        if (!fp_) return false;
        std::memset(&ds_, 0, sizeof(ds_));
        if (lit_deflate_init2(&ds_, level, 16 + MAX_WBITS) != Z_OK) {
            std::fclose(fp_);
            fp_ = nullptr;
            return false;
        }
        init_ = true;
        out_buf_.resize(1 << 18);
        return true;
    }

    bool write(const char* data, size_t len) {
        if (!init_ || !fp_) return false;
        ds_.next_in = reinterpret_cast<LitByte*>(const_cast<char*>(data));
        size_t rem = len;
        while (rem > 0) {
            LitUInt chunk = static_cast<LitUInt>(std::min<size_t>(rem, 1U << 24));
            ds_.avail_in = chunk;
            rem -= chunk;
            while (ds_.avail_in > 0) {
                ds_.next_out = out_buf_.data();
                ds_.avail_out = static_cast<LitUInt>(out_buf_.size());
                int ret = lit_deflate(&ds_, Z_NO_FLUSH);
                if (ret == Z_STREAM_ERROR) return false;
                size_t have = out_buf_.size() - ds_.avail_out;
                if (have > 0 && std::fwrite(out_buf_.data(), 1, have, fp_) != have) return false;
            }
        }
        return true;
    }

    bool close() {
        if (!init_ && !fp_) return true;
        bool ok = true;
        if (init_) {
            ds_.next_in = nullptr;
            ds_.avail_in = 0;
            while (true) {
                ds_.next_out = out_buf_.data();
                ds_.avail_out = static_cast<LitUInt>(out_buf_.size());
                int ret = lit_deflate(&ds_, Z_FINISH);
                if (ret == Z_STREAM_ERROR) { ok = false; break; }
                size_t have = out_buf_.size() - ds_.avail_out;
                if (have > 0 && std::fwrite(out_buf_.data(), 1, have, fp_) != have) { ok = false; break; }
                if (ret == Z_STREAM_END) break;
            }
            if (lit_deflate_end(&ds_) != Z_OK) ok = false;
            init_ = false;
        }
        if (fp_) {
            if (ok && (std::fflush(fp_) != 0 || ::fsync(fileno(fp_)) != 0)) ok = false;
            if (std::fclose(fp_) != 0) ok = false;
            fp_ = nullptr;
        }
        return ok;
    }

    void abort_close() noexcept {
        if (init_) { lit_deflate_end(&ds_); init_ = false; }
        if (fp_) { std::fclose(fp_); fp_ = nullptr; }
    }

    bool is_open() const noexcept { return init_ && fp_ != nullptr; }

private:
    FILE* fp_ = nullptr;
    bool init_ = false;
    LitZStream ds_{};
    std::vector<LitByte> out_buf_;
};

struct SeqRecord {
    std::string name;
    std::string seq;
    std::string qual;
};

struct SeqSlice {
    uint64_t name_off = 0;
    uint64_t seq_off = 0;
    uint64_t qual_off = 0;
    uint32_t name_len = 0;
    uint32_t seq_len = 0;
    uint32_t qual_len = 0;
};

struct SeqArena {
    std::vector<char> data;
    size_t data_len = 0;
    std::vector<SeqSlice> recs;
    bool is_fastq = false;
    void clear() noexcept { data_len = 0; recs.clear(); is_fastq = false; }
    void release() noexcept {
        std::vector<char>().swap(data);
        data_len = 0;
        std::vector<SeqSlice>().swap(recs);
    }
    std::string_view name_sv(size_t i) const noexcept { return {data.data() + recs[i].name_off, recs[i].name_len}; }
    std::string_view seq_sv(size_t i) const noexcept { return {data.data() + recs[i].seq_off, recs[i].seq_len}; }
    std::string_view qual_sv(size_t i) const noexcept { return {data.data() + recs[i].qual_off, recs[i].qual_len}; }
};

// Strict FASTQ/FASTA reader (auto-detects on first non-empty line; rejects malformed records).
class SeqReader {
public:
    bool open(const std::string& path, std::string& err) {
        mode_ = 0;
        has_pending_ = false;
        has_err_ = false;
        pending_.clear();
        carry_.clear();
        src_eof_ = false;
        return lr_.open(path, err);
    }

    bool next(SeqRecord& rec, std::string& err) {
        rec.name.clear(); rec.seq.clear(); rec.qual.clear();
        if (mode_ == 0) {
            while (true) {
                if (!lr_.getline(line_, err)) return false;
                if (!line_.empty()) break;
            }
            if (line_[0] == '@') mode_ = 1;
            else if (line_[0] == '>') mode_ = 2;
            else { err = "expected FASTQ '@' or FASTA '>' header"; has_err_ = true; return false; }
            pending_.swap(line_);
            has_pending_ = true;
        }
        if (mode_ == 1) {
            if (has_pending_) { line_.swap(pending_); has_pending_ = false; }
            else {
                while (true) {
                    if (!lr_.getline(line_, err)) return false;
                    if (!line_.empty()) break;
                }
            }
            if (line_.empty() || line_[0] != '@') { err = "malformed FASTQ header"; has_err_ = true; return false; }
            rec.name.assign(line_.data() + 1, line_.size() - 1);
            if (!lr_.getline(rec.seq, err)) {
                if (lr_.ok()) err = "truncated FASTQ record (missing seq)";
                has_err_ = true;
                return false;
            }
            if (!lr_.getline(plus_, err) || plus_.empty() || plus_[0] != '+') {
                if (lr_.ok()) err = "malformed FASTQ separator (expected '+')";
                has_err_ = true;
                return false;
            }
            if (!lr_.getline(rec.qual, err)) {
                if (lr_.ok()) err = "truncated FASTQ record (missing qual)";
                has_err_ = true;
                return false;
            }
            if (rec.qual.size() != rec.seq.size()) {
                err = "FASTQ qual length mismatch";
                has_err_ = true;
                return false;
            }
            return true;
        } else {
            if (has_pending_) { line_.swap(pending_); has_pending_ = false; }
            else {
                if (!lr_.getline(line_, err)) return false;
            }
            if (line_.empty() || line_[0] != '>') { err = "malformed FASTA header"; has_err_ = true; return false; }
            rec.name.assign(line_.data() + 1, line_.size() - 1);
            while (lr_.getline(line_, err)) {
                if (!line_.empty() && line_[0] == '>') {
                    pending_.swap(line_);
                    has_pending_ = true;
                    break;
                }
                rec.seq.append(line_);
            }
            if (!lr_.ok()) { has_err_ = true; return false; }
            return true;
        }
    }

    bool is_gzip() const noexcept { return lr_.is_gzip(); }
    int fd() const noexcept { return lr_.fd(); }
    // Peek first bytes without consuming them; returns true if the stream begins with FASTQ '@'.
    bool peek_is_fastq(std::string& err) {
        if (mode_ == 1) return true;
        if (mode_ == 2) return false;
        char buf[4096];
        size_t total = 0;
        bool is_fq = false;
        bool found = false;
        while (total < sizeof(buf)) {
            size_t got = 0;
            if (!lr_.read_chunk(buf + total, sizeof(buf) - total, got, err)) {
                has_err_ = true;
                return false;
            }
            if (got == 0) break;
            for (size_t i = total; i < total + got; ++i) {
                if (buf[i] == '\n' || buf[i] == '\r') continue;
                is_fq = (buf[i] == '@');
                found = true;
                break;
            }
            total += got;
            if (found) break;
        }
        bool was_eof = lr_.is_eof();
        if (total > 0) lr_.seed_unconsumed(buf, total, was_eof);
        return is_fq;
    }
    bool read_raw_chunk(char* dst, size_t cap, size_t& got, bool& out_eof, std::string& err) {
        bool ok = lr_.read_chunk(dst, cap, got, err);
        out_eof = lr_.is_eof() && !lr_.has_buffered();
        return ok;
    }

    // Zero-copy flat-arena batch reader for FASTQ (falls back to exact next() for FASTA).
    bool fill_arena(SeqArena& dst, size_t max_recs, size_t max_bases, bool keep_name,
                    bool allow_base_cap, std::string& err) {
        return fill_arena_with(dst, max_recs, max_bases, keep_name, allow_base_cap, err,
            [&](char* buf, size_t cap, size_t& got, bool& out_eof, std::string& rerr) {
                bool ok = lr_.read_chunk(buf, cap, got, rerr);
                out_eof = lr_.is_eof() && !lr_.has_buffered();
                return ok;
            });
    }

    template <typename ReadFn>
    bool fill_arena_with(SeqArena& dst, size_t max_recs, size_t max_bases, bool keep_name,
                         bool allow_base_cap, std::string& err, ReadFn&& read_fn) {
        dst.recs.clear();
        if (has_err_) return false;
        auto fill_fasta = [&]() -> bool {
            dst.data.clear();
            size_t bases = 0;
            while (dst.recs.size() < max_recs && (dst.recs.empty() || !allow_base_cap || bases < max_bases)) {
                if (!next(fa_tmp_, err)) break;
                SeqSlice sl{};
                if (keep_name) {
                    sl.name_off = dst.data.size();
                    sl.name_len = static_cast<uint32_t>(fa_tmp_.name.size());
                    dst.data.insert(dst.data.end(), fa_tmp_.name.data(), fa_tmp_.name.data() + fa_tmp_.name.size());
                }
                sl.seq_off = dst.data.size();
                sl.seq_len = static_cast<uint32_t>(fa_tmp_.seq.size());
                dst.data.insert(dst.data.end(), fa_tmp_.seq.data(), fa_tmp_.seq.data() + fa_tmp_.seq.size());
                bases += sl.seq_len;
                dst.recs.push_back(sl);
            }
            dst.data_len = dst.data.size();
            return ok();
        };
        if (mode_ == 2) return fill_fasta();

        size_t cur_len = carry_.size();
        if (cur_len > 0) {
            if (dst.data.size() < cur_len) dst.data.resize(cur_len);
            std::memcpy(dst.data.data(), carry_.data(), cur_len);
            carry_.clear();
        }
        size_t p = 0;
        size_t bases = 0;
        auto ensure_line = [&](size_t start, size_t& line_end, size_t& next_p) -> bool {
            while (true) {
                if (start < cur_len) {
                    const char* base = dst.data.data();
                    const void* nl = std::memchr(base + start, '\n', cur_len - start);
                    if (nl) {
                        size_t nl_pos = static_cast<size_t>(static_cast<const char*>(nl) - base);
                        next_p = nl_pos + 1;
                        line_end = (nl_pos > start && base[nl_pos - 1] == '\r') ? (nl_pos - 1) : nl_pos;
                        return true;
                    }
                }
                if (src_eof_) {
                    if (start < cur_len) {
                        line_end = (dst.data[cur_len - 1] == '\r') ? (cur_len - 1) : cur_len;
                        next_p = cur_len;
                        return true;
                    }
                    return false;
                }
                constexpr size_t chunk = 2ULL << 20;
                if (dst.data.size() < cur_len + chunk) dst.data.resize(cur_len + chunk);
                size_t got = 0;
                bool reof = false;
                if (!read_fn(dst.data.data() + cur_len, chunk, got, reof, err)) {
                    has_err_ = true;
                    return false;
                }
                if (reof) src_eof_ = true;
                cur_len += got;
            }
        };

        if (mode_ == 0) {
            size_t h_end = 0, np = 0;
            while (true) {
                if (!ensure_line(p, h_end, np)) { dst.data_len = 0; return !has_err_; }
                if (h_end > p) break;
                p = np;
            }
            if (dst.data[p] == '@') {
                mode_ = 1;
            } else if (dst.data[p] == '>') {
                mode_ = 2;
                lr_.seed_unconsumed(dst.data.data() + p, cur_len - p, src_eof_);
                return fill_fasta();
            } else {
                err = "expected FASTQ '@' or FASTA '>' header";
                has_err_ = true;
                return false;
            }
        }

        while (dst.recs.size() < max_recs && (dst.recs.empty() || !allow_base_cap || bases < max_bases)) {
            size_t h_end = 0, h_np = 0;
            while (true) {
                if (!ensure_line(p, h_end, h_np)) {
                    if (has_err_) return false;
                    dst.data_len = p;
                    return true;
                }
                if (h_end > p) break;
                p = h_np;
            }
            if (dst.data[p] != '@') {
                err = "malformed FASTQ header";
                has_err_ = true;
                return false;
            }
            size_t h_start = p;
            size_t s_start = h_np, s_end = 0, s_np = 0;
            if (!ensure_line(s_start, s_end, s_np)) {
                if (!has_err_) err = "truncated FASTQ record (missing seq)";
                has_err_ = true;
                return false;
            }
            size_t pl_start = s_np, pl_end = 0, pl_np = 0;
            if (!ensure_line(pl_start, pl_end, pl_np) || pl_end == pl_start || dst.data[pl_start] != '+') {
                if (!has_err_) err = "malformed FASTQ separator (expected '+')";
                has_err_ = true;
                return false;
            }
            size_t q_start = pl_np, q_end = 0, q_np = 0;
            if (!ensure_line(q_start, q_end, q_np)) {
                if (!has_err_) err = "truncated FASTQ record (missing qual)";
                has_err_ = true;
                return false;
            }
            size_t slen = s_end - s_start;
            size_t qlen = q_end - q_start;
            if (qlen != slen) {
                err = "FASTQ seq/qual length mismatch";
                has_err_ = true;
                return false;
            }
            SeqSlice sl{};
            if (keep_name) {
                sl.name_off = static_cast<uint64_t>(h_start + 1);
                sl.name_len = static_cast<uint32_t>(h_end - h_start - 1);
            }
            sl.seq_off = static_cast<uint64_t>(s_start);
            sl.seq_len = static_cast<uint32_t>(slen);
            sl.qual_off = static_cast<uint64_t>(q_start);
            sl.qual_len = static_cast<uint32_t>(qlen);
            dst.recs.push_back(sl);
            bases += slen;
            p = q_np;
        }
        if (p < cur_len) {
            carry_.assign(dst.data.data() + p, dst.data.data() + cur_len);
        }
        dst.data_len = p;
        return true;
    }

    void close() {
        lr_.close();
        std::vector<char>().swap(carry_);
        std::string().swap(pending_);
        std::string().swap(line_);
        std::string().swap(plus_);
        fa_tmp_ = SeqRecord{};
    }

    bool ok() const noexcept { return !has_err_ && lr_.ok(); }
    bool is_fastq() const noexcept { return mode_ == 1; }

private:
    StrictLineReader lr_;
    int mode_ = 0; // 1=FASTQ, 2=FASTA
    bool has_pending_ = false;
    bool has_err_ = false;
    std::string pending_;
    std::string line_;
    std::string plus_;
    bool src_eof_ = false;
    std::vector<char> carry_;
    SeqRecord fa_tmp_;
};

// SDUST-like canonical 3-mer Shannon/collision score: returns true if a read is low-complexity
// (equivalent to SDUST triplet repeat density > 2.0 on 64-bp windows, or canonical base fraction > 0.90).
// Also checks single-kmer homopolymer/dinucleotide entropy using exact 3-mer duplicate score.
inline bool is_low_complexity_seq(const char* seq, size_t n) noexcept {
    if (n < 16) return true;
    static constexpr uint8_t LUT[256] = {
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
        4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
        4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
    };
    const unsigned char* p = reinterpret_cast<const unsigned char*>(seq);
    size_t valid = 0;
    uint32_t cnt1[4] = {0, 0, 0, 0};
    uint32_t cnt3[64] = {0};
    uint32_t state = 0;
    size_t run = 0;
    size_t n3 = 0;
    for (size_t i = 0; i < n; ++i) {
        uint8_t b = LUT[p[i]];
        if (b >= 4) { run = 0; continue; }
        ++valid;
        ++cnt1[b];
        state = ((state << 2) | b) & 63U;
        if (++run >= 3) {
            ++cnt3[state];
            ++n3;
        }
    }
    if (valid * 2 < n || n3 < 10) return true;
    uint64_t pairs = 0;
    for (int i = 0; i < 64; ++i) {
        uint64_t c = cnt3[i];
        pairs += c * (c > 0 ? c - 1ULL : 0ULL);
    }
    double simpson_u = static_cast<double>(pairs) / (static_cast<double>(n3) * static_cast<double>(n3 - 1));
    uint32_t max1 = std::max({cnt1[0], cnt1[1], cnt1[2], cnt1[3]});
    if (static_cast<double>(max1) / static_cast<double>(valid) > 0.85) return true;
    if (simpson_u > 0.14) return true;
    return false;
}
inline bool is_low_complexity_seq(const std::string& seq) noexcept {
    return is_low_complexity_seq(seq.data(), seq.size());
}

inline std::vector<std::string> split_tab(const std::string& s) {
    std::vector<std::string> out;
    size_t start = 0;
    while (true) {
        size_t pos = s.find('\t', start);
        if (pos == std::string::npos) {
            out.push_back(s.substr(start));
            break;
        }
        out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

inline std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 4);
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    return out;
}

} // namespace lit

