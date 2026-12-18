// fast_tpp.cpp — Zero-disk, low-RAM streaming C++ drop-in for TRANSIT TPP (Sassetti / Himar1 / bwa mem)
//
// Usage:
//   fast_tpp extract --r1 R1.fastq.gz --r2 R2.fastq.gz --stats-tmp stats.tsv [--maxreads N] [--prefix SEQ] [--mm 1] [--window 0,20]
//                    [--r2-relaxed [--umi-len 9] [--const2-mm 2]]
//     | bwa mem -p -t <threads> <ref.fna> -
//     | fast_tpp count --ref <ref.fna> --stats-tmp stats.tsv --output <out_prefix> --r1 <R1> --r2 <R2> [--allow-improper]
//
// Exact algorithmic parity with pytransit/pytpp/tpp_tools.py (TRANSIT v3.3.20):
//   - mmfind1 exact + <=mm mismatch scan (range 0..n-m-1)
//   - R1 Himar1 junction trim + ADAPTER2 truncation + minReadLen=20
//   - R2 const1/const2/const3 UMI barcode & genomic extraction
//   - UMI embedded in FASTA read name (>idx|barcode) -> eliminates 75 GB barcode dict & 780 GB disk intermediates
//   - Exact SAM filter (no 'S' in CIGAR, flags 83/99 or improper if enabled, F=-2 / R=+readlen)
//   - On-the-fly unique (strand, tlen, barcode) deduplication at genomic TA sites -> .wig, .counts, .tn_stats
//
// Opt-in extension (NOT part of TPP; default behaviour is byte-identical to the above):
//   --r2-relaxed  R2 begins with the invariant const1 adapter and is not staggered, so on 2-colour
//                 SBS (NovaSeq X) those first ~21 cycles are monotemplate and systematically
//                 miscalled (T->C, G->A; Q 18-25 vs Q 35-40 in the UMI that follows). TPP's
//                 <=1-mismatch const1 rule then rejects the majority of R2 reads, which are
//                 barcoded XXXXXXXXXX and dropped, capping mapped_reads at ~15% of total reads.
//                 With --r2-relaxed, a const1 failure falls back to anchoring on const2
//                 (<= --const2-mm mismatches) and taking the --umi-len nt immediately before it as
//                 the UMI. See docs/R2_UMI_RECOVERY.md for the measurements.

#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

static int mmfind1(const std::string& G, int n, const char* H, int m, int max_mm) {
    if (n < m) return -1;
    // Shortcut for exact match (matches G[:n].find(H[:m]))
    const char* gptr = G.data();
    for (int i = 0; i <= n - m; ++i) {
        if (std::memcmp(gptr + i, H, m) == 0) return i;
    }
    // Mismatch scan (matches Python: for i in range(0, n-m))
    for (int i = 0; i < n - m; ++i) {
        int cnt = 0;
        for (int k = 0; k < m; ++k) {
            if (gptr[i + k] != H[k]) {
                if (++cnt > max_mm) break;
            }
        }
        if (cnt <= max_mm) return i;
    }
    return -1;
}

class FastqReader {
public:
    explicit FastqReader(const std::string& path) : path_(path) {
        fp_ = gzopen(path.c_str(), "rb");
        if (!fp_) {
            std::cerr << "Error: cannot open " << path << "\n";
            std::exit(1);
        }
        gzbuffer(fp_, 1 << 20); // 1 MB zlib buffer
        buf_.resize(1 << 20);
        pos_ = len_ = 0;
    }
    ~FastqReader() {
        if (fp_) gzclose(fp_);
    }
    // Reads one 4-line record. Returns false only at a clean end of file; exits on a
    // corrupt/truncated .gz, a partial final record, or a malformed record.
    bool next_seq(std::string& seq, std::string& id) {
        if (!readline(hdr_)) return false; // clean EOF between records
        if (hdr_.empty() || hdr_[0] != '@') die("malformed FASTQ record (header does not start with '@')");
        if (!readline(seq) || !readline(tmp_) || !readline(qual_)) die("truncated FASTQ record at end of file");
        if (tmp_.empty() || tmp_[0] != '+') die("malformed FASTQ record (separator line does not start with '+')");
        ++nrec_;
        // Read ID: header up to first whitespace, minus a trailing /1 or /2
        size_t e = hdr_.find_first_of(" \t");
        if (e == std::string::npos) e = hdr_.size();
        if (e >= 3 && hdr_[e - 2] == '/' && (hdr_[e - 1] == '1' || hdr_[e - 1] == '2')) e -= 2;
        id.assign(hdr_, 1, e - 1);
        return true;
    }
    const std::string& path() const { return path_; }
    int64_t records() const { return nrec_; }
private:
    [[noreturn]] void die(const char* what) const {
        std::cerr << "Error: " << path_ << ": " << what << " (after " << nrec_ << " complete records)\n";
        std::exit(1);
    }
    void check_gz_error() const {
        int err = Z_OK;
        const char* msg = gzerror(fp_, &err);
        if (err != Z_OK) {
            std::cerr << "Error: " << path_ << ": gzip read failed: " << (msg ? msg : "unknown error")
                      << " (after " << nrec_ << " complete records; file truncated or corrupt?)\n";
            std::exit(1);
        }
    }
    bool readline(std::string& out) {
        out.clear();
        while (true) {
            if (pos_ >= len_) {
                len_ = gzread(fp_, buf_.data(), static_cast<unsigned>(buf_.size()));
                pos_ = 0;
                if (len_ < 0) { check_gz_error(); die("gzip read failed"); }
                if (len_ == 0) { check_gz_error(); return !out.empty(); }
            }
            const char* start = buf_.data() + pos_;
            const char* nl = static_cast<const char*>(std::memchr(start, '\n', static_cast<size_t>(len_ - pos_)));
            if (nl) {
                size_t chunk = static_cast<size_t>(nl - start);
                out.append(start, chunk);
                pos_ += static_cast<int>(chunk) + 1;
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            } else {
                out.append(start, static_cast<size_t>(len_ - pos_));
                pos_ = len_;
            }
        }
    }
    std::string path_, hdr_, tmp_, qual_;
    int64_t nrec_ = 0;
    gzFile fp_ = nullptr;
    std::vector<char> buf_;
    int pos_ = 0;
    int len_ = 0;
};

static int cmd_extract(int argc, char** argv) {
    std::string r1_path, r2_path, stats_tmp;
    std::string prefix = "ACTTATCAGCCAACCTGTTA";
    int mm1 = 1;
    int win_p = 0, win_q = 20;
    int64_t maxreads = -1;
    bool r2_relaxed = false;   // fallback R2 parse anchored on const2 only (low-diversity R2 miscalls const1)
    int umi_len = 9;
    int const2_mm = 2;

    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--r1" && i + 1 < argc) r1_path = argv[++i];
        else if (arg == "--r2" && i + 1 < argc) r2_path = argv[++i];
        else if (arg == "--stats-tmp" && i + 1 < argc) stats_tmp = argv[++i];
        else if (arg == "--prefix" && i + 1 < argc) prefix = argv[++i];
        else if (arg == "--mm" && i + 1 < argc) mm1 = std::atoi(argv[++i]);
        else if (arg == "--maxreads" && i + 1 < argc) maxreads = std::atoll(argv[++i]);
        else if (arg == "--r2-relaxed") r2_relaxed = true;
        else if (arg == "--umi-len" && i + 1 < argc) umi_len = std::atoi(argv[++i]);
        else if (arg == "--const2-mm" && i + 1 < argc) const2_mm = std::atoi(argv[++i]);
        else if (arg == "--window" && i + 1 < argc) {
            std::string w = argv[++i];
            auto comma = w.find(',');
            if (comma != std::string::npos) {
                win_p = std::atoi(w.substr(0, comma).c_str());
                win_q = std::atoi(w.substr(comma + 1).c_str());
            }
        }
    }
    if (r1_path.empty() || r2_path.empty() || stats_tmp.empty()) {
        std::cerr << "Usage: fast_tpp extract --r1 R1 --r2 R2 --stats-tmp FILE [--maxreads N]\n";
        return 1;
    }

    const char* tn_c = prefix.c_str();
    const int lenTn = static_cast<int>(prefix.size());
    const char* ADAPTER2 = "TACCACGACCA";
    const int lenADAP = 11;
    const char* const1 = "GATGGCCGGTGGATTTGTG";
    const int nconst1 = 19;
    const char* const2 = "TGGTCGTGGTAT";
    const int nconst2 = 12;
    const char* const3 = "TAACAGGTTGGCTGATAAG";
    const int nconst3 = 19;

    const std::string primer_seq = "CTAGAGGGCCCAATTCGCCCTATAGTGAGT";
    const std::string vector_seq = "CTAGACCGTCCAGTCTGGCAGGCCGGAAAC";
    const std::string adapter_seq = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
    const std::string himar1_full = "ACTTATCAGCCAACCTGTTA";
    const std::string himar1_short = "ACTTATCAGCCAACC";

    // Drop any stats left by an earlier run, so count can never pair this stream with stale stats.
    std::remove(stats_tmp.c_str());

    FastqReader fq1(r1_path);
    FastqReader fq2(r2_path);

    // Large stdout buffer (4 MB) for fast piping into bwa mem -p
    static char outbuf[4 << 20];
    std::setvbuf(stdout, outbuf, _IOFBF, sizeof(outbuf));

    int64_t tot_reads = 0;
    int64_t truncated_reads = 0;
    int64_t tot_tgtta = 0;
    int64_t nprimer = 0, nvector = 0, nadapter = 0, misprimed = 0;
    int64_t sum_r1_len = 0, sum_r2_len = 0;
    int64_t r2_strict_ok = 0, r2_relaxed_ok = 0;
    int read_length = 0;

    std::string r1, r2, id1, id2;
    std::string out_chunk;
    out_chunk.reserve(1 << 20);

    while (true) {
        const bool ok1 = fq1.next_seq(r1, id1);
        const bool ok2 = fq2.next_seq(r2, id2);
        if (ok1 != ok2) {
            const FastqReader& shorter = ok1 ? fq2 : fq1;
            std::cerr << "Error: R1 and R2 have different numbers of reads: " << shorter.path()
                      << " ended after " << shorter.records() << " records but its mate file continues\n";
            return 1;
        }
        if (!ok1) break;
        if (id1 != id2) {
            std::cerr << "Error: R1/R2 out of sync at record " << (tot_reads + 1) << ": '" << id1
                      << "' vs '" << id2 << "'\n";
            return 1;
        }
        if (tot_reads == 0) read_length = static_cast<int>(r1.size());
        ++tot_reads;
        if (tot_reads % 10000000 == 0) {
            std::cerr << "[fast_tpp extract] " << (tot_reads / 1000000) << "M read pairs processed ("
                      << (tot_tgtta / 1000000) << "M valid Tn)\n";
        }

        const int r1len = static_cast<int>(r1.size());
        int a = mmfind1(r1, r1len, tn_c, lenTn, mm1);
        int b = mmfind1(r1, r1len, ADAPTER2, lenADAP, 1);

        if (a >= win_p && a <= win_q) {
            int gstart = a + lenTn;
            int gend = r1len;
            if (b != -1) {
                gend = b;
                ++truncated_reads;
            }
            if (gend - gstart >= 20) {
                ++tot_tgtta;
                std::string t1 = r1.substr(gstart, gend - gstart);
                sum_r1_len += static_cast<int64_t>(t1.size());

                if (t1.find(primer_seq) != std::string::npos) ++nprimer;
                if (t1.find(vector_seq) != std::string::npos) ++nvector;
                if (t1.find(adapter_seq) != std::string::npos) ++nadapter;
                if (t1.find(himar1_short) != std::string::npos && t1.find(himar1_full) == std::string::npos) ++misprimed;

                // R2 barcode + genomic extraction (exact pytransit extract_barcodes)
                const int r2len = static_cast<int>(r2.size());
                int a2 = mmfind1(r2, r2len, const1, nconst1, mm1);
                int b2 = mmfind1(r2, r2len, const2, nconst2, mm1);
                int c2 = mmfind1(r2, r2len, const3, nconst3, mm1);
                int bstart = a2 + nconst1;
                int bend = b2;
                int g2start = b2 + nconst2;
                int g2end = r2len;
                if (c2 != -1 && c2 - g2start > 20) g2end = c2;

                std::string barcode, genomic2;
                bool strict_fail = (a2 == -1 || bend < bstart + 5 || bend > bstart + 15);
                if (strict_fail && r2_relaxed) {
                    // const1 is read in the first ~21 R2 cycles, which are monotemplate and
                    // systematically miscalled (T->C, G->A) on 2-colour SBS. Anchor on const2,
                    // which follows the UMI and is read after cluster calibration recovers.
                    int b3 = mmfind1(r2, std::min(r2len, umi_len + 10 + 30 + nconst2), const2, nconst2, const2_mm);
                    if (b3 >= umi_len + 10) {
                        bstart = b3 - umi_len; bend = b3; g2start = b3 + nconst2; g2end = r2len;
                        if (c2 != -1 && c2 - g2start > 20) g2end = c2;
                        strict_fail = false;
                        ++r2_relaxed_ok;
                    }
                } else if (!strict_fail) {
                    ++r2_strict_ok;
                }
                if (strict_fail) {
                    barcode = "XXXXXXXXXX";
                    genomic2 = "XXXXXXXXXX";
                } else {
                    barcode = r2.substr(bstart, bend - bstart);
                    if (g2start >= g2end) genomic2 = "XXX";
                    else genomic2 = r2.substr(g2start, g2end - g2start);
                }
                sum_r2_len += static_cast<int64_t>(genomic2.size());

                // Emit interleaved FASTA with barcode embedded in read name
                out_chunk.push_back('>');
                out_chunk.append(std::to_string(tot_tgtta));
                out_chunk.push_back('|');
                out_chunk.append(barcode);
                out_chunk.push_back('\n');
                out_chunk.append(t1);
                out_chunk.push_back('\n');
                out_chunk.push_back('>');
                out_chunk.append(std::to_string(tot_tgtta));
                out_chunk.push_back('|');
                out_chunk.append(barcode);
                out_chunk.push_back('\n');
                out_chunk.append(genomic2);
                out_chunk.push_back('\n');

                if (out_chunk.size() >= (1 << 19)) {
                    std::fwrite(out_chunk.data(), 1, out_chunk.size(), stdout);
                    out_chunk.clear();
                }
            }
        }
        if (maxreads > 0 && tot_reads >= maxreads) break;
    }

    if (!out_chunk.empty()) {
        std::fwrite(out_chunk.data(), 1, out_chunk.size(), stdout);
        out_chunk.clear();
    }

    // Write extraction stats BEFORE flushing/closing stdout so downstream count sees complete file
    std::string tmp_part = stats_tmp + ".part";
    {
        std::ofstream sf(tmp_part);
        sf << "tot_reads\t" << tot_reads << "\n"
           << "truncated_reads\t" << truncated_reads << "\n"
           << "tot_tgtta\t" << tot_tgtta << "\n"
           << "nprimer\t" << nprimer << "\n"
           << "nvector\t" << nvector << "\n"
           << "nadapter\t" << nadapter << "\n"
           << "misprimed\t" << misprimed << "\n"
           << "read_length\t" << read_length << "\n"
           << "sum_r1_len\t" << sum_r1_len << "\n"
           << "sum_r2_len\t" << sum_r2_len << "\n"
           << "r2_strict_ok\t" << r2_strict_ok << "\n"
           << "r2_relaxed_ok\t" << r2_relaxed_ok << "\n";
    }
    std::rename(tmp_part.c_str(), stats_tmp.c_str());
    std::fflush(stdout);
    std::cerr << "[fast_tpp extract] Done: " << tot_reads << " pairs read, " << tot_tgtta << " valid Tn pairs sent to BWA\n";
    return 0;
}

struct TemplateKey {
    int32_t tlen;
    char strand;
    std::string bc;
    bool operator==(const TemplateKey& o) const {
        return tlen == o.tlen && strand == o.strand && bc == o.bc;
    }
};

struct TemplateKeyHash {
    size_t operator()(const TemplateKey& k) const {
        size_t h = std::hash<std::string>()(k.bc);
        h ^= (static_cast<size_t>(static_cast<uint32_t>(k.tlen)) + 0x9e3779b9 + (h << 6) + (h >> 2));
        h ^= (static_cast<size_t>(k.strand) << 1);
        return h;
    }
};

struct TASite {
    int coord;
    uint32_t fwd_reads = 0;
    uint32_t rev_reads = 0;
    std::unordered_set<TemplateKey, TemplateKeyHash> uniq;
};

static double pearson_corr(const std::vector<double>& x, const std::vector<double>& y) {
    size_t n = x.size();
    if (n < 2) return std::nan("");
    double mx = 0.0, my = 0.0;
    for (size_t i = 0; i < n; ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    double num = 0.0, dx2 = 0.0, dy2 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double dx = x[i] - mx, dy = y[i] - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    double den = std::sqrt(dx2 * dy2);
    return den > 0.0 ? num / den : std::nan("");
}

static int cmd_count(int argc, char** argv) {
    std::string ref_path, stats_tmp, out_prefix, r1_path, r2_path, bwa_flags;
    bool allow_improper = false;

    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--ref" && i + 1 < argc) ref_path = argv[++i];
        else if (arg == "--stats-tmp" && i + 1 < argc) stats_tmp = argv[++i];
        else if (arg == "--output" && i + 1 < argc) out_prefix = argv[++i];
        else if (arg == "--r1" && i + 1 < argc) r1_path = argv[++i];
        else if (arg == "--r2" && i + 1 < argc) r2_path = argv[++i];
        else if (arg == "--bwa-flags" && i + 1 < argc) bwa_flags = argv[++i];
        else if (arg == "--allow-improper") allow_improper = true;
    }
    if (ref_path.empty() || out_prefix.empty()) {
        std::cerr << "Usage: fast_tpp count --ref REF --stats-tmp FILE --output PREFIX\n";
        return 1;
    }

    // Load reference genome (single chromosome or first replicon) & index all TA coordinates
    std::string chrom_name, seq;
    {
        std::ifstream rf(ref_path);
        if (!rf) { std::cerr << "Error: cannot open ref " << ref_path << "\n"; return 1; }
        std::string line;
        while (std::getline(rf, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (!chrom_name.empty()) break; // single replicon (ATCC 19977 chr)
                std::istringstream iss(line.substr(1));
                iss >> chrom_name;
            } else {
                for (char c : line) seq.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
            }
        }
    }

    std::vector<TASite> sites;
    std::vector<int32_t> pos_to_idx(seq.size() + 16, -1);
    for (size_t i = 0; i + 1 < seq.size(); ++i) {
        if (seq[i] == 'T' && seq[i + 1] == 'A') {
            int coord = static_cast<int>(i) + 1;
            pos_to_idx[coord] = static_cast<int32_t>(sites.size());
            sites.push_back(TASite{coord});
        }
    }
    std::cerr << "[fast_tpp count] Loaded " << chrom_name << " (" << seq.size() << " bp, " << sites.size() << " TA sites)\n";

    // Stream SAM from stdin
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    int64_t r1_mapped = 0, r2_mapped = 0, proper_pairs = 0, improper_pairs = 0, mapped = 0;
    int64_t primary_r1 = 0;  // one per pair sent by extract; checked against its tot_tgtta below
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty() || line[0] == '@') continue;
        // Parse SAM tab fields: 0=QNAME, 1=FLAG, 2=RNAME, 3=POS, 4=MAPQ, 5=CIGAR, 6=RNEXT, 7=PNEXT, 8=TLEN, 9=SEQ
        const char* p = line.c_str();
        const char* f[10];
        int flen[10];
        int col = 0;
        const char* cur = p;
        while (col < 10) {
            const char* tab = std::strchr(cur, '\t');
            if (!tab) {
                f[col] = cur;
                flen[col] = static_cast<int>(std::strlen(cur));
                ++col;
                break;
            }
            f[col] = cur;
            flen[col] = static_cast<int>(tab - cur);
            cur = tab + 1;
            ++col;
        }
        if (col < 10) continue;

        int flag = std::atoi(f[1]);
        if ((flag & 0x40) && !(flag & 0x900)) ++primary_r1;

        // Check soft-clip 'S' in CIGAR (field 5)
        if (std::memchr(f[5], 'S', static_cast<size_t>(flen[5])) != nullptr) continue;

        bool is_r1 = (flag & 0x40) != 0;
        bool r1_unmapped = (flag & 0x4) != 0;
        bool r2_unmapped = (flag & 0x8) != 0;
        if (is_r1 && !r1_unmapped) ++r1_mapped;
        if (is_r1 && !r2_unmapped) ++r2_mapped;

        // Extract barcode from QNAME ("idx|barcode")
        const char* pipe = static_cast<const char*>(std::memchr(f[0], '|', static_cast<size_t>(flen[0])));
        if (!pipe) continue;
        const char* bc_ptr = pipe + 1;
        int bc_len = static_cast<int>((f[0] + flen[0]) - bc_ptr);
        if (bc_len == 10 && std::memcmp(bc_ptr, "XXXXXXXXXX", 10) == 0) continue;

        if (flag == 0 || flag == 16 || flag == 81 || flag == 83 || flag == 97 || flag == 99) {
            if (flag == 83 || flag == 99) ++proper_pairs;
            if (flag == 81 || flag == 97) {
                ++improper_pairs;
                if (!allow_improper) continue;
            }
            ++mapped;

            // Check replicon name matches
            if (static_cast<size_t>(flen[2]) != chrom_name.size() ||
                std::memcmp(f[2], chrom_name.data(), chrom_name.size()) != 0) {
                continue;
            }

            int pos = std::atoi(f[3]);
            int32_t tlen = static_cast<int32_t>(std::atoi(f[8]));
            bool is_rev = (flag & 0x10) != 0;
            char strand = is_rev ? 'R' : 'F';
            int delta = is_rev ? flen[9] : -2;
            pos += delta;

            if (pos >= 0 && static_cast<size_t>(pos) < pos_to_idx.size()) {
                int32_t idx = pos_to_idx[pos];
                if (idx >= 0) {
                    TASite& st = sites[idx];
                    if (is_rev) ++st.rev_reads;
                    else ++st.fwd_reads;
                    st.uniq.insert(TemplateKey{tlen, strand, std::string(bc_ptr, static_cast<size_t>(bc_len))});
                }
            }
        }
    }

    // Load extraction stats and check the stream was complete: extract writes its stats only after
    // emitting every pair, and bwa mem emits exactly one primary R1 record per pair. A missing stats
    // file or a count mismatch means extract or bwa died mid-stream (or the stats are stale).
    std::unordered_map<std::string, int64_t> est;
    if (!stats_tmp.empty()) {
        std::ifstream sf(stats_tmp);
        if (!sf) {
            std::cerr << "Error: extraction stats " << stats_tmp << " not found; fast_tpp extract did not finish. No output written.\n";
            return 1;
        }
        std::string k;
        int64_t v;
        while (sf >> k >> v) est[k] = v;
        if (est.find("tot_tgtta") == est.end() || est["tot_tgtta"] != primary_r1) {
            std::cerr << "Error: incomplete alignment stream: extract sent "
                      << (est.count("tot_tgtta") ? std::to_string(est["tot_tgtta"]) : std::string("?"))
                      << " pairs but " << primary_r1 << " primary R1 records arrived. No output written.\n";
            return 1;
        }
    } else {
        std::cerr << "Warning: no --stats-tmp given; cannot verify the alignment stream is complete.\n";
    }

    if (mapped == 0) {
        std::cerr << "Error: BWA was unable to map any reads to the genome.\n";
        return 1;
    }

    // Write .counts and .wig
    std::string counts_path = out_prefix + ".counts";
    std::string wig_path = out_prefix + ".wig";
    std::string stats_path = out_prefix + ".tn_stats";

    std::string ref_base = ref_path.substr(ref_path.find_last_of("/\\") + 1);
    std::string fi = ref_base.substr(0, ref_base.find('.'));
    std::string r1_base = r1_path.substr(r1_path.find_last_of("/\\") + 1);
    std::string r2_base = r2_path.substr(r2_path.find_last_of("/\\") + 1);

    // Write to .tmp and rename on success, so an interrupted run never leaves a final-looking file.
    const std::string tmp_sfx = ".tmp";
    std::ofstream cf(counts_path + tmp_sfx);
    std::ofstream wf(wig_path + tmp_sfx);
    cf << "coord\tFwd_Rd_Ct\tFwd_Templ_Ct\tRev_Rd_Ct\tRev_Templ_Ct\tTot_Rd_Ct\tTot_Templ_Ct\n";
    wf << "# Generated by fast_tpp from " << r1_base << " and " << r2_base << "\n";
    wf << "variableStep chrom=" << fi << "\n";

    int64_t total_rc = 0, total_tc = 0, tas_hit = 0, max_tc = 0, max_coord = 0;
    std::vector<double> fwd_vec, rev_vec, nz_rc, nz_tc;
    fwd_vec.reserve(sites.size());
    rev_vec.reserve(sites.size());

    for (const auto& st : sites) {
        uint32_t uf = 0, ur = 0;
        for (const auto& tk : st.uniq) {
            if (tk.strand == 'F') ++uf;
            else ++ur;
        }
        uint32_t tot_r = st.fwd_reads + st.rev_reads;
        uint32_t tot_u = uf + ur;
        cf << st.coord << "\t" << st.fwd_reads << "\t" << uf << "\t"
           << st.rev_reads << "\t" << ur << "\t" << tot_r << "\t" << tot_u << "\n";
        wf << st.coord << " " << tot_u << "\n";

        total_rc += tot_r;
        total_tc += tot_u;
        if (tot_r > 0) {
            ++tas_hit;
            nz_rc.push_back(static_cast<double>(tot_r));
            nz_tc.push_back(static_cast<double>(tot_u));
        }
        if (static_cast<int64_t>(tot_u) >= max_tc) {  // last of tied maxima, as TPP's stable sort
            max_tc = tot_u;
            max_coord = st.coord;
        }
        fwd_vec.push_back(static_cast<double>(st.fwd_reads));
        rev_vec.push_back(static_cast<double>(st.rev_reads));
    }

    double ratio = (total_rc > 0 && total_tc > 0) ? (double)total_rc / (double)total_tc : 0.0;
    double density = !sites.empty() ? (double)tas_hit / (double)sites.size() : 0.0;
    double nz_mean = tas_hit > 0 ? (double)total_tc / (double)tas_hit : 0.0;
    double fr_corr = pearson_corr(fwd_vec, rev_vec);
    double bc_corr = pearson_corr(nz_rc, nz_tc);

    int64_t tot_reads = est["tot_reads"];
    int64_t tot_tgtta = est["tot_tgtta"];
    int64_t trunc_r = est["truncated_reads"];
    int64_t nprimer = est["nprimer"];
    int64_t nvector = est["nvector"];
    int64_t nadapter = est["nadapter"];
    int64_t misprimed = est["misprimed"];
    double mean_r1 = tot_tgtta > 0 ? (double)est["sum_r1_len"] / (double)tot_tgtta : 0.0;
    double mean_r2 = tot_tgtta > 0 ? (double)est["sum_r2_len"] / (double)tot_tgtta : 0.0;

    std::time_t now = std::time(nullptr);
    char tbuf[64];
    std::strftime(tbuf, sizeof(tbuf), "%m/%d/%Y %H:%M:%S", std::localtime(&now));

    std::ofstream sf(stats_path + tmp_sfx);
    sf << "# title: Tn-Seq Pre-Processor (fast_tpp streaming)\n"
       << "# date: " << tbuf << "\n"
       << "# transposon type: Himar1\n"
       << "# protocol type: Sassetti\n"
       << "# bwa alg: mem\n"
       << "# bwa flags: " << bwa_flags << "\n"
       << "# read1: " << r1_path << "\n"
       << "# read2: " << r2_path << "\n"
       << "# ref_genome: " << ref_path << "\n"
       << "# replicon_ids: \n"
       << "# total_reads: " << tot_reads << "\n"
       << "# truncated_reads " << trunc_r << " (genomic inserts shorter than the read length; ADAP2 appears in read1)\n"
       << "# trimmed_reads (reads with valid Tn prefix, and insert size>20bp): " << tot_tgtta << "\n"
       << "# reads1_mapped: " << r1_mapped << "\n"
       << "# reads2_mapped: " << r2_mapped << "\n"
       << "# properly_mapped_read_pairs: " << proper_pairs << "\n"
       << "# improperly_mapped_read_pairs: " << improper_pairs << "\n"
       << "# mapped_reads: " << mapped << " (" << std::fixed << std::setprecision(1)
       << (tot_reads > 0 ? 100.0 * (double)mapped / (double)tot_reads : 0.0) << "%)\n"
       << "# read_count (TA sites only, for Himar1): " << total_rc << "\n"
       << "# template_count: " << total_tc << "\n"
       << "# template_ratio (reads per template): " << std::fixed << std::setprecision(2) << ratio << "\n"
       << "# TA_sites: " << sites.size() << "\n"
       << "# TAs_hit: " << tas_hit << "\n"
       << "# density: " << std::fixed << std::setprecision(3) << density << "\n"
       << "# max_count (among templates): " << max_tc << "\n"
       << "# max_site (coordinate): " << max_coord << "\n"
       << "# NZ_mean (among templates): " << std::fixed << std::setprecision(1) << nz_mean << "\n"
       << "# FR_corr (Fwd templates vs. Rev templates): " << std::fixed << std::setprecision(3) << fr_corr << "\n"
       << "# BC_corr (reads vs. templates, summed over both strands): " << std::fixed << std::setprecision(3) << bc_corr << "\n"
       << "# Break-down of total reads (" << tot_reads << "):\n"
       << "#  " << (tot_reads - tot_tgtta) << " reads (" << std::fixed << std::setprecision(1)
       << (tot_reads > 0 ? 100.0 * (double)(tot_reads - tot_tgtta) / (double)tot_reads : 0.0) << "%) lack the expected Tn prefix\n"
       << "# Break-down of trimmed reads with valid Tn prefix (" << tot_tgtta << "):\n"
       << "#  primer_matches: " << nprimer << " reads (" << std::fixed << std::setprecision(1)
       << (tot_tgtta > 0 ? 100.0 * (double)nprimer / (double)tot_tgtta : 0.0) << "%) contain CTAGAGGGCCCAATTCGCCCTATAGTGAGT (Himar1)\n"
       << "#  vector_matches: " << nvector << " reads (" << std::fixed << std::setprecision(1)
       << (tot_tgtta > 0 ? 100.0 * (double)nvector / (double)tot_tgtta : 0.0) << "%) contain CTAGACCGTCCAGTCTGGCAGGCCGGAAAC (phiMycoMarT7)\n"
       << "#  adapter_matches: " << nadapter << " reads (" << std::fixed << std::setprecision(1)
       << (tot_tgtta > 0 ? 100.0 * (double)nadapter / (double)tot_tgtta : 0.0) << "%) contain GATCGGAAGAGCACACGTCTGAACTCCAGTCAC (Illumina/TruSeq index)\n"
       << "#  misprimed_reads: " << misprimed << " reads (" << std::fixed << std::setprecision(1)
       << (tot_tgtta > 0 ? 100.0 * (double)misprimed / (double)tot_tgtta : 0.0) << "%) contain Himar1 prefix but don't end in TGTTA\n"
       << "# read_length: " << est["read_length"] << " bp\n"
       << "# mean_R1_genomic_length: " << std::fixed << std::setprecision(1) << mean_r1 << " bp\n"
       << "# mean_R2_genomic_length: " << std::fixed << std::setprecision(1) << mean_r2 << " bp\n";

    cf.close(); wf.close(); sf.close();
    if (!cf || !wf || !sf) {
        std::cerr << "Error: failed writing outputs for " << out_prefix << "\n";
        std::remove((counts_path + tmp_sfx).c_str());
        std::remove((wig_path + tmp_sfx).c_str());
        std::remove((stats_path + tmp_sfx).c_str());
        return 1;
    }
    // .wig last: the pipeline treats its presence as "sample done"
    if (std::rename((counts_path + tmp_sfx).c_str(), counts_path.c_str()) != 0 ||
        std::rename((stats_path + tmp_sfx).c_str(), stats_path.c_str()) != 0 ||
        std::rename((wig_path + tmp_sfx).c_str(), wig_path.c_str()) != 0) {
        std::cerr << "Error: could not rename outputs into place for " << out_prefix << "\n";
        return 1;
    }

    std::cerr << "[fast_tpp count] Done: mapped=" << mapped << ", templates=" << total_tc
              << ", TAs_hit=" << tas_hit << "/" << sites.size() << " (" << std::fixed << std::setprecision(1)
              << (100.0 * density) << "%), NZ_mean=" << nz_mean << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: fast_tpp <extract|count> ...\n";
        return 1;
    }
    std::string sub = argv[1];
    if (sub == "extract") return cmd_extract(argc, argv);
    if (sub == "count") return cmd_count(argc, argv);
    std::cerr << "Unknown subcommand: " << sub << "\n";
    return 1;
}
