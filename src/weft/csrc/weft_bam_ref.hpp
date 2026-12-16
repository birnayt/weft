#pragma once
// Native C++20/OpenMP BGZF/BAM Reference-Guided Splice-Graph Constructor & Parallel Locus Assembler
// Zero external dependencies beyond zlib (-lz, already linked).

#include <zlib.h>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace weft {

struct BamReadRec {
    int32_t ref_id = -1;
    int32_t start = 0;
    int32_t end = 0;
    uint16_t flag = 0;
    char strand = 0; // '+', '-', or 0 (unknown)
    float err_rate = 0.005f;
    std::string qname;
    std::string umi;
    std::string cb;
    std::vector<std::pair<int32_t, int32_t>> exons;
    std::vector<std::pair<int32_t, int32_t>> introns;
};

struct RefAssembledTx {
    std::string transcript_id;
    std::string gene_id;
    std::string chrom;
    char strand = '.';
    std::vector<std::pair<int32_t, int32_t>> exons; // 1-based inclusive [a, b]
    double abundance = 0.0;
    double tpm = 0.0;
    double delta_mdl = 0.0;
    bool phasing_certified = true;
    int n_unphased = 0;
};

static inline char rc_base_c(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

static inline std::string revcomp_ref(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[s.size() - 1 - i] = rc_base_c(s[i]);
    return r;
}

static inline bool gz_read_exact(gzFile fp, void* dst, size_t n) {
    uint8_t* p = static_cast<uint8_t*>(dst);
    size_t left = n;
    while (left > 0) {
        unsigned int chunk = static_cast<unsigned int>(std::min<size_t>(left, 1u << 28));
        int got = gzread(fp, p, chunk);
        if (got <= 0) return false;
        p += got;
        left -= static_cast<size_t>(got);
    }
    return true;
}

static inline int32_t read_le32(const uint8_t* p) {
    int32_t v;
    std::memcpy(&v, p, 4);
    return v;
}
static inline uint32_t read_leu32(const uint8_t* p) {
    uint32_t v;
    std::memcpy(&v, p, 4);
    return v;
}
static inline uint16_t read_leu16(const uint8_t* p) {
    uint16_t v;
    std::memcpy(&v, p, 2);
    return v;
}

static bool load_fasta_map(const std::string& path, std::unordered_map<std::string, std::string>& seqs) {
    if (path.empty()) return true;
    gzFile fp = gzopen(path.c_str(), "rb");
    if (!fp) return false;
    gzbuffer(fp, 1 << 20);
    std::vector<char> buf(1 << 20);
    std::string cur_name, cur_seq;
    while (gzgets(fp, buf.data(), static_cast<int>(buf.size()))) {
        size_t len = std::strlen(buf.data());
        while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r')) --len;
        if (len == 0) continue;
        if (buf[0] == '>') {
            if (!cur_name.empty()) seqs[cur_name] = std::move(cur_seq);
            cur_seq.clear();
            size_t sp = 1;
            while (sp < len && buf[sp] != ' ' && buf[sp] != '\t') ++sp;
            cur_name.assign(buf.data() + 1, sp - 1);
        } else {
            size_t old_sz = cur_seq.size();
            cur_seq.resize(old_sz + len);
            for (size_t i = 0; i < len; ++i) {
                char c = buf[i];
                cur_seq[old_sz + i] = (c >= 'a' && c <= 'z') ? static_cast<char>(c - 32) : c;
            }
        }
    }
    if (!cur_name.empty()) seqs[cur_name] = std::move(cur_seq);
    gzclose(fp);
    return true;
}

static inline int get_dinuc_motif_code(
    const std::string* chrom_seq, int32_t s, int32_t e, char strand, std::string& out_m
) {
    if (!chrom_seq || s < 0 || e <= s + 4 || static_cast<size_t>(e) > chrom_seq->size()) return 0;
    char d0 = (*chrom_seq)[s], d1 = (*chrom_seq)[s + 1];
    char a0 = (*chrom_seq)[e - 2], a1 = (*chrom_seq)[e - 1];
    out_m.resize(4);
    if (strand != '-') {
        out_m[0] = d0; out_m[1] = d1; out_m[2] = a0; out_m[3] = a1;
    } else {
        out_m[0] = rc_base_c(a1); out_m[1] = rc_base_c(a0);
        out_m[2] = rc_base_c(d1); out_m[3] = rc_base_c(d0);
    }
    return 1;
}

// Parse one coordinate-sorted BAM file directly via zlib BGZF stream!
// Returns 0 on success, -2 if cannot open, -4 if not a binary BAM file (caller falls back to pysam).
static int read_bam_bgzf(
    const std::string& path,
    std::vector<std::string>& ref_names,
    std::vector<int32_t>& ref_lens,
    std::unordered_map<std::string, int32_t>& ref_name_to_id,
    const std::unordered_map<std::string, std::string>& fasta_seqs,
    std::vector<BamReadRec>& out_reads,
    const std::string& umi_tag = "UB",
    const std::string& cb_tag = "CB"
) {
    {
        std::ifstream raw_f(path, std::ios::binary | std::ios::ate);
        if (!raw_f) return -2;
        std::streamoff fsz = raw_f.tellg();
        if (fsz < 2) return -4;
        uint8_t hdr2[2] = {0, 0};
        raw_f.seekg(0);
        raw_f.read(reinterpret_cast<char*>(hdr2), 2);
        if (hdr2[0] != 0x1fu || hdr2[1] != 0x8bu) return -4;
        if (fsz >= 16) {
            uint8_t bgzf_hdr[16] = {0};
            raw_f.seekg(0);
            raw_f.read(reinterpret_cast<char*>(bgzf_hdr), 16);
            bool is_bgzf = ((bgzf_hdr[3] & 0x04u) != 0 && bgzf_hdr[12] == 66 && bgzf_hdr[13] == 67);
            if (is_bgzf) {
                static const uint8_t kBgzfEof[28] = {
                    0x1f,0x8b,0x08,0x04,0x00,0x00,0x00,0x00,0x00,0xff,0x06,0x00,0x42,0x43,
                    0x02,0x00,0x1b,0x00,0x03,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00
                };
                if (fsz < 28) return -6;
                uint8_t tail28[28] = {0};
                raw_f.seekg(fsz - 28);
                raw_f.read(reinterpret_cast<char*>(tail28), 28);
                if (std::memcmp(tail28, kBgzfEof, 28) != 0) return -6;
            }
        }
    }

    gzFile fp = gzopen(path.c_str(), "rb");
    if (!fp) return -2;
    gzbuffer(fp, 1 << 20);

    char magic[4];
    if (!gz_read_exact(fp, magic, 4) || std::memcmp(magic, "BAM\1", 4) != 0) {
        gzclose(fp);
        return -4;
    }
    constexpr uint32_t kMaxText = 64u << 20;
    constexpr int32_t kMaxRefs = 2000000;
    constexpr uint32_t kMaxName = 4096u;
    constexpr uint32_t kMaxBlock = 64u << 20;

    uint32_t l_text = 0;
    if (!gz_read_exact(fp, &l_text, 4) || l_text > kMaxText) { gzclose(fp); return -6; }
    if (l_text > 0) {
        std::vector<char> skip(static_cast<size_t>(l_text));
        if (!gz_read_exact(fp, skip.data(), l_text)) { gzclose(fp); return -6; }
    }
    int32_t n_ref = 0;
    if (!gz_read_exact(fp, &n_ref, 4) || n_ref < 0 || n_ref > kMaxRefs) { gzclose(fp); return -6; }

    std::vector<int32_t> local_to_global(static_cast<size_t>(n_ref), -1);
    std::vector<const std::string*> local_fasta(static_cast<size_t>(n_ref), nullptr);
    for (int32_t i = 0; i < n_ref; ++i) {
        uint32_t l_name = 0;
        if (!gz_read_exact(fp, &l_name, 4) || l_name == 0 || l_name > kMaxName) { gzclose(fp); return -6; }
        std::string rname(static_cast<size_t>(l_name), '\0');
        if (!gz_read_exact(fp, rname.data(), l_name)) { gzclose(fp); return -6; }
        while (!rname.empty() && rname.back() == '\0') rname.pop_back();
        int32_t l_ref = 0;
        if (!gz_read_exact(fp, &l_ref, 4)) { gzclose(fp); return -4; }

        auto it = ref_name_to_id.find(rname);
        int32_t gid = -1;
        if (it == ref_name_to_id.end()) {
            gid = static_cast<int32_t>(ref_names.size());
            ref_names.push_back(rname);
            ref_lens.push_back(l_ref);
            ref_name_to_id[rname] = gid;
        } else {
            gid = it->second;
            if (l_ref > ref_lens[gid]) ref_lens[gid] = l_ref;
        }
        local_to_global[i] = gid;
        auto fit = fasta_seqs.find(rname);
        if (fit != fasta_seqs.end()) local_fasta[i] = &fit->second;
    }

    std::vector<uint8_t> rec_buf(65536);
    while (true) {
        uint8_t bsz_bytes[4];
        int got_b = gzread(fp, bsz_bytes, 4);
        if (got_b == 0) {
            int gz_err = 0;
            gzerror(fp, &gz_err);
            if (gz_err != Z_OK && gz_err != Z_STREAM_END) { gzclose(fp); return -6; }
            break;
        }
        if (got_b < 4) { gzclose(fp); return -6; }
        uint32_t block_size = read_leu32(bsz_bytes);
        if (block_size < 32u || block_size > kMaxBlock) { gzclose(fp); return -6; }
        size_t need = static_cast<size_t>(block_size);
        if (rec_buf.size() < need) rec_buf.resize(need + 4096u);
        if (!gz_read_exact(fp, rec_buf.data(), need)) { gzclose(fp); return -6; }

        const uint8_t* p = rec_buf.data();
        int32_t ref_id = read_le32(p);
        int32_t pos = read_le32(p + 4);
        uint32_t bin_mq_nl = read_leu32(p + 8);
        uint32_t l_read_name = bin_mq_nl & 0xFFu;
        uint32_t flag_nc = read_leu32(p + 12);
        uint16_t flag = static_cast<uint16_t>(flag_nc >> 16);
        uint32_t n_cigar_op = flag_nc & 0xFFFFu;
        int32_t l_seq = read_le32(p + 16);

        // Skip unmapped, secondary, QC-fail, supplementary
        if ((flag & 0x0B04u) != 0 || ref_id < 0 || ref_id >= n_ref || pos < 0 || n_cigar_op == 0) continue;

        size_t off = 32;
        if (off + l_read_name + 4u * n_cigar_op > block_size) continue;
        const char* qn_ptr = reinterpret_cast<const char*>(p + off);
        size_t qn_len = (l_read_name > 0 && qn_ptr[l_read_name - 1] == '\0') ? (l_read_name - 1) : l_read_name;
        off += l_read_name;

        // Parse CIGAR -> exons & introns (strictly CIGAR N >= 20 bp; D is deletion, never intron!)
        BamReadRec rec;
        rec.ref_id = local_to_global[ref_id];
        rec.flag = flag;
        rec.qname.assign(qn_ptr, qn_len);

        int32_t cur_pos = pos;
        int32_t cur_s = pos, cur_e = pos;
        int32_t aln_bp = 0, indel_bp = 0;
        for (uint32_t ci = 0; ci < n_cigar_op; ++ci) {
            uint32_t cop = read_leu32(p + off + 4u * ci);
            uint32_t op = cop & 0xFu;
            int32_t len = static_cast<int32_t>(cop >> 4);
            if (op == 0 || op == 7 || op == 8) { // M, =, X
                if (cur_e == cur_s) cur_s = cur_pos;
                cur_pos += len;
                cur_e = cur_pos;
                aln_bp += len;
            } else if (op == 2) { // D (deletion)
                if (cur_e == cur_s) cur_s = cur_pos;
                cur_pos += len;
                cur_e = cur_pos;
                indel_bp += len;
            } else if (op == 1) { // I (insertion)
                indel_bp += len;
            } else if (op == 3) { // N (splice intron)
                if (len >= 20) {
                    if (cur_e > cur_s) rec.exons.push_back({cur_s, cur_e});
                    rec.introns.push_back({cur_pos, cur_pos + len});
                    cur_pos += len;
                    cur_s = cur_pos;
                    cur_e = cur_pos;
                } else {
                    cur_pos += len;
                    cur_e = cur_pos;
                }
            }
        }
        if (cur_e > cur_s) rec.exons.push_back({cur_s, cur_e});
        if (rec.exons.empty()) continue;
        rec.start = rec.exons.front().first;
        rec.end = rec.exons.back().second;
        int32_t g_rlen = ref_lens[rec.ref_id];
        if (rec.start < 0 || (g_rlen > 0 && rec.end > g_rlen)) continue;

        // Skip seq & qual to parse aux tags (XS, ts, NM)
        off += 4u * n_cigar_op;
        size_t seq_bytes = static_cast<size_t>((l_seq + 1) / 2);
        size_t qual_bytes = static_cast<size_t>(l_seq);
        off += seq_bytes + qual_bytes;

        char xs_tag = 0, ts_tag = 0;
        int32_t nm_val = -1;
        while (off + 3 <= block_size) {
            char t0 = static_cast<char>(p[off]);
            char t1 = static_cast<char>(p[off + 1]);
            char vt = static_cast<char>(p[off + 2]);
            off += 3;
            auto is_xs = (t0 == 'X' && t1 == 'S');
            auto is_ts = (t0 == 't' && t1 == 's');
            auto is_nm = (t0 == 'N' && t1 == 'M');
            bool is_ub = (umi_tag.size() == 2 && t0 == umi_tag[0] && t1 == umi_tag[1]);
            bool is_cb = (cb_tag.size() == 2 && t0 == cb_tag[0] && t1 == cb_tag[1]);
            if (vt == 'A') {
                if (off + 1 > block_size) break;
                char val = static_cast<char>(p[off]);
                if (is_xs) xs_tag = val;
                else if (is_ts) ts_tag = val;
                off += 1;
            } else if (vt == 'c') {
                if (off + 1 > block_size) break;
                if (is_nm) nm_val = static_cast<int8_t>(p[off]);
                off += 1;
            } else if (vt == 'C') {
                if (off + 1 > block_size) break;
                if (is_nm) nm_val = static_cast<uint8_t>(p[off]);
                off += 1;
            } else if (vt == 's') {
                if (off + 2 > block_size) break;
                int16_t v; std::memcpy(&v, p + off, 2);
                if (is_nm) nm_val = v;
                off += 2;
            } else if (vt == 'S') {
                if (off + 2 > block_size) break;
                uint16_t v = read_leu16(p + off);
                if (is_nm) nm_val = v;
                off += 2;
            } else if (vt == 'i') {
                if (off + 4 > block_size) break;
                if (is_nm) nm_val = read_le32(p + off);
                off += 4;
            } else if (vt == 'I') {
                if (off + 4 > block_size) break;
                if (is_nm) nm_val = static_cast<int32_t>(read_leu32(p + off));
                off += 4;
            } else if (vt == 'f') {
                off += 4;
            } else if (vt == 'd') {
                off += 8;
            } else if (vt == 'Z' || vt == 'H') {
                size_t z_start = off;
                while (off < block_size && p[off] != 0) ++off;
                if (vt == 'Z') {
                    size_t zlen = off - z_start;
                    if (zlen == 1) {
                        char zv = static_cast<char>(p[z_start]);
                        if (zv == '+' || zv == '-') {
                            if (is_xs) xs_tag = zv;
                            else if (is_ts) ts_tag = zv;
                        }
                    }
                    if (zlen > 0) {
                        if (is_ub) rec.umi.assign(reinterpret_cast<const char*>(p + z_start), zlen);
                        else if (is_cb) rec.cb.assign(reinterpret_cast<const char*>(p + z_start), zlen);
                    }
                }
                if (off < block_size) ++off;
            } else if (vt == 'B') {
                if (off + 5 > block_size) break;
                char sub_t = static_cast<char>(p[off]);
                uint32_t cnt = read_leu32(p + off + 1);
                off += 5;
                size_t esz = 1;
                if (sub_t == 's' || sub_t == 'S') esz = 2;
                else if (sub_t == 'i' || sub_t == 'I' || sub_t == 'f') esz = 4;
                off += static_cast<size_t>(cnt) * esz;
            } else {
                break;
            }
        }

        // Empirical per-read error rate
        double er = 0.005;
        if (nm_val >= 0 && aln_bp > 0) {
            er = static_cast<double>(nm_val) / static_cast<double>(std::max(aln_bp, 1));
        } else if (aln_bp > 0) {
            er = static_cast<double>(indel_bp) / static_cast<double>(std::max(aln_bp, 1));
        }
        rec.err_rate = static_cast<float>(std::max(0.002, std::min(0.25, er)));

        // Strand from XS / ts / splice dinucleotides
        if (xs_tag == '+' || xs_tag == '-') {
            rec.strand = xs_tag;
        } else if (ts_tag == '+' || ts_tag == '-') {
            bool is_rev = (flag & 0x10u) != 0;
            if (ts_tag == '+') rec.strand = is_rev ? '-' : '+';
            else rec.strand = is_rev ? '+' : '-';
        } else if (!rec.introns.empty() && local_fasta[ref_id] != nullptr) {
            const std::string* fseq = local_fasta[ref_id];
            int vp = 0, vm = 0;
            std::string m_str;
            for (const auto& iv : rec.introns) {
                if (get_dinuc_motif_code(fseq, iv.first, iv.second, '+', m_str)) {
                    if (m_str == "GTAG" || m_str == "GCAG" || m_str == "ATAC") ++vp;
                    else if (m_str == "CTAC" || m_str == "CTGC" || m_str == "GTAT") ++vm;
                }
            }
            if (vp > vm) rec.strand = '+';
            else if (vm > vp) rec.strand = '-';
        }

        out_reads.push_back(std::move(rec));
    }

    gzclose(fp);
    return 0;
}

// Assemble one genomic same-strand locus in pure C++20 -> unified solve_locus_internal
static std::vector<RefAssembledTx> assemble_locus_ref_cpp(
    const std::string& chrom,
    char strand,
    int locus_idx,
    const std::vector<const BamReadRec*>& reads,
    const std::string* chrom_seq,
    int n_loci_total,
    double bg_density_per_bp,
    double phi_disp,
    bool use_umi = false
) {
    if (reads.size() < 2) return {};

    // 1. Snap & validate introns via inverse-variance Bayes posterior + local Channel-MDL
    std::map<std::pair<int32_t, int32_t>, int> raw_cnt;
    std::map<std::pair<int32_t, int32_t>, double> raw_err;
    for (const auto* r : reads) {
        for (size_t ii = 0; ii < r->introns.size(); ++ii) {
            const auto& iv = r->introns[ii];
            raw_cnt[iv] += 1;
            raw_err[iv] += r->err_rate;
        }
    }

    std::unordered_map<std::string, double> motif_cnts;
    double tot_m = 0.0;
    std::string m_tmp;
    if (chrom_seq && !raw_cnt.empty()) {
        for (const auto& kv : raw_cnt) {
            if (kv.second >= 2 && get_dinuc_motif_code(chrom_seq, kv.first.first, kv.first.second, strand, m_tmp)) {
                motif_cnts[m_tmp] += kv.second;
                tot_m += kv.second;
            }
        }
    }
    std::unordered_set<std::string> canon_motifs;
    if (tot_m > 0.0) {
        for (const auto& kv : motif_cnts) {
            if (kv.second >= 0.01 * tot_m) canon_motifs.insert(kv.first);
        }
    }
    auto is_canon = [&](int32_t s, int32_t e) -> bool {
        if (!chrom_seq || canon_motifs.empty()) return true;
        if (!get_dinuc_motif_code(chrom_seq, s, e, strand, m_tmp)) return false;
        return canon_motifs.count(m_tmp) > 0;
    };
    auto log_motif_prior = [&](int32_t s, int32_t e) -> double {
        if (!chrom_seq) return 0.0;
        if (!get_dinuc_motif_code(chrom_seq, s, e, strand, m_tmp)) return -5.5;
        double c = motif_cnts.count(m_tmp) ? motif_cnts[m_tmp] : 0.0;
        if (m_tmp == "GTAG") c += 50.0;
        else if (m_tmp == "GCAG" || m_tmp == "ATAC") c += 5.0;
        return std::log((c + 0.5) / (tot_m + 55.0 + 128.0));
    };

    std::vector<std::pair<int32_t, int32_t>> sorted_raw;
    sorted_raw.reserve(raw_cnt.size());
    for (const auto& kv : raw_cnt) sorted_raw.push_back(kv.first);
    std::sort(sorted_raw.begin(), sorted_raw.end(), [&](const auto& a, const auto& b) {
        if (raw_cnt[a] != raw_cnt[b]) return raw_cnt[a] > raw_cnt[b];
        return a < b;
    });

    struct IvCluster {
        int32_t as_, ae_;
        int rad;
        std::vector<std::pair<int32_t, int32_t>> members;
    };
    std::vector<IvCluster> clusters;
    std::unordered_map<int32_t, std::vector<int>> anchor_buckets;

    for (const auto& iv : sorted_raw) {
        int32_t s = iv.first, e = iv.second;
        double meps = raw_err[iv] / std::max(raw_cnt[iv], 1);
        bool ic = (chrom_seq && !canon_motifs.empty()) ? is_canon(s, e) : false;
        int rad = (meps < 0.015 && ic) ? 0 : std::max(1, std::min(8, static_cast<int>(std::ceil(2.5 * std::sqrt(meps * 25.0)))));
        int best_cid = -1, best_d = 1000000;
        if (rad > 0) {
            int32_t b0 = s / 32;
            for (int32_t b = b0 - 1; b <= b0 + 1; ++b) {
                auto bit = anchor_buckets.find(b);
                if (bit == anchor_buckets.end()) continue;
                for (int cid : bit->second) {
                    const auto& cl = clusters[cid];
                    if (ic && raw_cnt[iv] >= 2 && is_canon(cl.as_, cl.ae_) && (s != cl.as_ || e != cl.ae_)) {
                        int anchor_c = raw_cnt[cl.members[0]];
                        if (local_channel_mdl_branch_test(static_cast<double>(raw_cnt[iv]),
                                                          static_cast<double>(anchor_c + raw_cnt[iv]),
                                                          std::max(meps, 0.002), std::max(phi_disp, 0.05), 2,
                                                          std::max<int>(static_cast<int>(sorted_raw.size()), 1))) {
                            continue;
                        }
                    }
                    int reff = std::max(rad, cl.rad);
                    int ds = std::abs(s - cl.as_), de = std::abs(e - cl.ae_);
                    if (ds <= reff && de <= reff && ds + de < best_d) {
                        best_d = ds + de;
                        best_cid = cid;
                    }
                }
            }
        }
        if (best_cid >= 0) {
            clusters[best_cid].members.push_back(iv);
        } else {
            int cid = static_cast<int>(clusters.size());
            clusters.push_back({s, e, rad, {iv}});
            anchor_buckets[s / 32].push_back(cid);
        }
    }

    std::map<std::pair<int32_t, int32_t>, std::pair<int32_t, int32_t>> raw_to_snapped;
    std::map<std::pair<int32_t, int32_t>, double> intron_cnts, intron_meps;
    for (const auto& cl : clusters) {
        int tot_c = 0;
        double err_s = 0.0;
        for (const auto& m : cl.members) { tot_c += raw_cnt[m]; err_s += raw_err[m]; }
        double meps = err_s / std::max(tot_c, 1);
        std::set<std::pair<int32_t, int32_t>> cands(cl.members.begin(), cl.members.end());
        if (chrom_seq && meps >= 0.02) {
            int lim = std::min(cl.rad, 4);
            for (int ds = -lim; ds <= lim; ++ds) {
                for (int de = -lim; de <= lim; ++de) {
                    if (std::abs(ds) + std::abs(de) <= std::min(cl.rad, 5) && (cl.ae_ + de) - (cl.as_ + ds) >= 20)
                        cands.insert({cl.as_ + ds, cl.ae_ + de});
                }
            }
        }
        std::pair<int32_t, int32_t> best_c = cl.members[0];
        double best_sc = -1e18;
        for (const auto& c : cands) {
            double ll = 0.0;
            for (const auto& iv_m : cl.members) {
                double dm = std::abs(iv_m.first - c.first) + std::abs(iv_m.second - c.second);
                double em = raw_err[iv_m] / std::max(raw_cnt[iv_m], 1);
                double sig = std::max(0.3, 2.0 * std::sqrt(std::max(em, 0.002) * 25.0));
                ll -= raw_cnt[iv_m] * (dm / sig);
            }
            double sc = ll + log_motif_prior(c.first, c.second);
            if (sc > best_sc) { best_sc = sc; best_c = c; }
        }
        for (const auto& iv_m : cl.members) raw_to_snapped[iv_m] = best_c;
        intron_cnts[best_c] += static_cast<double>(tot_c);
        intron_meps[best_c] = meps;
    }

    // Donor/acceptor local depths
    std::map<int32_t, double> donor_d, acc_d;
    for (const auto& kv : intron_cnts) {
        donor_d[kv.first.first] += kv.second;
        acc_d[kv.first.second] += kv.second;
    }
    std::vector<int32_t> all_donors, all_accs;
    for (const auto& kv : donor_d) all_donors.push_back(kv.first);
    for (const auto& kv : acc_d) all_accs.push_back(kv.first);
    if (!all_donors.empty()) {
        for (const auto* r : reads) {
            for (const auto& bk : r->exons) {
                if (bk.second - bk.first < 10) continue;
                auto i0 = std::lower_bound(all_donors.begin(), all_donors.end(), bk.first + 5);
                auto i1 = std::upper_bound(all_donors.begin(), all_donors.end(), bk.second - 5);
                for (auto it = i0; it < i1; ++it) donor_d[*it] += 1.0;
                auto j0 = std::lower_bound(all_accs.begin(), all_accs.end(), bk.first + 5);
                auto j1 = std::upper_bound(all_accs.begin(), all_accs.end(), bk.second - 5);
                for (auto it = j0; it < j1; ++it) acc_d[*it] += 1.0;
            }
        }
    }

    double max_iv_cnt = 1.0;
    for (const auto& kv : intron_cnts) max_iv_cnt = std::max(max_iv_cnt, kv.second);
    std::set<std::pair<int32_t, int32_t>> valid_introns;
    int n_iv_tests = std::max(static_cast<int>(intron_cnts.size()), 1);
    for (const auto& kv : intron_cnts) {
        int32_t s = kv.first.first, e = kv.first.second;
        double cnt = kv.second;
        double pd = std::max({donor_d[s], acc_d[e], cnt});
        double meps = intron_meps[kv.first];
        bool ic = (chrom_seq && !canon_motifs.empty()) ? is_canon(s, e) : true;
        if (cnt < 2.0) continue;
        // Single continuous two-base junction error rate: meps^2 (1e-3 floor; 5x for non-canonical motifs)
        double eps_j = std::max(0.001, meps * meps) * (ic ? 1.0 : 5.0);
        double eff_p = ic ? pd : std::max(pd, 0.25 * max_iv_cnt);
        if (local_channel_mdl_branch_test(cnt, eff_p, std::min(0.25, eps_j),
                                          std::max(phi_disp, 0.05), ic ? 3 : 16, n_iv_tests)) {
            valid_introns.insert(kv.first);
        }
    }

    // 2. Split reads across invalid glitch introns into clean fragments
    struct CleanFrag {
        const BamReadRec* r;
        std::vector<std::pair<int32_t, int32_t>> blocks;
        std::vector<std::pair<int32_t, int32_t>> ivs;
    };
    std::vector<CleanFrag> clean_reads;
    clean_reads.reserve(reads.size());
    for (const auto* r : reads) {
        if (r->introns.empty()) {
            clean_reads.push_back({r, r->exons, {}});
            continue;
        }
        std::vector<std::pair<int32_t, int32_t>> cb, civ;
        int32_t seg_s = r->start;
        for (const auto& iv : r->introns) {
            auto it = raw_to_snapped.find(iv);
            if (it != raw_to_snapped.end() && valid_introns.count(it->second)) {
                auto sn = it->second;
                if (sn.first > seg_s) cb.push_back({seg_s, sn.first});
                civ.push_back(sn);
                seg_s = std::max(seg_s, sn.second);
            } else {
                if (!civ.empty()) {
                    if (iv.first > seg_s) cb.push_back({seg_s, iv.first});
                    clean_reads.push_back({r, std::move(cb), std::move(civ)});
                }
                cb.clear(); civ.clear();
                seg_s = iv.second;
            }
        }
        if (!civ.empty()) {
            if (r->end > seg_s) cb.push_back({seg_s, r->end});
            if (!cb.empty()) clean_reads.push_back({r, std::move(cb), std::move(civ)});
        }
    }
    if (clean_reads.size() < 2) return {};

    // 3. Sweep-line exonic coverage islands
    std::vector<std::pair<int32_t, int>> events;
    events.reserve(clean_reads.size() * 4);
    for (const auto& cf : clean_reads) {
        for (const auto& bk : cf.blocks) {
            if (bk.second > bk.first) {
                events.push_back({bk.first, 1});
                events.push_back({bk.second, -1});
            }
        }
    }
    if (events.empty()) return {};
    std::sort(events.begin(), events.end());
    int min_ex_d = 1;
    std::vector<std::pair<int32_t, int32_t>> islands;
    int cov = 0;
    int32_t isl_s = -1;
    size_t ie = 0;
    while (ie < events.size()) {
        int32_t pos = events[ie].first;
        while (ie < events.size() && events[ie].first == pos) { cov += events[ie].second; ++ie; }
        if (cov >= min_ex_d && isl_s < 0) isl_s = pos;
        else if (cov < min_ex_d && isl_s >= 0) {
            if (pos > isl_s) {
                if (!islands.empty() && isl_s - islands.back().second <= 5) islands.back().second = pos;
                else islands.push_back({isl_s, pos});
            }
            isl_s = -1;
        }
    }
    if (islands.empty()) return {};

    // Snap island boundaries <= 10 bp of validated splice sites
    std::vector<int32_t> splice_cuts;
    for (const auto& iv : valid_introns) { splice_cuts.push_back(iv.first); splice_cuts.push_back(iv.second); }
    std::sort(splice_cuts.begin(), splice_cuts.end());
    splice_cuts.erase(std::unique(splice_cuts.begin(), splice_cuts.end()), splice_cuts.end());

    std::vector<std::pair<int32_t, int32_t>> snapped;
    for (auto [ia, ib] : islands) {
        if (!splice_cuts.empty()) {
            auto it_a = std::lower_bound(splice_cuts.begin(), splice_cuts.end(), ia);
            if (it_a != splice_cuts.end() && std::abs(*it_a - ia) <= 10) ia = std::min(ia, *it_a);
            if (it_a != splice_cuts.begin() && std::abs(*(it_a - 1) - ia) <= 10) ia = std::min(ia, *(it_a - 1));
            auto it_b = std::lower_bound(splice_cuts.begin(), splice_cuts.end(), ib);
            if (it_b != splice_cuts.end() && std::abs(*it_b - ib) <= 10) ib = std::max(ib, *it_b);
            if (it_b != splice_cuts.begin() && std::abs(*(it_b - 1) - ib) <= 10) ib = std::max(ib, *(it_b - 1));
        }
        if (!snapped.empty() && ia <= snapped.back().second) snapped.back().second = std::max(snapped.back().second, ib);
        else snapped.push_back({ia, ib});
    }

    // Paired-end mate-bridged non-intronic dip closure
    if (snapped.size() >= 2 && !valid_introns.empty()) {
        std::unordered_map<std::string, std::vector<std::pair<int32_t, int32_t>>> by_q;
        for (const auto& cf : clean_reads) {
            if ((cf.r->flag & 0x1u) && !(cf.r->flag & 0x8u) && !cf.r->qname.empty()) {
                by_q[cf.r->qname].push_back({cf.blocks.front().first, cf.blocks.back().second});
            }
        }
        std::vector<std::pair<int32_t, int32_t>> bridges;
        for (auto& kv : by_q) {
            auto& sp = kv.second;
            if (sp.size() >= 2) {
                std::sort(sp.begin(), sp.end());
                if (sp.front().second < sp.back().first && sp.back().first - sp.front().second <= 350) {
                    bridges.push_back({sp.front().second, sp.back().first});
                }
            }
        }
        std::sort(bridges.begin(), bridges.end());
        std::vector<std::pair<int32_t, int32_t>> merged_i = {snapped[0]};
        for (size_t i = 1; i < snapped.size(); ++i) {
            auto [pa, pb] = merged_i.back();
            auto [ia, ib] = snapped[i];
            int32_t gap = ia - pb;
            bool iv_in_gap = false;
            for (const auto& iv : valid_introns) {
                if ((iv.first <= pb + 20 && iv.second >= ia - 20) ||
                    (iv.first >= pb - 10 && iv.first <= ia + 10) ||
                    (iv.second >= pb - 10 && iv.second <= ia + 10)) { iv_in_gap = true; break; }
            }
            if (!iv_in_gap && (gap <= 50 || (gap <= 350 && !bridges.empty()))) {
                bool bridged = (gap <= 50);
                for (const auto& br : bridges) {
                    if (br.first > pb + 2) break;
                    if (br.second >= ia - 2) { bridged = true; break; }
                }
                if (bridged) { merged_i.back().second = ib; continue; }
            }
            merged_i.push_back({ia, ib});
        }
        islands = std::move(merged_i);
    } else {
        islands = std::move(snapped);
    }

    // 4. Cut covered islands strictly at validated splice coordinates -> atomic intervals
    std::vector<std::pair<int32_t, int32_t>> raw_intervals;
    for (auto [ia, ib] : islands) {
        auto i0 = std::upper_bound(splice_cuts.begin(), splice_cuts.end(), ia);
        auto i1 = std::lower_bound(splice_cuts.begin(), splice_cuts.end(), ib);
        int32_t cur = ia;
        for (auto it = i0; it != i1; ++it) {
            if (*it > cur) raw_intervals.push_back({cur, *it});
            cur = *it;
        }
        if (ib > cur) raw_intervals.push_back({cur, ib});
    }
    if (raw_intervals.empty()) return {};

    // Prune pure retained-intron noise segments (same exact rule as ref_graph.py)
    int n_raw = static_cast<int>(raw_intervals.size());
    std::vector<double> seg_full(n_raw, 0.0), seg_ov(n_raw, 0.0);
    for (const auto& cf : clean_reads) {
        for (const auto& bk : cf.blocks) {
            auto it = std::lower_bound(raw_intervals.begin(), raw_intervals.end(), std::make_pair(bk.first, int32_t(-1)),
                [](const auto& a, const auto& b) { return a.second <= b.first; });
            for (int idx = static_cast<int>(it - raw_intervals.begin()); idx < n_raw; ++idx) {
                auto [ia, ib] = raw_intervals[idx];
                if (ia >= bk.second) break;
                int32_t ov = std::min(ib, bk.second) - std::max(ia, bk.first);
                if (ov > 0) {
                    int32_t ilen = ib - ia;
                    if (ov >= std::min(10, std::max(1, ilen / 2))) seg_ov[idx] += 1.0;
                    if (ov >= static_cast<int32_t>(0.8 * ilen) || (bk.first <= ia && bk.second >= ib)) seg_full[idx] += 1.0;
                }
            }
        }
    }

    std::vector<std::pair<int32_t, int32_t>> kept;
    for (int idx = 0; idx < n_raw; ++idx) {
        auto [ia, ib] = raw_intervals[idx];
        double skip_w = 0.0;
        for (const auto& iv : valid_introns) {
            if (iv.first <= ia && iv.second >= ib) skip_w += intron_cnts[iv];
        }
        bool is_canon_ex = false;
        for (const auto& iv : valid_introns) {
            if (iv.first == ib || iv.second == ia) { is_canon_ex = true; break; }
        }
        if (is_canon_ex) {
            if (seg_ov[idx] >= 1.0) kept.push_back({ia, ib});
            continue;
        }
        if (skip_w > 0.0) {
            if (ib - ia < 20) continue;  // exclude <20 bp intronic alignment overhang stubs
            double cov_s = seg_full[idx];
            if (cov_s < 2.0) continue;
            if (!local_channel_mdl_branch_test(cov_s, cov_s + skip_w, 0.05, std::max(phi_disp, 0.05), 2, std::max(n_raw, 1)))
                continue;
            kept.push_back({ia, ib});
        } else if (seg_ov[idx] >= 1.0) {
            if (valid_introns.empty() || seg_ov[idx] >= std::max(1.0, 0.01 * max_iv_cnt))
                kept.push_back({ia, ib});
        }
    }
    if (kept.empty()) return {};

    // Order nodes in transcript 5' -> 3' order!
    if (strand == '-') std::reverse(kept.begin(), kept.end());
    int n_nodes = static_cast<int>(kept.size());

    // Build genomic-sorted lookup table for fast O(log N) read-to-node mapping
    std::vector<std::tuple<int32_t, int32_t, int>> g_idx(n_nodes);
    for (int v = 0; v < n_nodes; ++v) g_idx[v] = {kept[v].first, kept[v].second, v};
    std::sort(g_idx.begin(), g_idx.end());

    // 5. Map each clean read fragment to node path + pair mates
    struct RawMeuRec {
        std::vector<int> path, mate_path;
        double weight = 1.0;
        int32_t start_bp = 0, end_bp = 0;
        float err_rate = 0.005f;
        std::string umi;
        std::string cb;
        bool is_single_mol_long = false;
    };
    auto map_blocks = [&](const std::vector<std::pair<int32_t, int32_t>>& blks) -> std::vector<int> {
        std::vector<int> nodes;
        for (const auto& bk : blks) {
            auto it = std::lower_bound(g_idx.begin(), g_idx.end(), bk.first,
                [](const auto& t, int32_t val) { return std::get<1>(t) <= val; });
            for (; it != g_idx.end(); ++it) {
                int32_t ia = std::get<0>(*it), ib = std::get<1>(*it);
                if (ia >= bk.second) break;
                int32_t ov = std::min(ib, bk.second) - std::max(ia, bk.first);
                if (ov >= std::min(5, std::max(1, (ib - ia) / 2))) nodes.push_back(std::get<2>(*it));
            }
        }
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
        return nodes;
    };

    std::unordered_map<std::string, std::vector<std::pair<std::vector<int>, const BamReadRec*>>> pe_groups;
    std::vector<RawMeuRec> raw_meus;
    raw_meus.reserve(clean_reads.size());
    for (const auto& cf : clean_reads) {
        auto p = map_blocks(cf.blocks);
        if (p.empty()) continue;
        bool is_paired = ((cf.r->flag & 0x1u) != 0) && ((cf.r->flag & 0x8u) == 0);
        if (is_paired && !cf.r->qname.empty()) {
            pe_groups[cf.r->qname].push_back({std::move(p), cf.r});
        } else {
            int32_t aln_bp = 0;
            for (const auto& bk : cf.blocks) aln_bp += (bk.second - bk.first);
            bool sml = ((cf.r->flag & 0x1u) == 0) && (aln_bp >= 250) && ((cf.r->end - cf.r->start) >= 300);
            raw_meus.push_back({std::move(p), {}, 1.0, cf.r->start, cf.r->end, cf.r->err_rate, cf.r->umi, cf.r->cb, sml});
        }
    }
    for (auto& kv : pe_groups) {
        auto& ml = kv.second;
        if (ml.size() == 1) {
            raw_meus.push_back({std::move(ml[0].first), {}, 1.0, ml[0].second->start, ml[0].second->end, ml[0].second->err_rate, ml[0].second->umi, ml[0].second->cb});
        } else {
            std::sort(ml.begin(), ml.end(), [](const auto& a, const auto& b) { return a.first.front() < b.first.front(); });
            const auto& p1 = ml[0].first;
            const auto& p2 = ml[1].first;
            int32_t sb = std::min(ml[0].second->start, ml[1].second->start);
            int32_t eb = std::max(ml[0].second->end, ml[1].second->end);
            float er = std::min(ml[0].second->err_rate, ml[1].second->err_rate);
            if (p1.back() >= p2.front()) {
                int jpos = -1;
                for (size_t k_i = 0; k_i < p1.size(); ++k_i) if (p1[k_i] == p2.front()) { jpos = static_cast<int>(k_i); break; }
                bool compat = (jpos >= 0);
                if (compat) {
                    for (size_t k_i = 0; k_i + static_cast<size_t>(jpos) < p1.size() && k_i < p2.size(); ++k_i) {
                        if (p1[static_cast<size_t>(jpos) + k_i] != p2[k_i]) { compat = false; break; }
                    }
                }
                if (compat) {
                    std::vector<int> comb(p1.begin(), p1.begin() + jpos);
                    comb.insert(comb.end(), p2.begin(), p2.end());
                    raw_meus.push_back({std::move(comb), {}, 1.0, sb, eb, er, !ml[0].second->umi.empty() ? ml[0].second->umi : ml[1].second->umi, !ml[0].second->cb.empty() ? ml[0].second->cb : ml[1].second->cb});
                } else {
                    raw_meus.push_back({p1, {}, 1.0, ml[0].second->start, ml[0].second->end, ml[0].second->err_rate, ml[0].second->umi, ml[0].second->cb});
                    raw_meus.push_back({p2, {}, 1.0, ml[1].second->start, ml[1].second->end, ml[1].second->err_rate, ml[1].second->umi, ml[1].second->cb});
                }
            } else {
                raw_meus.push_back({p1, p2, 1.0, sb, eb, er, !ml[0].second->umi.empty() ? ml[0].second->umi : ml[1].second->umi, !ml[0].second->cb.empty() ? ml[0].second->cb : ml[1].second->cb});
            }
        }
    }
    if (raw_meus.empty()) return {};

    // Smooth, strictly monotone duplicate shrinkage (bulk) OR compatible Hamming-1 UMI consensus-union (UMI-tagged)
    std::vector<RawMeuRec> dedup_meus;
    bool locus_has_umi = false;
    if (use_umi) {
        for (const auto& m : raw_meus) if (!m.umi.empty()) { locus_has_umi = true; break; }
    }
    if (locus_has_umi) {
        // Group by (cb, umi); merge compatible Hamming-1 satellites via local channel-MDL; preserve start_bp & end_bp!
        auto paths_compat = [](const std::vector<int>& a, const std::vector<int>& b) -> bool {
            if (a.empty() || b.empty()) return true;
            if (a == b) return true;
            // Compatible iff one is a contiguous sub-sequence of the other, or their overlap matches node-for-node
            const auto& first = (a.front() <= b.front()) ? a : b;
            const auto& second = (a.front() <= b.front()) ? b : a;
            if (first.back() < second.front()) return true;
            int jp = -1;
            for (size_t i = 0; i < first.size(); ++i) if (first[i] == second.front()) { jp = static_cast<int>(i); break; }
            if (jp < 0) return false;
            for (size_t i = 0; i + static_cast<size_t>(jp) < first.size() && i < second.size(); ++i) {
                if (first[static_cast<size_t>(jp) + i] != second[i]) return false;
            }
            return true;
        };
        std::map<std::string, std::map<std::string, std::vector<const RawMeuRec*>>> by_cb_umi;
        for (const auto& m : raw_meus) {
            if (!m.umi.empty()) by_cb_umi[m.cb][m.umi].push_back(&m);
        }
        for (auto& [cb_str, umi_map] : by_cb_umi) {
            std::vector<std::string> umis;
            umis.reserve(umi_map.size());
            for (const auto& kv : umi_map) umis.push_back(kv.first);
            std::sort(umis.begin(), umis.end(), [&](const std::string& a, const std::string& b) {
                if (umi_map[a].size() != umi_map[b].size()) return umi_map[a].size() > umi_map[b].size();
                return a < b;
            });
            std::unordered_map<std::string, std::string> parent_of;
            for (const auto& u : umis) parent_of[u] = u;
            // Fast 1-mismatch neighbor merge via single-position substitution lookup (O(U * L))
            std::unordered_map<std::string, size_t> umi_pos;
            for (size_t idx = 0; idx < umis.size(); ++idx) umi_pos[umis[idx]] = idx;
            for (size_t idx = 0; idx < umis.size(); ++idx) {
                const std::string& u_maj = umis[idx];
                if (parent_of[u_maj] != u_maj) continue;
                const auto& maj_recs = umi_map[u_maj];
                size_t c_maj = maj_recs.size();
                if (c_maj < 2) continue;
                std::string probe = u_maj;
                static const char bases4[4] = {'A', 'C', 'G', 'T'};
                for (size_t pos = 0; pos < probe.size(); ++pos) {
                    char orig = probe[pos];
                    for (char nb : bases4) {
                        if (nb == orig) continue;
                        probe[pos] = nb;
                        auto it = umi_pos.find(probe);
                        if (it != umi_pos.end() && it->second > idx && parent_of[probe] == probe) {
                            const auto& min_recs = umi_map[probe];
                            size_t c_min = min_recs.size();
                            if (c_min < c_maj && !local_channel_mdl_branch_test(
                                    static_cast<double>(c_min), static_cast<double>(c_maj + c_min),
                                    0.005 * static_cast<double>(u_maj.size()), 0.05, 4, std::max<int>(static_cast<int>(umis.size()), 1))) {
                                if (paths_compat(maj_recs[0]->path, min_recs[0]->path)) {
                                    parent_of[probe] = u_maj;
                                }
                            }
                        }
                    }
                    probe[pos] = orig;
                }
            }
            std::map<std::string, std::vector<const RawMeuRec*>> groups;
            for (const auto& u : umis) {
                std::string p = parent_of[u];
                auto& dst = groups[p];
                const auto& src = umi_map[u];
                dst.insert(dst.end(), src.begin(), src.end());
            }
            size_t m_obs = groups.size();
            size_t u_len = umis.empty() ? 10 : umis[0].size();
            double space = std::pow(4.0, static_cast<double>(std::min<size_t>(u_len, 12)));
            double frac = std::min(0.9999, static_cast<double>(m_obs) / space);
            double w_mol = (frac > 1e-6) ? (-std::log(1.0 - frac) / frac) : 1.0;
            for (const auto& [root_u, grecs] : groups) {
                // Pick longest representative path in UMI group & preserve exact min(start_bp), max(end_bp)!
                const RawMeuRec* best = grecs[0];
                int32_t s_min = grecs[0]->start_bp, e_max = grecs[0]->end_bp;
                for (const auto* r : grecs) {
                    if (r->path.size() > best->path.size()) best = r;
                    s_min = std::min(s_min, r->start_bp);
                    e_max = std::max(e_max, r->end_bp);
                }
                dedup_meus.push_back({best->path, best->mate_path, w_mol, s_min, e_max, best->err_rate, root_u, cb_str, best->is_single_mol_long});
            }
        }
    } else {
        std::vector<RawMeuRec> pass_m, coord_m;
        for (auto& m : raw_meus) {
            if (m.start_bp == 0 && m.end_bp == 0) pass_m.push_back(std::move(m));
            else coord_m.push_back(std::move(m));
        }
        if (coord_m.empty()) {
            dedup_meus = std::move(pass_m);
        } else {
            using CKey = std::tuple<std::vector<int>, std::vector<int>, int32_t, int32_t>;
            std::map<CKey, double> c_tot;
            std::map<CKey, float> c_err;
            std::map<CKey, bool> c_sml;
            for (const auto& m : coord_m) {
                CKey k{m.path, m.mate_path, m.start_bp, m.end_bp};
                c_tot[k] += m.weight;
                if (!c_err.count(k)) c_err[k] = m.err_rate;
                if (m.is_single_mol_long) c_sml[k] = true;
            }
            std::vector<double> depths;
            depths.reserve(c_tot.size());
            for (const auto& kv : c_tot) depths.push_back(kv.second);
            std::sort(depths.begin(), depths.end());
            double med_d = depths.empty() ? 1.0 : depths[depths.size() / 2];
            double tau = std::max(5.0 * med_d, 10.0);
            dedup_meus = std::move(pass_m);
            dedup_meus.reserve(dedup_meus.size() + c_tot.size());
            for (const auto& kv : c_tot) {
                double c = kv.second;
                double w_eff = (c <= tau) ? c : (tau + std::log1p(c - tau));
                dedup_meus.push_back({std::get<0>(kv.first), std::get<1>(kv.first), w_eff,
                                      std::get<2>(kv.first), std::get<3>(kv.first), c_err[kv.first], "", "", c_sml[kv.first]});
            }
        }
    }

    // 6. Build directed SegmentDAG edges (strictly adjacent exons OR validated splice introns!)
    std::vector<double> node_w(n_nodes, 0.0), start_hits(n_nodes, 0.0), end_hits(n_nodes, 0.0), thru_in(n_nodes, 0.0), thru_out(n_nodes, 0.0);
    std::vector<std::vector<int32_t>> st_coords(n_nodes), en_coords(n_nodes);
    std::map<std::pair<int, int>, double> edge_w;

    for (const auto& m : dedup_meus) {
        for (int v : m.path) node_w[v] += m.weight;
        for (size_t i = 0; i + 1 < m.path.size(); ++i) {
            int u = m.path[i], v = m.path[i + 1];
            auto [ua, ub] = kept[u];
            auto [va, vb] = kept[v];
            bool ok_e = (strand != '-') ? ((ub == va) || valid_introns.count({ub, va})) : ((vb == ua) || valid_introns.count({vb, ua}));
            if (ok_e) edge_w[{u, v}] += m.weight;
        }
        for (int v : m.mate_path) node_w[v] += m.weight;
        for (size_t i = 0; i + 1 < m.mate_path.size(); ++i) {
            int u = m.mate_path[i], v = m.mate_path[i + 1];
            auto [ua, ub] = kept[u];
            auto [va, vb] = kept[v];
            bool ok_e = (strand != '-') ? ((ub == va) || valid_introns.count({ub, va})) : ((vb == ua) || valid_introns.count({vb, ua}));
            if (ok_e) edge_w[{u, v}] += m.weight;
        }
        int mf = m.path.front();
        int ml = m.mate_path.empty() ? m.path.back() : m.mate_path.back();
        if (m.is_single_mol_long && m.mate_path.empty() && m.path.size() >= 3) {
            start_hits[mf] += m.weight;
            end_hits[ml] += m.weight;
            int reps = std::min(10, std::max(1, static_cast<int>(std::round(m.weight))));
            for (int r_i = 0; r_i < reps; ++r_i) {
                st_coords[mf].push_back(strand != '-' ? m.start_bp : m.end_bp);
                en_coords[ml].push_back(strand != '-' ? m.end_bp : m.start_bp);
            }
        }
        for (size_t i = 1; i < m.path.size(); ++i) thru_in[m.path[i]] += m.weight;
        for (size_t i = 0; i + 1 < m.path.size(); ++i) thru_out[m.path[i]] += m.weight;
    }

    // Add valid splice/adjacency edges backed by read support or validated introns
    for (int u = 0; u < n_nodes; ++u) {
        auto [ua, ub] = kept[u];
        for (int v = u + 1; v < n_nodes; ++v) {
            auto [va, vb] = kept[v];
            bool is_sp = (strand != '-') ? (valid_introns.count({ub, va}) > 0) : (valid_introns.count({vb, ua}) > 0);
            if (is_sp && !edge_w.count({u, v})) {
                double ic = (strand != '-') ? intron_cnts[{ub, va}] : intron_cnts[{vb, ua}];
                edge_w[{u, v}] = std::max(1.0, ic);
            }
        }
    }

    SegmentDAG dag;
    dag.n_nodes = n_nodes;
    dag.lengths.resize(n_nodes);
    double sum_len = 0.0;
    for (int i = 0; i < n_nodes; ++i) {
        dag.lengths[i] = static_cast<double>(std::max(1, kept[i].second - kept[i].first));
        sum_len += dag.lengths[i];
    }
    dag.edges.assign(n_nodes, {});
    dag.in_edges.assign(n_nodes, {});
    std::set<std::pair<int, int>> edges_set;
    for (const auto& kv : edge_w) {
        if (kv.second > 0.0 && kv.first.first < kv.first.second) {
            dag.edges[kv.first.first].push_back(kv.first.second);
            dag.in_edges[kv.first.second].push_back(kv.first.first);
            edges_set.insert(kv.first);
        }
    }
    for (int i = 0; i < n_nodes; ++i) {
        std::sort(dag.edges[i].begin(), dag.edges[i].end());
        std::sort(dag.in_edges[i].begin(), dag.in_edges[i].end());
    }

    // Unique-bridge paired-end mate closure + MEU validation
    auto unique_bridge = [&](int a, int b) -> std::pair<bool, std::vector<int>> {
        if (edges_set.count({a, b})) return {true, {}};
        std::vector<std::vector<int>> found;
        std::vector<std::pair<int, std::vector<int>>> st = {{a, {}}};
        while (!st.empty() && found.size() <= 1) {
            auto [u, mid] = std::move(st.back()); st.pop_back();
            if (mid.size() >= 4) continue;
            for (int v : dag.edges[u]) {
                if (v > b) continue;
                if (v == b) { found.push_back(mid); if (found.size() > 1) break; }
                else {
                    auto nm = mid; nm.push_back(v);
                    st.push_back({v, std::move(nm)});
                }
            }
        }
        if (found.size() == 1) return {true, std::move(found[0])};
        return {false, {}};
    };

    std::vector<MEU> valid_meus;
    valid_meus.reserve(dedup_meus.size());
    for (const auto& m : dedup_meus) {
        bool ok = true;
        for (size_t i = 0; i + 1 < m.path.size(); ++i) if (!edges_set.count({m.path[i], m.path[i + 1]})) { ok = false; break; }
        if (ok) for (size_t i = 0; i + 1 < m.mate_path.size(); ++i) if (!edges_set.count({m.mate_path[i], m.mate_path[i + 1]})) { ok = false; break; }
        if (!ok) continue;
        if (!m.mate_path.empty() && m.path.back() < m.mate_path.front()) {
            auto [has_ub, br] = unique_bridge(m.path.back(), m.mate_path.front());
            if (has_ub) {
                std::vector<int> full = m.path;
                full.insert(full.end(), br.begin(), br.end());
                full.insert(full.end(), m.mate_path.begin(), m.mate_path.end());
                valid_meus.push_back({std::move(full), {}, m.weight});
                continue;
            }
        }
        valid_meus.push_back({m.path, m.mate_path, m.weight});
    }
    if (valid_meus.empty()) return {};

    // Start & end nodes (+ long-read internal alt-TSS/TES)
    dag.is_start.assign(n_nodes, 0);
    dag.is_end.assign(n_nodes, 0);
    for (int u = 0; u < n_nodes; ++u) {
        if (dag.in_edges[u].empty()) dag.is_start[u] = 1;
        if (dag.edges[u].empty()) dag.is_end[u] = 1;
    }
    auto is_sharp = [&](std::vector<int32_t>& cs, double ex_len) -> bool {
        if (cs.size() < 5u || ex_len < 40.0) return false;
        std::sort(cs.begin(), cs.end());
        double med = static_cast<double>(cs[cs.size() / 2]);
        int hits = 0;
        for (int32_t x : cs) if (std::abs(static_cast<double>(x) - med) <= 15.0) ++hits;
        double frac = static_cast<double>(hits) / static_cast<double>(cs.size());
        double uexp = std::min(1.0, 30.0 / std::max(ex_len, 1.0));
        return (frac >= std::max(0.45, 2.0 * uexp));
    };
    // Compute exact incoming/outgoing observed edge flow per node & empirical locus coverage decay rates (gamma_3p / gamma_5p)
    std::vector<double> fin_w(n_nodes, 0.0), fout_w(n_nodes, 0.0);
    for (const auto& kv : edge_w) {
        fin_w[kv.first.second] += kv.second;
        fout_w[kv.first.first] += kv.second;
    }
    // Leave-one-out empirical per-base coverage decay estimator (never contaminated by node u's own alt-TSS/TES step!)
    std::vector<std::pair<int, double>> lr_nodes;
    for (int u = 0; u < n_nodes; ++u) {
        if (!dag.in_edges[u].empty() && !dag.edges[u].empty() && fin_w[u] >= 2.0 && fout_w[u] >= 2.0 && dag.lengths[u] >= 20.0) {
            lr_nodes.push_back({u, std::log(fout_w[u] / fin_w[u]) / dag.lengths[u]});
        }
    }
    auto loo_median_decay = [&](int excl_u, double sign) -> double {
        std::vector<double> vals;
        vals.reserve(lr_nodes.size());
        for (const auto& kv : lr_nodes) {
            if (kv.first == excl_u) continue;
            vals.push_back(std::max(0.0, std::min(0.005, sign * kv.second)));
        }
        if (vals.empty()) return -1.0;
        std::sort(vals.begin(), vals.end());
        size_t m = vals.size();
        return (m % 2 == 1) ? vals[m / 2] : 0.5 * (vals[m / 2 - 1] + vals[m / 2]);
    };
    for (int u = 0; u < n_nodes; ++u) {
        if (!dag.in_edges[u].empty()) {
            bool peak_s = (start_hits[u] >= 5.0 && is_sharp(st_coords[u], dag.lengths[u]) &&
                           local_channel_mdl_branch_test(start_hits[u], start_hits[u] + thru_in[u], 0.05, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1)));
            double exc_s = fout_w[u] - fin_w[u];
            double g3_u = loo_median_decay(u, 1.0);
            double p0_s = (g3_u >= 0.0) ? std::min(0.95, 1.0 - 0.65 * std::exp(-g3_u * dag.lengths[u])) : 1.0;
            bool flow_s = (exc_s > 0.0 && g3_u >= 0.0 &&
                           local_channel_mdl_branch_test(exc_s, fout_w[u], p0_s, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1)));
            if (peak_s || flow_s) dag.is_start[u] = 1;
        }
        if (!dag.edges[u].empty()) {
            bool peak_e = (end_hits[u] >= 5.0 && is_sharp(en_coords[u], dag.lengths[u]) &&
                           local_channel_mdl_branch_test(end_hits[u], end_hits[u] + thru_out[u], 0.03, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1)));
            double exc_e = fin_w[u] - fout_w[u];
            double g5_u = loo_median_decay(u, -1.0);
            double p0_e = (g5_u >= 0.0) ? std::min(0.95, 1.0 - 0.65 * std::exp(-g5_u * dag.lengths[u])) : 1.0;
            bool flow_e = (exc_e > 0.0 && g5_u >= 0.0 &&
                           local_channel_mdl_branch_test(exc_e, fin_w[u], p0_e, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1)));
            if (peak_e || flow_e) dag.is_end[u] = 1;
        }
    }

    // Exact mixture mean read error rate -> junction-level eps_hat (calibrated for short, long, and hybrid mixtures!)
    double sum_e = 0.0;
    for (const auto& cf : clean_reads) sum_e += static_cast<double>(cf.r->err_rate);
    double mean_e = clean_reads.empty() ? 0.005 : (sum_e / static_cast<double>(clean_reads.size()));
    dag.node_counts = node_w;
    dag.n_loci_genome = n_loci_total;
    dag.locus_len_bp = std::max(sum_len, 100.0);
    dag.bg_density_per_bp = bg_density_per_bp;
    dag.eps_hat = std::max(0.001, mean_e * mean_e);
    dag.phi_disp = phi_disp;
    dag.alpha_fwer = 0.01;

    // Lossless MEU class aggregation before core solver (shrinks 100K-read loci to ~500 unique classes!)
    std::map<std::pair<std::vector<int>, std::vector<int>>, double> agg_m;
    for (const auto& m : valid_meus) agg_m[{m.path, m.mate_path}] += m.weight;
    std::vector<MEU> compact_meus;
    compact_meus.reserve(agg_m.size());
    for (const auto& kv : agg_m) compact_meus.push_back({kv.first.first, kv.first.second, kv.second});

    // 7. Invoke the EXACT SAME unified WEFT core solver!
    auto sol = solve_locus_internal(dag, compact_meus);
    if (sol.paths.empty()) return {};

    // Convert paths -> merged biological exons + deduplicate identical intron chains
    struct CandTx {
        std::vector<std::pair<int32_t, int32_t>> ic, ex;
        double abund;
    };
    std::vector<CandTx> cands;
    for (size_t i = 0; i < sol.paths.size(); ++i) {
        std::vector<std::pair<int32_t, int32_t>> raw_ex;
        for (int v : sol.paths[i]) raw_ex.push_back(kept[v]);
        std::sort(raw_ex.begin(), raw_ex.end());
        std::vector<std::pair<int32_t, int32_t>> m_ex;
        for (auto [a, b] : raw_ex) {
            if (!m_ex.empty() && m_ex.back().second == a) m_ex.back().second = b;
            else m_ex.push_back({a, b});
        }
        std::vector<std::pair<int32_t, int32_t>> ic;
        for (size_t k = 0; k + 1 < m_ex.size(); ++k) ic.push_back({m_ex[k].second, m_ex[k + 1].first});
        cands.push_back({std::move(ic), std::move(m_ex), sol.abundances[i]});
    }
    std::sort(cands.begin(), cands.end(), [](const CandTx& a, const CandTx& b) {
        if (a.ic.size() != b.ic.size()) return a.ic.size() > b.ic.size();
        return a.abund > b.abund;
    });

    std::vector<RefAssembledTx> out;
    std::map<std::vector<std::pair<int32_t, int32_t>>, size_t> chain_idx;
    std::string gid = "WEFT." + chrom + "." + std::to_string(locus_idx);
    for (auto& c : cands) {
        if (!c.ic.empty()) {
            auto it = chain_idx.find(c.ic);
            if (it != chain_idx.end()) {
                out[it->second].abundance += c.abund;
                continue;
            }
            chain_idx[c.ic] = out.size();
        }
        RefAssembledTx tx;
        tx.gene_id = gid;
        tx.transcript_id = gid + "." + std::to_string(out.size() + 1);
        tx.chrom = chrom;
        tx.strand = strand;
        tx.exons.reserve(c.ex.size());
        for (auto [a, b] : c.ex) tx.exons.push_back({a + 1, b});
        tx.abundance = c.abund;
        tx.delta_mdl = sol.delta_mdl;
        tx.phasing_certified = sol.unphased_bridges.empty();
        tx.n_unphased = static_cast<int>(sol.unphased_bridges.size());
        out.push_back(std::move(tx));
    }
    return out;
}

// End-to-end native C++20/OpenMP reference-guided BAM assembly pipeline!
static int run_ref_bam_pipeline(
    const std::vector<std::string>& bam_paths,
    const std::string& out_gtf,
    const std::string& ref_fasta,
    const std::string& out_fasta,
    int stranded_mode, // 0=auto, 1=forward, 2=reverse, 3=unstranded
    int threads,
    int use_umi,
    const std::string& umi_tag,
    const std::string& cb_tag,
    int* out_n_tx
) {
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads(threads);
#endif
    std::unordered_map<std::string, std::string> fasta_seqs;
    if (!ref_fasta.empty() && !load_fasta_map(ref_fasta, fasta_seqs)) return -2;

    std::vector<std::string> ref_names;
    std::vector<int32_t> ref_lens;
    std::unordered_map<std::string, int32_t> ref_map;
    std::vector<BamReadRec> all_reads;
    for (const auto& bp : bam_paths) {
        int rc = read_bam_bgzf(bp, ref_names, ref_lens, ref_map, fasta_seqs, all_reads, umi_tag, cb_tag);
        if (rc != 0) return rc;
    }

    // 1. Auto-detect library strandedness (0=auto, 1=forward, 2=reverse, 3=unstranded)
    int se_mode = 3, pe_mode = 3;
    if (stranded_mode == 1) { se_mode = pe_mode = 1; }
    else if (stranded_mode == 2) { se_mode = pe_mode = 2; }
    else if (stranded_mode == 3) { se_mode = pe_mode = 3; }
    else {
        int se_f = 0, se_r = 0, pe_f = 0, pe_r = 0;
        for (const auto& r : all_reads) {
            if (r.strand != '+' && r.strand != '-') continue;
            bool is_p = ((r.flag & 0x1u) != 0) && ((r.flag & 0x8u) == 0);
            bool is_rev = (r.flag & 0x10u) != 0;
            bool is_r1 = (r.flag & 0x40u) != 0;
            char rd = is_rev ? '-' : '+';
            if (!is_p) {
                if (r.strand == rd) ++se_f; else ++se_r;
            } else {
                bool f_match = is_r1 ? (r.strand == rd) : (r.strand != rd);
                if (f_match) ++pe_f; else ++pe_r;
            }
        }
        if (se_f + se_r >= 20) {
            if (static_cast<double>(se_f) / (se_f + se_r) >= 0.85) se_mode = 1;
            else if (static_cast<double>(se_r) / (se_f + se_r) >= 0.85) se_mode = 2;
        }
        if (pe_f + pe_r >= 20) {
            if (static_cast<double>(pe_f) / (pe_f + pe_r) >= 0.85) pe_mode = 1;
            else if (static_cast<double>(pe_r) / (pe_f + pe_r) >= 0.85) pe_mode = 2;
        }
    }

    // Assign strand to unspliced reads when library is stranded + count unspliced background
    uint64_t n_unspliced = 0;
    for (auto& r : all_reads) {
        if (r.introns.empty()) ++n_unspliced;
        if (r.strand == 0) {
            bool is_p = ((r.flag & 0x1u) != 0) && ((r.flag & 0x8u) == 0);
            int mode = is_p ? pe_mode : se_mode;
            if (mode == 1 || mode == 2) {
                bool is_rev = (r.flag & 0x10u) != 0;
                bool is_r1 = (r.flag & 0x40u) != 0;
                char rd = is_rev ? '-' : '+', od = is_rev ? '+' : '-';
                if (mode == 1) r.strand = (!is_p || is_r1) ? rd : od;
                else r.strand = (!is_p || is_r1) ? od : rd;
            }
        }
    }
    uint64_t total_g_bp = 1;
    for (int32_t l : ref_lens) total_g_bp += static_cast<uint64_t>(std::max(l, 0));
    double bg_density = static_cast<double>(n_unspliced) / static_cast<double>(total_g_bp);

    // 2. Group reads by chromosome, propagate splice strand across paired mates, partition into loci!
    int n_chrom = static_cast<int>(ref_names.size());
    std::vector<std::vector<BamReadRec*>> by_chrom(n_chrom);
    for (auto& r : all_reads) by_chrom[r.ref_id].push_back(&r);

    struct LocusJob {
        int ref_id;
        char strand;
        int locus_idx;
        std::vector<const BamReadRec*> reads;
    };
    std::vector<LocusJob> jobs;

    for (int cid = 0; cid < n_chrom; ++cid) {
        auto& rl = by_chrom[cid];
        if (rl.empty()) continue;

        std::unordered_map<std::string, char> q_strand;
        for (auto* r : rl) {
            if (((r->flag & 0x1u) != 0) && !(r->flag & 0x8u) && !r->qname.empty() && (r->strand == '+' || r->strand == '-'))
                q_strand[r->qname] = r->strand;
        }
        for (auto* r : rl) {
            if (((r->flag & 0x1u) != 0) && !(r->flag & 0x8u) && !r->qname.empty() && r->strand == 0) {
                auto it = q_strand.find(r->qname);
                if (it != q_strand.end()) r->strand = it->second;
            }
        }

        std::vector<const BamReadRec*> st_plus, st_minus, st_un;
        for (auto* r : rl) {
            if (r->strand == '+') st_plus.push_back(r);
            else if (r->strand == '-') st_minus.push_back(r);
            else st_un.push_back(r);
        }

        struct SpanLocus { char strand; int32_t s, e; std::vector<const BamReadRec*> rs; };
        std::vector<SpanLocus> cloci;

        auto cluster_frags = [&](const std::vector<const BamReadRec*>& src, char st_c) {
            if (src.empty()) return;
            std::unordered_map<std::string, std::vector<const BamReadRec*>> by_q;
            std::vector<std::tuple<int32_t, int32_t, std::vector<const BamReadRec*>>> frags;
            for (const auto* r : src) {
                if (((r->flag & 0x1u) != 0) && !(r->flag & 0x8u) && !r->qname.empty()) by_q[r->qname].push_back(r);
                else frags.push_back({r->start, r->end, {r}});
            }
            for (auto& kv : by_q) {
                auto& ql = kv.second;
                int32_t smin = ql[0]->start, emax = ql[0]->end;
                for (const auto* x : ql) { smin = std::min(smin, x->start); emax = std::max(emax, x->end); }
                if (ql.size() > 1 && emax - smin <= 25000) frags.push_back({smin, emax, std::move(ql)});
                else for (const auto* x : ql) frags.push_back({x->start, x->end, {x}});
            }
            std::sort(frags.begin(), frags.end(), [](const auto& a, const auto& b) { return std::get<0>(a) < std::get<0>(b); });
            std::vector<const BamReadRec*> cur = std::move(std::get<2>(frags[0]));
            int32_t cs = std::get<0>(frags[0]), ce = std::get<1>(frags[0]);
            for (size_t i = 1; i < frags.size(); ++i) {
                int32_t fs = std::get<0>(frags[i]), fe = std::get<1>(frags[i]);
                // Allow <= 50 bp non-intronic bundle gap on sparse low-depth fragments (exon-gap bundling)
                if (fs <= ce + 50) {
                    auto& fl = std::get<2>(frags[i]);
                    cur.insert(cur.end(), fl.begin(), fl.end());
                    ce = std::max(ce, fe);
                } else {
                    cloci.push_back({st_c, cs, ce, std::move(cur)});
                    cur = std::move(std::get<2>(frags[i]));
                    cs = fs; ce = fe;
                }
            }
            cloci.push_back({st_c, cs, ce, std::move(cur)});
        };

        cluster_frags(st_plus, '+');
        cluster_frags(st_minus, '-');

        // Build connected unstranded exon intervals FIRST so a 600-bp constitutive middle exon tiled by
        // unspliced reads bridges left and right same-strand spliced sub-loci into ONE intact gene locus!
        if (!st_un.empty()) {
            std::sort(st_un.begin(), st_un.end(), [](const auto* a, const auto* b) { return a->start < b->start; });
            // Group st_un into contiguous coverage spans (gap <= 50 bp)
            struct UnSpan { int32_t s, e; std::vector<const BamReadRec*> rs; };
            std::vector<UnSpan> uspans;
            for (const auto* r : st_un) {
                if (!uspans.empty() && r->start <= uspans.back().e + 50) {
                    uspans.back().rs.push_back(r);
                    uspans.back().e = std::max(uspans.back().e, r->end);
                } else {
                    uspans.push_back({r->start, r->end, {r}});
                }
            }
            // Attach each unstranded exon span to ALL overlapping stranded loci (and bridge same-strand loci it spans!)
            std::sort(cloci.begin(), cloci.end(), [](const auto& a, const auto& b) { return a.s < b.s; });
            std::vector<const BamReadRec*> leftover;
            size_t li = 0;
            for (auto& us : uspans) {
                while (li < cloci.size() && cloci[li].e + 50 < us.s) ++li;
                std::vector<size_t> hit_p, hit_m;
                for (size_t j = li; j < cloci.size() && cloci[j].s <= us.e + 50; ++j) {
                    if (us.s <= cloci[j].e + 50 && us.e + 50 >= cloci[j].s) {
                        if (cloci[j].strand == '+') hit_p.push_back(j);
                        else if (cloci[j].strand == '-') hit_m.push_back(j);
                    }
                }
                if (!hit_p.empty() || !hit_m.empty()) {
                    // Attach us.rs to the first hit of each matching strand, and expand span to bridge same-strand hits!
                    for (auto* hits : {&hit_p, &hit_m}) {
                        if (hits->empty()) continue;
                        size_t j0 = (*hits)[0];
                        cloci[j0].rs.insert(cloci[j0].rs.end(), us.rs.begin(), us.rs.end());
                        cloci[j0].s = std::min(cloci[j0].s, us.s);
                        cloci[j0].e = std::max(cloci[j0].e, us.e);
                        for (size_t k = 1; k < hits->size(); ++k) {
                            size_t jk = (*hits)[k];
                            cloci[j0].rs.insert(cloci[j0].rs.end(), cloci[jk].rs.begin(), cloci[jk].rs.end());
                            cloci[j0].s = std::min(cloci[j0].s, cloci[jk].s);
                            cloci[j0].e = std::max(cloci[j0].e, cloci[jk].e);
                            cloci[jk].rs.clear();
                            cloci[jk].e = cloci[jk].s - 1000;
                        }
                    }
                } else {
                    leftover.insert(leftover.end(), us.rs.begin(), us.rs.end());
                }
            }
            // Compact non-empty cloci
            std::vector<SpanLocus> active_cl;
            for (auto& sl : cloci) if (!sl.rs.empty()) active_cl.push_back(std::move(sl));
            cloci = std::move(active_cl);
            cluster_frags(leftover, '.');
        }

        int l_idx = 0;
        for (auto& sl : cloci) {
            ++l_idx;
            jobs.push_back({cid, sl.strand, l_idx, std::move(sl.rs)});
        }
    }

    int n_jobs = static_cast<int>(jobs.size());
    int n_loci_total = std::max(n_jobs, 1);
    std::vector<std::vector<RefAssembledTx>> per_job(n_jobs);

    // 3. Parallel OpenMP locus assembly across all CPU threads!
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < n_jobs; ++i) {
        const auto& job = jobs[i];
        const std::string& cname = ref_names[job.ref_id];
        auto fit = fasta_seqs.find(cname);
        const std::string* fptr = (fit != fasta_seqs.end()) ? &fit->second : nullptr;
        per_job[i] = assemble_locus_ref_cpp(cname, job.strand, job.locus_idx, job.reads, fptr, n_loci_total, bg_density, 0.05, use_umi != 0);
    }

    std::vector<RefAssembledTx> all_txs;
    for (auto& v : per_job) {
        for (auto& t : v) all_txs.push_back(std::move(t));
    }

    // 4. Compute TPM across all emitted transcripts
    double tot_rpk = 0.0;
    std::vector<double> rpks(all_txs.size(), 0.0);
    for (size_t i = 0; i < all_txs.size(); ++i) {
        double kb = 0.0;
        for (auto [a, b] : all_txs[i].exons) kb += static_cast<double>(b - a + 1);
        rpks[i] = all_txs[i].abundance / std::max(kb / 1000.0, 0.05);
        tot_rpk += rpks[i];
    }
    if (tot_rpk > 0.0) {
        for (size_t i = 0; i < all_txs.size(); ++i) all_txs[i].tpm = 1e6 * rpks[i] / tot_rpk;
    }

    // 5. Write standard GTF
    std::ofstream gf(out_gtf);
    if (!gf) return -2;
    gf << "# WEFT unified isoform transcriptome assembly (v0.2.0)\n";
    gf << std::fixed;
    for (const auto& tx : all_txs) {
        int32_t ts = tx.exons.front().first, te = tx.exons.back().second;
        gf << tx.chrom << "\tWEFT\ttranscript\t" << ts << "\t" << te << "\t1000\t" << tx.strand << "\t.\t"
           << "gene_id \"" << tx.gene_id << "\"; transcript_id \"" << tx.transcript_id
           << "\"; cov \"" << std::setprecision(2) << tx.abundance
           << "\"; TPM \"" << std::setprecision(2) << tx.tpm
           << "\"; delta_mdl \"" << std::setprecision(2) << tx.delta_mdl
           << "\"; phasing_certified \"" << (tx.phasing_certified ? 1 : 0)
           << "\"; unphased_bridges \"" << tx.n_unphased << "\";\n";
        for (size_t ei = 0; ei < tx.exons.size(); ++ei) {
            gf << tx.chrom << "\tWEFT\texon\t" << tx.exons[ei].first << "\t" << tx.exons[ei].second
               << "\t1000\t" << tx.strand << "\t.\t"
               << "gene_id \"" << tx.gene_id << "\"; transcript_id \"" << tx.transcript_id
               << "\"; exon_number \"" << (ei + 1) << "\";\n";
        }
    }
    gf.close();

    // 6. Optional spliced transcript FASTA
    if (!out_fasta.empty() && !fasta_seqs.empty()) {
        std::ofstream ff(out_fasta);
        if (!ff) return -2;
        for (const auto& tx : all_txs) {
            auto fit = fasta_seqs.find(tx.chrom);
            if (fit == fasta_seqs.end()) continue;
            const std::string& cs = fit->second;
            std::string seq;
            for (auto [a, b] : tx.exons) {
                int32_t s0 = std::max<int32_t>(0, a - 1);
                int32_t e0 = std::min<int32_t>(static_cast<int32_t>(cs.size()), b);
                if (e0 > s0) seq.append(cs, s0, e0 - s0);
            }
            if (tx.strand == '-') seq = revcomp_ref(seq);
            ff << ">" << tx.transcript_id << " gene=" << tx.gene_id
               << " cov=" << std::fixed << std::setprecision(2) << tx.abundance
               << " TPM=" << tx.tpm << " unphased_bridges=" << tx.n_unphased << "\n"
               << seq << "\n";
        }
    }

    if (out_n_tx) *out_n_tx = static_cast<int>(all_txs.size());
    return 0;
}

} // namespace weft
