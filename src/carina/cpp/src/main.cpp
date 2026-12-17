#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/short_sa_lcp.hpp"
#include "carina/carina_short_multik.hpp"
#include "carina/carina_ec_poa.hpp"
#include "carina/carina_phased_graph.hpp"

#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace carina;

int main(int argc, char** argv) {
    std::string fq1, fq2, out_fa, out_gfa, out_stats;
    int n_threads = 16;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if ((a == "--reads" || a == "-1") && i + 1 < argc) fq1 = argv[++i];
        else if ((a == "--reads2" || a == "-2") && i + 1 < argc) fq2 = argv[++i];
        else if ((a == "--out" || a == "-o") && i + 1 < argc) out_fa = argv[++i];
        else if (a == "--gfa" && i + 1 < argc) out_gfa = argv[++i];
        else if (a == "--stats" && i + 1 < argc) out_stats = argv[++i];
        else if ((a == "--threads" || a == "-t") && i + 1 < argc) n_threads = std::max(1, std::atoi(argv[++i]));
        else {
            std::cerr << "[ERROR] Unknown argument: " << a << "\n";
            return 2;
        }
    }
    if (fq1.empty() || out_fa.empty()) {
        std::cerr << "Usage: carina_core --reads <fq1[.gz]> [--reads2 <fq2[.gz]>] "
                     "--out <out.fa> [--gfa <out.gfa>] [--stats <out.json>] [--threads N]\n";
        return 2;
    }

    omp_set_num_threads(n_threads);
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    // 0. Fast O(1)-RAM streaming geometric span peek:
    // Checks whether any read in fq1 reaches the geometric randstrobe span (605 bp).
    // Short-read-only streams dispatch straight to iterative multi-k + paired-end threading
    // without loading multi-million read files twice.
    bool all_short_geom = true;
    size_t peek_count = 0;
    {
        gzFile gz = gzopen(fq1.c_str(), "rb");
        if (!gz) {
            std::cerr << "[ERROR] Cannot open input file: " << fq1 << "\n";
            return 2;
        }
        gzbuffer(gz, 1 << 20);
        std::vector<char> buf(65536);
        std::string line, seq, plus, qual;
        constexpr size_t GEOM_SPAN_BP = 605;
        while (gz_readline(gz, line, buf)) {
            if (line.empty()) continue;
            if (line[0] == '@') {
                if (!gz_readline(gz, seq, buf)) break;
                if (!gz_readline(gz, plus, buf)) break;
                if (!gz_readline(gz, qual, buf)) break;
                peek_count++;
                if (seq.size() >= GEOM_SPAN_BP) { all_short_geom = false; break; }
            } else if (line[0] == '>') {
                size_t slen = 0;
                while (gz_readline(gz, line, buf)) {
                    if (line.empty()) continue;
                    if (line[0] == '>') {
                        peek_count++;
                        if (slen >= GEOM_SPAN_BP) { all_short_geom = false; break; }
                        slen = 0;
                    } else {
                        slen += line.size();
                    }
                }
                if (slen > 0) {
                    peek_count++;
                    if (slen >= GEOM_SPAN_BP) all_short_geom = false;
                }
                break;
            }
        }
        int gz_err = Z_OK; gzerror(gz, &gz_err);
        bool eof_bad = all_short_geom && (gzeof(gz) == 0 || (gz_err != Z_OK && gz_err != Z_STREAM_END));
        int cl = gzclose(gz);
        if (eof_bad || (all_short_geom && cl != Z_OK)) { std::cerr << "[ERROR] Corrupt or truncated input: " << fq1 << "\n"; return 2; }
    }
    if (peek_count == 0) {
        std::ofstream ofs(out_fa);
        if (!out_gfa.empty()) write_gfa1(out_gfa, {});
        if (!out_stats.empty()) {
            std::ofstream sfs(out_stats);
            sfs << "{\n  \"mode\": \"empty\",\n  \"regimes_M\": 0,\n  \"n_contigs\": 0,\n  \"n_circular\": 0,\n  \"elapsed_s\": 0.0\n}\n";
        }
        return 0;
    }

    // -------------------------------------------------------------------------
    // Branch 1: Short-Read-Only Streams (< 605 bp) -> Iterative Multi-k + PE Threading
    // -------------------------------------------------------------------------
    if (all_short_geom) {
        return carina_short::assemble_short_multik(fq1, fq2, out_fa, out_gfa, out_stats, n_threads);
    }

    // -------------------------------------------------------------------------
    // Branch 2: Long-Read & Unlabeled Hybrid Streams
    //   Stage A: Canonical load + Unsupervised EM+BIC Regime Mixture (zero flags)
    //   Stage B: 2-Round Haplotype-Aware Read Error Correction (Windowed DAG POA)
    //   Stage C: Containment-First High-Depth Phased String Graph + Onodera Superbubbles
    //   Stage D: Haplotype-Partitioned Windowed DAG POA Contig Polishing on Raw Reads
    // -------------------------------------------------------------------------
    auto raw_reads = load_canonical_reads(fq1, fq2);
    if (raw_reads.empty()) {
        std::ofstream ofs(out_fa);
        if (!out_gfa.empty()) write_gfa1(out_gfa, {});
        return 0;
    }

    RegimeMixture raw_mix = fit_regime_mixture(raw_reads);
    std::cerr << "[CARINA] Loaded " << raw_reads.size() << " reads in " << std::fixed
              << std::setprecision(2) << elapsed() << "s | EM+BIC regimes M=" << raw_mix.M << "\n";
    for (const auto& rp : raw_mix.regimes) {
        std::cerr << "  Regime " << rp.id << ": n=" << rp.count
                  << " meanL=" << std::setprecision(0) << rp.mean_len
                  << " meanQ=" << std::setprecision(1) << rp.mean_q
                  << " short_geom=" << (rp.is_short ? 1 : 0) << "\n";
    }

    // Separate short & long indices in hybrid inputs
    std::vector<int> short_idx, long_idx;
    for (int i = 0; i < (int)raw_reads.size(); ++i) {
        if (raw_mix.regimes[raw_reads[i].regime].is_short) short_idx.push_back(i);
        else long_idx.push_back(i);
    }

    // Stage B: 2-Round Haplotype-Aware Windowed POA Read Error Correction on a working copy
    // (preserving raw_reads untouched for Stage D final POA contig polishing!)
    std::vector<RawRead> ec_reads = raw_reads;
    RegimeMixture ec_mix = raw_mix;
    EcStats ec_st = correct_long_reads_poa(ec_reads, ec_mix, n_threads);
    std::cerr << "[CARINA] Read EC (" << std::setprecision(2) << elapsed() << "s): corrected="
              << ec_st.n_reads_corrected << " poly_r1=" << ec_st.poly_sites_r1 << " poly_r2=" << ec_st.poly_sites_r2 << "\n";

    // Build templates: super-reads from short regimes (if hybrid) + error-corrected long reads
    std::vector<Template> templates;
    std::vector<MateHyperedge> mate_edges;
    double est_ins_mean = 400.0, est_ins_std = 80.0;

    if (!short_idx.empty()) {
        auto sr = compress_short_reads_sa_lcp(raw_reads, short_idx, raw_mix, n_threads);
        est_ins_mean = sr.est_insert_mean;
        est_ins_std = sr.est_insert_std;
        for (auto& st : sr.super_reads) {
            st.regime = raw_reads[short_idx[0]].regime;
            templates.push_back(std::move(st));
        }
        mate_edges = std::move(sr.mate_edges);
    }

    {
        std::vector<int> kept_long;
        kept_long.reserve(long_idx.size());
        for (int ri : long_idx) if (ec_reads[ri].seq.size() >= 400) kept_long.push_back(ri);
        if (!kept_long.empty()) long_idx.swap(kept_long);
    }
    size_t base_id = templates.size();
    templates.resize(base_id + long_idx.size());
    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int k = 0; k < (int)long_idx.size(); ++k) {
        int ri = long_idx[k];
        Template tm;
        tm.seq = std::move(ec_reads[ri].seq);
        tm.rle = rle_encode(tm.seq);
        tm.regime = ec_reads[ri].regime;
        // Post-EC error rates are clean while preserving regime structure
        tm.err_rate = std::min(ec_mix.regimes[tm.regime].eps_base, 0.005);
        tm.rle_err_rate = std::min(ec_mix.regimes[tm.regime].eps_rle, 0.004);
        tm.hp_sigma = ec_mix.regimes[tm.regime].hp_sigma;
        tm.weight = 1.0;
        tm.support_reads = 1;
        tm.is_superread = false;
        tm.flipped_canon = ec_reads[ri].flipped_canon;
        tm.h = ec_reads[ri].h;
        templates[base_id + k] = std::move(tm);
    }
    ec_reads.clear();
    ec_reads.shrink_to_fit();
    for (int i = 0; i < (int)templates.size(); ++i) templates[i].id = i;

    // Stage C: Containment-First High-Depth Phased String Graph + General Onodera Superbubbles
    auto [overlaps, phase] = carina_v02::discover_contained_overlaps_and_phase(templates, ec_mix, n_threads, 70);
    std::array<int, 8> kh = {0};
    for (int k : phase.k_loc) if (k >= 1 && k < 8) kh[k]++;
    std::cerr << "[CARINA] Contained-Overlaps & Phasing (" << std::setprecision(2) << elapsed()
              << "s): ovls=" << overlaps.size()
              << " cross_cut=" << phase.n_cross_hap_cut
              << " chim=" << phase.n_chimeras_cut
              << " K=[1:" << kh[1] << ",2:" << kh[2] << ",3:" << kh[3] << ",4:" << kh[4] << "]\n";

    carina_v02::PhasedGraphOptions gopts;
    gopts.n_threads = n_threads;
    gopts.seed_sat_cap = 70;
    auto [contigs, gstats] = carina_v02::assemble_phased_string_graph(
        templates, overlaps, phase, mate_edges, est_ins_mean, est_ins_std, gopts);

    std::cerr << "[CARINA] Phased String Graph (" << std::setprecision(2) << elapsed()
              << "s): active=" << gstats.n_active_templates
              << " non_cont=" << gstats.n_non_contained
              << " ctgs=" << gstats.n_final_contigs
              << " circ=" << gstats.n_circular << "\n";

    overlaps.clear(); overlaps.shrink_to_fit();
    templates.clear(); templates.shrink_to_fit();

    // Stage D: Haplotype-Partitioned Windowed DAG POA Contig Polishing using original raw_reads
    if (!contigs.empty()) {
        PolishPoaStats pst = polish_contigs_poa(contigs, raw_reads, raw_mix, n_threads, 2);
        std::cerr << "[CARINA] Windowed POA Polish (" << std::setprecision(2) << elapsed()
                  << "s): windows=" << pst.windows_polished << " changed=" << pst.bases_changed << "\n";
    }

    // Write deterministic FASTA & GFA v1.0
    {
        std::ofstream ofs(out_fa);
        if (!ofs.is_open()) {
            std::cerr << "[ERROR] Cannot write " << out_fa << "\n";
            return 2;
        }
        for (const auto& c : contigs) {
            ofs << ">" << c.name << " len=" << c.seq.size()
                << " circ=" << (c.is_circular ? 1 : 0)
                << " dosage=" << c.dosage
                << " depth=" << std::fixed << std::setprecision(1) << c.mean_depth << "\n";
            const size_t W = 80;
            for (size_t p = 0; p < c.seq.size(); p += W) {
                ofs.write(c.seq.data() + p, std::min(W, c.seq.size() - p));
                ofs << "\n";
            }
        }
    }
    if (!out_gfa.empty()) write_gfa1(out_gfa, contigs);

    int final_circ = 0;
    for (const auto& c : contigs) if (c.is_circular) ++final_circ;
    double total_s = elapsed();
    if (!out_stats.empty()) {
        std::ofstream sfs(out_stats);
        sfs << std::fixed << std::setprecision(5);
        sfs << "{\n"
            << "  \"mode\": \"unified_ec_phased_graph_poa\",\n"
            << "  \"regimes_M\": " << raw_mix.M << ",\n"
            << "  \"n_contigs\": " << contigs.size() << ",\n"
            << "  \"n_circular\": " << final_circ << ",\n"
            << "  \"n_chimeras_cut\": " << phase.n_chimeras_cut << ",\n"
            << "  \"elapsed_s\": " << total_s << ",\n"
            << "  \"regimes\": [\n";
        for (int m = 0; m < (int)raw_mix.regimes.size(); ++m) {
            const auto& rp = raw_mix.regimes[m];
            sfs << "    {\"id\": " << rp.id << ", \"count\": " << rp.count
                << ", \"mean_len\": " << std::setprecision(1) << rp.mean_len
                << ", \"mean_q\": " << rp.mean_q
                << ", \"eps_rle\": " << std::setprecision(5) << rp.eps_rle
                << ", \"phi_bb\": " << rp.phi_bb << "}"
                << (m + 1 < (int)raw_mix.regimes.size() ? "," : "") << "\n";
        }
        sfs << "  ]\n}\n";
    }
    std::cerr << "[CARINA] Done in " << std::setprecision(2) << total_s
              << "s | contigs=" << contigs.size() << " circular=" << final_circ << "\n";
    return 0;
}
