#include <htslib/sam.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numeric>
#include <deque>
#include <unordered_map>
#include "process_bam.h"

// ---------------------------------------------------------------------------
// is_valid_read: read1 only, so each template contributes exactly one fragment.
// Flag checks (paired, mapped, mate mapped, proper pair, not dup/QC-fail/
// secondary/supplementary, same reference) and read-1 MAPQ. Note that
// BAM_FPROPER_PAIR embeds the aligner's own insert-size model; it is kept as a
// sanity filter only. The mate's MAPQ is NOT checked here -- that happens in
// collect_fragments() by pairing the records (FragFilter::mate_mapq).
// ---------------------------------------------------------------------------
bool is_valid_read(bam1_t* b, int min_mapq, int max_isize) {
    const bam1_core_t& core = b->core;
    if (!(core.flag & BAM_FPAIRED))      return false;
    if (core.flag & BAM_FUNMAP)          return false;
    if (core.flag & BAM_FMUNMAP)         return false;
    if (!(core.flag & BAM_FPROPER_PAIR)) return false;
    if (core.qual < min_mapq)            return false;
    if (core.flag & BAM_FDUP)            return false;
    if (core.flag & BAM_FQCFAIL)         return false;
    if (!(core.flag & BAM_FREAD1))       return false;
    if (core.flag & BAM_FSECONDARY)      return false;
    if (core.flag & BAM_FSUPPLEMENTARY)  return false;
    if (core.tid != core.mtid)           return false;
    if (core.mpos < 0)                   return false;
    if (core.isize == 0)                 return false;
    if (std::abs(core.isize) > max_isize) return false;
    return true;
}

// Template span = leftmost of the two mate positions, plus |TLEN|.
bool fragment_span(const bam1_core_t& core, int& raw_start, int& raw_end) {
    int mate_pos = static_cast<int>(core.mpos);
    int self_pos = static_cast<int>(core.pos);
    raw_start = std::min(self_pos, mate_pos);
    raw_end   = raw_start + std::abs(core.isize);
    if (raw_start < 0)        return false;
    if (raw_end <= raw_start) return false;
    return true;
}

FragStats compute_frag_stats(const std::vector<Insert>& frags) {
    if (frags.empty()) return {0.0, 0.0};
    double sum = 0.0, sum_sq = 0.0;
    for (const auto& f : frags) { double len = static_cast<double>(f.end - f.start); sum += len; sum_sq += len * len; }
    double n = static_cast<double>(frags.size());
    double m = sum / n, msq = sum_sq / n;
    return {m, (m > 0.0) ? msq / m : 0.0};
}

// Sweep line: pairwise overlapping pairs and max depth. Ends are processed
// before starts at equal coordinates, so abutting fragments do not overlap.
static std::pair<long long, int> sweep_overlaps(const std::vector<Insert>& frags) {
    if (frags.empty()) return {0, 0};
    std::vector<Event> events; events.reserve(frags.size() * 2);
    for (const auto& f : frags) { events.push_back({f.start, true, false}); events.push_back({f.end, false, false}); }
    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        if (a.pos == b.pos) return a.is_start < b.is_start;
        return a.pos < b.pos; });
    int max_depth = 0, active = 0; long long overlap_count = 0;
    for (const Event& e : events) {
        if (e.is_start) { overlap_count += active; active++; if (active > max_depth) max_depth = active; }
        else active--;
    }
    return {overlap_count, max_depth};
}
std::pair<int, int> compute_insert_stats(const std::vector<Insert>& frags) {
    auto r = sweep_overlaps(frags);
    return {static_cast<int>(r.first), r.second};
}

int compute_cross_overlaps(const std::vector<Insert>& a, const std::vector<Insert>& b) {
    if (a.empty() || b.empty()) return 0;
    std::vector<Event> events; events.reserve((a.size() + b.size()) * 2);
    for (const auto& f : a) { events.push_back({f.start, true, false}); events.push_back({f.end, false, false}); }
    for (const auto& f : b) { events.push_back({f.start, true, true});  events.push_back({f.end, false, true}); }
    std::sort(events.begin(), events.end(), [](const Event& x, const Event& y) {
        if (x.pos == y.pos) return x.is_start < y.is_start;
        return x.pos < y.pos; });
    int active_a = 0, active_b = 0; long long cross = 0;
    for (const Event& e : events) {
        if (e.is_start) { if (e.from_b) { cross += active_a; active_b++; } else { cross += active_b; active_a++; } }
        else { if (e.from_b) active_b--; else active_a--; }
    }
    return static_cast<int>(cross);
}

// Shadow filter (unchanged): fragments sharing a start OR end with a longer
// same-strand fragment are removed.
std::pair<std::vector<Insert>, int> filter_shadow_fragments(const std::vector<Insert>& frags) {
    int n = static_cast<int>(frags.size());
    if (n < 2) return {frags, 0};
    std::vector<bool> is_shadow(n, false);
    std::vector<size_t> idx(n); std::iota(idx.begin(), idx.end(), 0);
    auto flen = [&frags](size_t i) { return frags[i].end - frags[i].start; };
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        if (frags[a].forward_strand != frags[b].forward_strand) return frags[a].forward_strand > frags[b].forward_strand;
        if (frags[a].start != frags[b].start) return frags[a].start < frags[b].start;
        return flen(a) > flen(b); });
    for (int k = 1; k < n; k++) { const auto& cur = frags[idx[k]]; const auto& prev = frags[idx[k - 1]];
        if (cur.start == prev.start && cur.forward_strand == prev.forward_strand) is_shadow[idx[k]] = true; }
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        if (frags[a].forward_strand != frags[b].forward_strand) return frags[a].forward_strand > frags[b].forward_strand;
        if (frags[a].end != frags[b].end) return frags[a].end < frags[b].end;
        return flen(a) > flen(b); });
    for (int k = 1; k < n; k++) { const auto& cur = frags[idx[k]]; const auto& prev = frags[idx[k - 1]];
        if (cur.end == prev.end && cur.forward_strand == prev.forward_strand) is_shadow[idx[k]] = true; }
    std::vector<Insert> clean; clean.reserve(n); int n_removed = 0;
    for (int i = 0; i < n; i++) { if (!is_shadow[i]) clean.push_back(frags[i]); else n_removed++; }
    return {clean, n_removed};
}

// ---------------------------------------------------------------------------
// count_near_duplicates (NEW; process_bam_neardup.md)
//
// Pairs with |dstart| <= w and |dend| <= w, split by read-1 strand agreement.
// Same-strand pairs are near-duplicate re-reads of one molecule plus a chance
// component; opposite-strand pairs are the chance baseline (chance coincidences
// are strand-symmetric). beta1_cell = (N_same - N_opp) / n_fragments on the R
// side. If `remove`, the shorter member of each SAME-strand pair is dropped
// (ties: the later one) so that downstream counts exclude it and the model can
// run with beta1 = 0. Counts are taken before removal.
//
// Runs AFTER the shadow filter, because that is the fragment set the overlap
// count h is computed on: MarkDuplicates removed exact two-end matches, the
// shadow filter removed same-strand pairs with one exact end, and what is left
// is the class with both ends jittered by 1..w bp -- the per-read term beta1
// in the model. Since the shadow filter removed same-strand pairs with
// dstart == 0 or dend == 0 but not opposite-strand ones, the chance baseline
// is taken on the same coordinate class: opposite-strand pairs with BOTH
// |dstart| and |dend| in 1..w (exclude_exact = true); without that the
// baseline is inflated and beta1 is biased low.
// Cost O(n log n + n k), k = fragments within w bp of start.
// ---------------------------------------------------------------------------
NearDupResult count_near_duplicates(const std::vector<Insert>& frags, int w, bool remove, bool exclude_exact) {
    int n = static_cast<int>(frags.size());
    NearDupResult out{0, 0, {}};
    if (n < 2) { out.kept = frags; return out; }
    std::vector<size_t> idx(n); std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        if (frags[a].start != frags[b].start) return frags[a].start < frags[b].start;
        return (frags[a].end - frags[a].start) > (frags[b].end - frags[b].start); });
    std::vector<bool> drop(n, false);
    for (int i = 0; i < n; i++) {
        const Insert& a = frags[idx[i]];
        for (int j = i + 1; j < n; j++) {
            const Insert& b = frags[idx[j]];
            if (b.start - a.start > w) break;
            if (std::abs(b.end - a.end) > w) continue;
            if (exclude_exact && (b.start == a.start || b.end == a.end)) continue;
            if (a.forward_strand == b.forward_strand) {
                out.n_same++;
                if (remove) {
                    int la = a.end - a.start, lb = b.end - b.start;
                    drop[(lb < la) ? idx[j] : (la < lb ? idx[i] : idx[j])] = true;
                }
            } else {
                out.n_opp++;
            }
        }
    }
    out.kept.reserve(n);
    for (int i = 0; i < n; i++) if (!remove || !drop[i]) out.kept.push_back(frags[i]);
    return out;
}

// ---------------------------------------------------------------------------
// collect_fragments
//
// Shared by get_stats(), get_cross_stats() and get_pooled_cross_stats().
// Returns shadow-cleaned (and, if ff.near_dup_filter, near-dup-cleaned)
// fragments per bin, plus the per-chromosome counters.
//
// Mate MAPQ (NEW, ff.mate_mapq >= 0). The BAM is coordinate-sorted and the two
// mates of an accepted fragment lie within max_isize bp of each other, so a
// read-1 candidate and its primary read-2 record are both seen within a window
// of W = max_isize + pair_window bp. Records are paired by QNAME inside that
// window:
//   - a read-1 record that passes every other filter becomes a candidate; if
//     its mate was already seen it is resolved at once, otherwise it waits;
//   - a primary read-2 record resolves a waiting candidate, or is remembered;
//   - anything older than W bp is evicted: a waiting candidate whose mate never
//     appeared is dropped (mate_missing).
// A candidate is kept only if its mate's MAPQ >= ff.mate_mapq. O(W) memory,
// one pass, no name sort, no MQ tag needed.
// ---------------------------------------------------------------------------
namespace {
struct Candidate { int pos; int ts; int te; bool fwd; int bin; std::string qname; bool resolved; };
}

std::vector<std::vector<Insert>>
collect_fragments(std::string& chrom, samFile* fp, sam_hdr_t* hdr, hts_idx_t* idx,
                  int binsize, const FragFilter& ff, int& chrlen, CollectCounts* counts)
{
    chrlen = 0;
    for (int i = 0; i < hdr->n_targets; i++)
        if (std::string(hdr->target_name[i]) == chrom) { chrlen = static_cast<int>(hdr->target_len[i]); break; }
    if (chrlen == 0) return {};

    int nbins = (chrlen + binsize - 1) / binsize;
    std::vector<std::vector<Insert>> Fragments(nbins);
    if (counts) {
        counts->shadow.assign(nbins, 0); counts->near_dup_same.assign(nbins, 0);
        counts->near_dup_opp.assign(nbins, 0); counts->near_dup_removed.assign(nbins, 0);
        counts->mate_low_mapq = 0; counts->mate_missing = 0; counts->n_candidates = 0;
    }

    hts_itr_t* iter = sam_itr_querys(idx, hdr, chrom.c_str());
    if (!iter) return Fragments;
    bam1_t* b = bam_init1();

    const bool pair_check = ff.mate_mapq >= 0;
    const int  W = ff.max_isize + ff.pair_window;
    std::deque<Candidate> pending;                                  // waiting read-1 candidates, in coordinate order
    std::unordered_map<std::string, size_t> pending_by_name;        // qname -> index into pending (offset by `base`)
    size_t base = 0;                                                // index of pending.front() in the global numbering
    std::deque<std::pair<int, std::string>> seen_order;             // (pos, qname) of remembered read-2 records
    std::unordered_map<std::string, int> seen_mapq;                 // qname -> MAPQ of the primary read-2 record
    int n_low = 0, n_missing = 0, n_cand = 0;

    auto accept = [&](const Candidate& c) {
        if (c.bin >= 0 && c.bin < nbins) Fragments[c.bin].push_back({c.ts, c.te, c.fwd});
    };
    auto evict = [&](int pos) {
        while (!pending.empty() && pending.front().pos < pos - W) {
            Candidate& c = pending.front();
            if (!c.resolved) { n_missing++; pending_by_name.erase(c.qname); }
            pending.pop_front(); base++;
        }
        while (!seen_order.empty() && seen_order.front().first < pos - W) {
            seen_mapq.erase(seen_order.front().second); seen_order.pop_front();
        }
    };

    while (sam_itr_next(fp, iter, b) >= 0) {
        const bam1_core_t& core = b->core;
        if (pair_check) {
            evict(static_cast<int>(core.pos));
            if ((core.flag & BAM_FREAD2) && !(core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY))) {
                std::string q(bam_get_qname(b));
                auto it = pending_by_name.find(q);
                if (it != pending_by_name.end()) {
                    Candidate& c = pending[it->second - base];
                    if (static_cast<int>(core.qual) >= ff.mate_mapq) accept(c); else n_low++;
                    c.resolved = true; pending_by_name.erase(it);
                } else {
                    seen_mapq[q] = static_cast<int>(core.qual);
                    seen_order.emplace_back(static_cast<int>(core.pos), q);
                }
                continue;
            }
        }
        if (!is_valid_read(b, ff.mapq, ff.max_isize)) continue;
        int raw_start = 0, raw_end = 0;
        if (!fragment_span(core, raw_start, raw_end)) continue;
        int ts = raw_start + ff.tn5_trim, te = raw_end - ff.tn5_trim, fl = te - ts;
        if (fl < ff.min_fragment_length || fl > ff.max_fragment_length) continue;
        bool fwd = !(core.flag & BAM_FREVERSE);
        int bin_id = ts / binsize;
        n_cand++;
        if (!pair_check) {
            if (bin_id >= 0 && bin_id < nbins) Fragments[bin_id].push_back({ts, te, fwd});
            continue;
        }
        Candidate c{static_cast<int>(core.pos), ts, te, fwd, bin_id, std::string(bam_get_qname(b)), false};
        auto it = seen_mapq.find(c.qname);
        if (it != seen_mapq.end()) {                       // mate already seen (it was the leftmost record)
            if (it->second >= ff.mate_mapq) accept(c); else n_low++;
            seen_mapq.erase(it);
        } else {
            pending.push_back(c); pending_by_name[c.qname] = base + pending.size() - 1;
        }
    }
    if (pair_check) for (auto& c : pending) if (!c.resolved) n_missing++;

    bam_destroy1(b);
    hts_itr_destroy(iter);

    // Shadow filter, then near-duplicate pass, per bin, before any counting.
    for (int i = 0; i < nbins; i++) {
        if (Fragments[i].empty()) continue;
        auto res = filter_shadow_fragments(Fragments[i]);
        Fragments[i] = std::move(res.first);
        if (counts) counts->shadow[i] = res.second;
        if (Fragments[i].size() < 2) continue;
        auto nd = count_near_duplicates(Fragments[i], ff.near_dup_window, ff.near_dup_filter, true);
        if (counts) { counts->near_dup_same[i] = nd.n_same; counts->near_dup_opp[i] = nd.n_opp;
                      counts->near_dup_removed[i] = static_cast<int>(Fragments[i].size() - nd.kept.size()); }
        if (ff.near_dup_filter) Fragments[i] = std::move(nd.kept);
    }
    if (counts) { counts->mate_low_mapq = n_low; counts->mate_missing = n_missing; counts->n_candidates = n_cand; }
    return Fragments;
}

// ---------------------------------------------------------------------------
// get_stats: per-chromosome entry point. Indices 0-6 unchanged.
// ---------------------------------------------------------------------------
ChromResult get_stats(std::string& chrom, samFile* fp, sam_hdr_t* hdr, hts_idx_t* idx, int binsize, const FragFilter& ff) {
    int chrlen = 0; CollectCounts cc;
    auto Fragments = collect_fragments(chrom, fp, hdr, idx, binsize, ff, chrlen, &cc);
    if (chrlen == 0) return {{}, {}, {}, {}, {}, {}, 0, {}, {}, {}, {}};
    int nbins = static_cast<int>(Fragments.size());
    std::vector<int> mate{cc.mate_low_mapq, cc.mate_missing, cc.n_candidates};
    if (nbins == 0) {
        nbins = (chrlen + binsize - 1) / binsize;
        std::vector<int> zi(nbins, 0); std::vector<double> nd(nbins, NAN);
        return {zi, zi, zi, nd, nd, zi, chrlen, zi, zi, zi, mate};
    }
    std::vector<int> bin_counts(nbins, 0), overlap_counts(nbins, 0), max_overlaps(nbins, 0);
    std::vector<double> mfl(nbins, NAN), teff(nbins, NAN);
    for (int i = 0; i < nbins; i++) {
        const auto& cf = Fragments[i]; if (cf.empty()) continue;
        bin_counts[i] = static_cast<int>(cf.size());
        auto ov = compute_insert_stats(cf); overlap_counts[i] = ov.first; max_overlaps[i] = ov.second;
        auto fs = compute_frag_stats(cf); mfl[i] = fs.mean_fragment_length; teff[i] = fs.t_eff;
    }
    return {bin_counts, overlap_counts, max_overlaps, mfl, teff, cc.shadow, chrlen,
            cc.near_dup_same, cc.near_dup_opp, cc.near_dup_removed, mate};
}

// ---------------------------------------------------------------------------
// get_cross_stats: overlapping pairs BETWEEN two cells, per bin (unchanged logic).
// ---------------------------------------------------------------------------
CrossResult get_cross_stats(std::string& chrom,
                            samFile* fp_a, sam_hdr_t* hdr_a, hts_idx_t* idx_a,
                            samFile* fp_b, sam_hdr_t* hdr_b, hts_idx_t* idx_b,
                            int binsize, const FragFilter& ff)
{
    int len_a = 0, len_b = 0;
    auto FA = collect_fragments(chrom, fp_a, hdr_a, idx_a, binsize, ff, len_a, nullptr);
    auto FB = collect_fragments(chrom, fp_b, hdr_b, idx_b, binsize, ff, len_b, nullptr);
    if (len_a == 0 || len_b == 0 || len_a != len_b) return {{}, {}, {}, {}, 0};
    int nbins = std::min(static_cast<int>(FA.size()), static_cast<int>(FB.size()));
    std::vector<int> cross(nbins, 0), n_a(nbins, 0), n_b(nbins, 0); std::vector<double> mean_t(nbins, NAN);
    for (int i = 0; i < nbins; i++) {
        n_a[i] = static_cast<int>(FA[i].size()); n_b[i] = static_cast<int>(FB[i].size());
        if (n_a[i] == 0 || n_b[i] == 0) continue;
        cross[i] = compute_cross_overlaps(FA[i], FB[i]);
        double sum = 0.0;
        for (const auto& f : FA[i]) sum += (f.end - f.start);
        for (const auto& f : FB[i]) sum += (f.end - f.start);
        mean_t[i] = sum / static_cast<double>(n_a[i] + n_b[i]);
    }
    return {cross, n_a, n_b, mean_t, len_a};
}

// ---------------------------------------------------------------------------
// get_pooled_cross_stats (NEW): per-bin cross-cell overlaps over ALL cells of a
// library in one sweep. Overlaps among the pooled fragments of a bin minus the
// within-cell overlaps = pairs with members from two different cells. Under
// independent placement E[cross] = mean_t * (sum_n^2 - sum_n2) / L, so
//     k_cross_b = cross_b / (mean_t_b * (sum_n_b^2 - sum_n2_b) / L)
// is 1 by construction up to mappable-length, GC and bin-edge effects, which
// it therefore measures empirically for every bin. Cost: one pass per BAM per
// chromosome plus one O(N log N) sweep per bin.
// ---------------------------------------------------------------------------
PooledCrossResult get_pooled_cross_stats(std::string& chrom, const std::vector<std::string>& bam_files,
                                         int binsize, const FragFilter& ff)
{
    int chrlen_ref = 0; int nbins = 0;
    std::vector<std::vector<Insert>> pooled;
    std::vector<long long> within; std::vector<int> sum_n; std::vector<double> sum_n2, sum_len;
    for (const auto& bf : bam_files) {
        samFile* fp = sam_open(bf.c_str(), "r"); if (!fp) continue;
        hts_idx_t* idx = sam_index_load(fp, bf.c_str()); if (!idx) { sam_close(fp); continue; }
        sam_hdr_t* hdr = sam_hdr_read(fp); if (!hdr) { hts_idx_destroy(idx); sam_close(fp); continue; }
        int chrlen = 0;
        auto F = collect_fragments(chrom, fp, hdr, idx, binsize, ff, chrlen, nullptr);
        sam_hdr_destroy(hdr); hts_idx_destroy(idx); sam_close(fp);
        if (chrlen == 0) continue;
        if (chrlen_ref == 0) { chrlen_ref = chrlen; nbins = static_cast<int>(F.size()); pooled.resize(nbins);
            within.assign(nbins, 0); sum_n.assign(nbins, 0); sum_n2.assign(nbins, 0.0); sum_len.assign(nbins, 0.0); }
        if (chrlen != chrlen_ref || static_cast<int>(F.size()) != nbins) continue;
        for (int i = 0; i < nbins; i++) {
            const auto& cf = F[i]; if (cf.empty()) continue;
            within[i] += sweep_overlaps(cf).first;
            double n = static_cast<double>(cf.size());
            sum_n[i] += cf.size(); sum_n2[i] += n * n;
            for (const auto& f : cf) sum_len[i] += (f.end - f.start);
            pooled[i].insert(pooled[i].end(), cf.begin(), cf.end());
        }
    }
    if (chrlen_ref == 0) return {{}, {}, {}, {}, 0};
    std::vector<double> cross(nbins, 0.0), mean_t(nbins, NAN);
    for (int i = 0; i < nbins; i++) {
        if (sum_n[i] == 0) continue;
        long long total = sweep_overlaps(pooled[i]).first;
        cross[i]  = static_cast<double>(total - within[i]);
        mean_t[i] = sum_len[i] / static_cast<double>(sum_n[i]);
        std::vector<Insert>().swap(pooled[i]);
    }
    return {cross, sum_n, sum_n2, mean_t, chrlen_ref};
}
