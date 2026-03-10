#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cstdlib>
#include <cmath>
#include <htslib/sam.h>
#include "process_bam.h"

static const std::vector<std::string> HUMAN_CHROMS = {
    "chr1",  "chr2",  "chr3",  "chr4",  "chr5",  "chr6",
    "chr7",  "chr8",  "chr9",  "chr10", "chr11", "chr12",
    "chr13", "chr14", "chr15", "chr16", "chr17", "chr18",
    "chr19", "chr20", "chr21", "chr22", "chrX",  "chrY"
};

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog
              << " <bam_file> <out_csv> <binsize> <mapq> <max_isize> <tn5_trim>\n"
              << "\n"
              << "  bam_file   : Path to indexed BAM file (.bai must exist)\n"
              << "  out_csv    : Output CSV path\n"
              << "  binsize    : Bin size in bp (e.g. 500000)\n"
              << "  mapq       : Minimum mapping quality (e.g. 30)\n"
              << "  max_isize  : Maximum insert size (e.g. 1000)\n"
              << "  tn5_trim   : Tn5 trim in bp from each end (e.g. 10, 0 to disable)\n";
}

int main(int argc, char* argv[]) {
    if (argc != 7) {
        print_usage(argv[0]);
        return 1;
    }

    std::string bam_file = argv[1];
    std::string out_csv  = argv[2];
    int binsize   = std::atoi(argv[3]);
    int mapq      = std::atoi(argv[4]);
    int max_isize = std::atoi(argv[5]);
    int tn5_trim  = std::atoi(argv[6]);

    // ---- open BAM, index, header once --------------------------------------
    samFile* fp = sam_open(bam_file.c_str(), "r");
    if (!fp) {
        std::cerr << "ERROR: cannot open BAM file: " << bam_file << "\n";
        return 1;
    }

    hts_idx_t* idx = sam_index_load(fp, bam_file.c_str());
    if (!idx) {
        std::cerr << "ERROR: cannot load BAM index for: " << bam_file << "\n"
                  << "  Run: samtools index " << bam_file << "\n";
        sam_close(fp);
        return 1;
    }

    sam_hdr_t* hdr = sam_hdr_read(fp);
    if (!hdr) {
        std::cerr << "ERROR: cannot read BAM header: " << bam_file << "\n";
        hts_idx_destroy(idx);
        sam_close(fp);
        return 1;
    }

    // ---- open output CSV ---------------------------------------------------
    std::ofstream csv(out_csv);
    if (!csv.is_open()) {
        std::cerr << "ERROR: cannot open output file: " << out_csv << "\n";
        sam_hdr_destroy(hdr);
        hts_idx_destroy(idx);
        sam_close(fp);
        return 1;
    }

    // header matching bam_to_df() output
    csv << "chrom,bin_label,start,end,read_counts,overlaps,max_overlaps,mean_isize,chrlen\n";

    int total_reads = 0;

    // ---- process each chromosome -------------------------------------------
    for (const auto& chrom : HUMAN_CHROMS) {
        std::string chrom_str = chrom;
        ChromResult cr = get_stats(chrom_str, fp, hdr, idx,
                                   binsize, mapq, max_isize, tn5_trim);

        auto& read_counts  = std::get<0>(cr);
        auto& overlaps     = std::get<1>(cr);
        auto& max_overlaps = std::get<2>(cr);
        auto& mean_isize   = std::get<3>(cr);
        int chrlen         = std::get<4>(cr);

        if (read_counts.empty()) continue;

        int nbins = read_counts.size();
        for (int i = 0; i < nbins; i++) {
            int start = i * binsize + 1;
            int end   = (i + 1) * binsize;

            csv << chrom << ","
                << start << ":" << end << ","
                << start << ","
                << end << ","
                << read_counts[i] << ","
                << overlaps[i] << ","
                << max_overlaps[i] << ",";

            if (std::isnan(mean_isize[i])) {
                csv << "NaN";
            } else {
                csv << mean_isize[i];
            }

            csv << "," << chrlen << "\n";

            total_reads += read_counts[i];
        }
    }

    csv.close();

    // ---- clean up ----------------------------------------------------------
    sam_hdr_destroy(hdr);
    hts_idx_destroy(idx);
    sam_close(fp);

    std::cerr << "Done: " << bam_file << " -> " << out_csv
              << "  (" << total_reads << " total reads)\n";

    return 0;
}
