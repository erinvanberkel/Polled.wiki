Making genomic bins from the reference fna file (it needs a .fai index to work)

```
cut -f1,2 GCA_040286185.1_UOA_Wagyu_1_genomic.fna.fai > wagyu_ref_chrms
bedtools makewindows -g wagyu_ref_chrms -w 10000 > bins_10kb.bed
sort -k1,1 -k2,2n bins_10kb.bed > bins_10kb.sorted.bed
```


Filter for uniquely mapped reads

```
for bam in /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/wagyu_ref/map/*bam; do
    base=$(basename "$bam".bam)
    samtools view -b -q 30 -F 3844 "$bam" > "/lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/wagyu_ref/map/${base}.uniq.bam"
    samtools index "/lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/wagyu_ref/map/${base}.uniq.bam"
done
```

Read coverage for each count file

```
#!/bin/bash
#SBATCH -J read_counts
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem 64G
#SBATCH -A ACF-UTK0171
#SBATCH -p condo-trowan1
#SBATCH -q condo
#SBATCH -t 08:00:00


module load bedtools2/2.30.0
for bam in *uniq.bam; do
    base="${bam%.uniq.bam}"
    bedtools coverage -sorted -a /lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/wagyu_ref/bins_10kb.bed -b "$bam" -counts > "${base}.counts.txt"
done
```


DNAcopy R script

```
#!/lustre/isaac24/scratch/evanberk/envs/epp604_env/bin/Rscript

library(readr)
library(dplyr)
library(purrr)
library(stringr)
library(tidyr)
library(DNAcopy)

# -----------------------------
# 1. Directories containing.counts.txt files
# -----------------------------
count_dirs <- c(
  "/lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/wagyu_ref/map",
  "/lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled2/wagyu_ref/map"
  "/lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/wagyu_ref/map"
  # add more directories here if needed
)

# Output directory
out_dir <- "/lustre/isaac24/proj/UTK0204/evanberk/polled/wagyu_ref/dnacopy_results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 2. Find all count files
# -----------------------------
files <- unlist(lapply(count_dirs, function(d) {
  list.files(d, pattern = "\\.counts\\.txt$", full.names = TRUE)
}))

cat("Number of count files found:", length(files), "\n")
print(files)

# -----------------------------
# 3. Function to read one count file
# -----------------------------
read_count_file <- function(f) {
  sample_name <- basename(f) |>
    str_remove("\\.counts\\.txt$")

  read_tsv(
    f,
    col_names = c("chrom", "start", "end", "count"),
    col_types = cols(
      chrom = col_character(),
      start = col_double(),
      end = col_double(),
      count = col_double()
    )
  ) |>
    mutate(sample = sample_name)
}

# -----------------------------
# 4. Read all files into long format
# -----------------------------
counts_long <- map_dfr(files, read_count_file)

cat("counts_long dimensions:", dim(counts_long), "\n")
print(head(counts_long))

# -----------------------------
# 5. Convert to wide format
# -----------------------------
counts_wide <- counts_long |>
  pivot_wider(
    id_cols = c(chrom, start, end),
    names_from = sample,
    values_from = count
  )

# -----------------------------
# 6. Optional: remove unwanted sample(s)
# -----------------------------
if ("chr1_2P_wagyuref.bam.bam" %in% colnames(counts_wide)) {
  counts_wide <- counts_wide %>%
    select(-`chr1_2P_wagyuref.bam.bam`)
}

# -----------------------------
# 7. Clean sample names
# -----------------------------
colnames(counts_wide) <- gsub("\\.bam\\.bam$", "", colnames(counts_wide))
colnames(counts_wide) <- gsub("\\.bam$", "", colnames(counts_wide))

cat("counts_wide dimensions:", dim(counts_wide), "\n")
print(head(counts_wide))
print(colnames(counts_wide))

# -----------------------------
# 8. Define case and control groups
# -----------------------------
cases <- c(
  "15P_wagyuref_sorted",
  "18P_wagyuref_sorted",
  "21P_wagyuref_sorted",
  "5P_wagyuref_sorted",
  "8P_wagyuref_sorted"
  "A2_wagyu_ref_sorted"
  "B2_wagyu_ref_sorted"
  "C2_wagyu_ref_sorted"
  "D2_wagyu_ref_sorted"
  "E2_wagyu_ref_sorted"
  "F2_wagyu_ref_sorted"
  "G2_wagyu_ref_sorted"
  "H2_wagyu_ref_sorted"
)

controls <- c(
  "14P_wagyu_sorted",
  "2P_wagyuref_sorted"
  "183_wagyuref_sorted"
  "184_wagyuref_sorted"
  "191_wagyuref_sorted"
  "204_wagyuref_sorted"
  "205_wagyuref_sorted"
  "207_wagyuref_sorted"
  "208_wagyuref_sorted"
  "209_wagyuref_sorted"
  "213_wagyuref_sorted"
  "5480_wagyuref_sorted"
  "9194_wagyuref_sorted"
)

missing_samples <- setdiff(c(cases, controls), colnames(counts_wide))
if (length(missing_samples) > 0) {
  stop(paste("Missing expected samples:", paste(missing_samples, collapse = ", ")))
}

sample_cols <- c(cases, controls)

# -----------------------------
# 9. Normalize counts per sample
# -----------------------------
norm_counts <- counts_wide

for (s in sample_cols) {
  norm_counts[[s]] <- norm_counts[[s]] / sum(norm_counts[[s]], na.rm = TRUE) * 1e6
}

# -----------------------------
# 10. Compute group means and log2 ratio
# -----------------------------
eps <- 1

norm_counts <- norm_counts %>%
  mutate(
    case_mean = rowMeans(across(all_of(cases)), na.rm = TRUE),
    control_mean = rowMeans(across(all_of(controls)), na.rm = TRUE),
    log2ratio = log2((case_mean + eps) / (control_mean + eps)),
    maploc = floor((start + end) / 2)
  )

# Optional: remove bins with almost no coverage in both groups
norm_counts <- norm_counts %>%
  filter(case_mean > 0.1 | control_mean > 0.1)

# -----------------------------
# 11. DNAcopy input
# -----------------------------
dnacopy_input <- norm_counts %>%
  select(chrom, maploc, log2ratio)

write_tsv(dnacopy_input, file.path(out_dir, "dnacopy_input.tsv"))

# -----------------------------
# 12. Run DNAcopy
# -----------------------------
cna_obj <- CNA(
  genomdat = dnacopy_input$log2ratio,
  chrom = dnacopy_input$chrom,
  maploc = dnacopy_input$maploc,
  data.type = "logratio"
)

cna_smoothed <- smooth.CNA(cna_obj)
seg_obj <- segment(cna_smoothed, verbose = 1)

segments_df <- seg_obj$output
write_tsv(segments_df, file.path(out_dir, "dnacopy_segments.tsv"))

print(head(segments_df))

# -----------------------------
# 13. Plots
# -----------------------------
pdf(file.path(out_dir, "dnacopy_plot.pdf"), width = 14, height = 8)
plot(seg_obj, plot.type = "w")
dev.off()

# -----------------------------
# 14. Ranked candidate segments
# -----------------------------
top_gains <- segments_df %>%
  arrange(desc(seg.mean))

top_losses <- segments_df %>%
  arrange(seg.mean)

write_tsv(top_gains, file.path(out_dir, "top_gains.tsv"))
write_tsv(top_losses, file.path(out_dir, "top_losses.tsv"))

cat("Finished DNAcopy analysis.\n")
```