#Libraries
library(Rsamtools)
library(VariantAnnotation)
library(ggplot2)

#Loading
bf <- BamFile("aligned/SRR1291026.bam")
vcf <- readVcf("variants/SRR1291026.vcf.gz", "hg38")
cat('Total variants before filtering:', nrow(vcf), '\n')

#Filtering to biallelic SNPs only
vcf <- vcf[isSNV(vcf) & !isIndel(vcf)]
cat('Biallelic SNPs:', nrow(vcf), '\n')

#Extracting metadata
vcf_fixed <- fixed(vcf)
qual_scores <- vcf_fixed$QUAL
ref_alleles <- as.character(vcf_fixed$REF)
alt_alleles <- as.character(unlist(vcf_fixed$ALT))

#Read depth
info_fields <- info(vcf)
if ('DP' %in% colnames(info_fields)) {
  depths <- info_fields$DP
} else {
  depths <- as.integer(geno(vcf)$DP)
}
gc_data <- data.frame (
    QUAL = qual_scores,
    DP = depths,
    REF = ref_alleles,
    ALT = alt_alleles
)

gc_data <- na.omit(gc_data)
cat('Variants w/ complete QC data:', nrow(gc_data), '\n')


#Visualizations
#Qual score dist.
ggplot(gc_data, aes(x = QUAL)) +
  geom_histogram(bins = 100) +
  labs(title = "Raw QUAL score distribution")

#Quality vs depth
ggplot(gc_data, aes(x = log10(DP + 1), y = log10(QUAL + 1))) +
  geom_hex(bins = 80) +
  scale_fill_viridis_c(trans = "log10") + 
  labs(
    title = "Joint Distribution: Quality vs Depth",
    x = "log10(Read Depth + 1)",
    y = "log10(Quality Score + 1)",
    caption = "High-quality variants cluster upper-right; artifacts cluster lower-left."
  )

#Filtering

#Quantile-based
quantile(gc_data$QUAL, probs = c(0.05, 0.1, 0.25, 0.5))
quantile(gc_data$DP, probs = c(0.05, 0.1, 0.25, 0.5))

QUAL_CUTOFF <- 50
DP_CUTOFF <- 5

gc_filtered <- gc_data[gc_data$QUAL >= QUAL_CUTOFF &
    gc_data$DP >= DP_CUTOFF, ]
cat('Variants remaining after filtering:', nrow(gc_filtered))
cat('Percent removed:', round(100*(1-nrow(gc_filtered)/nrow(gc_data)), 1))


#Ti/Tv ratio
classify_mutation <- function(ref, alt) {
  transitions <- c('AG', 'GA', 'CT', "TC") 
  pair <- paste0(ref, alt)
  ifelse(pair %in% transitions, 'Ti', 'Tv')
}

gc_data$mutation_type <- classify_mutation(gc_data$REF, gc_data$ALT)


ti_count <- sum(gc_data$mutation_type == 'Ti', na.rm = TRUE)
tv_count <- sum(gc_data$mutation_type == 'Tv', na.rm = TRUE)
baseline_titv <- ti_count / tv_count
cat('Baseline (unfiltered) Ti/Tv ratio:', round(baseline_titv, 3))
#Ratio before filtering is 1.898


#Apply filter, recalculatef_ti_count <- sum(gc_filtered$mutation_type == 'Ti', na.rm = TRUE)
gc_filtered$mutation_type <- classify_mutation(gc_filtered$REF, gc_filtered$ALT)
f_tv_count <- sum(gc_filtered$mutation_type == 'Tv', na.rm = TRUE)
f_ti_count <- sum(gc_filtered$mutation_type == 'Ti', na.rm = TRUE)
filtered_titv <- f_ti_count / f_tv_count
cat('Ti/Tv ratio after filtering:', round(filtered_titv, 3))
     cat('Variants removed:',
    nrow(gc_data) - nrow(gc_filtered),
    sprintf('(%.1f%%)', 100*(1-nrow(gc_filtered)/nrow(gc_data))), '\n')
# Ratio after filtering is 2.013

#Optimization
thresholds <- seq(0, 500, by = 5)

titv_by_threshold <- sapply(thresholds, function(cutoff) {
  subset_data <- gc_data[gc_data$QUAL >= cutoff, ]
  if (nrow(subset_data) < 100) return(NA) 
  ti <- sum(subset_data$mutation_type == 'Ti', na.rm = TRUE)
  tv <- sum(subset_data$mutation_type == 'Tv', na.rm = TRUE)
  if (tv ==0) return(NA)
  ti / tv
})

curve_data <- data.frame(threshold = thresholds, titv = titv_by_threshold)

ggplot(curve_data, aes(x = threshold, y = titv)) + 
  geom_line(color = '#2E5090', linewidth = 1) + 
  geom_hline(yintercept = 2.0, linetype = 'dashed', color = 'darkgreen') + 
  geom_hline(yintercept = 2.1, linetype = 'dashed', color = 'darkgreen') +
  labs(
    title = 'Ti/Tv Ratio vs. QUAL Filter Threshold',
    x = 'Minimum QUAL Cutoff',
    y = 'Ti/Tv Ratio',
  )
