#Libraries
library(VariantAnnotation)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomicFeatures)
library(ggplot2)
library(dplyr)
library(GenomeInfoDb)
library(karyoploteR)

#Aliases
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
hg38 <- BSgenome.Hsapiens.UCSC.hg38

vcf_raw <- readVcf("variants/SRR1291026.vcf.gz", "hg38")
vcf_raw <- vcf_raw[isSNV(vcf_raw) & !isIndel(vcf_raw)]
vcf_filtered <- vcf_raw[fixed(vcf_raw)$QUAL >= 50]
cat('Variants entering annotation:', nrow(vcf_filtered))

#Sanity check, make sure the naming conventions for chromosomes are the same (chrX)
#If they don't, it's a pretty simple cut and paste job to fix.
head(seqlevels(vcf_filtered))
head(seqlevels(txdb))

#Data cleaning
vcf_filtered <- keepStandardChromosomes(vcf_filtered, pruning.mode = "coarse")
txdb <- keepStandardChromosomes(txdb, pruning.mode = "coarse")

#Intersecting so they match cleanly
common_seqlevels <- intersect(seqlevels(vcf_filtered), seqlevels(txdb))
seqlevels(vcf_filtered, pruning.mode = "coarse") <- common_seqlevels
seqlevels(txdb, pruning.mode = "coarse") <- common_seqlevels


#Predicting coding consequences
coding_variants <- predictCoding(
  vcf_filtered,
  txdb,
  seqSource = hg38
)

class(coding_variants)
length(coding_variants)
colnames(mcols(coding_variants))

coding_df <- as.data.frame(mcols(coding_variants))
coding_df$chrom <- as.character(seqnames(coding_variants))
coding_df$pos <- start(coding_variants)

table(coding_df$CONSEQUENCE)

#Mapping gene IDs to gene symbols
entrez_ids <- unique(as.character(coding_df$GENEID))
entrez_ids <- entrez_ids[!is.na(entrez_ids)]

gene_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = entrez_ids,
  columns = c('ENTREZID', 'SYMBOL', 'GENENAME'),
  keytype = 'ENTREZID'
)

coding_df$GENEID <- as.character(coding_df$GENEID)
coding_df <- merge(coding_df, gene_map,
  by.x = 'GENEID', by.y = 'ENTREZID',
  all.x = TRUE)

head(coding_df[, c('SYMBOL', 'CONSEQUENCE', 'REFAA', 'VARAA', 'chrom', 'pos')])

#De-duplicating transcript overlaps
consequence_rank <- c(
  'nonsense' = 1,
  'nonsynonymous' = 2,
  'synonymous' = 3
)

coding_dedup <- coding_df %>%
  mutate(rank = consequence_rank[as.character(CONSEQUENCE)]) %>%
  group_by(chrom, pos, SYMBOL) %>%
  slice_min(rank, n = 1, with_ties = FALSE) %>%
  ungroup()
cat('Unique coding variant-gene pairs:', nrow(coding_dedup), '\n')
table(coding_dedup$CONSEQUENCE)

#Summarizing by gene
gene_summary <- coding_dedup %>%
  filter(!is.na(SYMBOL)) %>%
  group_by(SYMBOL) %>%
  summarise(
    n_synonymous = sum(CONSEQUENCE == 'synonymous'),
    n_nonsynonymous = sum(CONSEQUENCE == 'nonsynonymous'),
    n_nonsense = sum(CONSEQUENCE == 'nonsense'),
    n_total = n(),
    .groups = 'drop'
  ) %>%
  mutate(
    nonsyn_syn_ratio = ifelse(
      n_synonymous > 0,
      n_nonsynonymous / n_synonymous,
      NA_real_
    )
  ) %>%
  arrange(desc(n_total))

#Top 20 most mutated
head(gene_summary, 20)

#Visualization
top30 <- gene_summary %>%
  slice_max(n_total, n=30) %>%
  tidyr::pivot_longer(
    cols = c(n_synonymous, n_nonsynonymous, n_nonsense),
    names_to = 'consequence',
    names_prefix = 'n_',
    values_to = 'count'
  ) %>%
  mutate(consequence = factor(consequence,
  levels = c('nonsense', 'nonsynonymous', 'synonymous')))


#Consequence breakdown (Stacked bar)
ggplot(top30, aes(x = reorder(SYMBOL, -n_total),
                  y = count, fill = consequence)) +
  geom_col() +
  scale_fill_manual(values = c(
    nonsense      = "#C0392B",
    nonsynonymous = "#E67E22",
    synonymous    = "#27AE60"
  )) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title   = "Variant Consequences: Top 30 Most-Mutated Genes",
    x       = "Gene",
    y       = "Variant Count",
    fill    = "Consequence"
  )

#Non-syn/syn ratio
ratio_plot_data <- gene_summary %>%
  filter(n_total >= 5, !is.na(nonsyn_syn_ratio)) %>%
  slice_max(nonsyn_syn_ratio, n = 30)

ggplot(ratio_plot_data,
       aes(x = reorder(SYMBOL, nonsyn_syn_ratio),
           y = nonsyn_syn_ratio,
           fill = nonsyn_syn_ratio > 1)) +
  geom_col() +
  geom_hline(yintercept = 1, linetype = 'dashed', color = 'black') +
  coord_flip() +
  scale_fill_manual(values = c('TRUE' = '#C0392B', 'FALSE' = '#2980B9'),
                    guide = 'none') +
  labs(
    title   = "Non-synonymous to Synonymous Ratio by Gene",
    subtitle = "Red bars: ratio > 1 (more disruptive than expected)",
    x = "Gene", y = "Non-syn / Syn Ratio"
  )

#Genome-wide consequence density. Useful for spotting variant-dense regions
coding_dedup %>%
  filter(CONSEQUENCE != 'synonymous') %>%
  filter(chrom %in% paste0('chr', 1:22)) %>%  # Autosomes only
  mutate(chrom = factor(chrom,
    levels = paste0('chr', 1:22))) %>%
  ggplot(aes(x = pos / 1e6, fill = CONSEQUENCE)) +
    geom_histogram(bins = 100) +
    facet_wrap(~ chrom, scales = 'free_x', ncol = 4) +
    scale_fill_manual(values = c(
      nonsynonymous = "#E67E22", nonsense = "#C0392B")) +
    labs(
      title = "Genome-wide Distribution of Non-synonymous Variants",
      x     = "Position (Mb)",
      y     = "Count"
    ) +
    theme(axis.text.x = element_text(size = 6))


create_gr <- function(df, consequence_type) {
  sub_df <- df %>% filter(CONSEQUENCE == consequence_type)
  GRanges(
    seqnames = sub_df$chrom,
    ranges = IRanges(start = sub_df$pos, width = 1)
  )
}

syn_gr      <- create_gr(coding_dedup, "synonymous")
nonsyn_gr   <- create_gr(coding_dedup, "nonsynonymous")
nonsense_gr <- create_gr(coding_dedup, "nonsense")

# 2. Extract top 10 mutated genes for Hotspot Markers
top_10_genes <- head(gene_summary$SYMBOL, 10)
top_genes_df <- gene_summary %>%
  slice_max(n_total, n = 10) %>%
  select(SYMBOL) %>%
  inner_join(
      coding_dedup %>%
      group_by(SYMBOL, chrom) %>%
      summarise(pos = min(pos), .groups = "drop"),
      by = "SYMBOL"
  )

top_genes_gr <- GRanges(
  seqnames = top_genes_df$chrom,
  ranges = IRanges(start = top_genes_df$pos, width = 1),
  labels = top_genes_df$SYMBOL
)

# 3. Calculate 10Mb rolling windows for the dN/dS Ratio Track
# We use standard chromosomes to avoid plotting issues on alternate contigs
std_chroms <- paste0("chr", 1:22)
windows <- tileGenome(seqinfo(hg38)[std_chroms], tilewidth = 10e6, cut.last.tile.in.chrom = TRUE)

# Count overlaps for each window
windows$nonsyn <- countOverlaps(windows, nonsyn_gr)
windows$syn    <- countOverlaps(windows, syn_gr)

# Add rolling dN/dS ratio (+1 pseudo-count to handle low-coverage cold regions gracefully)
windows$ratio  <- windows$nonsyn / (windows$syn + 1) 

# Calculate the maximum ratio, removing NAs, and fallback to 1 if empty
max_ratio      <- max(windows$ratio, na.rm = TRUE)
if(is.infinite(max_ratio) || is.na(max_ratio)) max_ratio <- 1


windows$total <- windows$nonsyn + windows$syn

#z-score
p_global <-
  sum(windows$nonsyn) /
  sum(windows$total)
windows$zscore <-
  (windows$nonsyn - windows$total * p_global) /
  sqrt(windows$total * p_global * (1-p_global))
windows$total <- windows$nonsyn + windows$syn
windows$expected_nonsyn <-
  windows$total * p_global
windows$variance <-
  windows$total * p_global * (1 - p_global)
windows$zscore <-
  (windows$nonsyn - windows$expected_nonsyn) /
  sqrt(windows$variance)
windows$zscore[is.nan(windows$zscore)] <- 0
windows$zscore[is.infinite(windows$zscore)] <- 0
zmax <- max(abs(windows$zscore), na.rm = TRUE)
zmax <- ceiling(zmax)
windows$zscore_plot <- pmax(
  pmin(windows$zscore, 5),
  -5
)
zmax <- 5

top_symbols <- unique(as.character(top30$SYMBOL))
png("genomewide_mutation_ideogram_final_real.png", width = 3200, height = 3000, res = 300)
par(oma = c(0, 0, 7, 0))
pp <- getDefaultPlotParams(plot.type = 2)
pp$data1outmargin <- 0.05
pp$data2outmargin <- 0.05
pp$topmargin      <- 1.55
pp$bottommargin   <- 0.08
 
kp <- plotKaryotype(genome = "hg38", plot.type = 2, plot.params = pp, main = NULL)
 
#Centromere shading
centromeres <- kp$cytobands[kp$cytobands$gieStain == "acen"]
kpRect(kp, data = centromeres, y0 = 0, y1 = 1, col = "#00000015", border = NA, data.panel = 1)
kpRect(kp, data = centromeres, y0 = 0, y1 = 1, col = "#00000015", border = NA, data.panel = 2)
 
#Density curves
kpPlotDensity(kp, data = syn_gr, col = "#27AE60", border = "#27AE60", 
              data.panel = 1, r0 = 0, r1 = 0.40, as.histogram = TRUE)

kpPlotDensity(kp, data = nonsyn_gr, col = "#E67E22", border = "#E67E22", 
              data.panel = 1, r0 = 0.42, r1 = 0.85, as.histogram = TRUE)

kpPlotMarkers(kp, data = top_genes_gr, 
             labels = top_genes_gr$labels,
              text.orientation = "horizontal", 
              r1 = 0.62, 
              cex = 0.7,
              line.color = "#2C3E50", label.color = "#2C3E50",
              data.panel = 1, 
              clipping = FALSE
            )


kpAbline(
  kp,
  h = 0,
  ymin = -zmax,
  ymax = zmax,
  col = "#66666680",
  lty = 1,
  data.panel = 2,
  r0 = 0.05,
  r1 = 0.72
)

kpAbline(
  kp,
  h = 2,
  ymin = -zmax,
  ymax = zmax,
  col = "#E74C3C30",
  lty = 2,
  data.panel = 2,
  r0 = 0.05,
  r1 = 0.72
)

kpAbline(
  kp,
  h = -2,
  ymin = -zmax,
  ymax = zmax,
  col = "#E74C3C30",
  lty = 2,
  data.panel = 2,
  r0 = 0.05,
  r1 = 0.72
)

#Z-score line
kpLines(
  kp,
  data = windows,
  y = windows$zscore,
  ymin = -zmax,
  ymax = zmax,
  col = "#2980B9",
  lwd = 1.5,
  data.panel = 2,
  r0 = 0.05,
  r1 = 0.72
)
 
kpAxis(
  kp,
  ymin = --5,
  ymax = 5,
  numticks = 2,
  data.panel = 2,
  r0 = 0.05,
  r1 = 0.72,
  side = "left",
  text.col = "#7F8C8D",
  cex = 0.55,
  tick.len = 0.02
)

#Nonsense mutation points
kpPoints(kp, data = nonsense_gr, 
  y = 0.5, 
  col = "#C0392B",         
  pch = 17, 
  cex = 0.8, 
  data.panel = 2, 
  r0 = 0.78, 
  r1 = 1.0
)
 
#Title
title("Genome-Wide Coding Variant Distribution",
      outer = TRUE, line = 3.5, cex.main = 1.6)

#Legend
legend(
  x = grconvertX(0.50, from = "ndc", to = "user"),
  y = grconvertY(0.94, from = "ndc", to = "user"),
  legend = c(
    "Syn Density",
    "Nonsyn Density",
    "Enrichment Z-score",
    "Nonsense Mutation"
  ),
  col = c("#27AE60", "#E67E22", "#2980B9", "#C0392B"),
  pch = c(15, 15, NA, 17),
  lty = c(NA, NA, 1, NA),
  lwd = c(NA, NA, 2, NA),
  ncol = 2,
  bty = "n",
  xpd = NA
)
dev.off()