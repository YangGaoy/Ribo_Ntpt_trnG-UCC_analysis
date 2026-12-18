deltaTE_analysis <- function(ribo, rna, coldata, size_factors, result_postfix,
                             write_separate_lists = TRUE) {

  # Step 1: Load necessary libraries
  library(DESeq2)
  library(ggplot2)
  library(openxlsx)

  # Step 2: Set batch mode
  batch <- 0  # Set to 1 if batch effect is present, otherwise 0

  # Step 3: Merge count matrices
  merge <- cbind(ribo, rna)
  # Display the first few rows of the merged data.
  # head(merge)

  # Step 4: Read sample information
  # Convert all columns in coldata to factors (useful for modeling categorical variables).
  coldata <- as.data.frame(apply(coldata, 2, as.factor))
  # head(coldata)

  # Step 5: Create DESeq2 object based on batch information
  # Detecting differential translation regulation
  # Create a DESeq2 dataset object, ddsMat, using the merged counts and sample information.
  if (batch == 1) {
    ddsMat <- DESeqDataSetFromMatrix(countData = merge,
                                     colData = coldata, design =~ Batch + Condition + SeqType + Condition:SeqType)
  } else if (batch == 0) {
    ddsMat <- DESeqDataSetFromMatrix(countData = merge,
                                     colData = coldata, design =~ Condition + SeqType + Condition:SeqType)
  } else {
    stop("Batch presence should be indicated by 0 or 1 only", call.=FALSE)
  }

  # Step 6: Relevel seqType factor
  # Relevel the SeqType factor so that "RNA" is the reference level.
  ddsMat$SeqType = relevel(ddsMat$SeqType, "RNA")

  # Step 7: Perform DESeq Analysis
  # Run the differential expression analysis using the DESeq() function.
  sizeFactors(ddsMat) <- size_factors
  ddsMat <- DESeq(ddsMat)
  resultsNames(ddsMat)

  # Step 8: Set up output directory
  # Define the base results directory
  results_base_dir <- paste0("/path/to/project/10_deltaTE/results/results_", result_postfix)
  # Create the results directory if it does not exist
  if (!dir.exists(results_base_dir)) {
    dir.create(results_base_dir)
  }

  # Subdirectories for different outputs
  fold_changes_dir <- file.path(results_base_dir, "fold_changes")
  gene_lists_dir <- file.path(results_base_dir, "gene_lists")
  normalized_dir <- file.path(results_base_dir, "normalized_counts")

  # Create the sub directories if they do not exist
  dir.create(fold_changes_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(gene_lists_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(normalized_dir, showWarnings = FALSE, recursive = TRUE)

  # Step 8b: Export normalized counts of every sample
  # counts / size factor (size factors = the ones supplied via size_factors).
  # Columns: Ribo-seq samples (WT + mutant) followed by RNA-seq samples (WT + mutant)
  norm_counts <- counts(ddsMat, normalized = TRUE)
  norm_counts_df <- data.frame(Gene = rownames(norm_counts), norm_counts,
                               check.names = FALSE, stringsAsFactors = FALSE)
  write.table(norm_counts_df, file.path(normalized_dir, "normalized_counts.txt"),
              quote = F, sep = "\t", col.names = T, row.names = F)
  # also keep the size factors that were used, so the normalization can be traced back
  write.table(data.frame(Sample = colnames(ddsMat), SizeFactor = sizeFactors(ddsMat)),
              file.path(normalized_dir, "size_factors_used.txt"),
              quote = F, sep = "\t", col.names = T, row.names = F)

  # Step 9: Obtain results
  # Choose the term you want to look at from resultsNames(ddsMat)
  # Condition2.SeqTypeRibo.seq means Changes in Ribo-seq levels in Condition2 vs
  # Condition1 accounting for changes in RNA-seq levels in Condition2 vs Condition1
  # independentFiltering = FALSE: padj is calculated for every gene (no NA from low-baseMean filtering)
  res <- results(ddsMat, contrast = list("Condition2.SeqTypeRIBO"), independentFiltering = FALSE)
  summary(res)
  length(which(res$padj < 0.05))

  # Step 10: Write full results
  write.table(res, file.path(fold_changes_dir, "deltaTE.txt"), quote = F, sep = "\t", col.names = T, row.names = T)

  ## Visualisation and interpretation
  # Step 11: PCA visualization for Ribo-seq
  # (the ggplot objects are stored and drawn at the end, see Step 16;
  #  inside a function a ggplot is NOT drawn automatically)
  ind = which(coldata$SeqType == "RIBO")
  coldata_ribo = coldata[ind,]

  if (batch == 1) {
    ddsMat_ribo <- DESeqDataSetFromMatrix(countData = ribo,
                                          colData = coldata_ribo, design =~ Condition + Batch)
    vsd <- vst(ddsMat_ribo)
    pcaData <- plotPCA(vsd, intgroup = c("Condition", "Batch"), returnData = TRUE)
    percentVar <- round(100 * attr(pcaData, "percentVar"))
    p_pca_ribo <- ggplot(pcaData, aes(PC1, PC2, color = Condition, shape = Batch)) +
      geom_point(size = 3) +
      ggtitle("Ribo-seq PCA") +
      xlab(paste0("PC1: ", percentVar[1], "% variance")) +
      ylab(paste0("PC2: ", percentVar[2], "% variance")) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black")) +
      theme(aspect.ratio = 1)
  } else if (batch == 0) {
    ddsMat_ribo <- DESeqDataSetFromMatrix(countData = ribo,
                                          colData = coldata_ribo, design =~ Condition)
    vsd <- varianceStabilizingTransformation(ddsMat_ribo, blind = FALSE)
    pcaData <- plotPCA(vsd, intgroup = "Condition", returnData = TRUE)
    percentVar <- round(100 * attr(pcaData, "percentVar"))
    p_pca_ribo <- ggplot(pcaData, aes(PC1, PC2, color = Condition)) +
      geom_point(size = 3) +
      ggtitle("Ribo-seq PCA") +
      xlab(paste0("PC1: ", percentVar[1], "% variance")) +
      ylab(paste0("PC2: ", percentVar[2], "% variance")) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black")) +
      theme(aspect.ratio = 1)
  }

  # Step 12: Analyze Ribo-seq results
  # Perform DESeq analysis on Ribo-seq data.
  sizeFactors(ddsMat_ribo) <- size_factors[1:6]
  ddsMat_ribo <- DESeq(ddsMat_ribo)
  res_ribo <- results(ddsMat_ribo, contrast = c("Condition", "2", "1"), independentFiltering = FALSE)
  #res_ribo <- lfcShrink(ddsMat_ribo, coef = 2, res = res_ribo, type = "apeglm")
  write.table(res_ribo, file.path(fold_changes_dir, "deltaRibo.txt"), quote = F, sep = "\t", col.names = T, row.names = T)

  # Step 13: Similar processing for RNA-seq
  # DESeq2 object with batch for RNA-seq
  ind = which(coldata$SeqType == "RNA")
  coldata_rna = coldata[ind,]

  # PCA
  if (batch == 1) {
    ddsMat_rna <- DESeqDataSetFromMatrix(countData = rna,
                                         colData = coldata_rna, design =~ Condition + Batch)
    vsd <- vst(ddsMat_rna)
    pcaData <- plotPCA(vsd, intgroup = c("Condition", "Batch"), returnData = TRUE)
    percentVar <- round(100 * attr(pcaData, "percentVar"))
    p_pca_rna <- ggplot(pcaData, aes(PC1, PC2, color = Condition, shape = Batch)) +
      geom_point(size = 3) +
      ggtitle("RNA-seq PCA") +
      xlab(paste0("PC1: ", percentVar[1], "% variance")) +
      ylab(paste0("PC2: ", percentVar[2], "% variance")) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black")) +
      theme(aspect.ratio = 1)
  } else if (batch == 0) {
    ddsMat_rna <- DESeqDataSetFromMatrix(countData = rna,
                                         colData = coldata_rna, design =~ Condition)
    vsd <- varianceStabilizingTransformation(ddsMat_rna, blind = FALSE)
    pcaData <- plotPCA(vsd, intgroup = "Condition", returnData = TRUE)
    percentVar <- round(100 * attr(pcaData, "percentVar"))
    p_pca_rna <- ggplot(pcaData, aes(PC1, PC2, color = Condition)) +
      geom_point(size = 3) +
      ggtitle("RNA-seq PCA") +
      xlab(paste0("PC1: ", percentVar[1], "% variance")) +
      ylab(paste0("PC2: ", percentVar[2], "% variance")) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black")) +
      theme(aspect.ratio = 1)
  }

  sizeFactors(ddsMat_rna) <- size_factors[7:12]
  ddsMat_rna <- DESeq(ddsMat_rna)
  res_rna <- results(ddsMat_rna, contrast = c("Condition", "2", "1"), independentFiltering = FALSE)
  #res_rna <- lfcShrink(ddsMat_rna, coef = 2, type = "apeglm", res = res_rna)
  write.table(res_rna, file.path(fold_changes_dir, "deltaRNA.txt"), quote = F, sep = "\t", col.names = T, row.names = T)

  # Step 14: Gene classification based on differential expression results
  DTEG = rownames(res)[which(res$padj < 0.05)]
  DTG = rownames(res_rna)[which(res_rna$padj < 0.05)]

  forwarded = rownames(res)[which(res$padj > 0.05 & res_ribo$padj < 0.05 & res_rna$padj < 0.05)]
  exclusive = rownames(res)[which(res$padj < 0.05 & res_ribo$padj < 0.05 & res_rna$padj > 0.05)]

  both = which(res$padj < 0.05 & res_ribo$padj < 0.05 & res_rna$padj < 0.05)
  intensified = rownames(res)[both[which(res[both, 2] * res_rna[both, 2] > 0)]]

  buffered = rownames(res)[both[which(res[both, 2] * res_rna[both, 2] < 0)]]
  buffered = c(rownames(res)[which(res$padj < 0.05 & res_ribo$padj > 0.05 & res_rna$padj < 0.05)], buffered)

  # Identify "No Change" Genes
  no_change = rownames(res)[which(res$padj >= 0.05 & res_ribo$padj >= 0.05 & res_rna$padj >= 0.05)]

  # Step 14b: Write the gene lists
  # (a) One table with ALL genes: fold changes, padj and the class of each gene.
  #     Class is one of forwarded / exclusive / intensified / buffered / no_change / unclassified
  #     "unclassified" = gene fits none of the five classes (e.g. only Ribo or only RNA significant,
  #     or padj = NA because DESeq2 filtered the gene out)
  gene_class <- setNames(rep("unclassified", nrow(res)), rownames(res))
  gene_class[no_change]   <- "no_change"
  gene_class[forwarded]   <- "forwarded"
  gene_class[exclusive]   <- "exclusive"
  gene_class[intensified] <- "intensified"
  gene_class[buffered]    <- "buffered"

  gene_table <- data.frame(
    Gene        = rownames(res),
    log2FC_TE   = res$log2FoldChange,      padj_TE   = res$padj,
    log2FC_Ribo = res_ribo$log2FoldChange, padj_Ribo = res_ribo$padj,
    log2FC_RNA  = res_rna$log2FoldChange,  padj_RNA  = res_rna$padj,
    DTEG = !is.na(res$padj) & res$padj < 0.05,
    DTG  = !is.na(res_rna$padj) & res_rna$padj < 0.05,
    Class = unname(gene_class[rownames(res)]),
    stringsAsFactors = FALSE
  )
  write.table(gene_table, file.path(gene_lists_dir, "gene_classification.txt"),
              quote = F, sep = "\t", col.names = T, row.names = F)

  # (b) One Excel file: sheet "gene_classification" + one sheet per gene list
  gene_lists <- list(DTEG = DTEG, DTG = DTG, forwarded = forwarded, exclusive = exclusive,
                     intensified = intensified, buffered = buffered, no_change = no_change)
  sheets <- c(list(gene_classification = gene_table),
              lapply(gene_lists, function(x) data.frame(Gene = as.character(x), stringsAsFactors = FALSE)))
  openxlsx::write.xlsx(sheets, file.path(gene_lists_dir, "all_gene_lists.xlsx"), overwrite = TRUE)

  # (c) Optional: the original separate txt files
  if (write_separate_lists) {
    for (nm in names(gene_lists)) {
      out_name <- if (nm == "DTEG") "DTEGs.txt" else paste0(nm, ".txt")
      write.table(gene_lists[[nm]], file.path(gene_lists_dir, out_name),
                  quote = F, sep = "\t", col.names = F, row.names = F)
    }
  }

  # Step 15: Visualize the results
  # Create a scatter plot to visualize the log fold changes for Ribo-seq and RNA-seq.
  # Light small dots   = all genes (background)
  # Dark gray big dots = "no_change" genes; blue = forwarded; red = exclusive; magenta = intensified / buffered
  draw_scatter <- function() {
    plot(y = res_ribo[,2], x = res_rna[,2], xlab = "RNA-seq log2 fold change", ylab = "Ribo-seq log2 fold change",
         asp = 1, pch = 16, col = rgb(128/255, 128/255, 128/255, 0.1), ylim = c(-3, 3), xlim = c(-2, 2), cex = 0.5)
    abline(a = 0, b = 1, col = "gray")
    abline(h = 0, v = 0, col = "gray")
    points(y = res_ribo[forwarded, 2], x = res_rna[forwarded, 2], pch = 16, col = rgb(0, 0, 1, 1))
    points(y = res_ribo[exclusive, 2], x = res_rna[exclusive, 2], pch = 16, col = rgb(1, 0, 0, 1))
    points(y = res_ribo[intensified, 2], x = res_rna[intensified, 2], pch = 16, col = rgb(1, 0, 1, 1))
    points(y = res_ribo[buffered, 2], x = res_rna[buffered, 2], pch = 16, col = rgb(1, 0, 1, 1))
    points(y = res_ribo[no_change, 2], x = res_rna[no_change, 2], pch = 16, col = rgb(0.5, 0.5, 0.5, 1))  # Gray color
    #legend("topright", legend = c("Forwarded", "Exclusive", "Intensified", "Buffered", "No_Change"),
    #      col = c(rgb(0, 0, 1, 1), rgb(1, 0, 0, 1), rgb(1, 0, 1, 1), rgb(1, 0, 1, 1), rgb(0.5, 0.5, 0.5, 1)),
    #       pch = 16, bty = "n")
  }

  draw_all <- function() {
    print(p_pca_ribo)
    print(p_pca_rna)
    draw_scatter()
  }

  # Step 16: Save figures
  # PDF (text stays as text; Illustrator can open it directly)
  pdf(file.path(results_base_dir, "Result_figures.pdf"), useDingbats = F)
  draw_all()
  dev.off()

  # SVG via svglite: axis numbers / labels are written as <text> elements, so in Illustrator
  # they are editable text and not outlines/shapes.  One file per plot: Result_figures_01.svg ...
  # install once with:  install.packages("svglite")
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(file.path(results_base_dir, "Result_figures_%02d.svg"),
                     width = 7, height = 7,
                     fix_text_size = FALSE,                 # no textLength attribute -> clean editable text
                     system_fonts = list(sans = "Arial"))
    draw_all()
    dev.off()
  } else {
    warning("Package 'svglite' is not installed -> SVG files were not written. Run install.packages('svglite').")
  }
}
