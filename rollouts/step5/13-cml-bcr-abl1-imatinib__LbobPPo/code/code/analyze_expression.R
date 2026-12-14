suppressPackageStartupMessages({
    library(oligo)
    library(limma)
})

RAW <- '/app/data/geo/raw'
DATA <- '/app/data/geo'
ANNOTATION <- '/app/analysis/data/annotation'
OUT <- '/app/analysis/outputs/expression'
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

read_hallmark <- function(path) {
    lines <- readLines(path)
    sets <- lapply(lines, function(line) strsplit(line, '\t', fixed = TRUE)[[1]][-c(1, 2)])
    names(sets) <- vapply(strsplit(lines, '\t', fixed = TRUE), `[`, character(1), 1)
    sets
}

hallmark <- read_hallmark(file.path(DATA, 'hallmark_collection.gmt'))

read_geo_processed <- function(path) {
    lines <- readLines(path, warn = FALSE)
    header <- strsplit(lines[1], '\t', fixed = TRUE)[[1]]
    fields <- strsplit(lines[2], '\t', fixed = TRUE)[[1]]
    matrix <- read.table(text = lines[-c(1, 2)], header = FALSE, sep = '\t', check.names = FALSE, quote = '')
    value_columns <- which(fields == 'GEO:AFFYMETRIX_VALUE')
    if (length(value_columns) == 0) stop('No GEO:AFFYMETRIX_VALUE columns found')
    probe_ids <- as.character(matrix[[1]])
    expression <- as.matrix(matrix[, value_columns, drop = FALSE])
    storage.mode(expression) <- 'double'
    rownames(expression) <- probe_ids
    colnames(expression) <- header[value_columns]
    list(expression = expression, probes = length(probe_ids), samples = ncol(expression))
}

annotate_probes <- function(object, platform) {
    probes <- if (is.matrix(object)) rownames(object) else featureNames(object)
    table <- read.csv(file.path(ANNOTATION, paste0(platform, '_probe_symbol.csv')), stringsAsFactors = FALSE)
    index <- match(probes, table$probe_id)
    symbols <- table$symbol[index]
    entrez <- table$entrez_id[index]
    ids <- ifelse(is.na(symbols) | symbols == '', ifelse(is.na(entrez) | entrez == '', probes, paste0('ENTREZ:', entrez)), symbols)
    list(ids = ids, symbols = symbols, entrez = entrez)
}

fit_limma <- function(expression, design, coefficient) {
    fit <- lmFit(expression, design)
    fit <- eBayes(fit)
    result <- topTable(fit, coef = coefficient, number = Inf, adjust.method = 'BH', sort.by = 'P')
    result$gene <- rownames(result)
    list(fit = fit, result = result)
}

run_camera <- function(expression, design, coefficient) {
    result <- camera(expression, index = hallmark, design = design, contrast = coefficient)
    result$gene_set <- rownames(result)
    result
}

analyze_12211 <- function() {
    cat('Analyzing E-GEOD-12211 deposited linear expression matrix\n')
    path <- file.path(DATA, 'E-GEOD-12211.processed', 'E-GEOD-12211-processed-data-1679253568.txt')
    processed <- read_geo_processed(path)
    expression <- log2(processed$expression)
    expression <- limma::normalizeQuantiles(expression)
    colnames(expression) <- colnames(processed$expression)
    rownames(expression) <- rownames(processed$expression)
    sdrf <- read.delim(file.path(DATA, 'E-GEOD-12211.sdrf.txt'), check.names = FALSE)
    match_index <- match(colnames(expression), sdrf$`Scan Name`)
    if (anyNA(match_index)) stop('Unmatched E-GEOD-12211 samples')
    sampleData <- data.frame(
        scan = colnames(expression),
        patient = sub('.*CML Patient ([0-9]+).*', '\\1', sdrf$`Scan Name`[match_index]),
        treatment = factor(ifelse(grepl('before', sdrf$`Scan Name`[match_index]), 'before', 'after'), levels = c('before', 'after')),
        row.names = colnames(expression)
    )
    annotation <- annotate_probes(expression, 'hgu133plus2')
    gene_expression <- avereps(expression, ID = annotation$ids)
    keep <- rowSums(gene_expression >= 5) >= 6
    gene_expression <- gene_expression[keep, , drop = FALSE]
    design <- model.matrix(~ patient + treatment, data = sampleData)
    fitted <- fit_limma(gene_expression, design, 'treatmentafter')
    camera_result <- run_camera(gene_expression, design, 'treatmentafter')
    write.csv(fitted$result, file.path(OUT, 'GSE12211_limma.csv'), row.names = FALSE)
    write.csv(gene_expression, file.path(OUT, 'GSE12211_normalized_gene_expression.csv'))
    write.csv(sampleData, file.path(OUT, 'GSE12211_sample_metadata.csv'))
    write.csv(camera_result, file.path(OUT, 'GSE12211_hallmark_camera.csv'), row.names = FALSE)
    saveRDS(list(gene_expression = gene_expression, fit = fitted$fit, design = design), file.path(OUT, 'GSE12211_analysis.rds'))
    pdf(file.path(OUT, 'GSE12211_qc.pdf'), width = 8, height = 6)
    plotMDS(gene_expression, col = as.integer(sampleData$treatment) + 1, pch = 19, main = 'E-GEOD-12211 RMA PCA')
    plot(fitted$result$AveExpr, fitted$result$logFC, pch = 16, cex = 0.4, xlab = 'Mean log2 expression', ylab = 'logFC after imatinib', main = 'E-GEOD-12211 MA')
    abline(h = 0, col = 'grey')
    dev.off()
    de <- fitted$result[fitted$result$adj.P.Val < 0.05 & abs(fitted$result$logFC) >= 1, ]
    summary <- list(
        data_level = 'deposited linear-scale expression values; log2-transformed and quantile-normalized; raw CEL files also acquired',
        samples = processed$samples,
        probes = processed$probes,
        genes_tested = nrow(gene_expression),
        de_FDR_0.05_abs_log2FC_1 = nrow(de),
        de_down = sum(de$logFC < 0),
        de_up = sum(de$logFC > 0),
        top_camera = head(camera_result[order(camera_result$PValue), ], 10)
    )
    library(jsonlite)
    write_json(summary, file.path(OUT, 'GSE12211_summary.json'), auto_unbox = TRUE, pretty = TRUE, na = 'null')
    cat('E-GEOD-12211:', nrow(de), 'DE genes; top camera sets:\n')
    print(head(camera_result[order(camera_result$PValue), c('gene_set', 'Direction', 'PValue')], 10))
    list(result = fitted$result, camera = camera_result)
}

analyze_5550 <- function() {
    cat('Analyzing E-GEOD-5550 processed expression matrix\n')
    path <- file.path(DATA, 'E-GEOD-5550.processed', 'E-GEOD-5550-processed-data-1530557060.txt')
    processed <- read_geo_processed(path)
    expression <- processed$expression
    sdrf <- read.delim(file.path(DATA, 'E-GEOD-5550.sdrf.txt'), check.names = FALSE)
    match_index <- match(colnames(expression), sdrf$`Scan Name`)
    if (anyNA(match_index)) stop('Unmatched E-GEOD-5550 samples')
    sampleData <- data.frame(
        scan = colnames(expression),
        group = factor(ifelse(sdrf$`Characteristics [DiseaseState]`[match_index] == 'normal', 'normal', 'CML'), levels = c('normal', 'CML')),
        stage = sdrf$`Characteristics [DiseaseStaging]`[match_index],
        cell_type = sdrf$`Characteristics [CellType]`[match_index],
        row.names = colnames(expression)
    )
    annotation <- annotate_probes(expression, 'hgu133a')
    gene_expression <- avereps(expression, ID = annotation$ids)
    keep <- rowSums(gene_expression >= 5) >= 8
    gene_expression <- gene_expression[keep, , drop = FALSE]
    design <- model.matrix(~ group, data = sampleData)
    fitted <- fit_limma(gene_expression, design, 'groupCML')
    camera_result <- run_camera(gene_expression, design, 'groupCML')
    write.csv(fitted$result, file.path(OUT, 'GSE5550_limma.csv'), row.names = FALSE)
    write.csv(gene_expression, file.path(OUT, 'GSE5550_normalized_gene_expression.csv'))
    write.csv(sampleData, file.path(OUT, 'GSE5550_sample_metadata.csv'))
    write.csv(camera_result, file.path(OUT, 'GSE5550_hallmark_camera.csv'), row.names = FALSE)
    saveRDS(list(gene_expression = gene_expression, fit = fitted$fit, design = design), file.path(OUT, 'GSE5550_analysis.rds'))
    de <- fitted$result[fitted$result$adj.P.Val < 0.05 & abs(fitted$result$logFC) >= 1, ]
    summary <- list(
        data_level = 'processed log2 expression matrix; raw CEL not available in ArrayExpress mirror',
        samples = ncol(gene_expression),
        CML_samples = sum(sampleData$group == 'CML'),
        normal_samples = sum(sampleData$group == 'normal'),
        probes = processed$probes,
        genes_tested = nrow(gene_expression),
        de_FDR_0.05_abs_log2FC_1 = nrow(de),
        de_up_in_CML = sum(de$logFC > 0),
        de_down_in_CML = sum(de$logFC < 0),
        top_camera = head(camera_result[order(camera_result$PValue), ], 10)
    )
    library(jsonlite)
    write_json(summary, file.path(OUT, 'GSE5550_summary.json'), auto_unbox = TRUE, pretty = TRUE, na = 'null')
    cat('E-GEOD-5550:', nrow(de), 'DE genes; top camera sets:\n')
    print(head(camera_result[order(camera_result$PValue), c('gene_set', 'Direction', 'PValue')], 10))
    list(result = fitted$result, camera = camera_result)
}

compare_datasets <- function(imatinib, cml) {
    merged <- merge(imatinib[, c('gene', 'logFC', 'adj.P.Val')], cml[, c('gene', 'logFC', 'adj.P.Val')], by = 'gene', suffixes = c('_imatinib', '_CML'))
    all_rho <- cor(merged$logFC_imatinib, merged$logFC_CML, method = 'spearman')
    all_p <- cor.test(merged$logFC_imatinib, merged$logFC_CML, method = 'spearman')$p.value
    both_de <- merged[merged$adj.P.Val_imatinib < 0.05 & merged$adj.P.Val_CML < 0.05 & abs(merged$logFC_imatinib) >= 1 & abs(merged$logFC_CML) >= 1, ]
    reversal <- sign(both_de$logFC_imatinib) == -sign(both_de$logFC_CML)
    result <- list(
        overlapping_genes = nrow(merged),
        spearman_log2FC_imatinib_vs_CML = all_rho,
        spearman_p = all_p,
        genes_DE_in_both = nrow(both_de),
        opposite_direction_among_DE_in_both = sum(reversal),
        opposite_direction_fraction = mean(reversal)
    )
    library(jsonlite)
    write_json(result, file.path(OUT, 'cross_dataset_reversal.json'), auto_unbox = TRUE, pretty = TRUE, na = 'null')
    write.csv(merged, file.path(OUT, 'cross_dataset_log2FC.csv'), row.names = FALSE)
    print(result)
}

imatinib <- analyze_12211()
cml <- analyze_5550()
compare_datasets(imatinib$result, cml$result)
