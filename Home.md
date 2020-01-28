Welcome to the ribosomeProfilingQC wiki!

Introduction
============

Ribosome profiling measures translation by direct quantification of the coding sequence currently bound by the 80S ribosome (ribosome-protected fragments, RPFs)<sup>1</sup>. The size of RPFs is around 28-nt, where the P-site of the ribosome is in position 13.

![Schematic representation of ribosome profiling.](schematic.ribosome.profiling.png)

There are several packages available in Bioconductor already, riboSeqR<sup>2</sup>, RiboProfiling<sup>3</sup> and ORFik<sup>4</sup>. These packages are powerful in analyze the ribosome profiling data. And ORFik package can also find the new transcription start site with the use of CageSeq data.

To help researchers quickly assess the quality of ribosome profiling data, We have developed the ribosomeProfilingQC package for easily making diagnostic plots to check the mapping quality and frameshifts. In addition, it has functions to preprocess ribosome profiling data for subsequent differentical analysis.

Please note that all analysis is based on known annoation.

Quick start
===========

Here is an example using ribosomeProfilingQC with a subset of ribo-seq data.

First install ribosomeProfilingQC and other packages required to run the examples. Please note that the example dataset used here is from zebrafish. To run analysis with dataset from a different species or different assembly, please install the corresponding Bsgenome and TxDb. For example, to analyze mouse data aligned to mm10, please install BSgenome.Mmusculus.UCSC.mm10, and TxDb.Mmusculus.UCSC.mm10.knownGene. You can also generate a TxDb object by functions `makeTxDbFromGFF` from a local gff file, or `makeTxDbFromUCSC`, `makeTxDbFromBiomart`, and `makeTxDbFromEnsembl`, from online resources in `GenomicFeatures` package.

``` r
library(BiocManager)
BiocManager::install(c("ribosomeProfilingQC", 
                       "AnnotationDbi", "Rsamtools",
                       "BSgenome.Drerio.UCSC.danRer10",
                       "motifStack"))
```

``` r
## load the library
library(ribosomeProfilingQC)
library(AnnotationDbi)
library(Rsamtools)
```

Load genome
-----------

Here we use fish genome.

``` r
library(BSgenome.Drerio.UCSC.danRer10)
## set genome
genome <- Drerio
```

If your assembly are Human hg38 please try to load library,

``` r
library(BSgenome.Hsapiens.UCSC.hg38)
genome <- Hsapiens
```

If your assembly are Mouse mm10 please try to load library,

``` r
library(BSgenome.Mmusculus.UCSC.mm10)
genome <- Mmusculus
```

Prepare annotaiton CDS
----------------------

Function `prepareCDS` is used to prepare the information for downstream analysis from a `TxDb` object.

``` r
library(TxDb.Drerio.UCSC.danRer10.refGene) ## which is corresponding to BSgenome.Drerio.UCSC.danRer10
txdb <- TxDb.Drerio.UCSC.danRer10.refGene ## give it a short name
CDS <- prepareCDS(txdb)
```

If your assembly are Human hg38 please try to load library,

``` r
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene ## give it a short name
CDS <- prepareCDS(txdb)
```

If your assembly are Mouse mm10 please try to load library,

``` r
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene ## give it a short name
CDS <- prepareCDS(txdb)
```

Here we use a prepared TxDb object for testing.

``` r
## load a small TxDb object which only contain chr1 information.
txdb <- loadDb(system.file("extdata", "danRer10.chr1.txdb",
               package="ribosomeProfilingQC"))
CDS <- prepareCDS(txdb)
```

Inputs
------

The input of `ribosomeProfilingQC` is bam file. To prepare bam file, different from riboSeqR package which ask reads mapped to transcriptome, `ribosomeProfilingQC` use the bam file mapped to whole genome. To get correct mapped reads, first try to map adaptor trimmed sequences to genome assembly by bowtie2 with following parameters: --local --ma 5 --mp 8,4 --rdg 7,7 --rfg 7,7 --fr --nofw and then fileter the reads mapped to rRNA, tRNA, snRNA, snoRNA and misc\_RNA from Ensembl and Repeatmasker annotations. After that map the clean reads to genome assembly by tophat2 with following parameters: --library-type fr-firststrand --transcriptome-index=Transcriptome\_data/genome. Because the library type of ribo-seq usally is strand-specific, please make sure to map the reads with correct library type.

``` r
## input the bamFile from the ribosomeProfilingQC package 
bamfilename <- system.file("extdata", "RPF.chr1.bam",
                           package="ribosomeProfilingQC")
## For your own data, please set bamfilename as your file path.
yieldSize <- 10000000
bamfile <- BamFile(bamfilename, yieldSize = yieldSize)
```

Estimate P site
---------------

As it shown in above figure, P site of the ribosome is in position 13. However, in different experiments, the P site may shift caused by experiment conditions such as enzyme. `estimatePsite` function can be used to check the P site. `estimatePsite` function will search start/stop codon occured in reads and `bestPsite` function will meta-plot the distribution for each position. The `estimatePsite` will only use 12, 13 or 14 as best P site candidates.

``` r
psite <- estimatePsite(bamfile, CDS, genome)
bestpsite <- bestPsite(psite)
```

![](doc_files/figure-markdown_github/unnamed-chunk-12-1.png)

Plot start/stop windows
-----------------------

`readsEndPlot` function plot the 5' end or 3' end reads shifted from start/stop position of CDS.

``` r
readsEndPlot(bamfile, CDS, toStartCodon=TRUE)
```

![](doc_files/figure-markdown_github/unnamed-chunk-13-1.png)

``` r
readsEndPlot(bamfile, CDS, toStartCodon=TRUE, fiveEnd=FALSE)
```

![](doc_files/figure-markdown_github/unnamed-chunk-13-2.png)

``` r
readsEndPlot(bamfile, CDS, toStartCodon=FALSE)
```

![](doc_files/figure-markdown_github/unnamed-chunk-13-3.png)

Read all P site coordinates
---------------------------

`getPsiteCoordinates` function is used to read all P site coordinates. Ideally, the bestpsite should be 13. To test the data quality, we set bestpsite = 13.

``` r
pc <- getPsiteCoordinates(bamfile, bestpsite = 13)
```

Fragment size distribution
--------------------------

Ribosome-protected fragments ideally is 27 to 29-nt long. To check the fragment size distribution can help researcher to make sure the fragment size is correct.

``` r
readsLen <- summaryReadsLength(pc)
```

![](doc_files/figure-markdown_github/unnamed-chunk-15-1.png)

### Fragment Length Organization Similarity Score (FLOSS)<sup>5</sup>

FLOSS can be used to compare the distribution of reads length to a background such as a cluster of genes. The gene cluster could be extracted from gtf/gff files downloaded from [ensembl](http://useast.ensembl.org/info/data/ftp/index.html).

``` r
## documentation: https://useast.ensembl.org/Help/Faq?id=468
gtf <- import("Danio_rerio.GRCz10.91.gtf.gz")
```

The gtf files can be also download via `AnnotationHub`

``` r
BiocManager::install("AnnotationHub")
library(AnnotationHub)
ah = AnnotationHub()
## for human hg38
hg38 <- query(ah, c("Ensembl", "GRCh38", "gtf"))
hg38 <- hg38[[length(hg38)]]
## for mouse mm10
mm10 <- query(ah, c("Ensembl", "GRCm38", "gtf"))
mm10 <- mm10[[length(mm10)]]
## because the gene ids in TxDb.Mmusculus.UCSC.mm10.knownGene and
## TxDb.Hsapiens.UCSC.hg38.knownGene
## are entriz_id, the gene_id in mm10 or hg38 need to changed to entriz_id.
library(ChIPpeakAnno)
library(org.Mm.eg.db)
mm10$gene_id <- ChIPpeakAnno::xget(mm10$gene_id, org.Mm.egENSEMBL2EG)
library(org.Hg.eg.db)
hg38$gene_id <- ChIPpeakAnno::xget(hg38$gene_id, org.Mm.egENSEMBL2EG)
```

``` r
gtf <- gtf[!is.na(gtf$gene_id)]
gtf <- gtf[gtf$gene_id!=""]
## protein coding
protein <- 
  gtf$gene_id[gtf$transcript_biotype %in% 
                  c("IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_LV_gene", 
                    "IG_M_gene", "IG_V_gene", "IG_Z_gene", 
                    "nonsense_mediated_decay", "nontranslating_CDS", 
                    "non_stop_decay", 
                    "protein_coding", "TR_C_gene", "TR_D_gene", "TR_gene", 
                    "TR_J_gene", "TR_V_gene")]
## mitochondrial genes
mito <- gtf$gene_id[grepl("^mt\\-", gtf$gene_name) | 
                        gtf$transcript_biotype %in% c("Mt_tRNA", "Mt_rRNA")]
## long noncoding
lincRNA <- 
  gtf$gene_id[gtf$transcript_biotype %in% 
                  c("3prime_overlapping_ncrna", "lincRNA", 
                    "ncrna_host", "non_coding")]
## short noncoding
sncRNA <- 
  gtf$gene_id[gtf$transcript_biotype %in% 
                  c("miRNA", "miRNA_pseudogene", "misc_RNA", 
                    "misc_RNA_pseudogene", "Mt_rRNA", "Mt_tRNA", 
                    "Mt_tRNA_pseudogene", "ncRNA", "pre_miRNA", 
                    "RNase_MRP_RNA", "RNase_P_RNA", "rRNA", "rRNA_pseudogene", 
                    "scRNA_pseudogene", "snlRNA", "snoRNA", 
                    "snRNA_pseudogene", "SRP_RNA", "tmRNA", "tRNA",
                    "tRNA_pseudogene", "ribozyme", "scaRNA", "sRNA")]
## pseudogene
pseudogene <- 
  gtf$gene_id[gtf$transcript_biotype %in% 
                  c("disrupted_domain", "IG_C_pseudogene", "IG_J_pseudogene", 
                    "IG_pseudogene", "IG_V_pseudogene", "processed_pseudogene", 
                    "pseudogene", "transcribed_processed_pseudogene",
                    "transcribed_unprocessed_pseudogene", 
                    "translated_processed_pseudogene", 
                    "translated_unprocessed_pseudogene", "TR_J_pseudogene", 
                    "TR_V_pseudogene", "unitary_pseudogene", 
                    "unprocessed_pseudogene")]
danrer10.annotations <- list(protein=unique(protein), 
                             mito=unique(mito),
                             lincRNA=unique(lincRNA),
                             sncRNA=unique(sncRNA),
                             pseudogene=unique(pseudogene))
```

``` r
readsLengths <- 20:34
fl <- FLOSS(pc, ref = danrer10.annotations$protein, 
            CDS = CDS, readLengths=readsLengths, level="gene", draw = TRUE)
```

![](doc_files/figure-markdown_github/unnamed-chunk-20-1.png)

``` r
head(fl)
```

    ##                                    id      FLOSS totalReads    p.value
    ## ref                               ref 0.00000000      22728 1.00000000
    ## ENSDARG00000000086 ENSDARG00000000086 0.12275607         18 0.62207031
    ## ENSDARG00000000606 ENSDARG00000000606 0.99780007          1 0.03417969
    ## ENSDARG00000001470 ENSDARG00000001470 0.22709559          7 0.46972656
    ## ENSDARG00000001870 ENSDARG00000001870 0.50531503          5 0.51855469
    ## ENSDARG00000002190 ENSDARG00000002190 0.07496404         92 0.67724609
    ##                    cooks.distance           20           21          22
    ## ref                  0.000000e+00 0.0001759944 0.0006159803 0.007919747
    ## ENSDARG00000000086   1.961703e-03 0.0000000000 0.0000000000 0.000000000
    ## ENSDARG00000000606   0.000000e+00 0.0000000000 0.0000000000 0.000000000
    ## ENSDARG00000001470   5.778408e-04 0.0000000000 0.0000000000 0.000000000
    ## ENSDARG00000001870   8.176843e-05 0.0000000000 0.0000000000 0.000000000
    ## ENSDARG00000002190   3.008147e-04 0.0000000000 0.0000000000 0.000000000
    ##                            23         24         25         26        27
    ## ref                0.03181098 0.03651883 0.04329461 0.04857445 0.2760032
    ## ENSDARG00000000086 0.11111111 0.00000000 0.05555556 0.00000000 0.2777778
    ## ENSDARG00000000606 0.00000000 0.00000000 0.00000000 0.00000000 0.0000000
    ## ENSDARG00000001470 0.14285714 0.14285714 0.00000000 0.00000000 0.2857143
    ## ENSDARG00000001870 0.20000000 0.20000000 0.00000000 0.00000000 0.2000000
    ## ENSDARG00000002190 0.03260870 0.04347826 0.03260870 0.04347826 0.3260870
    ##                           28         29         30           31 32 33 34
    ## ref                0.5261352 0.02635516 0.00219993 0.0003959873  0  0  0
    ## ENSDARG00000000086 0.5555556 0.00000000 0.00000000 0.0000000000  0  0  0
    ## ENSDARG00000000606 0.0000000 0.00000000 1.00000000 0.0000000000  0  0  0
    ## ENSDARG00000001470 0.4285714 0.00000000 0.00000000 0.0000000000  0  0  0
    ## ENSDARG00000001870 0.2000000 0.20000000 0.00000000 0.0000000000  0  0  0
    ## ENSDARG00000002190 0.4782609 0.04347826 0.00000000 0.0000000000  0  0  0

``` r
fl.max <- t(fl[c(1, which.max(fl$cooks.distance)), as.character(readsLengths)])
matplot(fl.max, type = "l", x=readsLengths, 
        xlab="Fragment Length", ylab="Fraction of Reads", 
        col = c("gray", "red"), lwd = 2, lty = 1)
legend("topright",  legend = c("ref", "selected gene"), 
       col = c("gray", "red"), lwd = 2, lty = 1)
```

![](doc_files/figure-markdown_github/unnamed-chunk-20-2.png)

### Filter the reads by fragment size

``` r
## for QC we only use reads length 28-29
pc.sub <- pc[pc$qwidth %in% c(28, 29)]
```

Sense/antisense strand plot
---------------------------

Because the library is strand-specific, most of the reads should be mapped to sense strand.

``` r
strandPlot(pc.sub, CDS)
```

![](doc_files/figure-markdown_github/unnamed-chunk-22-1.png)

Genomic element distribution
----------------------------

Most of the reads should located in CDS region. `readsDistribution` function will show the P site locations in different genoic elements: CDS, 5'UTR, 3'UTR, other type exon, intron, promoter, downstream or intergenic region.

``` r
pc.sub <- readsDistribution(pc.sub, txdb, las=2)
```

![](doc_files/figure-markdown_github/unnamed-chunk-23-1.png)

Metagene analysis plot for UTR5/CDS/UTR3
----------------------------------------

``` r
gtf <- system.file("extdata", "Danio_rerio.GRCz10.91.chr1.gtf.gz", 
                   package="ribosomeProfilingQC")
cvgs.utr5 <- coverageDepth(RPFs = bamfilename, gtf = gtf, region="utr5")
cvgs.CDS <- coverageDepth(RPFs = bamfilename, gtf = gtf, region="cds")
cvgs.utr3 <- coverageDepth(RPFs = bamfilename, gtf = gtf, region="utr3")
metaPlot(cvgs.utr5, cvgs.CDS, cvgs.utr3, sample=1)
```

![](doc_files/figure-markdown_github/unnamed-chunk-24-1.png)

Reading frame
-------------

Function `assignReadingFrame` is used to set the reading frame for the P sites located within known CDS. And then `plotDistance2Codon` function can be used to plot the reading frame usage in transcription initiation or termination sites. Function `plotFrameDensity` can be used to collapse all the RPFs in each frame.

``` r
pc.sub <- assignReadingFrame(pc.sub, CDS)
plotDistance2Codon(pc.sub)
```

![](doc_files/figure-markdown_github/unnamed-chunk-25-1.png)

``` r
plotDistance2Codon(pc.sub, start=FALSE)
```

![](doc_files/figure-markdown_github/unnamed-chunk-25-2.png)

``` r
plotFrameDensity(pc.sub)
```

![](doc_files/figure-markdown_github/unnamed-chunk-25-3.png)

To determine how many of my raw reads are mapping with a P site in frame 0.

``` r
pc <- assignReadingFrame(pc, CDS)
plotFrameDensity(pc)
```

![](doc_files/figure-markdown_github/unnamed-chunk-26-1.png)

Function `plotTranscript` can be used to view the reading frame distribution for given transcript.

``` r
plotTranscript(pc.sub, c("ENSDART00000161781", "ENSDART00000166968",
                         "ENSDART00000040204", "ENSDART00000124837"))
```

![](doc_files/figure-markdown_github/unnamed-chunk-27-1.png)

ORFscore vs coverageRate
------------------------

ORFscore<sup>1</sup> can be used to quantify the biased distribution of RPFs toward the first frame of a given CDS. And coverage rate for whole CDS can help research to check the RPFs distribution along whole CDS. Coverage is dtermined by measuring the proportion of in-frame CDS positions with &gt;= 1 reads. If coverage is about 1, the whole CDS is covered by active ribosomes.

``` r
cvg <- frameCounts(pc.sub, coverageRate=TRUE)

ORFscore <- getORFscore(pc.sub)
plot(cvg[names(ORFscore)], ORFscore,
     xlab="coverage ORF1", ylab="ORF score",
     type="p", pch=16, cex=.5, xlim=c(0, 1))
```

![](doc_files/figure-markdown_github/unnamed-chunk-28-1.png)

Prepare for downstream analysis
-------------------------------

### RPFs only

#### Count for RPFs

As we know, the P site is determined by arbitory value 13 for quality control. For downstream analysis, we should adjust the reads to fit every reading frame located at 0.

``` r
## filter the reads by fragment size
(keep <- readsLenToKeep(readsLen))
```

    ## [1] 27 28 29

``` r
pc.sub <- pc[pc$qwidth %in% keep]

pc.sub <- shiftReadsByFrame(pc.sub, txdb)
## test the result
plotDistance2Codon(pc.sub)
```

![](doc_files/figure-markdown_github/unnamed-chunk-29-1.png)

``` r
plotDistance2Codon(pc.sub, start=FALSE)
## P site distribution
table(pc.sub$Psite)
```

    ## 
    ##     11     12     13 
    ##   4972  28427 274342

``` r
## motif for P site and A site
library(motifStack)
PAmotif(pc.sub, genome)
```

![](doc_files/figure-markdown_github/unnamed-chunk-29-2.png)![](doc_files/figure-markdown_github/unnamed-chunk-29-3.png)

Downstream analysis including differential analysis, comparison with RNAseq, and so on. Function `frameCounts` will generate a count vector for each transcripts or genes, which can be used for differentical analysis.

``` r
cnts <- frameCounts(pc.sub)
head(cnts)
```

    ## 
    ## ENSDART00000000087 ENSDART00000002886 ENSDART00000003022 ENSDART00000003278 
    ##                 48                 25                  1                  1 
    ## ENSDART00000003317 ENSDART00000003463 
    ##                  2                 28

``` r
cnts.gene <- frameCounts(pc.sub, level="gene")
head(cnts.gene)
```

    ## 
    ## ENSDARG00000000086 ENSDARG00000001470 ENSDARG00000001870 ENSDARG00000002190 
    ##                 48                 14                  6                308 
    ## ENSDARG00000002285 ENSDARG00000002377 
    ##                  1                258

#### Count for multiple RPFs

`countReads` can be used for count multiple files of ribo-seq.

``` r
path <- system.file("extdata", package="ribosomeProfilingQC")
RPFs <- dir(path, "RPF.*?\\.[12].bam$", full.names=TRUE)
gtf <- file.path(path, "Danio_rerio.GRCz10.91.chr1.gtf.gz")
cnts <- countReads(RPFs, gtf=gtf, level="gene",
                   bestpsite=13, readsLen=c(28,29))
```

To get GTF file, you can download it from [ensembl](http://useast.ensembl.org/info/data/ftp/index.html) or get the online file infor via `AnnotationHub`.

``` r
BiocManager::install("AnnotationHub")
library(AnnotationHub)
ah = AnnotationHub()
## for human hg38
hg38 <- query(ah, c("Ensembl", "GRCh38", "gtf"))
hg38 <- hg38[length(hg38)]
gtf <- mcols(hg38)$sourceurl
## for mouse mm10
mm10 <- query(ah, c("Ensembl", "GRCm38", "gtf"))
mm10 <- mm10[length(mm10)]
gtf <- mcols(mm10)$sourceurl
```

#### Differentail analysis only for RPFs

``` r
library(edgeR)
gp <- c("KD1", "KD1", "KD2", "KD2", "WT", "WT")
y <- DGEList(counts = cnts$RPFs, group = gp)
y <- calcNormFactors(y)
design <- model.matrix(~0+gp)
colnames(design) <- sub("gp", "", colnames(design))
y <- estimateDisp(y, design)
## To perform quasi-likelihood F-tests:
fit <- glmQLFit(y, design)
contrast.matrix <- makeContrasts(contrasts = c("KD2-WT", "KD1-WT"), 
                                 levels=design)
qlf.KD2vsWT <- glmQLFTest(fit, contrast = contrast.matrix[, "KD2-WT"])
qlf.KD1vsWT <- glmQLFTest(fit, contrast = contrast.matrix[, "KD1-WT"])
topTags(qlf.KD2vsWT)
```

    ## Coefficient:  1*KD2 -1*WT 
    ##                          logFC    logCPM         F        PValue           FDR
    ## ENSDARG00000035692  -3.8605803 14.296775 2309.2781  0.000000e+00  0.000000e+00
    ## ENSDARG00000002791  -1.1497134 15.255260  622.8680 1.193602e-119 3.909045e-117
    ## ENSDARG00000034093 -10.7241072 10.857129  360.4899  6.124463e-74  1.337174e-71
    ## ENSDARG00000092693  -4.7245691 11.300892  317.0568  7.168410e-66  1.173827e-63
    ## ENSDARG00000036371  -1.0378533 14.768865  314.2262  2.435927e-65  3.191065e-63
    ## ENSDARG00000037100   6.0511057  9.387005  294.2520  1.428148e-61  1.559061e-59
    ## ENSDARG00000037099  -7.6711582 10.039473  287.0441  3.333746e-60  2.753467e-58
    ## ENSDARG00000016470   2.4763828 12.684147  287.0241  3.363013e-60  2.753467e-58
    ## ENSDARG00000017772  -0.6622014 15.604176  266.3764  2.958191e-56  2.152906e-54
    ## ENSDARG00000030368  -7.4930233 10.988021  253.3872  9.367927e-54  6.135992e-52

``` r
## To perform likelihood ratio tests:
fit <- glmFit(y, design)
lrt.KD2vsWT <- glmLRT(fit, contrast = contrast.matrix[, "KD2-WT"])
topTags(lrt.KD2vsWT)
```

    ## Coefficient:  1*KD2 -1*WT 
    ##                         logFC    logCPM        LR        PValue           FDR
    ## ENSDARG00000035692  -3.860580 14.296775 2410.0226  0.000000e+00  0.000000e+00
    ## ENSDARG00000002791  -1.149713 15.255260  619.3058 1.058631e-136 3.467017e-134
    ## ENSDARG00000034093 -10.724107 10.857129  402.1853  1.841726e-89  4.021101e-87
    ## ENSDARG00000092693  -4.724569 11.300892  354.8023  3.814168e-79  6.245701e-77
    ## ENSDARG00000036371  -1.037853 14.768865  320.6022  1.070829e-71  1.402786e-69
    ## ENSDARG00000016470   2.476383 12.684147  316.5976  7.980339e-71  8.711870e-69
    ## ENSDARG00000037100   6.051106  9.387005  315.2412  1.575773e-70  1.449093e-68
    ## ENSDARG00000037099  -7.671158 10.039473  315.0096  1.769885e-70  1.449093e-68
    ## ENSDARG00000030368  -7.493023 10.988021  283.0654  1.612907e-63  1.173838e-61
    ## ENSDARG00000017744   5.152569 10.933364  262.9367  3.930043e-59  2.574178e-57

#### Alternative splicing, translation initiation and polyadenylation

``` r
coverage <- coverageDepth(RPFs[grepl("KD1|WT", RPFs)], gtf=gtf, 
                          level="gene", region="feature with extension")
group1 <- c("RPF.KD1.1", "RPF.KD1.2")
group2 <- c("RPF.WT.1", "RPF.WT.2")
## subset the data
coverage <- lapply(coverage, function(.ele){
  .ele$coverage <- lapply(.ele$coverage, `[`, i=seq.int(50))
  .ele$granges <- .ele$granges[seq.int(50)]
  .ele
}) ## do not run this step for real data
se <- spliceEvent(coverage, group1, group2)
head(se)
```

    ## GRanges object with 6 ranges and 8 metadata columns:
    ##                      seqnames            ranges strand |                gp1
    ##                         <Rle>         <IRanges>  <Rle> |          <numeric>
    ##   ENSDARG00000003866     chr1 29016599-29016710      + | 0.0751970068408287
    ##   ENSDARG00000003866     chr1 29019442-29019509      + |  0.172362820394493
    ##   ENSDARG00000004246     chr1 23212107-23212395      + | 0.0207612456747405
    ##   ENSDARG00000004246     chr1 23174108-23174271      + | 0.0973523431991591
    ##   ENSDARG00000004246     chr1 23179833-23179976      + | 0.0416666666666667
    ##   ENSDARG00000004634     chr1 52038641-52038797      + |  0.112870520935195
    ##                                     gp2             mu_gp1             mu_gp2
    ##                               <numeric>          <numeric>          <numeric>
    ##   ENSDARG00000003866  0.192051562538633  0.113339422191587 0.0926350608990135
    ##   ENSDARG00000003866  0.272202573593043  0.113339422191587 0.0926350608990135
    ##   ENSDARG00000004246 0.0716978262519915 0.0257455734745613 0.0150383656323435
    ##   ENSDARG00000004246  0.158447160325097 0.0257455734745613 0.0150383656323435
    ##   ENSDARG00000004246  0.137186718765024 0.0257455734745613 0.0150383656323435
    ##   ENSDARG00000004634  0.170195361699526 0.0276553144377016 0.0143926651630323
    ##                                    pvalue                  FDR
    ##                                 <numeric>            <numeric>
    ##   ENSDARG00000003866                    0                    0
    ##   ENSDARG00000003866                    0                    0
    ##   ENSDARG00000004246                    0                    0
    ##   ENSDARG00000004246 8.54396235038443e-53 2.75542785799898e-51
    ##   ENSDARG00000004246 1.33629624258476e-50 3.44764430586868e-49
    ##   ENSDARG00000004634  3.3065757802345e-50 7.10913792750418e-49
    ##                                 feature     type
    ##                             <character> <factor>
    ##   ENSDARG00000003866 ENSDARG00000003866      aSE
    ##   ENSDARG00000003866 ENSDARG00000003866      aSE
    ##   ENSDARG00000004246 ENSDARG00000004246      aSE
    ##   ENSDARG00000004246 ENSDARG00000004246      aSE
    ##   ENSDARG00000004246 ENSDARG00000004246      aSE
    ##   ENSDARG00000004634 ENSDARG00000004634      aSE
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome; no seqlengths

``` r
table(se$type)
```

    ## 
    ##  aSE aTIS 
    ##  127    2

``` r
plotSpliceEvent(se, se$feature[1], coverage, group1, group2)
```

![](doc_files/figure-markdown_github/unnamed-chunk-34-1.png)

### RPFs and RNA-seq

#### By counts

##### Count for RPFs and RNA-seq

`countReads` can be used for count multiple files of ribo-seq and RNA-seq.

``` r
path <- system.file("extdata", package="ribosomeProfilingQC")
RPFs <- dir(path, "RPF.*?\\.[12].bam$", full.names=TRUE)
RNAs <- dir(path, "mRNA.*?\\.[12].bam$", full.names=TRUE)
gtf <- file.path(path, "Danio_rerio.GRCz10.91.chr1.gtf.gz")
## make sure that the order or RPFs is corresponded to RNAs.
cnts <- countReads(RPFs, RNAs, gtf, level="tx")
```

##### Translational Efficiency (TE)

Because the absolute level of ribosome occupancy is strongly correlated with RNA levels for both coding and noncoding transcripts, transslational efficiency is introduced<sup>6</sup>. TE is the ratio of normalized ribosome footprint abundance to mRNA density. The normalization method usally is using Fragments Per Kilobase of transcript per Million mapped reads (FPKM).

``` r
fpkm <- getFPKM(cnts)
TE <- translationalEfficiency(fpkm)
```

##### Differentail analysis for TE

We suppose that the log2 transformed translational efficiency we calculated by the ratios of the levels of RPFs and mRNAs has linear correlation with real translational efficiency. We use limma to test the differential translational efficiency.

``` r
library(limma)
gp <- c("KD1", "KD1", "KD2", "KD2", "WT", "WT")
TE.log2 <- log2(TE$TE + 1)
plot(TE.log2[, 1], TE.log2[, 5], 
     xlab=colnames(TE.log2)[1], ylab=colnames(TE.log2)[5],
     main="Translational Efficiency", pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-37-1.png)

``` r
design <- model.matrix(~0+gp)
colnames(design) <- sub("gp", "", colnames(design))
fit <- lmFit(TE.log2, design)
contrast.matrix <- makeContrasts(contrasts = c("KD2-WT", "KD1-WT"), 
                                 levels=design)
fit2 <- contrasts.fit(fit, contrasts = contrast.matrix)
fit2 <- eBayes(fit2)
topTable(fit2, coef = "KD2-WT")
```

    ##                         logFC  AveExpr          t      P.Value    adj.P.Val
    ## ENSDART00000150326 -11.426631 4.808877 -118.79326 9.243462e-08 7.773751e-05
    ## ENSDART00000054981  -8.140876 3.713625  -73.97368 5.325469e-07 1.727415e-04
    ## ENSDART00000164520  -8.601920 6.761082  -71.11056 6.162004e-07 1.727415e-04
    ## ENSDART00000159925  -7.096739 3.365580  -64.61160 8.781259e-07 1.846260e-04
    ## ENSDART00000161874  -8.359131 8.242804  -59.47855 1.192357e-06 1.971799e-04
    ## ENSDART00000170832  -9.002594 4.000865  -54.46194 1.651191e-06 1.971799e-04
    ## ENSDART00000152205  -9.641568 4.213856  -53.95281 1.709493e-06 1.971799e-04
    ## ENSDART00000135300  -5.105717 2.701906  -52.61486 1.875671e-06 1.971799e-04
    ## ENSDART00000102969  -5.541049 2.847016  -48.39317 2.554667e-06 2.387194e-04
    ## ENSDART00000148086  -9.292924 4.097641  -46.79902 2.891098e-06 2.431413e-04
    ##                           B
    ## ENSDART00000150326 5.934224
    ## ENSDART00000054981 5.657069
    ## ENSDART00000164520 5.622267
    ## ENSDART00000159925 5.528050
    ## ENSDART00000161874 5.434635
    ## ENSDART00000170832 5.321762
    ## ENSDART00000152205 5.308867
    ## ENSDART00000135300 5.273544
    ## ENSDART00000102969 5.146746
    ## ENSDART00000148086 5.091887

#### By coverage

##### Coverage ratio (CR)

Coverage is a measure as percentage of postion with reads along the CDS. CR is the rato of ribosome coverage to mRNA coverage. Coverage will be calculated based on best P sites for RPFs and 5'end for RNA-seq.

``` r
path <- system.file("extdata", package="ribosomeProfilingQC")
RPFs <- dir(path, "RPF.*?\\.[12].bam$", full.names=TRUE)
RNAs <- dir(path, "mRNA.*?\\.[12].bam$", full.names=TRUE)
gtf <- file.path(path, "Danio_rerio.GRCz10.91.chr1.gtf.gz")
cvgs <- coverageDepth(RPFs, RNAs, gtf)
cr <- coverageRates(cvgs)
plot(cr$mRNA[, 1], cr$RPFs[, 1], 
     xlab="coverage of mRNA", ylab="coverage of RPFs",
     main=colnames(cr$RPFs)[1], pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-38-1.png)

``` r
plot(cr$coverageRatio[, 1], cr$coverageRatio[, 5], 
     xlab=colnames(cr$coverageRatio)[1], ylab=colnames(cr$coverageRatio)[5],
     main="Coverage ratio", pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-38-2.png)

##### Maximum N-mer translational efficiency

If we plot the correlation of level of mRNAs or RPFs to the levels translational efficiency calculated by all counts within a transcript, we will find that TE is not well normalized. It shows higher value in low level transcripts while low value in high level transcripts.

``` r
plotTE(TE, sample=2, xaxis="mRNA", log2=TRUE, pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-39-1.png)

``` r
plotTE(TE, sample=2, xaxis="RPFs", log2=TRUE, pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-39-2.png)

This issue can be fixed by calculate maximum value (TE max) in the most highly ribosome-occupied 90 nt window within a feature<sup>6</sup>.

``` r
TE90 <- translationalEfficiency(cvgs, window = 90)
plotTE(TE90, sample=2, xaxis="mRNA", log2=TRUE, pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-40-1.png)

``` r
plotTE(TE90, sample=2, xaxis="RPFs", log2=TRUE, pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-40-2.png)

Above examples are TE90 for CDS region. Following codes show how to calculate TE90 for 3'UTR region.

``` r
cvgs.utr3 <- coverageDepth(RPFs, RNAs, gtf, region="utr3")
TE90.utr3 <- translationalEfficiency(cvgs.utr3, window = 90)
plotTE(TE90.utr3, sample=2, xaxis="mRNA", log2=TRUE, pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-41-1.png)

``` r
plotTE(TE90.utr3, sample=2, xaxis="RPFs", log2=TRUE, pch=16, cex=.5)
```

![](doc_files/figure-markdown_github/unnamed-chunk-41-2.png)

##### Ribosome Release Score (RRS)

RRS is calculated as the ratio of RPFs (normalized by RNA-seq reads) in the CDS with RPFs in the 3'UTR. Because it is hard to define the CDS region for non-coding RNAs, RRS can not be calculated by Function `ribosomeReleaseScore`.

``` r
RRS <- ribosomeReleaseScore(TE90, TE90.utr3, log2 = TRUE)
plot(RRS[, 1], RRS[, 5],
     xlab="log2 transformed RRS of KD1", 
     ylab="log2 transformed RRS of WT1")
```

![](doc_files/figure-markdown_github/unnamed-chunk-42-1.png)

``` r
plot(RRS[, 1], log2(TE90$TE[rownames(RRS), 1]),
     xlab="log2 transformed RSS of KD1", 
     ylab="log2 transformed TE of KD1")
```

![](doc_files/figure-markdown_github/unnamed-chunk-42-2.png)

##### Metagene analysis plot

Plot metagene coverage for CDS, 5'UTR and 3'UTR.

``` r
cvgs.utr5 <- coverageDepth(RPFs, RNAs, gtf, region="utr5")
metaPlot(cvgs.utr5, cvgs, cvgs.utr3, sample=2)
```

![](doc_files/figure-markdown_github/unnamed-chunk-43-1.png)

``` r
metaPlot(cvgs.utr5, cvgs, cvgs.utr3, sample=2, xaxis = "mRNA")
```

![](doc_files/figure-markdown_github/unnamed-chunk-43-2.png)

Bad case
========

Here I show a bad case.

``` r
bamfilename <- system.file("extdata", "RPF.chr1.bad.bam",
                           package="ribosomeProfilingQC")
yieldSize <- 10000000
bamfile <- BamFile(bamfilename, yieldSize = yieldSize)
pc <- getPsiteCoordinates(bamfile, bestpsite = 13)
pc.sub <- pc[pc$qwidth %in% c(27, 28, 29)]
## here will show most of the reads mapped to antisense strand
## which indicate that there may have some issue in mapping step
strandPlot(pc.sub, CDS)
```

![](doc_files/figure-markdown_github/unnamed-chunk-44-1.png)

``` r
## here will show most of the reads mapped to inter-genic region 
pc.sub <- readsDistribution(pc.sub, txdb, las=2)
```

![](doc_files/figure-markdown_github/unnamed-chunk-44-2.png)

``` r
## If we assign wrong P site postion
pc <- getPsiteCoordinates(bamfile, 12)
pc.sub <- pc[pc$qwidth %in% c(27, 28, 29)]
pc.sub <- assignReadingFrame(pc.sub, CDS)
plotDistance2Codon(pc.sub)
```

![](doc_files/figure-markdown_github/unnamed-chunk-44-3.png)

``` r
plotDistance2Codon(pc.sub, start=FALSE)
```

![](doc_files/figure-markdown_github/unnamed-chunk-44-4.png)

``` r
plotFrameDensity(pc.sub)
```

![](doc_files/figure-markdown_github/unnamed-chunk-44-5.png)

References
==========

1. Bazzini, A. A. *et al.* Identification of small orfs in vertebrates using ribosome footprinting and evolutionary conservation. *The EMBO journal* **33,** 981–993 (2014).

2. Chung, B. Y. *et al.* The use of duplex-specific nuclease in ribosome profiling and a user-friendly software package for ribo-seq data analysis. *Rna* **21,** 1731–1745 (2015).

3. Popa, A. *et al.* RiboProfiling: A bioconductor package for standard ribo-seq pipeline processing. *F1000Research* **5,** (2016).

4. Tjeldnes, H. An atlas of the human uORFome and its regulation across tissues. (The University of Bergen, 2018).

5. Ingolia, N. T. *et al.* Ribosome profiling reveals pervasive translation outside of annotated protein-coding genes. *Cell reports* **8,** 1365–1379 (2014).

6. Ingolia, N. T., Ghaemmaghami, S., Newman, J. R. & Weissman, J. S. Genome-wide analysis in vivo of translation with nucleotide resolution using ribosome profiling. *science* **324,** 218–223 (2009).

