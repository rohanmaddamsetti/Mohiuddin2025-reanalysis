##one-day-expt-copy-number-analysis.R by Rohan Maddamsetti.

## 1) use xml2 to get negative binomial fit from
## breseq output summary.html. This is H0 null distribution of 1x coverage.

## 2) Find intervals longer than max.read.len that reject H0 coverage in genome.
##    at an uncorrected alpha = 0.05. This is to have generous predicted boundaries for amplifications.

## 3) Do a more rigorous test for each region. take positions in the region separated by more than max.read.len,
## and determine the probability that all are independently significant under the null, compared to
## a corrected bonferroni. The max.read.len ensures positions cannot be spanned by a single Illumina read.

## 4) Estimate copy number by dividing mean coverage in each region by the mean
##   of the H0 1x coverage distribution.

## 5) return copy number and boundaries for each significant amplification.

library(tidyverse)
library(xml2)
library(cowplot)
library(data.table)
library(dtplyr)
library(assertthat)
library(viridis)

## Bioconductor dependencies
library(IRanges)
library(GenomicRanges)
library(rtracklayer)

#' parse the summary.html breseq output file, and return the mean and relative variance
#' of the negative binomial fit to the read coverage distribution, returned as a
#' data.frame with columns {mean, relative.variance}.
#' NOTE: this code has only been tested on the summary file
#' output by breseq 0.37 and later. "relative variance" here is same as "fit dispersion".

coverage.nbinom.from.html <- function(breseq.output.dir) {
    summary.html.f <- file.path(breseq.output.dir, "output", "summary.html")
    tree <- read_html(summary.html.f)
    ## print text in the table 'Reference Sequence Information.
    query <- '//table[./tr/th[contains(text(),"fit dispersion")]]'
    table <- xml_find_first(tree,query)
    table.data <- xml_find_all(table,'./tr/td')
    chromosome.avg <- as.numeric(xml_text(table.data[5]))
    chromosome.relative.variance <- as.numeric(xml_text(table.data[6]))
    ## all samples should have these data.
    coverage.df <- data.frame('Sample' = basename(breseq.output.dir),
                              'mean'=c(chromosome.avg),
                              'relative.variance'=c(chromosome.relative.variance),
                              'variance'=c(chromosome.avg * chromosome.relative.variance),
                              'replicon'=c("chromosome"))
    return(coverage.df)
}

#' get the maximum length of a sequencing read from the summary.html breseq
#' output file.
max.readlen.from.html <- function(breseq.output.dir) {
    summary.html.f <- file.path(breseq.output.dir, "output", "summary.html")
    tree <- read_html(summary.html.f)
    ## print text in the table 'Read File Information.
    query <- '//table[./tr/th[contains(text(),"longest")]]'
    table <- xml_find_first(tree,query)
    table.data <- xml_find_all(table,'./tr/td')
    readlen.index <- length(table.data) - 1
    max.readlen <- xml_integer(xml_find_all(table.data[readlen.index],".//b//text()"))
    return(max.readlen)
}


#' Find intervals longer than max.read.len that reject H0 coverage in genome.
#' at an uncorrected alpha = 0.05. This is to have generous predicted boundaries for amplifications.
#' Then do a more rigorous test for each region. take positions in the region separated by more than max.read.len,
#' and determine the probability that all are independently significant under the null, compared to
#' a corrected bonferroni. max.read.len ensures positions cannot be spanned by a single Illumina read.
#' Estimate copy number by dividing mean coverage in each region by the mean of the H0 1x coverage distribution.
#' return mean copy number, and boundaries for each region that passes the amplification test.

find.K12.candidate.amplifications <- function(breseq.output.dir, gnome) { #gnome is not a misspelling.

    gnome <- as.character(gnome)
    print(gnome)
    ## Use xml2 to get negative binomial fit and relative variance from
    ## breseq output summary.html. This is H0 null distribution of 1x coverage.
    nbinom.fit <- coverage.nbinom.from.html(breseq.output.dir) %>%
        filter(replicon=="chromosome")
    
    ## Use xml2 to get max read length from summary.html.
    max.read.len <- max.readlen.from.html(breseq.output.dir)
    genome.length <- 4641652 ## length of K-12 MG1655 reference.
    my.size.parameter <- nbinom.fit$mean^2/(nbinom.fit$variance - nbinom.fit$mean)
    
    alpha <- 0.05
   
    uncorrected.threshold <- qnbinom(p=alpha, mu=nbinom.fit$mean, size=my.size.parameter, lower.tail=FALSE)
    
    genome.coverage.file <- file.path(breseq.output.dir,"08_mutation_identification", "NC_000913.coverage.tab")
    
    ## use dtplyr for speed!
    genome.coverage <- lazy_dt(fread(genome.coverage.file)) %>%
        select(position,unique_top_cov,unique_bot_cov) %>% mutate(coverage=unique_top_cov+unique_bot_cov)
    
    ## find candidate amplifications that pass the uncorrected threshold.
    candidate.amplifications <- genome.coverage %>%
        filter(coverage > uncorrected.threshold) %>%
        ## now finally turn into a tibble.
        as_tibble()
    
    ## calculate intervals of candidate amplifications.
    boundaries <- candidate.amplifications %>%
        mutate(left.diff=position - lag(position)) %>%
        mutate(right.diff=lead(position) - position) %>%
        ## corner case: check for the NA values at the endpoints and set them as boundaries.
        mutate(is.right.boundary=is.na(right.diff)|ifelse(right.diff>1,TRUE,FALSE)) %>%
        mutate(is.left.boundary=is.na(left.diff)|ifelse(left.diff>1,TRUE,FALSE)) %>%
        filter(is.left.boundary==TRUE | is.right.boundary==TRUE)
 
    left.boundaries <- filter(boundaries,is.left.boundary==TRUE) %>%
        arrange(position)
        
    right.boundaries <- filter(boundaries,is.right.boundary==TRUE) %>%
        arrange(position)
    
    assert_that(nrow(left.boundaries) == nrow(right.boundaries))
    
    ## helper higher-order function to get min, max, mean coverage of each segment.
    get.segment.coverage <- function(left.bound,right.bound,coverage.table,funcx) {
        seg <- coverage.table %>% filter(position>left.bound) %>% filter(position<right.bound)
        return(funcx(seg$coverage))
    }
    
    amplified.segments <- data.frame(left.boundary=left.boundaries$position,right.boundary=right.boundaries$position) %>%
        ## filter out intervals less than 2 * max.read.len.
        mutate(len=right.boundary-left.boundary) %>%
    filter(len>(2*max.read.len)) %>% mutate(amplication.index=row_number())

    ## return empty dataframe  if there are no significant amplified segments.
    if (nrow(amplified.segments) == 0) return(data.frame())

    amplified.segments <- amplified.segments %>%
        ## find min, max, and mean coverage of each amplified segment.
        group_by(left.boundary,right.boundary) %>%
        summarise(coverage.min=get.segment.coverage(left.boundary,right.boundary,candidate.amplifications,min),
                  coverage.max=get.segment.coverage(left.boundary,right.boundary,candidate.amplifications,max),
                  coverage.mean=get.segment.coverage(left.boundary,right.boundary,candidate.amplifications,mean)) %>%
        mutate(len=right.boundary-left.boundary) %>%
        mutate(copy.number.min=coverage.min/nbinom.fit$mean,copy.number.max=coverage.max/nbinom.fit$mean,
               copy.number.mean=coverage.mean/nbinom.fit$mean) %>%
        ## annotate with the sample name.
        mutate(Sample=as.character(gnome))

    return(amplified.segments)
}


find.K12.chromosomal.amplifications <- function(breseq.output.dir, gnome) { #gnome is not a misspelling.
  
    amplified.segments <- find.K12.candidate.amplifications(breseq.output.dir, gnome)
    ## handle the case that there are no amplified.segments (empty dataframe).
    if (nrow(amplified.segments) == 0) return(amplified.segments)
    
    ## Use xml2 to get negative binomial fit and relative variance from
    ## breseq output summary.html. This is H0 null distribution of 1x coverage.
    nbinom.fit <- coverage.nbinom.from.html(breseq.output.dir) %>%
        filter(replicon=="chromosome")  
    ## Use xml2 to get max read length from summary.html.
    max.read.len <- max.readlen.from.html(breseq.output.dir)
    genome.length <- 4641652 ## length of K-12 MG1655 reference.
    my.size.parameter <- nbinom.fit$mean^2/(nbinom.fit$variance - nbinom.fit$mean)
    alpha <- 0.05

    ## divide alpha by the number of tests for the bonferroni correction.
    bonferroni.alpha <- alpha/(genome.length + sum(amplified.segments$len))
    corrected.threshold <- qnbinom(p = bonferroni.alpha, mu = nbinom.fit$mean, size = my.size.parameter, lower.tail=FALSE)
    
    ## This is my test: take the probability of the minimum coverage under H0 to the power of the number of
    ## uncorrelated sites in the amplification (sites more than max.read.len apart). Then see if this is smaller than the
    ## bonferroni corrected p-value for significance..
    significant.amplifications <- amplified.segments %>%
        mutate(pval=(pnbinom(q = coverage.min,
                             mu = nbinom.fit$mean,
                             size = my.size.parameter,
                             lower.tail=FALSE))^(len%/%max.read.len)) %>%
        mutate(is.significant=ifelse(pval < bonferroni.alpha,TRUE,FALSE)) %>%
        filter(is.significant==TRUE) %>%
        mutate(bonferroni.corrected.pval=pval*alpha/bonferroni.alpha)
    
    return(significant.amplifications)
}


annotate.sample.amplifications <- function(sample.amplifications) {

    ancestor.gff <- unique(sample.amplifications$gff_path)
    
    ## create the IRanges object.
    amp.ranges <- IRanges(sample.amplifications$left.boundary,
                          sample.amplifications$right.boundary)
    ## Turn into a GRanges object in order to find overlaps with K12 genes.
    g.amp.ranges <- GRanges("NC_000913", ranges=amp.ranges)
    ## and add the data.frame of sample.amplifications as metadata.
    mcols(g.amp.ranges) <- sample.amplifications
    
    ## find the genes within the amplifications.
    ancestor.gff.data <- import.gff(ancestor.gff)
    ancestor.Granges <- as(ancestor.gff.data, "GRanges")
    
    ancestor.genes <- ancestor.Granges[ancestor.Granges$type == 'gene']
    ## find overlaps between annotated genes and amplifications.
    hits <- findOverlaps(ancestor.genes,g.amp.ranges,ignore.strand=FALSE)
    
    ## take the hits, the ancestor annotation, and the amplifications,
    ## and produce a table of genes found in each amplication.
    
    hits.df <- data.frame(query.index=queryHits(hits),subject.index=subjectHits(hits))
    
    query.df <- data.frame(query.index=seq_len(length(ancestor.genes)),
                           gene=ancestor.genes$Name,locus_tag=ancestor.genes$ID,
                           start=start(ranges(ancestor.genes)),end=end(ranges(ancestor.genes)))
    
    subject.df <- bind_cols(data.frame(subject.index=seq_len(length(g.amp.ranges))),data.frame(mcols(g.amp.ranges)))
    
    amplified.genes.df <- left_join(hits.df,query.df) %>% left_join(subject.df) %>%
        ## if gene is NA, replace with locus_tag. have to change factors to strings!
        mutate(gene = ifelse(is.na(gene),as.character(locus_tag),as.character(gene)))
    
    return(amplified.genes.df)
}


annotate.amplifications <- function(amps.with.ancestors) {
    amps.with.ancestors %>% split(.$Sample) %>%
        map_dfr(.f = annotate.sample.amplifications)    
}


plot.amp.segments <- function(annotated.amps) {
    
    labeled.annotated.amps <- annotated.amps %>%
        mutate(log2.copy.number.mean=log2(copy.number.mean)) %>%
        mutate(left.boundary.MB = left.boundary/1000000) %>%
        mutate(right.boundary.MB = right.boundary/1000000)
    
    ## order the genes by start to get axes correct on heatmap.
    labeled.annotated.amps$gene <- with(labeled.annotated.amps, reorder(gene, start))
    ## reverse the order of genomes to make axes consistent with stacked barplot.
    labeled.annotated.amps$Sample <- factor(labeled.annotated.amps$Sample)
    labeled.annotated.amps$Sample <- factor(labeled.annotated.amps$Sample,
                                            levels=rev(levels(labeled.annotated.amps$Sample)))
    
    segmentplot <- ggplot(
        labeled.annotated.amps,
        aes(x=left.boundary.MB,
            xend=right.boundary.MB,
            y=Sample,
            yend=Sample,
            color=copy.number.mean,
            size=20)) +
        geom_segment() +
        ## draw vertical line at bamA start.
        geom_vline(size=0.05,
                   color = 'red',
                   linetype = 'dashed',
                   xintercept = c(197928/1000000)) +
        ## draw vertical line at rpoB start
        geom_vline(size=0.05,
                   color = 'purple',
                   linetype = 'dashed',
                   xintercept = c(4182022/1000000)) + 
        ## draw vertical lines at lldP start
        geom_vline(size=0.05,
                   color = 'green',
                   linetype = 'dashed',
                   xintercept = c(3778176/1000000)) +
        xlab("Genomic position (Mb)") +
        ylab("") +
        scale_color_viridis(name="copy number",option="plasma") +
        theme_classic(base_family='Helvetica') +
        guides(size= "none") +
        theme(legend.position="bottom") +
        theme(axis.ticks=element_line(size=0.1))
    return(segmentplot)
}

#######################################
## Analysis time!

## assert that we are in the src directory, such that
## proj.dir is the parent of the current directory.
stopifnot(endsWith(getwd(), file.path("Mehmet-Orman-gene-amplification-screen","src")))
projdir <- file.path("..")

## get metadata for all the evolved population metagenomes.
metagenome.metadata <- read.csv("../data/evolved-sample-metadata.csv") %>%
    ## IMPORTANT: add the path to their ancestor gff file.
    mutate(gff_path = "../results/WT_genome.gff3")

mixedpop.output.dir <- file.path(projdir, "results", "evolved-breseq-results")
all.mixedpops <- list.files(mixedpop.output.dir,pattern='^S')
all.mixedpop.paths <- sapply(all.mixedpops, function(x) file.path(mixedpop.output.dir,x))
mixedpop.input.df <- data.frame(Sample=all.mixedpops, path=all.mixedpop.paths) %>%
    inner_join(metagenome.metadata)

########################################################
## Figure.
## Heatmap for examining amplifications.
## Find chromosomal amplifications in evolved samples, and annotate with their ancestor gff file.

amps <- map2_df(mixedpop.input.df$path,
                               mixedpop.input.df$Sample,                              
                               ##find.K12.candidate.amplifications) %>% ## for uncorrected p-values
                               find.K12.chromosomal.amplifications) %>% ## for corrected p-values
    ungroup() %>%
    left_join(metagenome.metadata) %>%
    select(-SampleType)

annotated.amps <- annotate.amplifications(amps)

## make a figure of the significant amplifications found with the bonferroni method.
amp.segment.plot <- plot.amp.segments(annotated.amps)

## save the plot.
ggsave("../results/amplification-heatmap.pdf", amp.segment.plot, height=3)

parallel.amplified.genes <- annotated.amps %>%
    group_by(gene, locus_tag, start, end) %>%
    summarize(parallel.amplifications = n()) %>%
    arrange(desc(parallel.amplifications))

write.csv(x=annotated.amps, file="../results/annotated-amplifications.csv")
write.csv(x=parallel.amplified.genes, file="../results/parallel-amplified-genes.csv")

################################################################################
## Figure.
## Make a figure of normalized chromosomal coverage per gene in E. coli K12 samples.

## for each sample, calculate mean coverage per protein-coding gene.
get.protein.coverage.per.sample <- function(row.df) { 

    breseq.output.dir <- row.df$path
    gnome <- row.df$Sample #gnome is not a misspelling.
    
    gnome <- as.character(gnome)
    print(gnome)
   
    genome.coverage.file <- file.path(breseq.output.dir, "08_mutation_identification", "NC_000913.coverage.tab")
    ## use dtplyr for fast input.
    genome.coverage.df <- fread(genome.coverage.file) %>%
        lazy_dt() %>%
        select(position,unique_top_cov,unique_bot_cov) %>%
        mutate(coverage=unique_top_cov+unique_bot_cov) %>%
        ## immediately turn into a data.frame when we are done.
        ## just reading the data into memory is a major bottleneck.
        as.data.frame()

    get.coverage.per.protein <- function(my.protein) {        
        relevant.coverage <- genome.coverage.df %>%
            dplyr::filter(position >= my.protein$start) %>%
            dplyr::filter(position <= my.protein$end)
        
        mean.coverage <- base::mean(relevant.coverage$coverage) 
        my.protein.coverage.df <- mutate(my.protein, mean_coverage=mean.coverage)
        return(my.protein.coverage.df)
    }

    ## get the proteins in the reference genome.
    reference.gff <- row.df$gff_path
    ref.gff.data <- import.gff(reference.gff)
    ref.proteins <- ref.gff.data[ref.gff.data$type == 'CDS']
    ## AFAIK Granges and GrangeLists are not designed for split-apply-combine.
    ## trying is incredibly slow and truly painful... convert into a vanilla R data frame.
    ref.protein.df <- data.frame(ref = ref.proteins) %>%
        select(ref.start, ref.end, ref.width, ref.Note, ref.Name, ref.Alias, ref.ID) %>%
        dplyr::rename(Gene = ref.Name) %>%
        dplyr::rename(Alias = ref.Alias) %>%
        dplyr::rename(ID = ref.ID) %>%
        dplyr::rename(start = ref.start) %>%
        dplyr::rename(end = ref.end) %>%
        dplyr::rename(gene_length = ref.width) %>%
        dplyr::rename(product = ref.Note) %>%
        ## this next line filters out the tetA and CmR genes on the transposon and plasmid.
        dplyr::filter(!is.na(gene_length)) %>%
        ## IMPORTANT: some genes have multiple protein products.
        ## However, each protein corresponds to unique row in ref.protein.df.
        ## To address this issue, add a protein.index column, and
        ## split by protein.index rather than Gene (which is non-unique).
        mutate(protein.index = row_number())

    ## now get the coverage for each annotated protein in the reference genome.
    protein.coverage.df <- ref.protein.df %>%
        split(.$protein.index) %>%
        map_dfr(.f = get.coverage.per.protein) %>%
        ## this is a critical step: we need to label with the sample,
        mutate(Sample = gnome) %>%
        ## and add the sample metadata.
        left_join(row.df)

    return(protein.coverage.df)
}


evolved.protein.coverage.input.df <- mixedpop.input.df %>%
    left_join(metagenome.metadata) %>%
    select(-SampleType)

## Make data structure for Figure.
## get coverage per gene for all evolved samples.
Fig.df <- evolved.protein.coverage.input.df %>%
    split(.$Sample) %>%
    map_dfr(.f = get.protein.coverage.per.sample)


## make Figure.
Fig <- ggplot(Fig.df, aes(x=start, y=mean_coverage)) +
    facet_wrap(Sample~.) +
    geom_point(size=0.01,alpha=0.05) +
    theme_classic() +
    ## draw vertical lines at bamA, rpoB, and lldP start coordinates.
    geom_vline(size=0.2,
               color = 'red',
               linetype = 'dashed',
               xintercept = c(197928, 3778176, 4182022)) +
    scale_x_continuous(name = "Genomic position (Mb)", breaks = c(0,1000000,2000000,3000000,4000000),
                       labels = c(0,1,2,3,4)) +
    scale_y_continuous(name = "Illumina read coverage", breaks = c(0,250,500)) +
    theme(axis.text.y = element_text(size = 5)) +
    guides(color = "none") +
    scale_color_manual(values=c("gray", "blue"))

ggsave("../results/Fig.pdf", Fig, height=3,width=7)

