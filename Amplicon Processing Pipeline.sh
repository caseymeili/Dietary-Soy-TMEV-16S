#!/bin/bash

# 16S Data Processing (V3-V4)
# mothur v.1.48.3
# adapted from MiSeq SOP (accessed August 2025), https://mothur.org/wiki/miseq_sop/

####################################################################################

# launch mothur, set working directory, and set processors
ml mothur/1.48.3
set.dir(input=/Users/caseymeili/Desktop/26454R/Fastq/Diet/take3) 
set.current(processors=12)

# make stability file (file containing gz files in directory)
make.file(inputdir=/Users/caseymeili/Desktop/26454R/Fastq/Diet/take3, type=gz, prefix=stability) 

# combine two sets of reads for each sample, and then combine the data from all of the samples
make.contigs(file=stability.files)
summary.seqs(fasta=stability.trim.contigs.fasta, count=stability.contigs.count_table) 

# screen to remove sequences longer than 460 bp, shorter than 400 bp, with ambiguous bases, or more than 8 homopolymers
screen.seqs(fasta=stability.trim.contigs.fasta, count=stability.contigs.count_table, maxambig=0, minlength=400, maxlength=460, maxhomop=8) 
summary.seqs(fasta=stability.trim.contigs.good.fasta, count=stability.contigs.good.count_table)

# merge duplicated sequences
unique.seqs(fasta=stability.trim.contigs.good.fasta, count=stability.contigs.good.count_table)
summary.seqs(fasta=stability.trim.contigs.good.unique.fasta, count=stability.trim.contigs.good.count_table)

# create database customized to the region of interest (V3-V4)
# SILVA database (silva.nr_v138_2.align & silva.nr_v138_2.tax) obtained from mothur silva reference files, release 138.2

# determine where primers sit on the alignment using oligos file
pcr.seqs(fasta=silva.nr_v138_2.align, taxonomy=silva.nr_v138_2.tax, oligos=zymo_primers.oligos, keepdots=F)

# rename output files to friendlier names
rename.file(input=silva.nr_v138_2.pcr.align, new=silva.V3V4.pcr.align)
rename.file(input=silva.nr_v138_2.pcr.tax,   new=silva.V3V4.pcr.tax)

# align primer-trimmed sequences to new V3–V4 SILVA reference
align.seqs(fasta=stability.trim.contigs.good.unique.fasta, reference=silva.V3V4.pcr.align)
summary.seqs(fasta=stability.trim.contigs.good.unique.align)

# remove sequences that align outside of expected positions (start=4965, end=21977), usually due to poor alignment or non-specific amplification
screen.seqs(fasta=stability.trim.contigs.good.unique.align, count=stability.trim.contigs.good.count_table, start=4965, end=21977)                      
summary.seqs(fasta=stability.trim.contigs.good.unique.good.align, count=stability.trim.contigs.good.good.count_table)

# remove overhangs 
filter.seqs(fasta=stability.trim.contigs.good.unique.good.align, vertical=T, trump=.)

# remove redundancy (potentially created by trimming the ends)
unique.seqs(fasta=stability.trim.contigs.good.unique.good.filter.fasta, count=stability.trim.contigs.good.good.count_table)
summary.seqs(fasta=stability.trim.contigs.good.unique.good.filter.unique.fasta, count=stability.trim.contigs.good.unique.good.filter.count_table)

# precluster allowing for up to 2 differences between sequences
pre.cluster(fasta=stability.trim.contigs.good.unique.good.filter.unique.fasta, count=stability.trim.contigs.good.unique.good.filter.count_table, diffs=2)

# remove chimeras using VSEARCH algorithm
chimera.vsearch(fasta=stability.trim.contigs.good.unique.good.filter.unique.precluster.fasta, count=stability.trim.contigs.good.unique.good.filter.unique.precluster.count_table, dereplicate=t)
summary.seqs(fasta=stability.trim.contigs.good.unique.good.filter.unique.precluster.denovo.vsearch.fasta, count=stability.trim.contigs.good.unique.good.filter.unique.precluster.denovo.vsearch.count_table)

# classify sequences using reference files
# PDS reference files (trainset19_072023.pds.fasta & trainset19_072023.pds.tax) were obtained from mothur RDP reference files version 19 (https://mothur.org/wiki/rdp_reference_files/)
classify.seqs(fasta=stability.trim.contigs.good.unique.good.filter.unique.precluster.denovo.vsearch.fasta, count=stability.trim.contigs.good.unique.good.filter.unique.precluster.denovo.vsearch.count_table, reference=trainset19_072023.pds.fasta, taxonomy=trainset19_072023.pds.tax)

# remove unwanted sequences (18S, archaea, chloroplasts, mitochondria, unknown)
remove.lineage(fasta=stability.trim.contigs.good.unique.good.filter.unique.precluster.denovo.vsearch.fasta, count=stability.trim.contigs.good.unique.good.filter.unique.precluster.denovo.vsearch.count_table, taxonomy=stability.trim.contigs.good.unique.good.filter.unique.precluster.denovo.vsearch.pds.wang.taxonomy, taxon=Chloroplast-Mitochondria-unknown-Archaea-Eukaryota)
summary.tax(taxonomy=current, count=current)

# rename files before analysis (so the file names aren't so yucky)
rename.file(fasta=current, count=current, taxonomy=current, prefix=diet2)

# calculate distances
dist.seqs(fasta=diet2.fasta, cutoff=0.03)

# clustering into OTUs
# default cutoff used for clustering = 0.03
cluster(column=diet2.dist, count=diet2.count_table)

# make shared file
make.shared(list=diet2.opti_mcc.list, count=diet2.count_table, label=0.03)
# output is diet2.opti_mcc.shared, this file will be modified to be a phyloseq object for beta diversity analysis

# consensus taxonomy for each OTU
# taxonomy file is the output of the classify.seqs command
classify.otu(list=diet2.opti_mcc.list, count=diet2.count_table, taxonomy=diet2.taxonomy, label=0.03)

# get number of sequences in each sample
count.groups(shared=diet2.opti_mcc.shared)

# alpha diversity
# generate rarefaction curves for plotting in R
rarefaction.single(shared=diet2.opti_mcc.shared, calc=sobs)

# calculate coverage, number of seqs, and diversity indices (Simpson, inverse Simpson, Shannon)
# subsample to 6000 sequences 
summary.single(shared=diet2.opti_mcc.shared, calc=nseqs-coverage-sobs-simpson-invsimpson-shannon, subsample=6000)


