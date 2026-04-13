#!/usr/bin/Rscript
args = commandArgs(trailingOnly=TRUE)

# test if there are enough arguments: if not, return an error
if(any(args=="-h") | any(args=="--help") | sum(args %in% c("-i","-o","-x"))!=3) {
  cat("Usage: \n 
      -i <input fasta to be reordered>
      -o <output fasta>
      -x <fasta with desired sample order>\n")
}else{
  #alignment in
  seqfile<-args[grep("-i",args)+1]
  #output alignment
  outfile<-args[grep("-o",args)+1]
  #sequences to keep
  orderfile<-args[grep("-x",args)+1]
  
  #check dependency and load alignments
  if (!require(seqinr)) {install.packages("seqinr")}
  suppressMessages(suppressPackageStartupMessages(library(seqinr)))
  
  fas<-read.fasta(paste(seqfile))
  fas_ordered<-read.fasta(paste(orderfile))

  if(any(!names(fas_ordered) %in% names(fas))) stop("Some names specified are present in the file!")
  fas<-fas[names(fas_ordered)]

  write.fasta(fas,names=names(fas),file=paste(outfile))
  cat("Wrote output file to",outfile,"\n")
}