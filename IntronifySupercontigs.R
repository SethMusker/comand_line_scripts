myhelp<-"Usage:
      ***Required***
      -i <input supercontigs> 
      -o <output file> 
      -d <path to gff directory (no trailing '/')>
      -b <pattern of the gff file name BEFORE the sample name>
      -a <pattern of the gff file name AFTER  the sample name>\n
      ***Optional***
      --introns_only <Flag: Only return introns (ignore flanking regions)>\n"
arguments = commandArgs(trailingOnly=TRUE)
# print(arguments)
if(any(grepl("-h",arguments) | grepl("--help",arguments))) {
  cat(myhelp)
  q()
}
# test if there are enough correct arguments: if not, return an error
if (!all(c("-i","-o","-d","-a") %in% arguments)) {
  stop("Some arguments are missing. Run Rscript IntronifySupercontigs.R -h to see usage." , call.=FALSE)
} 

suppressMessages(suppressPackageStartupMessages(library(seqinr)))
suppressMessages(suppressPackageStartupMessages(library(ape)))

exciseExons<-function(supercontigs_file,gff_dir,pattern_before="",pattern_after){
  supercontigs<-read.fasta(supercontigs_file)
  introns_and_flanks<-list()
  for(i in names(supercontigs)){
    # cat("Reading GFF file ",paste0(gff_dir,"/",pattern_before,i,pattern_after),"\n")
    gff_fname<-paste0(gff_dir,"/",pattern_before,i,pattern_after)
    if(file.exists(gff_fname)){
      gff<-read.gff(gff_fname)
      exons_start_end<-gff[gff$type=="exon",c("start","end")]
      exons_vec<-Reduce(c,apply(exons_start_end,1,function(x)x[1]:x[2]))
      introns_and_flanks[[i]]<-supercontigs[[i]][-c(exons_vec)]
    }
  }
  return(introns_and_flanks)
}

getIntrons<-function(supercontigs_file,gff_dir,pattern_before,pattern_after){
  supercontigs<-read.fasta(supercontigs_file)
  introns<-list()
  for(i in names(supercontigs)){
    # cat("Reading GFF file ",paste0(gff_dir,"/",pattern_before,i,pattern_after),"\n")
    gff_fname<-paste0(gff_dir,"/",pattern_before,i,pattern_after)
    if(file.exists(gff_fname)){
      gff<-read.gff(gff_fname)
      introns_start_end<-gff[gff$type=="intron",c("start","end")]
      introns_vec<-Reduce(c,apply(introns_start_end,1,function(x)x[1]:x[2]))
      introns[[i]]<-supercontigs[[i]][c(introns_vec)]
    }
  }
  return(introns)
}


#alignment in
seqfile<-arguments[which(arguments=="-i")+1]
#output alignment
outfile<-arguments[which(arguments=="-o")+1]
#gff dir
gff_dir<-arguments[which(arguments=="-d")+1]
#pattern after
pattern_after<-arguments[which(arguments=="-a")+1]
# pattern before
if("-b" %in% arguments){
  pattern_before<-arguments[which(arguments=="-b")+1]
}else{
  pattern_before<-""
}

if("--introns_only" %in% arguments){
  cat("Only getting introns (ignoring flanking regions)\n")
  out<-getIntrons(supercontigs_file = seqfile,
                  gff_dir = gff_dir,
                  pattern_before = pattern_before,
                  pattern_after = pattern_after)
}else{
  out<-exciseExons(supercontigs_file = seqfile,
                  gff_dir = gff_dir,
                  pattern_before = pattern_before,
                  pattern_after = pattern_after)
}

write.fasta(out,names(out),outfile)


## Testing ##

# setwd("C:/Users/Seth/Google Drive/Vincetoxicum_2022")
# 
# V9_VV00G03130_gff<-read.gff("intronerate_gffs/V9.VV00G03130.intronerate.gff")
# exons_start_end<-V9_VV00G03130_gff[V9_VV00G03130_gff$type=="exon",c("start","end")]
# exons_vec<-Reduce(c,apply(exons_start_end,1,function(x)x[1]:x[2]))
# 
# VV00G03130_supercontigs<-read.fasta("assemblies/supercontigs/VV00G03130.fasta")
# names(VV00G03130_supercontigs)
# str(VV00G03130_supercontigs)
# VV00G03130_supercontigs$V9
# 
# VV00G03130_supercontigs$V9[-c(exons_vec)]|>length()
# VV00G03130_supercontigs$V9[exons_vec]|>length()
# test<-exciseExons("assemblies/supercontigs/VV00G01900_first3Seqs.fasta",
#                   gff_dir = "intronerate_gffs",
#                   pattern_before = "",
#                   pattern_after = ".VV00G01900.intronerate.gff")
# write.fasta(test,names(test),"VV00G01900_first3Seqs_introns_and_flanks.fasta")
# (as.DNAbin(test))
# library(DECIPHER)
# library(Biostrings)
# test_al<-DECIPHER::AlignSeqs(readDNAStringSet("VV00G01900_first3Seqs_introns_and_flanks.fasta"))
# BrowseSeqs(test_al)
# 
# test<-getIntrons("assemblies/supercontigs/VV00G01900_first3Seqs.fasta",
#                   gff_dir = "intronerate_gffs",
#                   pattern_before = "",
#                   pattern_after = ".VV00G01900.intronerate.gff")
# write.fasta(test,names(test),"VV00G01900_first3Seqs_introns.fasta")
# (as.DNAbin(test))
# 
# test_al<-DECIPHER::AlignSeqs(readDNAStringSet("VV00G01900_first3Seqs_introns.fasta"))
# BrowseSeqs(test_al)




