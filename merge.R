library("knitr")
library("ggplot2")
library("gridExtra")
library("dada2")
library("phyloseq")
library("DECIPHER")
library("ape")
library("phangorn")
library("ShortRead")



setwd("/mnt/scratch/adamssei/COLONIZATION_DYNAMICS/16S_Combined/RDSSS/")

seqtab_run1= readRDS("PRJEB46353.rds")
seqtab_run2= readRDS("PRJEB57580.rds")
seqtab_run3= readRDS("PRJEB6070.rds")
seqtab_run4= readRDS("PRJNA1028103.rds")
seqtab_run5= readRDS("PRJNA1228183.rds")
seqtab_run6= readRDS("PRJNA298957.rds")
seqtab_run7= readRDS("PRJNA325650.rds")
seqtab_run8= readRDS("PRJNA507548.rds")
seqtab_run9= readRDS("PRJNA534511_single_end.rds")
seqtab_run10= readRDS("PRJNA743150.rds")
seqtab_run11= readRDS("PRJNA899104.rds")
seqtab_run12= readRDS("PRJNA941834.rds")
seqtab_run13= readRDS("PRJNA995580.rds")








all_13_runs= mergeSequenceTables(seqtab_run1,seqtab_run2,seqtab_run3,seqtab_run4,seqtab_run5,seqtab_run6,seqtab_run7,seqtab_run8,seqtab_run9,seqtab_run10,seqtab_run11,seqtab_run12,seqtab_run13 )
dim(all_13_runs)
#remove chimeras

seqtab_all_13_run_NOC= removeBimeraDenovo(all_13_runs, method = "consensus", multithread= T)
dim(seqtab_all_13_run_NOC)

saveRDS(seqtab_all_13_run_NOC, "seqtab_all_13_run_NOC.rds")

seqtab_all_13_run_NOC= readRDS("seqtab_all_13_run_NOC.rds")


seqtab.nochim2 <- removeBimeraDenovo(seqtab_all_13_run_NOC, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim2)

saveRDS(seqtab.nochim2, "16S_Run.rds")
#save(out,dadaFs,dadaRs,errF,errR,mergers,derepFs,derepRs,seqtab, file="Multistate_First_Run_Study.RData")
#load("Selby_Calf_Study_Samples_Selby_Calf_Study.RData")

taxa <- assignTaxonomy(seqtab_all_13_run_NOC, "/mnt/scratch/adamssei/COLONIZATION_DYNAMICS/16SSilva_DB/silva_nr99_v138.1_wSpecies_train_set.fa.gz", multithread=TRUE)

save(seqtab_all_13_run_NOC,all_13_runs,taxa, file="Multistate_All_13_Run_seqtab.nonchim_taxa.RData")


dir.create("Analysis")

asv_seqs <- colnames(seqtab_all_13_run_NOC)
asv_headers <- vector(dim(seqtab_all_13_run_NOC)[2], mode="character")

for (i in 1:dim(seqtab_all_13_run_NOC)[2]) {
	                  asv_headers[i] <- paste(">ASV", i, sep="_")
}

 # making and writing out a fasta of our final ASV seqs:
asv_fasta <- c(rbind(asv_headers, asv_seqs))
write(asv_fasta, "Analysis/ASVs.fa")

 # count table:
asv_tab <- t(seqtab_all_13_run_NOC)
row.names(asv_tab) <- sub(">", "", asv_headers)
write.table(asv_tab, "Analysis/ASVs_counts.txt", sep="\t", quote=F)

 # tax table:
asv_tax <- taxa
row.names(asv_tax) <- sub(">", "", asv_headers)
write.table(asv_tax, "Analysis/ASVs_taxonomy.txt", sep="\t", quote=F)
write.table(taxa, "Analysis/taxonomy.txt", sep="\t", quote=F)
