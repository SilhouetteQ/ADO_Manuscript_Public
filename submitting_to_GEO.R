library(dplyr)
library(writexl)
#! raw file columns
sample1 <- read.csv("script/samplesheet1.csv")
sample2 <- read.csv("script/samplesheet2.csv")
sample2_sim <- sample2 %>%
    mutate(fastq_1 = gsub("./data/", "", fastq_1),
           fastq_2 = gsub("./data/", "", fastq_2))

rbind(sample1, sample2_sim) %>%
    write_xlsx("script/samplesheet_for_GEO.xlsx")

#! processed file columns
# perl -F'\t' -lane '
#   if($.==1){ 
#     # Find indices of columns NOT matching the pattern
#     @cols = grep { $F[$_] !~ /KO|m6|ME/ } 0..$#F 
#   } 
#   # Print only the kept columns
#   print join("\t", @F[@cols])
# ' rsem.merged.gene_counts.tsv > Batch2_rsem.merged.gene_counts.tsv

# perl -F'\t' -lane '
#   if($.==1){ 
#     # Find indices of columns NOT matching the pattern
#     @cols = grep { $F[$_] !~ /KO|m6|ME/ } 0..$#F 
#   } 
#   # Print only the kept columns
#   print join("\t", @F[@cols])
# ' rsem.merged.gene_tpm.tsv > Batch2_rsem.merged.gene_tpm.tsv