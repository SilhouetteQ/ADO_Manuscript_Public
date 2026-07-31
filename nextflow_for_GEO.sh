# reference files obtained from https://www.gencodegenes.org/mouse/
ref=~/annotation/gencode.vM35.primary_assembly.annotation.gtf
gen=~/annotation/GRCm39.primary_assembly.genome.fa
rsem-prepare-reference --gtf $ref \
    --star \
    --star-path ~/STAR-2.7.11a/source \
    $gen \
    ~/annotation/ref/mouse -p 16

#! preprocessing batch 1 data
nextflow run nf-core/rnaseq \
    --input samplesheet1.csv \
    --outdir ./data_output \
    --aligner star_rsem \
    --gencode \
    --rsem_index ~/annotation/ref/ \
    --fasta $gen \
    --gtf $ref \
    -profile singularity -r 3.14.0

#! preprocessing batch 2 data
nextflow run nf-core/rnaseq \
    --input samplesheet2.csv \
    --outdir ./data_output \
    --aligner star_rsem \
    --gencode \
    --rsem_index ~/annotation/ref/ \
    --fasta $gen \
    --gtf $ref \
    -profile singularity -r 3.14.0 


