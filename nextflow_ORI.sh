
# reference files obtained from https://www.gencodegenes.org/mouse/
ref=~/annotation/gencode.vM35.primary_assembly.annotation.gtf
gen=~/annotation/GRCm39.primary_assembly.genome.fa
rsem-prepare-reference --gtf $ref \
    --star \
    --star-path ~/STAR-2.7.11a/source \
    $gen \
    ~/annotation/ref/mouse -p 16

cd ~/MF/data_output/nextflow
nextflow run nf-core/rnaseq \
    --input samplesheet_for_GEO.csv \
    --outdir .\
    --aligner star_rsem \
    --gencode \
    --rsem_index ~/annotation/ref/ \
    --fasta ~/annotation/GRCm39.primary_assembly.genome.fa \
    --gtf ~/annotation/gencode.vM35.primary_assembly.annotation.gtf \
    -profile singularity -r 3.14.0