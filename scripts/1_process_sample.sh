#!/bin/bash
#
#SBATCH --job-name=1_process_sample
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=2-00:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
SCRIPT_COMMAND="$@"
while [ "$1" != "" ]; do
    case $1 in
        --fastq_dir )               shift
                                    FASTQ_DIR=$1
                                    ;;
        --scratch_dir )             shift
                                    SCRATCH_DIR=$1
                                    ;;
        --R1_suffix )               shift
                                    R1_SUFFIX=$1
                                    ;;
        --R2_suffix )               shift
                                    R2_SUFFIX=$1
                                    ;;
        --skip_trimmomatic )        shift
                                    SKIP_TRIMMOMATIC=$1
                                    ;;
        --rna )                     shift
                                    RNA=$1
                                    ;;
        --ref_fasta_string )        shift
                                    REF_FASTA_ARRAY=( $(echo $1 | sed 's/:/ /g') )
                                    ;;
        --ref_name_string )         shift
                                    REF_NAME_ARRAY=( $(echo $1 | sed 's/:/ /g') )
                                    ;;
        --kraken_db_types_string )  shift
                                    KRAKEN_DB_TYPES_ARRAY=( $(echo $1 | sed 's/-/ /g') )
                                    ;;
        --kraken_db_dir_prefix )    shift
                                    KRAKEN_DB_DIR_PREFIX=$1
                                    ;;
        --tools_dir )               shift
                                    TOOLS_DIR=$1
                                    ;;
        --sample_string )           shift
                                    SAMPLE_ARRAY=( $(echo $1 | sed 's/:/ /g') )
                                    ;;
    esac
    shift
done

if [ -z $FASTQ_DIR ] || [ -z $SCRATCH_DIR ] || [ -z $R1_SUFFIX ] || [ -z $R2_SUFFIX ] || \
    [ -z $SKIP_TRIMMOMATIC ] || [ -z $RNA ] || [ -z $REF_FASTA_ARRAY ] || [ -z $REF_NAME_ARRAY ] || \
    [ -z $KRAKEN_DB_TYPES_ARRAY ] || [ -z $KRAKEN_DB_DIR_PREFIX ] || [ -z $TOOLS_DIR ] || [ -z $SAMPLE_ARRAY ]; then
    echo "Variables not supplied correctly. Check script for intake parameters. All are required to be specified. Exiting with code 1"
    exit 1
fi

SAMPLE=${SAMPLE_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}
echo -e "START: $(date)\nMetagenomics Pipeline\nScript command: $SCRIPT_COMMAND\nSample: $SAMPLE"
cd $SCRATCH_DIR

ml java/11.0.11 perl python/3.6.1 py-pandas/0.23.0_py36
ml biology bwa samtools gatk

R1_FASTQ=${FASTQ_DIR}/${SAMPLE}${R1_SUFFIX}
R2_FASTQ=${FASTQ_DIR}/${SAMPLE}${R2_SUFFIX}
export PATH=${TOOLS_DIR}/kraken2-2.0.8-beta:$PATH

if [ $SKIP_TRIMMOMATIC -eq 0 ]; then
    UNTRIMMED_R1_FASTQ=$R1_FASTQ
    UNTRIMMED_R2_FASTQ=$R2_FASTQ
    R1_FASTQ=$(echo ${SAMPLE}${R1_SUFFIX} | sed "s/_R1/_R1_trimmed/")
    R2_FASTQ=$(echo ${SAMPLE}${R2_SUFFIX} | sed "s/_R2/_R2_trimmed/")
    UNPAIRED_R1_FASTQ=$(echo ${SAMPLE}${R1_SUFFIX} | sed "s/_R1_/_R1_trimmed_unpaired_/")
    UNPAIRED_R2_FASTQ=$(echo ${SAMPLE}${R2_SUFFIX} | sed "s/_R2_/_R2_trimmed_unpaired_/")
    
    echo "### Trimming fastqs ### - START: $(date)"
    java -jar ${TOOLS_DIR}/Trimmomatic-0.35/trimmomatic-0.35.jar PE -phred33 -trimlog \
        ${SAMPLE}_trimmomatic_log.txt ${UNTRIMMED_R1_FASTQ} ${UNTRIMMED_R2_FASTQ} \
        ${R1_FASTQ} ${UNPAIRED_R1_FASTQ} \
        ${R2_FASTQ} ${UNPAIRED_R2_FASTQ} \
        ILLUMINACLIP:${TOOLS_DIR}/Trimmomatic-0.35/adapters/TruSeq3-PE-2.fa:2:30:10:2:keepBothReads \
        LEADING:3 TRAILING:3 MINLEN:36
    echo "### Trimming fastqs ### - END: $(date)"
fi

echo "### Counting fastq read counts ### - START: $(date)"
READ_COUNT=$(echo $(zcat $R1_FASTQ | wc -l ) \
    $(zcat $R2_FASTQ | wc -l) | awk '{ print ($1 + $2) / 4 }' )
echo -e "sample\tread_count" > ${SAMPLE}.read_counts.tsv
echo -e "$SAMPLE\t$READ_COUNT" >> ${SAMPLE}.read_counts.tsv
echo "### Counting fastq read counts ### - END: $(date)"

PREV_R1_FASTQ=$R1_FASTQ
PREV_R2_FASTQ=$R2_FASTQ
for ((REF_INDEX = 0 ; REF_INDEX < ${#REF_FASTA_ARRAY[@]} ; REF_INDEX++)); do
    REF_FASTA=${REF_FASTA_ARRAY[$REF_INDEX]}
    REF_NAME=${REF_NAME_ARRAY[$REF_INDEX]}

    if [ $RNA -eq 1 ]; then
        echo "### Aligning RNA fastqs to $REF_NAME ### - START: $(date)"
        UNZIPPED_R1_FASTQ=$(basename $PREV_R1_FASTQ | sed "s/.gz//")
        UNZIPPED_R2_FASTQ=$(basename $PREV_R1_FASTQ | sed "s/.gz//")
        zcat $PREV_R1_FASTQ > $UNZIPPED_R1_FASTQ
        zcat $PREV_R1_FASTQ > $UNZIPPED_R2_FASTQ
        STAR --genomeDir \
            /oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/hg38_STAR_index/ \
            --readFilesIn $UNZIPPED_R1_FASTQ $UNZIPPED_R2_FASTQ \
            --runThreadN 2 \
            --outFileNamePrefix $SAMPLE \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMunmapped Within \
            --outSAMattributes Standard
        rm $UNZIPPED_R1_FASTQ $UNZIPPED_R2_FASTQ
        mv ${SAMPLE}Aligned.sortedByCoord.out.bam ${SAMPLE}_${REF_NAME}_aligned.bam
        samtools index ${SAMPLE}_${REF_NAME}_aligned.bam
        echo "### Aligning RNA fastqs to $REF_NAME ### - END: $(date)"
    else
        echo "### Aligning DNA fastqs to $REF_NAME ### - START: $(date)"
        echo -e "Ref fasta: $REF_FASTA\nR1 fastq: $PREV_R1_FASTQ\nR2 fastq: $PREV_R2_FASTQ"
        bwa aln -t 2 $REF_FASTA $PREV_R1_FASTQ > ${SAMPLE}_${REF_NAME}_R1.sai
        bwa aln -t 2 $REF_FASTA $PREV_R2_FASTQ > ${SAMPLE}_${REF_NAME}_R2.sai
        bwa sampe -a 700 $REF_FASTA ${SAMPLE}_${REF_NAME}_R1.sai ${SAMPLE}_${REF_NAME}_R2.sai \
            $PREV_R1_FASTQ $PREV_R2_FASTQ | samtools view -b - | samtools sort -o ${SAMPLE}_${REF_NAME}_aligned.bam -
        samtools index ${SAMPLE}_${REF_NAME}_aligned.bam
        rm ${SAMPLE}_${REF_NAME}_R1.sai ${SAMPLE}_${REF_NAME}_R2.sai
        echo "### Aligning DNA fastqs to $REF_NAME ### - END: $(date)"
    fi
    
    echo "### Collecting $REF_NAME alignment metrics ### - START: $(date)"
    gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx64g" CollectAlignmentSummaryMetrics \
        -R $REF_FASTA -I ${SAMPLE}_${REF_NAME}_aligned.bam -O ${SAMPLE}_${REF_NAME}_alignment_metrics.tsv
    echo "### Collecting $REF_NAME alignment metrics ### - END: $(date)"
    
    echo "### Filtering unaligned reads from $REF_NAME into a new BAM ### - START: $(date)"
    samtools view -b -f 4 ${SAMPLE}_${REF_NAME}_aligned.bam > ${SAMPLE}_no_${REF_NAME}.bam
    echo "### Filtering unaligned reads from $REF_NAME into a new BAM ### - END: $(date)"
    
    echo "### Converting unaligned reads from $REF_NAME from BAM to fastq ### - START: $(date)"
    gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx64g" SamToFastq -I ${SAMPLE}_no_${REF_NAME}.bam \
        -F ${SAMPLE}_no_${REF_NAME}${R1_SUFFIX} -F2 ${SAMPLE}_no_${REF_NAME}${R2_SUFFIX} --VALIDATION_STRINGENCY SILENT
    echo "### Converting unaligned reads from $REF_NAME from BAM to fastq ### - START: $(date)"
    
    PREV_R1_FASTQ=${SAMPLE}_no_${REF_NAME}${R1_SUFFIX}
    PREV_R2_FASTQ=${SAMPLE}_no_${REF_NAME}${R2_SUFFIX}
    rm ${SAMPLE}_${REF_NAME}_aligned.bam ${SAMPLE}_${REF_NAME}_aligned.bam.bai
done

for ((REF_INDEX = 0 ; REF_INDEX < ${#REF_FASTA_ARRAY[@]} ; REF_INDEX++)); do
    REF_FASTA=${REF_FASTA_ARRAY[$REF_INDEX]}
    REF_NAME=${REF_NAME_ARRAY[$REF_INDEX]}
    
    NEXT_INDEX=$((REF_INDEX+1))
    if [ $NEXT_INDEX -eq ${#REF_FASTA_ARRAY[@]} ]; then
        cp ${SAMPLE}_no_${REF_NAME}${R1_SUFFIX} ${SAMPLE}_ref_filtered${R1_SUFFIX}
        cp ${SAMPLE}_no_${REF_NAME}${R2_SUFFIX} ${SAMPLE}_ref_filtered${R2_SUFFIX}
        cp ${SAMPLE}_no_${REF_NAME}.bam ${SAMPLE}_ref_filtered.bam
        cp ${SAMPLE}_no_${REF_NAME}.bam.bai ${SAMPLE}_ref_filtered.bam.bai
    else
        rm ${SAMPLE}_no_${REF_NAME}${R1_SUFFIX} ${SAMPLE}_no_${REF_NAME}${R2_SUFFIX}
        rm ${SAMPLE}_no_${REF_NAME}.bam ${SAMPLE}_no_${REF_NAME}.bam.bai
    fi
done

echo "### Marking low complexity regions in contigs ### - START: $(date)"
${TOOLS_DIR}/ncbi-blast-2.10.0+/bin/dustmasker -in ${SAMPLE}_ref_filtered_contigs.fasta -outfmt fasta -out ${SAMPLE}_contigs_high_complexity.fasta
echo "### Marking low complexity regions in contigs ### - END: $(date)"

samtools view ${SAMPLE}_ref_filtered.bam > ${SAMPLE}_ref_filtered.sam
samtools view ${SAMPLE}_no_rhesus.bam > ${SAMPLE}_ref_filtered.sam
for DB_TYPE in ${KRAKEN_DB_TYPES_ARRAY[@]}; do
    echo "### Identifying matches between unaligned reads and kraken2 $DB_TYPE database ### - START: $(date)"
    kraken2 --db ${KRAKEN_DB_DIR_PREFIX}${DB_TYPE} --threads 4 --output ${SAMPLE}_${DB_TYPE}_kraken_vs_ref_filtered.tsv --paired --gzip-compressed \
        --report ${SAMPLE}_${DB_TYPE}_kraken_report.tsv ${SAMPLE}_ref_filtered${R1_SUFFIX} ${SAMPLE}_ref_filtered${R2_SUFFIX}
    echo "### Identifying matches between unaligned reads and kraken2 $DB_TYPE database ### - END: $(date)"
    
    echo "### Filtering out species from kraken2 $DB_TYPE results ### - START: $(date)"
    cat ${SAMPLE}_${DB_TYPE}_kraken_report.tsv | awk '{ if ($3 >= 10.00 && ($4 == "S" || $4 == "S1")) { print } }' | \
        tr -s '  ' ' ' | sed 's/^[ ]*//' > ${SAMPLE}_${DB_TYPE}_kraken_species.tsv
    echo "### Filtering out species from kraken2 $DB_TYPE results ### - END: $(date)"
    
    echo "### Building species contigs from $DB_TYPE results ### - START: $(date)"
    SPECIES_COUNT=$(cat ${SAMPLE}_${DB_TYPE}_kraken_species.tsv | wc -l)
    for ((SPECIES_NUM = 1 ; SPECIES_NUM <= $SPECIES_COUNT ; SPECIES_NUM++)); do
        SPECIES_ID=$(sed "${SPECIES_NUM}q;d" ${SAMPLE}_${DB_TYPE}_kraken_species.tsv | cut -f 5)
        SPECIES=$(sed "${SPECIES_NUM}q;d" ${SAMPLE}_${DB_TYPE}_kraken_species.tsv | cut -f 6 | sed "s/^[ ]*//")
        echo -e "Species number $SPECIES_NUM\nSpecies ID $SPECIES_ID"
        grep $SPECIES_ID ${SAMPLE}_${DB_TYPE}_kraken_vs_ref_filtered.tsv | cut -f 2 > ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}_read_headers.tsv
        echo "Species read headers filtered"
        
        grep -wFf ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}_read_headers.tsv ${SAMPLE}_ref_filtered.sam > ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}.sam
        echo "Species reads filtered"
        
        gatk --java-options "-XX:+UseParallelGC -XX:ParallelGCThreads=4 -Xmx64g" SamToFastq \
            -I ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}.sam --VALIDATION_STRINGENCY SILENT \
            -F ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R1_SUFFIX} -F2 ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R2_SUFFIX}
        echo "Species converted from reads to fastqs"
        
        mkdir contigs_${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}
        python3 /oak/stanford/groups/cgawad/Sequencing_Analysis_Tools/SPAdes-3.14.0-Linux/bin/spades.py \
            -t 4 -m 64 -1 ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R1_SUFFIX} -2 ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R2_SUFFIX} \
            -o contigs_${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}
        mv contigs_${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}/contigs.fasta temp_${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contigs.fasta
        echo "Species contigs built"
        
        bwa index temp_${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contigs.fasta
        bwa mem -M temp_${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contigs.fasta \
            ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R1_SUFFIX} ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R2_SUFFIX} | \
            samtools view -b - | samtools sort -o ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contig_aligned.bam -
        echo "Aligned reads to contigs"
        
        samtools view ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contig_aligned.bam | cut -f 3 | \
            grep "NODE" > ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_temp_contig_read_targets.txt
        echo -e "sample\tcontig" > ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contig_read_targets.tsv
        printf "${SAMPLE}\n%0.s" $(seq $(cat ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_temp_contig_read_targets.txt | wc -l)) | \
            paste - ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_temp_contig_read_targets.txt \
            >> ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contig_read_targets.tsv
        echo "Matched reads to contigs"
        
        cat temp_${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contigs.fasta | \
            sed "s/>/>${SAMPLE}.${SPECIES_ID}.${SPECIES}.${DB_TYPE}./" > ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contigs.fasta
        echo "Contigs renamed"
        
        rm ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}_read_headers.tsv
        rm ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}.sam
        rm ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R1_SUFFIX} ${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}${R2_SUFFIX}
        rm -r contigs_${SAMPLE}_${DB_TYPE}_kraken_${SPECIES_ID}
        rm temp_${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contigs.fasta*
        rm ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contig_aligned.bam
        rm ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_contig_aligned.bam.bai
        rm ${SAMPLE}.${SPECIES_ID}_${DB_TYPE}_kraken_temp_contig_read_targets.txt
    done
    echo "### Building species contigs from $DB_TYPE results ### - END: $(date)"
    
    echo "### Consolidating final species files for $DB_TYPE results ### - START: $(date)"
    CONTIG_FILENAMES=( $(ls ${SAMPLE}.*_${DB_TYPE}_kraken_contigs.fasta) )
    echo "${#CONTIG_FILENAMES[@]} species files consolidated"
    cat ${CONTIG_FILENAMES[@]} > ${SAMPLE}.${DB_TYPE}_kraken_contigs.fasta
    
    READ_TARGET_FILENAMES=( $(ls ${SAMPLE}.*_${DB_TYPE}_kraken_contig_read_targets.tsv) )
    python3 ${SCRIPT_DIR}/summarize_contig_read_targets.py $SAMPLE $DB_TYPE
    
    rm ${CONTIG_FILENAMES[@]} ${READ_TARGET_FILENAMES[@]}
    rm ${SAMPLE}_${DB_TYPE}_kraken_species.tsv
    rm ${SAMPLE}_${DB_TYPE}_kraken_vs_ref_filtered.tsv
    echo "### Consolidating final species files for $DB_TYPE results ### - END: $(date)"
done

if [ ! -f ${SAMPLE}_${KRAKEN_DB_TYPES_ARRAY[0]}_kraken_report.tsv ]; then
    echo "Final file ${SAMPLE}_${KRAKEN_DB_TYPES_ARRAY[0]}_kraken_report.tsv not found. Exiting with code 1"
    exit 1
fi
if [ $SKIP_TRIMMOMATIC -eq 0 ]; then
    rm ${SAMPLE}_trimmomatic_log.txt
    rm $R1_FASTQ $R2_FASTQ
    rm $UNPAIRED_R1_FASTQ $UNPAIRED_R2_FASTQ
fi
rm ${SAMPLE}_ref_filtered${R1_SUFFIX} ${SAMPLE}_ref_filtered${R2_SUFFIX}
rm ${SAMPLE}_ref_filtered.bam ${SAMPLE}_ref_filtered.bam.bai
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"
