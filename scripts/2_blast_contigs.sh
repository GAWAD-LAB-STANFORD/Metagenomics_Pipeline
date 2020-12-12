#!/bin/bash
#
#SBATCH --job-name=2_blast_contigs
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=12:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
RESULTS_DIR=$1
TOOLS_DIR=$2
BLAST_DB_TYPES_ARRAY=( $(echo $3 | sed 's/-/ /g') )
NCBI_DB_DIR_PREFIX=$4
IDENTIFY=$5
NUM_ALIGNMENTS=$6
PERC_IDENTITY=$7
LONG_CONTIG_ARRAY=( $(echo $8 | sed 's/:/ /g') )
CONTIG=${LONG_CONTIG_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}
SAMPLE=$(echo $CONTIG | sed "s/${IDENTIFY}.//" | sed "s/.long_contigs.fasta//")

echo -e "START: $(date)\nMetagenomics pipeline\nResults dir: $RESULTS_DIR\nSlurm ID: $SLURM_ARRAY_TASK_ID\nContig: $CONTIG\nSample: $SAMPLE"
cd $RESULTS_DIR

for DB_TYPE in ${BLAST_DB_TYPES_ARRAY[@]}; do
    echo "DB type: $DB_TYPE"
    export BLASTDB=${NCBI_DB_DIR_PREFIX}${DB_TYPE}
    ${TOOLS_DIR}/ncbi-blast-2.10.0+/bin/blastn \
        -db $DB_TYPE -num_alignments ${NUM_ALIGNMENTS} -perc_identity ${PERC_IDENTITY} \
        -num_threads 4 -outfmt 15 -query $CONTIG -out ${IDENTIFY}.${SAMPLE}.blast_results_${DB_TYPE}.json
done
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"