#!/bin/bash
#
#SBATCH --job-name=2_blast_contigs
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=12:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
SCRIPT_COMMAND="$@"
while [ "$1" != "" ]; do
    case $1 in
        --scratch_dir )             shift
                                    SCRATCH_DIR=$1
                                    ;;
        --tools_dir )               shift
                                    TOOLS_DIR=$1
                                    ;;
        --blast_db_types_string )   shift
                                    BLAST_DB_TYPES_ARRAY=( $(echo $1 | sed 's/-/ /g') )
                                    ;;
        --ncbi_db_dir_prefix )      shift
                                    NCBI_DB_DIR_PREFIX=$1
                                    ;;
        --identify )                shift
                                    IDENTIFY=$1
                                    ;;
        --num_alignments )          shift
                                    NUM_ALIGNMENTS=$1
                                    ;;
        --long_contig_string )      shift
                                    LONG_CONTIG_ARRAY=( $(echo $1 | sed 's/:/ /g') )
                                    ;;
    esac
    shift
done

if [ -z $SCRATCH_DIR ] || [ -z $TOOLS_DIR ] || [ -z $BLAST_DB_TYPES_ARRAY ] || [ -z $NCBI_DB_DIR_PREFIX ] || \
    [ -z $IDENTIFY ] || [ -z $NUM_ALIGNMENTS ] || [ -z $LONG_QUERY_ARRAY ]; then
    echo "Variables not supplied correctly. Check script for intake parameters. All are required to be specified. Exiting with code 1"
    exit 1
fi

CONTIG=${LONG_CONTIG_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}
SAMPLE=$(echo $CONTIG | sed "s/${IDENTIFY}.//" | sed "s/.long_contigs.fasta//")
echo -e "START: $(date)\nMetagenomics Pipeline\nScript command: $SCRIPT_COMMAND\nContig: $CONTIG\nSample: $SAMPLE"
cd $SCRATCH_DIR

for DB_TYPE in ${BLAST_DB_TYPES_ARRAY[@]}; do
    echo "DB type: $DB_TYPE"
    export BLASTDB=${NCBI_DB_DIR_PREFIX}${DB_TYPE}
    ${TOOLS_DIR}/ncbi-blast-2.10.0+/bin/blastn \
        -db $DB_TYPE -num_alignments ${NUM_ALIGNMENTS} \
        -num_threads 4 -outfmt 15 -query $CONTIG -out ${IDENTIFY}.${SAMPLE}.blast_results_${DB_TYPE}.json
done
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"