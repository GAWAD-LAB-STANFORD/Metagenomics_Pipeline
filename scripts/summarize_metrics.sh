#!/bin/bash
PIPELINE_STATUS=$1
PROJECT=$2
KRAKEN_DB_TYPES=$3
SCRIPT_DIR=$4
RUN_DIR=$5
SAMPLE_SHEET=$6

echo "### Summarizing metrics ### - START: $(date)" >> $PIPELINE_STATUS
SAMPLE_READ_COUNTS="${PROJECT}.sample_read_counts.tsv"
READ_COUNT_FILENAMES=( $(ls *.read_counts.tsv) )
head -n 1 ${READ_COUNT_FILENAMES[0]} > $SAMPLE_READ_COUNTS
for i in ${READ_COUNT_FILENAMES[@]}; do tail -n +2 $i; done >> $SAMPLE_READ_COUNTS
if [ ! -z $RUN_DIR ]; then
    DESIRED_CLUSTER_DENSITY=$(sed -n $(grep -n "Lane" $SAMPLE_SHEET | sed "s/:Lane.*//" | \
        awk '{print $1 + 1}')p $SAMPLE_SHEET | cut -d , -f $(grep "Lane" $SAMPLE_SHEET | \
        sed "s/,/\n/g" | nl | grep "Desired_Cluster_Density" | cut -f 1))
    INITAL_CONCENTRATION_COLUMN=$(grep "Initial_Concentration" $SAMPLE_SHEET | tr , "\n" | nl | grep "Initial_Concentration" | cut -f 1)
    LIBRARY_GROUP_COLUMN=$(grep "Library_Group" $SAMPLE_SHEET | tr , "\n" | nl | grep "Library_Group" | cut -f 1)
    if [ ! -z $INITAL_CONCENTRATION_COLUMN ] && [ ! -z $DESIRED_CLUSTER_DENSITY ]; then
        echo "### Calculating library concentration corrections ### - START: $(date)" >> $PIPELINE_STATUS
        cat $SAMPLE_READ_COUNTS > ${SAMPLE_READ_COUNTS}.temp
        tail -n +$(cat -n $SAMPLE_SHEET | grep "Initial_Concentration" | cut -f 1 | tr -d '[:blank:]') $SAMPLE_SHEET | \
            cut -d , -f $INITAL_CONCENTRATION_COLUMN | awk '{print tolower($0)}' | \
            paste ${SAMPLE_READ_COUNTS}.temp - > $SAMPLE_READ_COUNTS
        if [ ! -z $LIBRARY_GROUP_COLUMN ]; then
            cat $SAMPLE_READ_COUNTS > ${SAMPLE_READ_COUNTS}.temp
            tail -n +$(cat -n $SAMPLE_SHEET | grep "Library_Group" | cut -f 1 | tr -d '[:blank:]') $SAMPLE_SHEET | \
                cut -d , -f $LIBRARY_GROUP_COLUMN | awk '{print tolower($0)}' | \
                paste ${SAMPLE_READ_COUNTS}.temp - > $SAMPLE_READ_COUNTS
        fi
        rm ${SAMPLE_READ_COUNTS}.temp
        Rscript ${SCRIPT_DIR}/correct_library_concentrations.R \
            "${RUN_DIR}/RunCompletionStatus.xml" $DESIRED_CLUSTER_DENSITY $SAMPLE_READ_COUNTS $PROJECT
        echo "### Calculating library concentration corrections ### - END: $(date)" >> $PIPELINE_STATUS
    fi
fi

KRAKEN_DB_TYPE_ARRAY=( $(echo $KRAKEN_DB_TYPES | sed 's/-/ /g') )
for DB_TYPE in ${KRAKEN_DB_TYPE_ARRAY[@]}; do
    KRAKEN_REPORT_FILENAMES=( $(ls *_${DB_TYPE}_kraken_report.tsv) )
    echo -e "sample\tpercent_fragments_covered\tfragments_covered\tfragments_assigned\trank_code\ttaxid\tsciname" > \
        ${PROJECT}.${DB_TYPE}.kraken_reports.tsv
    for i in ${KRAKEN_REPORT_FILENAMES[@]}; do
        SAMPLE=$(echo $i | sed "s/_${DB_TYPE}_kraken_report.tsv//")
        cat $i | sed 's/^ \+/'${SAMPLE}'\t/' | awk '$4 >= 10.00' >> ${PROJECT}.${DB_TYPE}.kraken_reports.tsv
    done
    
    KRAKEN_TARGET_FILENAMES=( $(ls *.${DB_TYPE}_kraken_contig_read_targets.tsv) )
    echo -e "sample\tcontig\tcontig_reads" > ${PROJECT}.${DB_TYPE}.kraken_contig_read_targets.tsv
    cat ${KRAKEN_TARGET_FILENAMES[@]} >> ${PROJECT}.${DB_TYPE}.kraken_contig_read_targets.tsv
    
    rm ${KRAKEN_REPORT_FILENAMES[@]} ${KRAKEN_TARGET_FILENAMES[@]}
done
echo "Merged kraken reports and contig reads" >> $PIPELINE_STATUS

rm ${READ_COUNT_FILENAMES[@]}
echo "### Summarizing metrics ### - END: $(date)" >> $PIPELINE_STATUS