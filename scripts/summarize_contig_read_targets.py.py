import pandas as pd
import sys


project = sys.argv[1]
kraken_db_types = sys.argv[2].split("-")


for kraken_db in kraken_db_types:
    kraken_db_files = glob.glob("*{}_kraken_contig_read_targets.tsv".format(kraken_db))
    contig_reads_list = []
    for kraken_db_file in kraken_db_files:
        sample_df = pd.read_csv(kraken_db_file, sep="\t")
        for contig in sample_df['contig'].unique():
            contig_df = sample_df[sample_df['contig'] == contig]
            summed_read_targets_list.append([sample, contig, len(contig_df)])
    contig_reads_df = pd.DataFrame(kraken_species_list, columns=['sample', 'contig', 'contig_reads'])
    contig_reads_df.to_csv("{}.{}.kraken_contig_read_targets.tsv".format(project, db_type), header = True, index = False, sep="\t")