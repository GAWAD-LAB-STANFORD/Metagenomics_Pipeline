import pandas as pd
import glob
import sys


project = sys.argv[1]
kraken_db = sys.argv[2]


kraken_db_files = glob.glob("*{}_kraken_contig_read_targets.tsv".format(kraken_db))
contig_reads_list = []
for kraken_db_file in kraken_db_files:
    sample = kraken_db_file.split(".")[0]
    sample_df = pd.read_csv(kraken_db_file, sep="\t")
    sample_df = sample_df.dropna()
    print(sample_df['contig'].unique())
    for contig in sample_df['contig'].unique():
        contig_df = sample_df[sample_df['contig'] == contig]
        contig_reads_list.append([sample, contig, len(contig_df)])
contig_reads_df = pd.DataFrame(contig_reads_list, columns=['sample', 'contig', 'contig_reads'])
contig_reads_df.to_csv("{}.{}.kraken_contig_read_targets.tsv".format(project, kraken_db), header = True, index = False, sep="\t")