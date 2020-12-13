import pandas as pd
import glob
import sys


sample = sys.argv[1]
kraken_db = sys.argv[2]


kraken_db_files = glob.glob("{}.*_{}_kraken_contig_read_targets.tsv".format(sample, kraken_db))
contig_reads_list = []
for kraken_db_file in kraken_db_files:
    species_df = pd.read_csv(kraken_db_file, sep="\t")
    species_df = species_df.dropna()
    print(species_df['contig'].unique())
    for contig in species_df['contig'].unique():
        contig_df = species_df[species_df['contig'] == contig]
        contig_reads_list.append([sample, contig, len(contig_df)])
contig_reads_df = pd.DataFrame(contig_reads_list, columns=['sample', 'contig', 'contig_reads'])
contig_reads_df.to_csv("{}.{}_kraken_contig_read_targets.tsv".format(sample, kraken_db), header = False, index = False, sep="\t")