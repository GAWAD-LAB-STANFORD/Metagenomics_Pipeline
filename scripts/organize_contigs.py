from Bio.Alphabet import SingleLetterAlphabet
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import SeqIO
import glob
import sys
import os
import re


identify = sys.argv[1]
kraken_db_types = sys.argv[2].split("-")
contig_file_suffix = sys.argv[3]
record_length_minimum = int(sys.argv[4])
pipeline_status_filename = sys.argv[5]


pipeline_status_output = "Finding contigs of at least {} bases long\n".format(record_length_minimum)
contigs = glob.glob("*{}".format(contig_file_suffix))
samples = []
for contig in contigs:
    sample = contig.split(".")[0]
    if sample not in samples:
        samples.append(sample)
    
    
for sample in samples:
    long_contigs = []
    long_contig_count = 0
    total_contig_count = 0
    pipeline_status_output += "{} sample\n".format(sample)
    for db_type in kraken_db_types:
        long_contig_db_count = 0
        contigs = list(SeqIO.parse("{}.{}{}".format(sample, db_type, contig_file_suffix), "fasta"))
        for contig in contigs:
            if len(contig) >= record_length_minimum:
                long_contig_db_count += 1
                long_contigs.append(contig)
        pipeline_status_output += "\t{} long records found from {} records of kraken db type {}\n".format(long_contig_db_count, len(contigs), db_type)
        long_contig_count += long_contig_db_count
        total_contig_count += len(contigs)
    pipeline_status_output += "\t{} total long records found from {} total records\n".format(long_contig_count, total_contig_count)
    if len(long_contigs) > 0:
        SeqIO.write(long_contigs, "{}.{}.long_contigs.fasta".format(identify, sample), "fasta")
    

file1 = open(pipeline_status_filename, "a")
file1.write(pipeline_status_output) 
file1.close()