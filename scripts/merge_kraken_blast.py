import pandas as pd
import json
import glob
import sys


project = sys.argv[1]
identify = sys.argv[2]
db_type = sys.argv[3]
blast_results_suffix = sys.argv[4]
kraken_db_types = sys.argv[5].split("-")
contig_align_minimum = int(sys.argv[6])
pipeline_status_filename = sys.argv[7]
blastn_jsons = glob.glob("{}.*{}".format(identify, blast_results_suffix))
pipeline_status_output = "{} blast json result files found with pattern {}.*{}\n".format(len(blastn_jsons), identify, blast_results_suffix)
blast_hits_list = []


# Convert the BLAST JSON files into a python list
for blastn_json in blastn_jsons:
    json_file = open(blastn_json, "r")
    blastn_dict = json.load(json_file)
    json_file.close()
    for blast_result in blastn_dict['BlastOutput2']:
        contig_name_list = blast_result['report']['results']['search']['query_title'].split(".")
        sample = contig_name_list[0]
        kraken_species_id = contig_name_list[1]
        kraken_species = contig_name_list[2]
        kraken_db = contig_name_list[3]
        query_contig_name = ".".join(contig_name_list[4:])
        query_contig_length = blast_result['report']['results']['search']['query_len']
        hits = blast_result['report']['results']['search']['hits']
        if len(hits) > 0:
            for hit_count in range(len(hits)):
                hit =  hits[hit_count]
                if db_type == "plasmid":
                    new_addition = [sample, kraken_species_id, kraken_species, kraken_db, 
                                    hit_count + 1, query_contig_name, query_contig_length, 
                                    hit['description'][0]['title'], hit['description'][0]['accession'], 
                                    hit['hsps'][0]['align_len'], hit['len'],
                                    (hit['hsps'][0]['align_len']/query_contig_length)*100]
                elif db_type == "viral":
                    new_addition = [sample, kraken_species_id, kraken_species, kraken_db,
                                    hit_count + 1, query_contig_name, query_contig_length, 
                                    hit['description'][0]['title'], hit['description'][0]['accession'], 
                                    hit['hsps'][0]['align_len'], hit['len'],
                                    (hit['hsps'][0]['align_len']/query_contig_length)*100]
                else:
                    new_addition = [sample, kraken_species_id, kraken_species, kraken_db,
                                    hit_count + 1, query_contig_name, query_contig_length, 
                                    hit['description'][0]['sciname'], hit['description'][0]['sciname'].split(" ")[0],
                                    hit['description'][0]['taxid'],
                                    hit['description'][0]['accession'], hit['hsps'][0]['align_len'], hit['len'],
                                    (hit['hsps'][0]['align_len']/query_contig_length)*100]
                if '' not in new_addition:
                    blast_hits_list.append(new_addition)


if len(blast_hits_list) > 0:
    # Convert the BLAST python list to python pandas dataframe 
    if db_type == "plasmid":
        blast_results_df = pd.DataFrame(blast_hits_list, 
                                    columns=['sample', 'kraken_species_id', 'kraken_species', 'kraken_db', 
                                    'hit_rank', 'contig', 'contig_length', 'blast_plasmid', 'accession', 
                                    'top_hsp_align_len', 'reference_len', 'percent_aligned'])
    elif db_type == "viral":
        blast_results_df = pd.DataFrame(blast_hits_list, 
                                    columns=['sample', 'kraken_species_id', 'kraken_species', 'kraken_db', 
                                    'hit_rank', 'contig', 'contig_length', 'blast_virus', 'accession', 
                                    'top_hsp_align_len', 'reference_len', 'percent_aligned'])
    else:
        blast_results_df = pd.DataFrame(blast_hits_list, 
                                        columns=['sample', 'kraken_species_id', 'kraken_species', 'kraken_db',
                                        'hit_rank', 'contig', 'contig_length', 'blast_species', 'blast_genus',
                                        'hit_taxid', 'accession', 
                                        'top_hsp_align_len', 'reference_len', 'percent_aligned'])
    blast_results_df = blast_results_df[blast_results_df['percent_aligned'] >= contig_align_minimum]
    
    
    columns = ['sample', 'kraken_percent_fragments_covered', 
            'kraken_fragments_covered', 'kraken_fragments_assigned', 'kraken_species_id', 'kraken_species', 
            'kraken_domain', 'kraken_kingdom', 'kraken_phylum', 'kraken_class', 
            'kraken_order', 'kraken_family', 'kraken_genus', 'kraken_kraken_db']
    kraken_species_df = pd.DataFrame(columns=columns)
    contig_reads_df = pd.DataFrame(columns=['sample', 'contig', 'contig_reads'])
    # For each kraken database type, perform the following steps
    for kraken_db in kraken_db_types:
        # Load in reads per contig data
        new_contig_reads_df = pd.read_csv("{}.{}.kraken_contig_read_targets.tsv".format(project, kraken_db), sep="\t", error_bad_lines=False)
        contig_reads_df = contig_reads_df.append(new_contig_reads_df, ignore_index=True)
        
        
        # Determine taxonomic information for each species
        kraken_df = pd.read_csv("{}.{}.kraken_reports.tsv".format(project, kraken_db), sep="\t")
        kraken_species_list = []
        domain, kingdom, phylum, k_class, order, family, genus = '', '', '', '', '', '', ''
        for index, row in kraken_df.iterrows():
            if row['rank_code'] == 'U' or row['rank_code'] == 'R':
                domain, kingdom, phylum, k_class, order, family, genus = '', '', '', '', '', '', ''
            elif row['rank_code'] == 'D':
                domain, kingdom, phylum, k_class, order, family, genus = row['sciname'], '', '', '', '', '', ''
            elif row['rank_code'] == 'K':
                kingdom, phylum, k_class, order, family, genus = row['sciname'], '', '', '', '', ''
            elif row['rank_code'] == 'P':
                phylum, k_class, order, family, genus = row['sciname'], '', '', '', ''
            elif row['rank_code'] == 'C':
                k_class, order, family, genus = row['sciname'], '', '', ''
            elif row['rank_code'] == 'O':
                order, family, genus = row['sciname'], '', ''
            elif row['rank_code'] == 'F':
                family, genus = row['sciname'], ''
            elif row['rank_code'] == 'G':
                genus = row['sciname']
            elif row['rank_code'] == 'S':
                new_species = row.tolist() + [domain.strip(), kingdom.strip(), phylum.strip(), k_class.strip(), order.strip(), family.strip(), genus.strip(), kraken_db]
                new_species[6] = new_species[6].strip()
                kraken_species_list.append(new_species)
        
        
        new_species_df = pd.DataFrame(kraken_species_list, columns=['sample', 'kraken_percent_fragments_covered', 
            'kraken_fragments_covered', 'kraken_fragments_assigned', 'rank_code', 'kraken_species_id', 'kraken_species', 
            'kraken_domain', 'kraken_kingdom', 'kraken_phylum', 'kraken_class', 'kraken_order', 'kraken_family', 
            'kraken_genus', 'kraken_db'])
        new_species_df = new_species_df.drop(columns=['rank_code'])
        kraken_species_df = kraken_species_df.append(new_species_df, ignore_index=True, sort=False)
    
    
    # Ensure columns that will be compared are of the same data type
    contig_reads_df['sample'] = contig_reads_df['sample'].astype(str)
    kraken_species_df['sample'] = kraken_species_df['sample'].astype(str)
    blast_results_df['sample'] = blast_results_df['sample'].astype(str)
    contig_reads_df['contig'] = contig_reads_df['contig'].astype(str)
    blast_results_df['contig'] = blast_results_df['contig'].astype(str)
    kraken_species_df['kraken_db'] = kraken_species_df['kraken_db'].astype(str)
    blast_results_df['kraken_db'] = blast_results_df['kraken_db'].astype(str)
    kraken_species_df['kraken_species_id'] = kraken_species_df['kraken_species_id'].astype(int)
    blast_results_df['kraken_species_id'] = blast_results_df['kraken_species_id'].astype(int)
    
    
    # Merge all data into single pandas dataframe
    blast_contigs_df = pd.merge(blast_results_df, contig_reads_df, how='left', on=['sample', 'contig'])
    merged_df = pd.merge(blast_contigs_df, kraken_species_df, how='left', on=['sample', 'kraken_species_id', 'kraken_db'])
    merged_df.to_csv("{}.{}.blast_results.tsv".format(identify, db_type), header = True, index = False, sep="\t")


file1 = open(pipeline_status_filename, "a")
file1.write(pipeline_status_output) 
file1.close()