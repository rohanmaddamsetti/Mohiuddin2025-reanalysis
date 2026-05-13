#!/usr/bin/env python

"""
process-gdiffs.py by Rohan Maddamsetti.

I take the evolved genomes, and write out evolved-mutations.csv for
downstream analysis in R.

Usage: python process-gdiffs.py

"""

from os.path import join, dirname, realpath
from os import listdir, walk
import pandas as pd

## add genomediff parser to path.
import sys
sys.path.append("genomediff-python")
import genomediff


def write_evolved_pop_mutations(evol_pop_labels, mixed_pop_paths, outf, FALSE_POSITIVE_BLACKLIST=[]):
    outfh = open(outf,"w")
    outfh.write("Sample,Population,Mutation,Mutation_Category,Gene,Position,Allele,Frequency\n")
    
    for input_dir in mixed_pop_paths:
        for path, subdirs, files in walk(input_dir):
            for f in [x for x in files if x.endswith('annotated.gd')]:
                full_f = join(path, f)
                infh = open(full_f, 'r', encoding='utf-8')
                sample = full_f.split("evolved-breseq-results/")[1].split("/output/evidence/")[0]
                my_row = evol_pop_labels[evol_pop_labels.Sample == sample].iloc[0]
                population = str(int(my_row["Population"]))
                
                gd = genomediff.GenomeDiff.read(infh)
                muts = gd.mutations
                muttype = ""
                allele = ""
                for rec in muts:
                    pos = str(rec.attributes['position'])
                    mut_category = rec.attributes['mutation_category']
                    gene = rec.attributes['gene_name']
                    ## skip over false positive blacklisted genes.
                    if gene in FALSE_POSITIVE_BLACKLIST: continue
                    freq = str(rec.attributes['frequency'])
                    if 'new_seq' in rec.attributes:
                        allele = rec.attributes['ref_seq'] + "->" + rec.attributes['new_seq']
                    else:
                        allele = rec.type
                    if rec.type == 'SNP':
                        muttype = rec.attributes['snp_type']
                    else:
                        muttype = rec.type
                    mutation_row_data = ','.join([sample, population, muttype, mut_category, gene, pos, allele, freq])
                    outfh.write(mutation_row_data + "\n")


def main():
    srcdir = dirname(realpath(__file__))
    assert srcdir.endswith("src")
    projdir = dirname(srcdir)
    assert projdir.endswith("Mehmet-Orman-gene-amplification-screen")

    results_dir = join(projdir,"results")
    breseq_pops_results_dir = join(results_dir, "evolved-breseq-results")

    pop_label_f = join(projdir,"data","evolved-sample-metadata.csv")
    evolved_pop_labels = pd.read_csv(pop_label_f)

    ## skip .DS_Store or other weird files
    mixed_pops = [x for x in listdir(breseq_pops_results_dir) if x.startswith('S')]
    mixed_pop_paths = [join(breseq_pops_results_dir, x, "output", "evidence") for x in mixed_pops]
    
    ''' tabulate the mutations in the evolved populations.'''
    mut_table_outf = join(results_dir,"evolved_mutations.csv")
    write_evolved_pop_mutations(evolved_pop_labels, mixed_pop_paths, mut_table_outf)

    
main()
    
