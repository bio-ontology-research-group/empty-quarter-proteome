#!/usr/bin/env python3
"""Recover original genome_index from the archived population gene_classes view.
Usage: recover_allele_index.py GENE_CLASSES_TSV OUTPUT_TSV
Run on a compute node; this reads the complete archived gene-call table.
"""
import sys
import pandas as pd
G=pd.read_csv(sys.argv[1],sep='\t',usecols=['genome','partial','length'],dtype={'partial':str})
G=G[(G.partial.str.strip().str.zfill(2)=='00')&(G.length>=300)]
M=G.groupby('genome',sort=True).size().rename('eligible_genes').reset_index().reset_index(names='genome_index')
M.to_csv(sys.argv[2],sep='\t',index=False)
