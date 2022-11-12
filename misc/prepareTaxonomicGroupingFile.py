#!/usr/bin/env python3
# coding: utf-8

""" Prepare taxonomic grouping information file in CSV format, given an eggNOG `_members.tsv` file
"""

from ete3 import NCBITaxa
import pandas as pd
import csv
import argparse
import time
from datetime import timedelta, datetime


def retrieveAndWriteTaxonomicGroupingInfo(inputFilePath, outputFilePath):
    
    ncbi = NCBITaxa()

    membersFile  = inputFilePath    # from eggNOG, e.g. for cyanobacteria(NCBI taxa ID: 1117)

    # read in the file
    with open(membersFile, 'r') as membersFObj:
        membersF = [i.split() for i in membersFObj.readlines()]
    # last column in the tab separated values file, is the list of genomes involved, comma separated.
    listOfGenomes = [i[-1].split(',') for i in membersF]
    listOfGenomes = [int(j) for i in listOfGenomes for j in i]
    # print(len(listOfGenomes))
    # since there can be overlaps between the gene families, reduce this to a non-redundant list
    nrListOfGenomes = list(set(listOfGenomes))
    # print(len(nrListOfGenomes))
    # nrListOfGenomes[:10]

    # find lineages for every OTU in nrListOfGenomes
    allLineagesAsTaxaIDs = {i:ncbi.get_lineage(i) for i in nrListOfGenomes}
    # print(list(allLineagesAsTaxaIDs.items())[:3])

    # extract names for all Lineages, and flip the dictionary to rank:value instead of vice-versa
    allLineagesWithNames = {}
    for smkey in allLineagesAsTaxaIDs.keys():
        allLineagesWithNames[smkey] = {smvalue:list(ncbi.get_taxid_translator([smkey]).values())[0] for smkey,smvalue in ncbi.get_rank(allLineagesAsTaxaIDs[smkey]).items()}
        idDictValue = {smvalue + ' ID':smkey for smkey,smvalue in ncbi.get_rank(allLineagesAsTaxaIDs[smkey]).items()}
        nameDictValue = {'name':list(ncbi.get_taxid_translator([smkey]).values())[0]}   # can be non-redundant for species, strains, etc
        allLineagesWithNames[smkey] = {**allLineagesWithNames[smkey], **idDictValue, **nameDictValue}
    # list(allLineagesWithNames.items())[:2] 

    # to pandas df
    allLineagesDf = pd.DataFrame.from_dict(allLineagesWithNames, orient='index')
    allLineagesDf = allLineagesDf.convert_dtypes()
    # reordering: ['name', 'superkingdom', 'superkingdom ID', 'phylum', 'phylum ID', 'class', 'class ID', 'clade', 'clade ID', 'order', 'order ID',  'family', 'family ID', 'genus', 'genus ID', 'species', 'species ID', , 'strain', 'strain ID']
    allLineagesDf = allLineagesDf[['name', 'superkingdom', 'superkingdom ID', 'phylum', 'phylum ID', 'class', 'class ID', 'clade', 'clade ID', 'order', 'order ID',  'family', 'family ID', 'genus', 'genus ID', 'species', 'species ID', 'strain', 'strain ID']]
    allLineagesDf.index.name = 'OTU ID'
    # allLineagesDf

    with open(outputFilePath, 'w') as outF:
        outF.write(allLineagesDf.to_csv(quoting=csv.QUOTE_ALL))


if __name__ == '__main__':

    start_time = time.time()
    # Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser()
    # General stuff
    parser.add_argument('--Input', '-i', required=True, type=str,
                        help="path to input file, which is an eggNOG `_members.tsv` file or similar")
    parser.add_argument('--Output', '-o', required=True, type=str,
                        help="path to output csv file")

    args = parser.parse_args()

    retrieveAndWriteTaxonomicGroupingInfo(args.Input, args.Output)

    print('Process time taken from start to finish: ' +
                str(timedelta(seconds=time.time() - start_time)) )