#!/usr/bin/env python
# coding: utf-8

import pandas as pd
import csv
import argparse
import time
from datetime import timedelta, datetime

def preparePPIAndGenePositionsInputInfo(cogLinksFilePath, ppiThr, cogMappingsFilePath, eggNOGMembersFilePath, outputFilePath):
    """
    function name and arguments are self explanatory
    """
    # read in COG links file
    links_orig = pd.read_csv(cogLinksFilePath, sep=' ')  # note that this is a symmetric matrix represented as a list of pairs of which COG interacts with which other COG\nlinks")
    allCOGS = links_orig['group1'].unique()
    links = links_orig[links_orig['association_score']>=ppiThr]
    # group these COGs and count how many times a COG is mentioned in the first column
    cogLinksCountDict = links.groupby('group1').count()['group2'].to_dict()
    cogsUnderThr = [cog for cog in allCOGS if cog not in list(cogLinksCountDict.keys())]
    for i in cogsUnderThr:
        cogLinksCountDict[i] = 0

    # read in eggNOG members file used for this run
    membersFile = pd.read_csv(eggNOGMembersFilePath, sep='\t', usecols=[1,2,3,4], names=['NOG', 'num of genes', 'num of taxa', 'genes'], engine='python')
    membersFile['genes'] = membersFile['genes'].str.split(',')
    membersFile = membersFile.set_index('NOG')
    # create dict of this file to map NOGs to genes
    membersDict = membersFile.to_dict(orient='index')

    # create the reverse dict to map genes to NOGs
    gene2NOGDict = {}
    for k,v in membersDict.items():
        for gene in v['genes']:
            gene2NOGDict.setdefault(gene, []).append(k)
    for k,v in gene2NOGDict.items():
        if len(v)==1:
            gene2NOGDict[k] = v[0]
    gene2NOGDict

    # read in mappings file mapping genes to COGs
    mappings = pd.read_csv(cogMappingsFilePath, sep='\\t', engine='python')
    mappings = mappings.sort_values('##protein')

    # take subset of this mappings file for relevant taxonomic group used for current run, 
    # using the members file read in previously
    mappingsSubset = mappings[mappings['##protein'].isin(list(gene2NOGDict.keys()))]
    # put the PPI and NOG information in this dataframe using the dicts prepared previously
    mappingsSubset['PPI'] = mappingsSubset['orthologous_group'].copy().map(cogLinksCountDict)   # pandas gives a SettingWithCopyWarning here, but that's a false positive
    mappingsSubset['NOG'] = mappingsSubset['##protein'].copy().map(gene2NOGDict)    # the warning is irrelevant because we selected the column and mapped it, then assigned it to a new column. 

    # reset index
    mappingsSubset.reset_index(inplace=True, drop=True)

    with open(outputFilePath, 'w') as outF:
        outF.write(mappingsSubset.to_csv(quoting=csv.QUOTE_ALL))

if __name__ == '__main__':

    start_time = time.time()
    # Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser()
    # General stuff
    parser.add_argument('--Links', '-l', required=True, type=str,
                        help="path to `COG.links.*` file from STRING Database")
    parser.add_argument('--PPIThr', '-t', required=False, type=int, default=900,
                        help="(Integer) on a scale of 0 to 1000, the threshold above which the interaction score" 
                                "between two COGs in STRING-DB shall be considered for this analysis. Default:900")
    parser.add_argument('--Mappings', '-map', required=True, type=str,
                        help="path to `COG.mappings.*` file from STRING Database")
    parser.add_argument('--Members', '-mem', required=True, type=str,
                        help="path to `*_mambers.tsv` file from eggNOG Database")
    parser.add_argument('--Output', '-o', required=True, type=str,
                        help="path to output file")

    args = parser.parse_args()

    preparePPIAndGenePositionsInputInfo(args.Links, args.PPIThr, args.Mappings, args.Members, args.Output)

    print('Process time taken from start to finish: ' +
                str(timedelta(seconds=time.time() - start_time)) )


