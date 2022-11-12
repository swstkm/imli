#!/usr/bin/env python
# coding: utf-8

import pandas as pd
import sys
import csv
import argparse
import time
from datetime import timedelta, datetime
import subprocess
from os import path, remove
from warnings import warn

# the files we are reading in later may have huge fields for pandas.read_csv to deal with. Increase that size limit and make sure overflow error doesn't occur
maxInt = sys.maxsize
while True:
    # decrease the maxInt value by factor 10
    # as long as the OverflowError occurs.

    try:
        csv.field_size_limit(maxInt)
        break
    except OverflowError:
        maxInt = int(maxInt/10)
currentTime = datetime.now()
print(currentTime, ' csv.field_size_limit changed to ', csv.field_size_limit())


def preparePPIAndGenePositionsInputInfo(cogLinksFilePath, ppiThr, cogMappingsFilePath, eggNOGMembersFilePath, genePositions, outputFilePath):
    """
    function name and arguments are self explanatory
    """
    # read in COG links file
    # note that this is a symmetric matrix represented as a list of pairs of which COG interacts with which other COG\nlinks")
    links_orig = pd.read_csv(cogLinksFilePath, sep=' ')
    allCOGS = links_orig['group1'].unique()
    links = links_orig[links_orig['association_score'] >= ppiThr]
    # group these COGs and count how many times a COG is mentioned in the first column
    cogLinksCountDict = links.groupby('group1').count()['group2'].to_dict()
    cogsUnderThr = [cog for cog in allCOGS if cog not in list(
        cogLinksCountDict.keys())]
    for i in cogsUnderThr:
        cogLinksCountDict[i] = 0

    currentTime = datetime.now()
    print(currentTime, 'COG links have been read.')

    # read in eggNOG members file used for this run
    membersFile = pd.read_csv(eggNOGMembersFilePath, sep='\t', usecols=[1, 2, 3, 4], names=[
                              'NOG', 'num of genes', 'num of taxa', 'genes'], engine='python')
    membersFile['genes'] = membersFile['genes'].str.split(',')
    membersFile = membersFile.set_index('NOG')
    # create dict of this file to map NOGs to genes
    membersDict = membersFile.to_dict(orient='index')

    # create the reverse dict to map genes to NOGs
    gene2NOGDict = {}
    for k, v in membersDict.items():
        for gene in v['genes']:
            gene2NOGDict.setdefault(gene, []).append(k)
    for k, v in gene2NOGDict.items():
        if len(v) == 1:
            gene2NOGDict[k] = v[0]
    gene2NOGDict
    subsetOfGenes = list(gene2NOGDict.keys())

    currentTime = datetime.now()
    print(currentTime, 'genes have been mapped to their NOGs')

    # read in mappings file mapping genes to COGs
    mappings = pd.read_csv(cogMappingsFilePath, sep='\\t', engine='python')
    mappings = mappings.sort_values('##protein')

    # take subset of this mappings file for relevant taxonomic group used for current run,
    # using the members file read in previously
    mappingsSubset = mappings[mappings['##protein'].isin(subsetOfGenes)]
    # put the PPI and NOG information in this dataframe using the dicts prepared previously
    # pandas gives a SettingWithCopyWarning here, but that's a false positive
    mappingsSubset['PPI'] = mappingsSubset['orthologous_group'].copy().map(
        cogLinksCountDict)
    # the warning is irrelevant because we selected the column and mapped it, then assigned it to a new column.
    mappingsSubset['NOG'] = mappingsSubset['##protein'].copy().map(
        gene2NOGDict)

    currentTime = datetime.now()
    print(currentTime, 'subset of gene ID mappings to NOG, PPI, and COG IDs, has been prepared')

    # find contig ID from `gene.chromosome.positions.tsv` from STRING database
    # use awk and fgrep instead of using python because the file is too big for python to do this efficiently

    # write out the list of genes to temporary file
    tmpOTUSFile = 'tmp.otus.list'
    if path.exists(tmpOTUSFile):
        warn('temporary file named '+tmpOTUSFile +
             ' already exists! Removing it.')
        remove(tmpOTUSFile)
    with open(tmpOTUSFile, 'w') as tmpFO:
        tmpFO.write('\n'.join([i+'.' for i in subsetOfGenes]) + '\n')
        grepCommand = ['fgrep', '-f', tmpOTUSFile, genePositions]
        grepped_gene_positions = open(genePositions + '_subset', 'w')
        grepProcess = subprocess.Popen(
            grepCommand, stdout=grepped_gene_positions, universal_newlines=True)
        if grepProcess.wait() != 0:
            raise subprocess.CalledProcessError(
                grepProcess.returncode, grepCommand)
    remove(tmpOTUSFile)
    grepped_gene_positions.close()

    with open(genePositions + '_subset', 'r') as genePosFO:
        genePosF = [i.strip() for i in genePosFO.readlines()]
    subsetContigMap = {i.rsplit('.', maxsplit=2)[0]: i.split()[
        1] for i in genePosF}
    subsetStartMap = {i.rsplit('.', maxsplit=2)[0]: i.split()[
        2] for i in genePosF}
    subsetEndMap = {i.rsplit('.', maxsplit=2)[0]: i.split()[
        3] for i in genePosF}

    # add these contig values to mappingsSubset
    mappingsSubset['contig'] = mappingsSubset['##protein'].copy().map(
        subsetContigMap)
    mappingsSubset['start_position'] = mappingsSubset['##protein'].copy().map(
        subsetStartMap)
    mappingsSubset['end_position'] = mappingsSubset['##protein'].copy().map(
        subsetEndMap)

    currentTime = datetime.now()
    print(currentTime, 'contig positions prepared')

    # reset index
    mappingsSubset.reset_index(inplace=True, drop=True)

    with open(outputFilePath, 'w') as outF:
        outF.write(mappingsSubset.to_csv(quoting=csv.QUOTE_ALL))

    currentTime = datetime.now()
    print(currentTime, 'Finished writing output file. Fin.')


if __name__ == '__main__':

    start_time = time.time()
    # Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser(description='Use STRING database files to prepare a condensed output file with PPI values for NOGs from eggNOG and a subset of gene positions for the genes under consideration. Example command: python preparePPIAndGenePositionsFiles.py -l COG.links.v11.0.txt -map COG.mappings.v11.0.txt -mem ../33958_members_subset.tsv -p gene.chromosome.positions_eggNOG.tsv -o 33958_PPI.csv')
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
    parser.add_argument('--Positions', '-p', required=True, type=str,
                        help="path to `gene.chromosome.positions_eggNOG.tsv` file from STRING Database")
    parser.add_argument('--Output', '-o', required=True, type=str,
                        help="path to output file with PPI and COG mappings. The subset of gene positions is written out into the file with filename `<PositionsFilenameWithExtension>_subset")

    args = parser.parse_args()

    preparePPIAndGenePositionsInputInfo(
        args.Links, args.PPIThr, args.Mappings, args.Members, args.Positions, args.Output)

    print('Process time taken from start to finish: ' +
          str(timedelta(seconds=time.time() - start_time)))
