#!/usr/bin/env python3

import numpy as np
from scipy import stats
import pandas as pd
import dendropy as dp
from multiprocessing import Pool, cpu_count
from os import environ, listdir
import json
import pickle
import argparse
from pathlib import Path
import time
from sys import argv, exit, stdout
from pprint import pprint
from Bio import pairwise2, AlignIO
import math

from functools import reduce

# set up logger
from loguru import logger
logger.remove()  # remove default logger sink
###############################


def gather_hgts(userArgs):
    """
    Find and analyze the HGT events of gene families.

    Parameters
    ----------
    userArgs : argparse.Namespace
        Contains path to files and additional, user input:
        -> GeneTrees: Path to the gene tree file in TSV format.
        -> TaxGroupings: Path to CSV file with taxonomic groupings for the OTU members represented in the gene trees.
        -> TaxRank: Integer representing the taxonomic grouping the user is interested in.
        -> SequenceIdentities: Path to the file containing every pair with sequence identity in CSV format.
        -> IdentityThreshold: List of floats representing the thresholds for the similarity.

    Returns
    """

    startFn = time.time()

    # how many CPUs should be used for multiprocessing
    totalCPUs = cpu_count()
    numberOfCPUsToUse = int(userArgs.Threads)
    environ['NUMEXPR_MAX_THREADS'] = str(numberOfCPUsToUse)
    processPool = Pool(numberOfCPUsToUse)

    listOfNOGIDsWithSeqIDFiles = [
        i.split('.')[0] for i in listdir(userArgs.SequenceIdentities)]

    # 1. Read files
    # read in the trees
    with open(userArgs.GeneTrees, 'r') as gtFO:
        geneTreeF_original = [i.strip().split() for i in gtFO.readlines()]
        # prepare (NOG_ID, geneTree) tuple for NOGs for which we have seq iD files.
        geneTreeF = [(k[1], k[3]) for k in geneTreeF_original if k[1]
                     in listOfNOGIDsWithSeqIDFiles]   # (NOG_ID, geneTree)

        logger.info('number of gene trees found is: ' +
                    str(len(geneTreeF)))
        # log warning if CSV files of seq ids is not found for NOG IDs that were provided
        missingCSVFileNOGs = [
            k[1] for k in geneTreeF_original if not k[1] in listOfNOGIDsWithSeqIDFiles]
        if not missingCSVFileNOGs == []:
            logger.warning('Sequence ID files not found for the following NOGs: ' +
                           str(missingCSVFileNOGs))
            logger.warning('number of gene trees processed with corresponding CSV files is: ' +
                           str(len(listOfNOGIDsWithSeqIDFiles)-len(missingCSVFileNOGs)))

    # taxa groupings
    # file columns: [0] OTU ID, [1] OTU, [2,3] superkingdom, ID, [3,4] phylum, ID, ...
    # continued with always name and the ID in the following column of the next smaller grouping
    taxonomicGroupings_Df = pd.read_csv(userArgs.TaxGroupings, sep=",",
                                        index_col=0  # Column to use as the row labels of the DataFrame
                                        )
    # Using ALL the columns here, for possible later uses!
    # Missing info (aka no number or name) is already replaced with NaN

    # 2. Enforce integer values for ID columns
    taxonomicGroupings_Df = taxonomicGroupings_Df.convert_dtypes()

    # 3. check for NaN values in this input Df. Raise exception if found.
    if taxonomicGroupings_Df.loc[:, userArgs.TaxRank].isna().values.any():
        logger.warning(userArgs.TaxRank + " column contains missing values!")

    # 4. Make dictionary from the one wished ranking
    taxa_dict = taxonomicGroupings_Df.loc[:, userArgs.TaxRank].to_dict()
    logger.debug(taxa_dict)

    ###################################
    # 5. multiprocessing each family for finding HGTs

    # prepare list of family IDs, and iterate over this.
    # For each ID, processPool takes the corresponding tree,
    # the taxonomic grouping table, and reads in the corresponding csv file
    poolInputList = [(i, taxonomicGroupings_Df, userArgs,
                      taxa_dict) for i in geneTreeF]  # i is (NOG_ID, geneTree)
    chkpt = time.time()

    familiesWithNoHGTs = []
    familiesSmallerThanThreshold = []
    familiesWithHGTs = {}

    for processOut in processPool.imap(process_gene_family, poolInputList):
        try:
            if type(processOut) == str and processOut.startswith("small Tree"):
                logger.debug(processOut.split()
                             [-1] + ' has very few members. Discarding.')
                familiesSmallerThanThreshold.append(processOut.split()[-1])
            elif type(processOut) == str and processOut.startswith("no HGTs"):
                logger.debug(processOut.split()[-1] + ' has no HGTs')
                familiesWithNoHGTs.append(processOut.split()[-1])
            elif type(processOut) == tuple:
                logger.debug("process for " + str(processOut[0]) +
                             " finished after " + str(time.time()-chkpt))
                familiesWithHGTs[processOut[0]] = processOut[1]
        except Exception as e:
            if isinstance(e, AttributeError):
                logger.info(
                    'Exception occured, when processOut is ', processOut)
                logger.error(e)
                raise e

    logger.info('time taken in gather_hgts: ' + str(time.time()-startFn))

    return familiesWithHGTs


@logger.catch
def process_gene_family(poolArgs):
    """function for process pool of multiprocessing.Pool

    Parameters
    ----------
    poolArgs : tuple
        info of ((familyID, geneTree), taxonomicGroupings_Df, userArgsFromUserInput, (individualsPerTaxonomicGrouping, taxonomyDictForAllTaxaInInput))

    Returns
    -------
    familyID : string
        gene family ID
    thisFamily_Dict : dict
        information of this family with familyID, geneTree, HGT_pairs_in_a_DataFrame, geneMembers, etc
    """

    geneTreeTuple, taxonomicGroupings_Df, userArgs, taxa_dict = poolArgs
    familyID, geneTree = geneTreeTuple
    dpGeneTree = dp.Tree.get(data=geneTree,
                             schema='newick',
                             label=familyID,   # name of gene
                             preserve_underscores=True  # unquoted underscores in labels not converted to spaces
                             )
    if len(dpGeneTree.leaf_nodes()) <= 4:
        return "small Tree ignored: "+familyID
    thisFamily_Dict = {'ID': familyID,
                       'newick tree': geneTree,
                       'tree': dpGeneTree}

    # read in pairwise seq identities file
    pairs_df = pd.read_csv(userArgs.SequenceIdentities + "/" + familyID +
                           ".csv",
                           #   names=["family", "gene A", "gene B", "sequence identity",
                           #  "substitutions", "insertions/deletions", "aa length of smaller gene"]
                           )

    pairs_df = find_HGTs(pairs_df, userArgs, familyID, taxonomicGroupings_Df)
    logger.debug('HGTs processed for family ID '+familyID)

    # if no pair has passed a threshold
    if len(pairs_df.index) == 0:
        return "no HGTs in "+familyID
    logger.debug('no. of pairs passing the threshold for ' +
                 familyID + ' is '+str(len(pairs_df.index)))

    thisFamily_Dict['members'] = [
        i.taxon.label for i in dpGeneTree.leaf_nodes()]
    thisFamily_Dict['no. members'] = len(thisFamily_Dict['members'])
    thisFamily_Dict['organisms'] = list(
        set([i.taxon.label.split('.')[0] for i in dpGeneTree.leaf_nodes()]))
    thisFamily_Dict['no. organisms'] = len(thisFamily_Dict['organisms'])

    for thr in userArgs.IdentityThreshold:
        # take df at column of thr, only where it is True and sum -> number of passing pairs
        thisFamily_Dict['HEs ' + str(thr)] = pairs_df["threshold " + str(
            thr)][pairs_df["threshold " + str(thr)] == True].sum(axis=0)

    ##################################################

    # Determine direction of transfers

    pairs_df = find_directions(full_tree=thisFamily_Dict['tree'],
                               pair_df=pairs_df,
                               taxa_dict=taxa_dict,
                               #   track_df=tracking_df
                               )
    pairs_df['highest threshold passed'] = [max([float(col.split()[1]) for col in smrow[1].index if col.startswith(
        'threshold') and smrow[1][col] == True]) for smrow in pairs_df.iterrows()]

    thisFamily_Dict['pairs'] = pairs_df
    # thisFamily_Dict['pairs big df'] = pairs_df
    # note that till here the direction being -1 means gene B is donor, and A is recipient,
    # and vice versa for direction being 1. If direction is 0 then it is unknown.

    logger.debug(familyID+' : pairs have been processed')
    # note that from here onwards if direction is 1 then A is donor,
    # but if direction is 0 then we don't know the direction. There is no direction -1.

    return familyID, thisFamily_Dict


@logger.catch
def find_HGTs(pair_df, userArgs, family, taxa_table):
    """
    Find the HGT events of a tree using sequence identity thresholds and taxonomic groupings.

    Parameters
    ----------
    pair_df : pandas.DataFrame
        All pairs of one gene family with their properties.
    thresholds: list[float]
        All thresholds the user wants HGTs to be found for.
    family : str
        The name of the gene family.
    taxa_table : pandas.DataFrame
        All taxonomic ranks (names and IDs) of each individual gene.
    """

    thresholds = sorted(userArgs.IdentityThreshold)
    taxaRank = userArgs.TaxRank

    # 1a. Sort pair_df by sequence identity
    pair_df.sort_values("sequence identity", axis=0,  # sort by a column not a row
                        ascending=False, inplace=True)  # descending -> highest score first & change the df directly

    # 1b. Delete index -> back to numbering
    pair_df.reset_index(drop=True, inplace=True)
    # but keep family name as name of index
    pair_df.rename_axis(family, inplace=True)

    ############

    # 2a. Check sequence identity thresholds and save bool in new column
    pair_df[["threshold " + str(x) for x in thresholds]] = [  # create columns named "threshold x"
        [True if simiscore >= threshold else np.NaN  # if score >= threshold put True, else NaN
         for threshold in thresholds]  # do it for all given thresholds
        for simiscore in pair_df["sequence identity"]]  # do it for every pair in the list
    # idea: use different approach bc list is sorted: Find first element smaller than threshold & put True till there?

    # 2b. Drop all rows that have NaNs for all Thresholds
    firstth = "threshold " + str(thresholds[0])  # column of first threshold
    pair_df.dropna(axis=0, subset=[firstth], inplace=True)

    # 2c. Replace NaNs in the higher threshold columns with False
    pair_df.fillna(False, inplace=True)

    ############
    # 3. Get taxonomic groupings for both members
    # check for the grouping via the species ID (which is only the first part of the entry, therefore split)
    pair_df["taxa A"] = pair_df["gene A"].apply(
        lambda x: taxa_table.loc[int(str(x).split(".")[0])][taxaRank])
    pair_df["taxa B"] = pair_df["gene B"].apply(
        lambda x: taxa_table.loc[int(str(x).split(".")[0])][taxaRank])
    # drop NaN values in taxa if there are missing values
    pair_df.dropna(subset=["taxa A", "taxa B"], inplace=True)
    if pair_df.empty:
        return pair_df

    ############
    # 4. Write True in new column if members are from different taxonomic groupings AND GROUPINGS ARE BOTH KNOWN
    pair_df["different grouping"] = np.where(
        pair_df["taxa A"] != pair_df["taxa B"], True, np.NaN)

    # 5. Drop all rows that have NaNs for different groupings & reindex
    pair_df.dropna(axis=0, subset=["different grouping"], inplace=True)
    pair_df.reset_index(drop=True, inplace=True)
    # but keep family name as name of index
    pair_df.rename_axis(family, inplace=True)
    pair_df.drop(columns="different grouping", inplace=True)

    return pair_df


@logger.catch
def find_directions(full_tree, pair_df,
                    # individuals_per_rank,
                    taxa_dict):
    """
    Determine all directions of transfer in found HGT events for a gene family. 
    If A and B are two taxonomic groups such that A1 and B1 are genes from each of these taxonomic groups with very high sequence identity, 
    then if outgroup of A1 and B1 in the rooted gene tree provided is gene A2 from taxonomic group A, then we infer that there was an HGT event from A to B, and vice versa. 

    Parameters
    ----------
    full_tree : dendropy.datamodel.treemodel.Tree
        A DendroPy tree.
    pair_df : pandas.DataFrame
        All pairs of one gene family with their properties.
    # individuals_per_rank: dict[int, int]
    #     The amount of the single groupings for the current family in the user wished taxonomic rank: rank ID -> amount.
    taxa_dict : dict[int, int]
        The amounts of the user wished taxonomic rank with individual ID -> rank ID.
    track_df : pandas.DataFrame
        Number of certain situations while determining the direction of HEs.

    Returns
    -------
    pandas.DataFrame
        Pairs of a gene family that are potential HGT candidates, along with their direction of transfer
    """

    # for each pair in the pair_df, if MRCA of this pair is not at the root, find outgroup of this pair in the full gene tree (this is a rooted tree)
    # check if the outgroup taxon is one of the two genes in this pair - and infer direction based on this
    # additionally check if the next outgroup taxon is the same as the first outgroup taxon
    allDirectionsAndOutgroupInfo = [find_direction_for_this_pair(
        full_tree, (row[2], row[3]), taxa_dict) for row in pair_df.itertuples()]
    pair_df['direction'], pair_df['outgroup taxonomic grouping ID composition'] = [i[0]
                                                                                   for i in allDirectionsAndOutgroupInfo], [i[1] for i in allDirectionsAndOutgroupInfo]

    return pair_df


@logger.catch
def find_direction_for_this_pair(full_tree, pair, taxa_dict):
    """
    Determine direction of transfer for this pair of genes 
    """

    # for geneA, geneB, the taxonomic groupings for them (e.g. their class, or order, or family, etc)
    a, b = (taxa_dict[int(i.split('.')[0])] for i in pair)

    # if np.nan in [a,b]:
    #     return 0, []

    mrcaForThisPair = full_tree.mrca(taxon_labels=pair)
    if mrcaForThisPair == full_tree.seed_node:
        inferredDirection = 0  # i.e couldn't infer direction
        outgroupTaxonomicGroupingComposition = {}
        return inferredDirection, outgroupTaxonomicGroupingComposition
    else:
        outgroupLeaves = mrcaForThisPair.sibling_nodes()[0].leaf_nodes()
        outgroupTaxa = list(
            set([int(i.taxon.label.split('.')[0]) for i in outgroupLeaves]))
        outgroupTaxonomicGroupingComposition = [
            taxa_dict[i] for i in outgroupTaxa]
        # remove nan values from this list
        try:
            outgroupTaxonomicGroupingComposition = [
                x for x in outgroupTaxonomicGroupingComposition if pd.notna(x)]
        except TypeError as te:
            logger.exception([pd.isna(x)
                             for x in outgroupTaxonomicGroupingComposition])
            raise te
        if outgroupTaxonomicGroupingComposition == []:
            return 0, {}
        if a in outgroupTaxonomicGroupingComposition and b in outgroupTaxonomicGroupingComposition:
            # if both are there, we don't determine direction
            inferredDirection = 0
        elif a in outgroupTaxonomicGroupingComposition and not b in outgroupTaxonomicGroupingComposition:
            inferredDirection = 1
        elif a not in outgroupTaxonomicGroupingComposition and b in outgroupTaxonomicGroupingComposition:
            inferredDirection = -1
        elif a not in outgroupTaxonomicGroupingComposition and b not in outgroupTaxonomicGroupingComposition:
            inferredDirection = 0
        else:
            raise Exception("While inferring direction of potential HGT " +
                            a + " " + b + " something went wrong")

        outgroupTaxonomicCompositionDict = {}
        for i in outgroupTaxonomicGroupingComposition:
            outgroupTaxonomicCompositionDict[i] = outgroupTaxonomicCompositionDict.get(
                i, 0) + 1

        return inferredDirection, list(outgroupTaxonomicCompositionDict.items())

# analyse/supplement the HGTs inferred so far


def supplementGeneInfo(userArgs, folderPath, gatheredHGTs):
    """
    Analyse HGT information saved earlier at `folderPath/projectName.transfers`

    Parameters
    -----------
    userArgs : argparse.Namespace object
        user defined arguments passed to the program

    folderPath : pathlib.Path
        path where `[projectName].transfers` file exists for analysing

    gatheredHGTs : dict
        object retrieved from lib.informationCollector.gather_hgts

    Returns
    -------

    gatheredHGTs : dict
        similar to gatheredHGTs in input, but with additional info of PPI, median gene size, etc for every family

    coTransferDFs : pandas.DataFrame
        dict('A':pd.DataFrame, 'B':pd.DataFrame)
        dict with dataframes about co-transferred genes for every contig in the index. Dataframe mapped to 'A' is for contigs which are donors of the genes and the genes are neighbor pairs. Similarly for 'B' except the contigs are the target/recipient of the genes in the HGT.
    """

    # 1. Read in additional file with PPI, positions, and COG mapping
    supplementInfo_Df = pd.read_csv(userArgs.PPI)
    nog2COGmapping = supplementInfo_Df.loc[:, ['NOG', 'orthologous_group']].set_index(
        'NOG').to_dict()['orthologous_group']
    cog2PPImapping = supplementInfo_Df.loc[:, ['orthologous_group', 'PPI']].set_index(
        'orthologous_group').to_dict()['PPI']
    genePositionMapping = supplementInfo_Df.loc[:, ['##protein', 'start_position', 'end_position']].drop_duplicates(
        '##protein').set_index('##protein').to_dict(orient='index')

    # find median gene size, COG, and PPI for every gene family
    geneSizeDict = {}
    for fam in gatheredHGTs.keys():
        medianGeneSize = np.median(
            [genePositionMapping[i]['end_position']-genePositionMapping[i]['start_position'] for i in gatheredHGTs[fam]['members']])
        # geneSizeDict[fam] = medianGeneSize
        gatheredHGTs[fam]['median gene size'] = medianGeneSize
        thisFamCOG = nog2COGmapping[gatheredHGTs[fam]['ID']]
        gatheredHGTs[fam]['COG'] = thisFamCOG
        if thisFamCOG in cog2PPImapping.keys():
            thisFamPPI = cog2PPImapping[nog2COGmapping[gatheredHGTs[fam]['ID']]]
        else:
            thisFamPPI = 0
        gatheredHGTs[fam]['PPI'] = thisFamPPI

    # return some stats
    gatheredHGTs_Df = pd.DataFrame.from_dict(
        gatheredHGTs, orient='index')

    for thr in userArgs.IdentityThreshold:
        logger.info('Threshold: '+str(thr))
        ppi_r, ppi_r_pval = stats.pearsonr(gatheredHGTs_Df['HEs '+str(
            thr)].values, gatheredHGTs_Df['PPI'].values)
        logger.info('\nPPI correlation: \n\tPearson r, pval: '+str(round(ppi_r, 3)
                                                                   )+' '+str(np.format_float_scientific(ppi_r_pval, precision=3)))
        ppi_rho, ppi_rho_pval = stats.spearmanr(gatheredHGTs_Df['HEs '+str(
            thr)].values, gatheredHGTs_Df['PPI'].values)
        logger.info('\nPPI correlation: \n\tSpearman r, pval: '+str(round(ppi_rho, 3)
                                                                    )+' '+str(np.format_float_scientific(ppi_rho_pval, precision=3)))

    return gatheredHGTs_Df


@logger.catch
def pairwise_substitutions_finder(allTransferPairs_Df, userArgs):
    """
    take pairs that have been identified as HGTs and find the number of substitutions in their pairwise alignment

    do this in parallel across user defined number of threads

    """

    # split the transfers Df into groups based on family ID
    familyID_TransferPairsDfs = [(familyID, allTransferPairs_Df[(allTransferPairs_Df["family"] == familyID) & (
        allTransferPairs_Df["sequence identity"] >= userArgs.HGTIDThreshold)], userArgs) for familyID in allTransferPairs_Df["family"].unique()]
    # because of the HGT ID Threshold criteria, many of the Dfs will be empty. Remove them
    familyID_TransferPairsDfs = [
        i for i in familyID_TransferPairsDfs if not i[1].empty]
    if familyID_TransferPairsDfs == []:
        logger.info(
            'No pairs found with sequence identity greater than the HGT ID threshold')
        exit(0)
    # how many CPUs should be used for multiprocessing. Using cpu_count() and Pool() from `multiprocessing libary`
    totalCPUs = cpu_count()
    numberOfCPUsToUse = int(userArgs.Threads)
    environ['NUMEXPR_MAX_THREADS'] = str(numberOfCPUsToUse)
    processPool = Pool(numberOfCPUsToUse)

    returnedFamilyID_TransferPairsDfs = {}
    for returnedValues in processPool.imap(pairwise_substitutions_finder_subprocess, familyID_TransferPairsDfs):
        try:
            returnedPairs, seqIDs, pairwiseSubs = returnedValues
            returnedFamilyID_TransferPairsDfs[returnedPairs['family'].values[0]
                                          ] = returnedPairs
        except TypeError as type_err:
            logger.info(returnedValues)
            raise type_err

    returnedFamilyID_TransferPairsDf = pd.concat(
        list(returnedFamilyID_TransferPairsDfs.values()))

    return returnedFamilyID_TransferPairsDf


@logger.catch
def pairwise_substitutions_finder_subprocess(args):

    familyID, pairs_Df, userArgs = args

    original_pairs_Df = pairs_Df.copy()

    alignmentsFolder = userArgs.AlignmentsFolder
    alignmentFilePath = alignmentsFolder + familyID + '.trimmed_alg.faa'
    alignment = AlignIO.read(alignmentFilePath, "fasta")
    # halfComparisonLength = int(userArgs.ComparisonLength / 2)

    # for every record in the alignment, check if the sequence length is higher than what we require
    # then take the middle segment of length == ComparisonLength as the sequence to be used for the pairwise alignment
    # alignmentDict = {record.id: record.seq.ungap("-")[math.ceil(len(record.seq.ungap("-"))/2) - halfComparisonLength + 1: math.ceil(len(
        # record.seq.ungap("-"))/2) + halfComparisonLength] for record in alignment if len(record.seq.ungap("-")) > userArgs.ComparisonLength}
    alignmentDict = {record.id: record.seq.ungap("-") for record in alignment if len(record.seq.ungap("-")) >= userArgs.ComparisonLength}

    pairwiseAlignments = {}
    sequenceIdentities = {}
    pairwiseAlignmentSubstitutions = {}
    for row in pairs_Df.iterrows():
        pair = row[1]
        pairIndex = pair.name
        # if the two sequences in the pair are both longer than ComparisonLength, then they are there in alignmentDict,
        # and we can retrieve them. If not, then we continue to next row.
        if (pair['gene A'] in alignmentDict.keys()) and (pair['gene B'] in alignmentDict.keys()):
            seqA = alignmentDict[pair['gene A']]._data
            seqB = alignmentDict[pair['gene B']]._data
        else:
            logger.info(str(pair['gene A']) + " of length:" + str(len(pair['gene A'])) + " or " + str(
                pair['gene B']) + " of length:" + str(len(pair['gene B'])) + "\n not greater than ComparisonLength")
            continue
        pairwiseAlignment = pairwise2.align.localxx(seqA, seqB)
        pairwiseAlignment = sorted(pairwiseAlignment)[0]
        formattedStringOfAlignment = pairwise2.format_alignment(
            *pairwiseAlignment, full_sequences=True).splitlines()
        # extract the aligned sequences only from the alignment, but only till comparisonLength
        alignedSeq1 = formattedStringOfAlignment[0][:userArgs.ComparisonLength]
        alignedSeq2 = formattedStringOfAlignment[2][:userArgs.ComparisonLength]
        logger.info(alignedSeq1)
        logger.info(alignedSeq2)
        seqZip = list(zip(str(alignedSeq1), str(alignedSeq2)))
        matches = len([i for i in seqZip if (
            i[0] == i[1]) and i[0] != '-'])  # number of matches
        indel = len([i for i in seqZip if (i[0] != i[1])
                     and ('-' in i)])    # insertion/deletion
        # calculate percentage sequence identity w.r.t the len of shorter sequence
        # plus insertions and deletion (internal gaps)
        pairwiseAlignments[pairIndex] = formattedStringOfAlignment
        ident = 100 * matches / \
            (min([len(str(alignedSeq1).replace('-', '')),
                  len(str(alignedSeq2).replace('-', ''))]) + indel)
        sub = len([i for i in seqZip if (i[0] != i[1])
                   and i[0] != '-' and i[1] != '-'])
        sequenceIdentities[pairIndex] = ident
        pairwiseAlignmentSubstitutions[pairIndex] = sub
    pairs_Df['pairwise alignment sequence identity'] = pairs_Df.index.map(
        sequenceIdentities)
    pairs_Df['pairwise alignment substitutions'] = pairs_Df.index.map(
        pairwiseAlignmentSubstitutions)

    return pairs_Df, sequenceIdentities, pairwiseAlignmentSubstitutions

@logger.catch
def main():

    # timer start
    start_time = time.time()

    # A. Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser()
    # General stuff
    parser.add_argument('--Mode', '-m', required=True,  # expected result: ["g", "s", "p"] or subversion
                        type=lambda x: sorted([mode for mode in x.split(',')]),
                        help="Modus of the program. 'g' = gather and calculate pair data, 's' = supplement add info about PPI etc for each of the gene families, 'p' = perform pairwise alignments of inferred HGT pairs to infer number of substitutions between the pairs of sequences.")
    parser.add_argument('--ProjectName', '-name', required=False, default="ExampleOutput", type=str,
                        help="Name of the project aka the name, the results folder should have.")
    parser.add_argument('--logginglevel', '-log', required=False, default="10", type=int,
                        help="Logging level. Choose from:\
                             0:verbose level,\
                              10:debug level (default),\
                              20:info level")
    parser.add_argument('--Threads', '-thr', required=True, type=int,
                        help="(Integer) Number of threads to use for subprocesses. Each subprocess calculates the HGTs for a single gene family.")
    # Mode g = gather
    parser.add_argument('--GeneTrees', '-gt', required=False, type=str, default="data/ExampleData/Trees.rooted.tsv",
                        help="Path to the gene tree file (in TSV format with family-ID and newick tree as the only two columns). Mode 'g' required.")
    parser.add_argument('--Range', '-r', required=False, default=[0, -1],
                        type=lambda r: [int(number)
                                        for number in r.split(',')],
                        help="Start and end indices of gene families to work on. `-1` denotes last index. Only mode g. Default is all: 0,-1")
    parser.add_argument('--TaxGroupings', '-tg', required=False, type=str, default="data/ExampleData/TaxaGroupings.csv",
                        help="Path to the CSV file with taxonomic groupings for the OTU members represented in the "
                             "gene trees. Only mode g.")
    parser.add_argument('--TaxRank', '-tr', required=False, type=str, default="class ID",
                        help="(String) Which rank variant from the taxonomic groupings file is to be taken."
                        "This needs to be the name of the column name in the taxonomic groupings file"
                             "(see documentation for formatting required for taxonomic groupings file)."
                             "Required for mode g. Default = \"class ID\"")
    parser.add_argument('--SequenceIdentities', '-si', required=False, type=str,
                        default="data/ExampleData/33958_sequenceIdentities",
                        help="Path to the dir with files containing the sequence identities for every pair in every gene tree: one CSV file per tree/family."
                             " Only mode g.")
    parser.add_argument('--IdentityThreshold', '-sit', required=False, default=[95.0, 97.0, 99.0, 100.0],
                        type=lambda st: sorted(
                            [float(number) for number in st.split(',')]),
                        help="List of thresholds to determine if an alignment is similar enough for possible HGT events"
                             ". Input only relevant for mode g.")
    parser.add_argument('--SizeGroup', '-sg', required=False, type=int,
                        help="(Integer) Only calculate on families of a certain family size. Value must be out of "
                             "0-20.")

    # mode s = supplement
    parser.add_argument('--PPI', '-ppi', required=False, type=str, default="data/ExampleData/Interaction.txt",
                        help="Path to the file with PPI, gene position, and COG mapping in CSV format. Only mode s.")
    # mode p = pairwise alignment substitutions finding
    parser.add_argument('--HGTIDThreshold', '-hit', required=False, type=float, default=98,
                        help="(Float, default=98) Sequence identity threshold for inferred HGT pairs. Used later to filter the pairs to pairwise aligned to find number of substitutions.")
    parser.add_argument('--ComparisonLength', '-cl', required=False, type=int, default=100,
                        help="(Integer, default=100) this is the length at the beginning of the sequences to be used for pairwise alignment ")
    parser.add_argument('--AlignmentsFolder', '-al', required=False, type=str,
                        help="Name of the folder where XXXX.trimmed_algs.faa named MSA fasta files are present, one for each gene family.")

    # -> hand down the args object containing all the information
    args = parser.parse_args()

    # Folder to save results in
    folder = Path("./results", args.ProjectName)
    # ensure folder exists
    # parents=True: creates parents if necessary
    folder.mkdir(parents=True, exist_ok=True)

    ######
    # A.A add logger
    if 'g' in args.Mode:
        logger.add(Path(folder, args.ProjectName + '.log'),
                   level=args.logginglevel, mode='w', enqueue=True)
    else:
        if 's' in args.Mode:
            logger.add(Path(folder, args.ProjectName + '.supplementary.log'),
                       level=args.logginglevel, mode='w', enqueue=True)
        if 'p' in args.Mode:
            logger.add(Path(folder, args.ProjectName + '.pairwiseAlignment.log'),
                       level=args.logginglevel, mode='w', enqueue=True)
    logger.add(stdout, level=20)

    logger.info('Command entered: '+' '.join(argv))

    # B. If program should gather the data
    if 'g' in args.Mode:

        logger.info('starting "gather" mode processes')

        gatheredHGTs = gather_hgts(args)
        with open(Path(folder, args.ProjectName + '.transfers'), 'w') as transfersFO:
            allTransferPairs_Df = pd.concat(
                [v['pairs'] for k, v in gatheredHGTs.items()])
            transfersFO.write(allTransferPairs_Df.to_csv(index=False))

        # remove those columns from the dfs in the full dict and proceed.
        gatheredHGTs_WithoutPairs = {k: {x: y for x, y in v.items() if x != 'pairs'}
                                     for k, v in gatheredHGTs.items()}

        with open(Path(folder, args.ProjectName + '.allGatheredInfo.pickle'), 'wb') as gatherPickleFO:
            pickle.dump(gatheredHGTs_WithoutPairs, gatherPickleFO)

    # C. If program should supplement data with PPI, gene position, etc info
    if "s" in args.Mode:
        if "g" not in args.Mode:
            with open(Path(folder, args.ProjectName + '.allGatheredInfo.pickle'), 'rb') as pickledFO:
                gatheredHGTs_WithoutPairs = pickle.load(pickledFO)
        supplemented_Df = supplementGeneInfo(
            args, folder, gatheredHGTs_WithoutPairs)
        supplemented_Df.to_csv(
            Path(folder, args.ProjectName + '.allAnalysed.csv'))

    # D. If program should calculate substitutions within comparison length (default 100) with a pairwise alignment of the HGT pairs
    if "p" in args.Mode:
        if args.AlignmentsFolder == None:
            raise FileNotFoundError(
                'You need to provide path to folder with MSA alignment fasta files using the `-al` flag')
        if "g" not in args.Mode:  # then read in the gathered data about HGT pairs
            allTransferPairs_Df = pd.read_csv(
                Path(folder, args.ProjectName + '.transfers'))
        hgts_with_pairwiseSubstitutions = pairwise_substitutions_finder(
            allTransferPairs_Df, args)
        hgts_with_pairwiseSubstitutions.to_csv(
            Path(folder, args.ProjectName + '.datedtransfers'))
        logger.info(
            'Written out CSV file with pairwise alignment based substitutions information')


if __name__ == '__main__':

    main()
