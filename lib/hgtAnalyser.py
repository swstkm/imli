import numpy as np
from scipy import stats
import pandas as pd
import time
import logging
import pickle


logger = logging.getLogger('analysislog')

#########################################################################


def analyseHGTs(userArgs, folderPath, gatheredHGTs):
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

    # 1. Read in mapping
    # index = gene families (multiple times), only column = COGs
    with open(userArgs.Mapping, 'r') as mappingFO:
        nog2COGmapping = {i.strip().split()[1]: i.strip().split()[
            2] for i in mappingFO.readlines()}
    # 2. Read in combined association scores
    # index = family pair member 1 COG, cols: member 2 COG, score
    scores = pd.read_csv(userArgs.Interaction, delimiter=' ', index_col=0, names=[
                         "mem1COG", "mem2COG", "score"])
    # filter COGs above InteractionThreshold, which is a measure of confidence in whether the COGs interact or not
    scoresFiltered = scores[scores["score"] >= userArgs.InteractionThreshold]
    interactionCounts = scoresFiltered.groupby(
        ["mem1COG"])["mem2COG"].count().to_dict()    # PPI dict for COG -> PPI mapping

    # 3a. Read in gene chromosome localisation
    chromo_loc = pd.read_csv(userArgs.ChromosomePosition, delimiter='\t',
                             index_col=None, names=["gene", "contig", "start", "end"])
    # 3b. delete the additional stuff after the gene ID
    chromo_loc['gene'] = chromo_loc['gene'].str.rsplit('.', n=2).str[0]
    chromo_locD = chromo_loc.set_index('gene').to_dict(orient='index')
    # find median gene size, COG, and PPI for every gene family
    geneSizeDict = {}
    for fam in gatheredHGTs.keys():
        medianGeneSize = np.median(
            [chromo_locD[i]['end']-chromo_locD[i]['start'] for i in gatheredHGTs[fam]['members']])
        # geneSizeDict[fam] = medianGeneSize
        gatheredHGTs[fam]['median gene size'] = medianGeneSize
        thisFamCOG = nog2COGmapping[gatheredHGTs[fam]['ID']]
        gatheredHGTs[fam]['COG'] = thisFamCOG
        if thisFamCOG in interactionCounts.keys():
            thisFamPPI = interactionCounts[nog2COGmapping[gatheredHGTs[fam]['ID']]]
        else:
            thisFamPPI = 0
        gatheredHGTs[fam]['PPI ' +
                          str(userArgs.InteractionThreshold)] = thisFamPPI

    allTransferPairsDf = pd.concat([v['pairs']
                                   for k, v in gatheredHGTs.items()])

    # return some stats
    gatheredHGTsSummarised = {k: {k1: v1 for k1, v1 in v.items(
    ) if k1 != 'pairs'} for k, v in gatheredHGTs.items()}
    # for fam in gatheredHGTsSummarised.keys():
    #     gatheredHGTsSummarised[fam]['pairs'] = len(gatheredHGTsSummarised[fam]['pairs'])
    gatheredHGTsSummarised = pd.DataFrame.from_dict(
        gatheredHGTsSummarised, orient='index')

    for thr in userArgs.IdentityThreshold:
        logger.info('Threshold: '+str(thr))
        ppi_r, ppi_r_pval = stats.pearsonr(gatheredHGTsSummarised['HEs '+str(
            thr)].values, gatheredHGTsSummarised['PPI ' + str(userArgs.InteractionThreshold)].values)
        logger.info('\nPPI correlation: \n\tPearson r, pval: '+str(round(ppi_r, 3)
                                                                   )+' '+str(np.format_float_scientific(ppi_r_pval, precision=3)))
        ppi_rho, ppi_rho_pval = stats.spearmanr(gatheredHGTsSummarised['HEs '+str(
            thr)].values, gatheredHGTsSummarised['PPI ' + str(userArgs.InteractionThreshold)].values)
        logger.info('\nPPI correlation: \n\tSpearman r, pval: '+str(round(ppi_rho, 3)
                                                                    )+' '+str(np.format_float_scientific(ppi_rho_pval, precision=3)))

    coTransfersDfs = analyseCoTransfers(
        userArgs, gatheredHGTs, chromo_locD, allTransferPairsDf)

    return gatheredHGTs, coTransfersDfs


def analyseCoTransfers(userArgs, gatheredHGTs, chromo_loc, allTransferPairsDf):
    """Find co transfers for all given pairs of genes for which directions are known.

    Parameters
    ----------
    userArgs : argparse.Namespace
        user defined arguments
    gatheredHGTs : dict
        dict with HGT information for every gene family, previously processed in 'gather' mode
    chromo_loc : dict
        lib.hgtAnalyser.analyseHGTs.chromo_locD which is a dict with mapping geneID -> (contig, start position, and end position) of gene in the contig.
    allTransferPairsDf : pandas.DataFrame
        pd.concat on all the 'pairs' dataframes calculated for every gene family in 'gather' mode

    Returns
    -------
    dict('A':pd.DataFrame, 'B':pd.DataFrame)
        dict with dataframes about co-transferred genes for every contig in the index. Dataframe mapped to 'A' is for contigs which are donors of the genes and the genes are neighbor pairs. Similarly for 'B' except the contigs are the target/recipient of the genes in the HGT.
    """

    # get rid of transfers with no known direction information: gene A is always the donor
    directedTransfersDf = allTransferPairsDf[allTransferPairsDf['direction'] == 1].copy()

    # l = [chromo_loc.loc[chromo_loc['gene']==i, 'contig'].values for i in directedTransfersDf['donor or geneA']]
    
    # find contig and taxon information for 'gene A' and 'gene B'
    directedTransfersDf.loc[:, 'contig A'] = [chromo_loc[gene]['contig']
                                       for gene in directedTransfersDf.loc[:, 'gene A']]
    directedTransfersDf.loc[:, 'contig B'] = [chromo_loc[gene]['contig']
                                       for gene in directedTransfersDf.loc[:, 'gene B']]
    directedTransfersDf.loc[:, 'taxon A'] = directedTransfersDf.loc[:,
                                                             'gene A'].str.split('.').str[0]
    directedTransfersDf.loc[:, 'taxon B'] = directedTransfersDf.loc[:,
                                                             'gene B'].str.split('.').str[0]

    # Groupby the contig and apply lambda fn to find the number of neighbors that have been co-transferred
    multiple = {}
    for ab in ['A', 'B']:
        multiple[ab] = directedTransfersDf.groupby(
            by='contig '+ab).apply(lambda x: findCoTransferInfo(userArgs, x, ab, chromo_loc))

    for k in multiple.keys():
        # Get percent on how many are co-transported out of the neighbors
        multiple[k]["co-traveling"] = multiple[k]["together"] / \
            multiple[k]["neighbor pairs"]
        # Reduce to groups containing at least one neighboring pair
        multiple[k] = multiple[k].dropna(
            axis="index", how="any", subset=["co-traveling"])

    return multiple


def findCoTransferInfo(args, df, ab, chromo_loc):
    """lambda function for applying to pandas.DataFrame.groupby

    Parameters
    ----------
    args : argparse.Namespace
        user defined inputs
    df : pandas.DataFrame

    ab : string
        'A' for grouping df by donor contigs and checking for neighboring genes in donor contig, or 'B' for the same but in target/recipient contig
    chromo_loc : dict
        chromosome location for genes with contig ID, start, and end positions.

    Returns
    -------
    pandas.Series
        info for a single contig, about the number of genes ('citizens') it contains, how many of them are neighbors, and how many of the neighbors are transferred together to the same target taxon/taxa
    """

    # 1. Get different genes on contig
    genes = list(set(df["gene "+ab]))
    if ab == 'A':
        ba = 'B'
    else:
        ba = 'A'

    # 2. Check if more than one different gene is on this contig
    if len(genes) <= 1:
        return pd.Series(data=[len(genes), 0, 0], index=["citizens", "neighbor pairs", "together"])

    neighbors = 0
    together = 0

    # loop over every pair of genes possible
    for i, gene1 in enumerate(genes[:-1]):
        for gene2 in genes[i+1:]:
            # A. Get start and end positions
            start1, end1 = chromo_loc[gene1]['start'], chromo_loc[gene1]['end']
            start2, end2 = chromo_loc[gene2]['start'], chromo_loc[gene2]['end']

            geneDistance = min([np.abs(start2-end1), np.abs(end2-start1)])
            if geneDistance <= args.NeighborDistance:
                neighbors += 1

                # the variable here is called `targets` but these are donors when ab=='A'
                # when ab=='A' we are looking at how many neighbors in the donor contig
                #  are co-transferred genes, but when ab=='B' then we are looking at the
                #  neighbors in the target contig instead of the donor contig
                targets1 = np.unique(
                    df[df.loc[:, 'gene '+ab] == gene1]['taxon '+ba].values)
                targets2 = np.unique(
                    df[df.loc[:, 'gene '+ab] == gene2]['taxon '+ba].values)

                # if there's at least one set of targets among the
                if np.array_equal(targets1, targets2):
                    together += 1

    return pd.Series(data=[len(genes), neighbors, together], index=["citizens", "neighbor pairs", "together"])
