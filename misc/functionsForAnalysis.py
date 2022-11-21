#!/usr/bin/env python
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scipy as sp
import scipy.stats as stats
import numpy as np

"""functions for analysis of the inferred HGT pairs"""

def read_and_clean_data(eggNOG_members_file=None, 
                        eggNOG_annotations_file=None, 
                        chromosome_locations_file=None, 
                        inferred_transfer_pairs_file=None, supplemented_output_file=None):
    """reads files and cleans data, to be analysed by other functions

    Parameters
    ----------
    eggNOG_members_file : string, required
        TSV file, as part of eggNOG database, by default None
    eggNOG_annotations_file : string, required
        TSV file, as part of eggNOG database, by default None
    chromosome_locations_file : string, required
        TSV file, as part of STRING database. Ideally, the subset of that file that contains data regarding NOGs that were processed. Otherwise this file is too big to be handled. by default None
    inferred_transfer_pairs_file : string, required
        CSV file, as part of output from IMLI, by default None
    supplemented_output_file : string, required
        CSV file, as part of output from IMLI, by default None
    """
    # read table with previously analysed data from model
    supplemented_output_Df = pd.read_csv(supplemented_output_file, index_col=0)

    # read gene locations in their chromosomes
    chromosome_locations_Df = pd.read_csv(chromosome_locations_file, delimiter='\t', skiprows=[0], index_col=None, 
                                names=["gene",     "contig",     "start",     "end"], 
                                dtype={'gene':str, 'contig':str, 'start':int, 'end':int})    
    # delete the additional stuff after the gene ID and assign to 'gene' column
    chromosome_locations_Df['gene'] = chromosome_locations_Df['gene'].str.rsplit('.', n=2).str[0]
    chromosome_locations_Df = chromosome_locations_Df.set_index('gene')   # index the dataframe using the gene IDs

    # read dataframe of transfers that have been inferred
    inferred_transfer_pairs_Df = pd.read_csv(inferred_transfer_pairs_file)    # read the csv file of all transfers
    # add PPI info and family size info to transfers dataframe
    inferred_transfer_pairs_Df['PPI for corresponding NOG with confidence above 900'] = inferred_transfer_pairs_Df['family'].map(supplemented_output_Df['PPI'])
    inferred_transfer_pairs_Df['number of genes in the family'] = inferred_transfer_pairs_Df['family'].map(supplemented_output_Df['no. members'])

    return supplemented_output_Df, chromosome_locations_Df, inferred_transfer_pairs_Df


def plot_PPI_correlations_together_across_substituted(inferred_transfer_pairs_Df, supplemented_output_Df, logscaling=False):

    fig1 = plt.figure(figsize=(20,10))

    # num of substitutions == 0
    familywise_transfers_substitutions_equalsZero = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['substitutions']==0].groupby(['family']).count()['gene A']
    familywise_transfers_substitutions_equalsZero = familywise_transfers_substitutions_equalsZero/supplemented_output_Df.loc[familywise_transfers_substitutions_equalsZero.index]['no. members']
    ppi_substitutionsEqualZero = supplemented_output_Df.loc[familywise_transfers_substitutions_equalsZero.index]['PPI']

    ppi_substitutionsEqualZero_Df = pd.DataFrame.from_dict({'normalised transfers':familywise_transfers_substitutions_equalsZero, 'ppi for null substitutions':ppi_substitutionsEqualZero})
    rho, rho_pval = stats.spearmanr(familywise_transfers_substitutions_equalsZero, ppi_substitutionsEqualZero)

    ax_i = fig1.add_subplot(1,2,1)
    thisLabel = 'Recent transfers\n'+r'$\rho$'+': '+str(round(rho, 3))+' *\nN:'+str(len(familyWiseTransfers_subEq0))
    sns.scatterplot(data=ppi_substitutionsEqualZero_Df, y='normalised transfers', x='ppi for null substitutions', label=thisLabel, ax=ax_i)
    if logscaling==True:
        ax_i.set_yscale('log')
        ax_i.set_xscale('log')

    # num of substitions > 0
    familywise_transfers_substitutions_notEqualsZero = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['substitutions']!=0].groupby(['family']).count()['gene A']
    familywise_transfers_substitutions_notEqualsZero = familywise_transfers_substitutions_notEqualsZero/supplemented_output_Df.loc[familywise_transfers_substitutions_notEqualsZero.index]['no. members']
    ppi_substitutionsNotEqualZero = supplemented_output_Df.loc[familywise_transfers_substitutions_notEqualsZero.index]['PPI']

    ppi_substitutionsNotEqualZero_Df = pd.DataFrame.from_dict({'normalised transfers':familywise_transfers_substitutions_notEqualsZero, 'ppi for non-null substitutions':ppi_substitutionsNotEqualZero})
    rho, rho_pval = stats.spearmanr(familywise_transfers_substitutions_notEqualsZero, ppi_substitutionsNotEqualZero)

    thisLabel = 'Older transfers\n'+r'$\rho$'+': '+str(round(rho, 3))+' *\nN:'+str(len(familywise_transfers_substitutions_notEqualsZero))
    sns.scatterplot(data=ppi_substitutionsNotEqualZero_Df, y='normalised transfers', x='ppi for non-null substitutions', label=thisLabel, ax=ax_i)
    if logscaling==True:
        ax_i.set_yscale('log')
        ax_i.set_xscale('log')
    
    
    ax_i.set_ylabel('HGTs per gene family, \nnormalised by gene family size'
                   )
    ax_i.set_xlabel('PPI for gene family,\n with confidence >= 90%')
    ax_i.legend(loc=1, fontsize='x-large')
    fig1.subplots_adjust(wspace=0.3, hspace=0.4)

    plt.grid(True)
    plt.show()
    
    return ppi_substitutionsEqualZero_Df, ppi_substitutionsNotEqualZero_Df

def plot_PPI_correlations_together_across_identity(inferred_transfer_pairs_Df, supplemented_output_Df, logscaling=False):

    fig1 = plt.figure(figsize=(20,10))

    # num of substitutions == 0
    familyWiseTransfers_identityEquals100 = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['pairwise alignment sequence identity']==100].groupby(['family']).count()['gene A']
    familyWiseTransfers_identityEquals100 = familyWiseTransfers_identityEquals100/supplemented_output_Df.loc[familyWiseTransfers_identityEquals100.index]['no. members']
    ppi_identityEquals100 = supplemented_output_Df.loc[familyWiseTransfers_identityEquals100.index]['PPI']

    ppi_identityEquals100_Df = pd.DataFrame.from_dict({'normalised transfers':familyWiseTransfers_identityEquals100, 'PPI for PSI 100':ppi_identityEquals100})
    rho, rho_pval = stats.spearmanr(familyWiseTransfers_identityEquals100, ppi_identityEquals100)

    ax_i = fig1.add_subplot(1,2,1)
    thisLabel = 'Recent transfers\n'+r'$\rho$'+': '+str(round(rho, 3))+' *\nN:'+str(len(familyWiseTransfers_identityEquals100))
    sns.scatterplot(data=ppi_identityEquals100_Df, y='normalised transfers', x='PPI for PSI 100', label=thisLabel, ax=ax_i)
    if logscaling==True:
        ax_i.set_yscale('log')
        ax_i.set_xscale('log')

    # num of substitions > 0
    familyWiseTransfers_identityNotEquals100 = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['pairwise alignment sequence identity']!=100].groupby(['family']).count()['gene A']
    familyWiseTransfers_identityNotEquals100 = familyWiseTransfers_identityNotEquals100/supplemented_output_Df.loc[familyWiseTransfers_identityNotEquals100.index]['no. members']
    ppi_identityNotEquals100 = supplemented_output_Df.loc[familyWiseTransfers_identityNotEquals100.index]['PPI']

    ppi_identityNotEquals100_Df = pd.DataFrame.from_dict({'normalised transfers':familyWiseTransfers_identityNotEquals100, 'PPI for PSI not 100':ppi_identityNotEquals100})
    rho, rho_pval = stats.spearmanr(familyWiseTransfers_identityNotEquals100, ppi_identityNotEquals100)

    thisLabel = 'Older transfers\n'+r'$\rho$'+': '+str(round(rho, 3))+' *\nN:'+str(len(familyWiseTransfers_identityNotEquals100))
    sns.scatterplot(data=ppi_identityNotEquals100_Df, y='normalised transfers', x='PPI for PSI not 100', label=thisLabel, ax=ax_i)
    if logscaling==True:
        ax_i.set_yscale('log')
        ax_i.set_xscale('log')
    
    
    ax_i.set_ylabel('HGTs per gene family, \nnormalised by gene family size'
                   )
    ax_i.set_xlabel('PPI for gene family,\n with confidence >= 90%')
    ax_i.legend(loc=1, fontsize='x-large')
    fig1.subplots_adjust(wspace=0.3, hspace=0.4)
    plt.grid(True)
    plt.show()
    
    return ppi_identityEquals100_Df, ppi_identityNotEquals100_Df


def compare_recent_and_older_rho_values(recentDf, olderDf):
    len_recentTransferFamilies = len(recentDf)   # len of 0 substituted transfers families Df with PPI
    len_nonrecentTransferFamilies = len(olderDf)    # same with non-zero substituted transfers

    # prepare combined array that will be randomly shuffled
    stackedPPI_Df = np.vstack((recentDf.values, olderDf.values))

    #find original rho difference
    recentRho = stats.spearmanr(recentDf.values[:,0],recentDf.values[:,1])[0]
    nonrecentRho = stats.spearmanr(olderDf.values[:,0],olderDf.values[:,1])[0]
    originalRhoDifference = recentRho- nonrecentRho
    print('rho for recent transfers:', recentRho, ' , rho for older transfers:', nonrecentRho, ' and their difference is: ', originalRhoDifference)

    rhoDifferences = []
    for i in range(10000):
        np.random.shuffle(stackedPPI_Df)    # shuffle the stacked array
        # take first len_recentTransferFamilies as zero sub transfers and the rest as non-zero
        recent = stackedPPI_Df[:len_recentTransferFamilies]
        nonrecent = stackedPPI_Df[len_recentTransferFamilies:]

        # find difference in rho values between these two arrays now that they are randomised
        firstRho = stats.spearmanr(recent[:,0],recent[:,1])[0]
        secondRho = stats.spearmanr(nonrecent[:,0],nonrecent[:,1])[0]
        rhoDifferences.append(firstRho-secondRho)

    rhoDifferences_Df = pd.DataFrame({'Difference in Spearman rho values':rhoDifferences})
    sns.histplot(data=rhoDifferences_Df, x='Difference in Spearman rho values', kde=False)

    plt.axvline(originalRhoDifference, c='k', ls='--', lw=2, label=' = '+str(round(originalRhoDifference,3)))
    plt.legend(fontsize=20)
    plt.grid(True)
    plt.show()

    print('Percentage of Spearman rho differences that are lower than what we observe:', 100*len([i for i in rhoDifferences if i<=originalRhoDifference])/len(rhoDifferences))   # fraction of randomised rho differences that are less than what we observe


def plot_gene_size_correlations_together_pairwise_identity(inferred_transfer_pairs_Df, supplemented_output_Df, logscaling=False):

    # plot median gene size vs no of transfers per gene family
    fig1 = plt.figure(figsize=(20,10))

    # substitutions==0
    familywise_transfers_identity_Equals100 = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['pairwise alignment sequence identity']==100].groupby(['family']).count()['substitutions']
    familywise_transfers_identity_Equals100 = familywise_transfers_identity_Equals100/supplemented_output_Df.loc[familywise_transfers_identity_Equals100.index]['no. members']    # normalise transfers by NOG size
    median_gene_sizes_identity_equals100 = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['pairwise alignment sequence identity']==100].groupby(['family']).median()['aa length of smaller gene']
    median_gene_sizes_identity_equals100_Df = pd.DataFrame.from_dict({'HGTs':familywise_transfers_identity_Equals100, 'median gene sizes':median_gene_sizes_identity_equals100})

    rho, rho_pval = stats.spearmanr(familywise_transfers_identity_Equals100, median_gene_sizes_identity_equals100)

    ax_i = fig1.add_subplot(121)
    thisLabel = label='Recent transfers\n'+r'$\rho$'+': '+str(round(rho, 3)) + ' *\nN: '+str(len(median_gene_sizes_identity_equals100_Df))
    sns.scatterplot(data=median_gene_sizes_identity_equals100_Df, y='HGTs', x='median gene sizes', label=thisLabel, ax=ax_i)
    ax_i.legend(loc=1,fontsize='x-large')

    # substitutions>0
    familywise_transfers_identity_notEquals100 = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['pairwise alignment sequence identity']!=100].groupby(['family']).count()['substitutions']
    familywise_transfers_identity_notEquals100 = familywise_transfers_identity_notEquals100/supplemented_output_Df.loc[familywise_transfers_identity_notEquals100.index]['no. members']
    median_gene_sizes_identity_notEquals100 = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['pairwise alignment sequence identity']!=100].groupby(['family']).median()['aa length of smaller gene']

    rho, rho_pval = stats.spearmanr(familywise_transfers_identity_notEquals100, median_gene_sizes_identity_notEquals100)

    median_gene_sizes_identity_notEquals100_Df = pd.DataFrame.from_dict({'HGTs': familywise_transfers_identity_notEquals100, 'median gene sizes': median_gene_sizes_identity_notEquals100})
#     ax_i = fig1.add_subplot(122)
    thisLabel = label='Older transfers\n'+r'$\rho$'+': '+str(round(rho, 3)) + ' *\nN: '+str(len(median_gene_sizes_identity_notEquals100_Df))
    sns.scatterplot(data=median_gene_sizes_identity_notEquals100_Df, y='HGTs', x='median gene sizes', label=thisLabel, ax=ax_i)
    if logscaling==True:
        ax_i.set_yscale('log')
        ax_i.set_xscale('log')
    ax_i.set_ylabel('HGTs per gene family,\nnormalised by gene family size')
    ax_i.set_xlabel('Median amino acid length\n')
    ax_i.legend(loc=1,fontsize='x-large')


    fig1.subplots_adjust(wspace=0.2, hspace=0.4)
    plt.grid(True)
    plt.show()
    
    return median_gene_sizes_identity_equals100_Df, median_gene_sizes_identity_notEquals100_Df


def findCoTransferInfo(NeighborDistance, df, ab, chromo_loc):
    """lambda function for applying to pandas.DataFrame.groupby

    Parameters
    ----------
    NeighborDistance : int
        distance threshold to consider two genes as neighbors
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
        return pd.Series(data=[len(genes), 0, 0, 0, [], []], index=["citizens", "neighbor pairs", "neighbors together", "non-neighbors together", "neighbor pairs list (gene1, gene2, targets1, targets2)", "co-transferred pairs list"])

    neighbors = 0
    neighborsTogether = 0
    nonNeighborsTogether = 0

    neighborList = []
    coTransferList = []
    # loop over every pair of genes possible
    for i, gene1 in enumerate(genes[:-1]):
        for gene2 in genes[i+1:]:
            # A. Get start and end positions
            start1, end1 = chromo_loc.loc[gene1,'start'], chromo_loc.loc[gene1,'end']
            start2, end2 = chromo_loc.loc[gene2,'start'], chromo_loc.loc[gene2,'end']

            geneDistance = min([np.abs(start2-end1), np.abs(end2-start1)])
            if geneDistance <= NeighborDistance:
                neighbors += 1

                # the variable here is called `targets` but these are targets only when ab=='A'
                # when ab=='A' we are looking at how many neighbors in the donor contig
                #  are co-transferred genes, but when ab=='B' then we are looking at the
                #  neighbors in the target contig instead of the donor contig
                targets1 = np.unique(
                    df[df.loc[:, 'gene '+ab] == gene1]['taxon '+ba].values)
                
                targets2 = np.unique(
                    df[df.loc[:, 'gene '+ab] == gene2]['taxon '+ba].values)

                    
                # find intersection of the two sets of targets
                targetIntersection = set(targets1).intersection(set(targets2))
                # if at least one taxon is common between the two sets, count a co-transfer
                if len(targetIntersection)>=1:
                    neighborsTogether+=1
                    coTransferList.append((gene1, gene2))
                
                neighborList.append((gene1, gene2, targets1.tolist(), targets2.tolist()))
            else:
                # the variable here is called `targets` but these are targets only when ab=='A'
                # when ab=='A' we are looking at how many neighbors in the donor contig
                #  are co-transferred genes, but when ab=='B' then we are looking at the
                #  neighbors in the target contig instead of the donor contig
                targets1 = np.unique(
                    df[df.loc[:, 'gene '+ab] == gene1]['taxon '+ba].values)
                
                targets2 = np.unique(
                    df[df.loc[:, 'gene '+ab] == gene2]['taxon '+ba].values)

                    
                # find intersection of the two sets of targets
                targetIntersection = set(targets1).intersection(set(targets2))
                # if at least one taxon is common between the two sets, count a co-transfer
                if len(targetIntersection)>=1:
                    nonNeighborsTogether+=1
                    coTransferList.append((gene1, gene2))
                

    return pd.Series(data=[len(genes), neighbors, neighborsTogether, nonNeighborsTogether, neighborList, coTransferList], index=["citizens", "neighbor pairs", "neighbors together", "non-neighbors together", "neighbor pairs list (gene1, gene2, targets1, targets2)", "co-transferred pairs list"])


def find_cotransfers_among_neighbors_across_identity(inferred_transfer_pairs_Df, chromosome_locations_Df):

    NeighborDistance=1000
    # create transfers_with_known_directions_Df from inferred_transfer_pairs_Df and add columns for contig ID and taxa ID to directedTransferDf

    transfers_with_known_directions_Df = inferred_transfer_pairs_Df[inferred_transfer_pairs_Df['direction']==1].copy()

    transfers_with_known_directions_Df.loc[:, 'contig A'] = [chromosome_locations_Df.loc[gene,'contig']
                                        for gene in transfers_with_known_directions_Df.loc[:, 'gene A']]
    transfers_with_known_directions_Df.loc[:, 'contig B'] = [chromosome_locations_Df.loc[gene,'contig']
                                        for gene in transfers_with_known_directions_Df.loc[:, 'gene B']]
    transfers_with_known_directions_Df.loc[:, 'taxon A'] = transfers_with_known_directions_Df.loc[:,
                                                                'gene A'].str.split('.').str[0]
    transfers_with_known_directions_Df.loc[:, 'taxon B'] = transfers_with_known_directions_Df.loc[:,
                                                                'gene B'].str.split('.').str[0]

    # substitutions == 0
    contigDict_identity_Eq100 = {}
    for ab in ['A', 'B']:
        contigDict_identity_Eq100[ab] = transfers_with_known_directions_Df[transfers_with_known_directions_Df['pairwise alignment sequence identity']==100].groupby(
            by='contig '+ab).apply(lambda x: findCoTransferInfo(NeighborDistance, x, ab, chromosome_locations_Df))

    for k in contigDict_identity_Eq100.keys():
        # Get percent on how many are co-transported out of the neighbors
        contigDict_identity_Eq100[k]["co-traveling"] = contigDict_identity_Eq100[k]["neighbors together"] / \
            contigDict_identity_Eq100[k]["neighbor pairs"]
        # Reduce to groups containing at least one neighboring pair
        contigDict_identity_Eq100[k] = contigDict_identity_Eq100[k].dropna(
            axis="index", how="any", subset=["co-traveling"])
        
        # find num of possible transfer pairs
        contigDict_identity_Eq100[k]['num of possible transfer pairs'] = (contigDict_identity_Eq100[k]['citizens']*(contigDict_identity_Eq100[k]['citizens']-1))/2

    print('Out of all the neighbors in each of the chromosomes, this is the fraction of neighboring pairs that were co-transferred to the same target with identity== '+str(100)+ ' : ', round(contigDict_identity_Eq100['B']["neighbors together"].sum()/contigDict_identity_Eq100['B']['neighbor pairs'].sum(), 3))
    print('Out of all the neighbors in each of the chromosomes, this is the fraction of neighboring pairs that were co-transferred from the same source with identity== '+str(100)+' : ', round(contigDict_identity_Eq100['A']["neighbors together"].sum()/contigDict_identity_Eq100['A']['neighbor pairs'].sum(), 3))

    ##############################################################

    # substitutions != 0

    contigDict_identity_NEq100 = {}
    for ab in ['A', 'B']:
        contigDict_identity_NEq100[ab] = transfers_with_known_directions_Df[transfers_with_known_directions_Df['pairwise alignment sequence identity']!=100].groupby(
            by='contig '+ab).apply(lambda x: findCoTransferInfo(NeighborDistance, x, ab, chromosome_locations_Df))

    for k in contigDict_identity_NEq100.keys():
        # Get percent on how many are co-transported out of the neighbors
        contigDict_identity_NEq100[k]["co-traveling"] = contigDict_identity_NEq100[k]["neighbors together"] / \
            contigDict_identity_NEq100[k]["neighbor pairs"]
        # Reduce to groups containing at least one neighboring pair
        contigDict_identity_NEq100[k] = contigDict_identity_NEq100[k].dropna(
            axis="index", how="any", subset=["co-traveling"])
        
        # find num of possible transfer pairs
        contigDict_identity_NEq100[k]['num of possible transfer pairs'] = (contigDict_identity_NEq100[k]['citizens']*(contigDict_identity_NEq100[k]['citizens']-1))/2
        
    ##

    print('Out of all the neighbors in each of the chromosomes, this is the fraction of neighboring pairs that were co-transferred to the same target with identity!= '+str(100)+ ' : ', round(contigDict_identity_NEq100['B']["neighbors together"].sum()/contigDict_identity_NEq100['B']['neighbor pairs'].sum(), 3))
    print('Out of all the neighbors in each of the chromosomes, this is the fraction of neighboring pairs that were co-transferred from the same source with identity!= '+str(100)+' : ', round(contigDict_identity_NEq100['A']["neighbors together"].sum()/contigDict_identity_NEq100['A']['neighbor pairs'].sum(), 3))



    return transfers_with_known_directions_Df

def analyse_data(annotations_filepath, chromosome_locations_filepath, inferred_transfers_filepath, supplemented_output_filepath, minSeqID=90):

    supplemented_output_Df, chromosome_locations_Df, inferred_transfer_pairs_Df = read_and_clean_data(eggNOG_annotations_file=annotations_filepath, chromosome_locations_file=chromosome_locations_filepath, inferred_transfer_pairs_file=inferred_transfers_filepath, supplemented_output_file=supplemented_output_filepath)
    # plot the distribution of 'substitutions' across all the transfers
    fig1 = plt.figure(figsize=(20,10))

    ax1 = fig1.add_subplot(121)
    sns.histplot(data=inferred_transfer_pairs_Df, x='substitutions', kde=False, log_scale=False, ax=ax1, binwidth=1)
    plt.grid(True)
    plt.xlabel('Number of substitutions \nacross MSA of transferred genes')
    plt.ylim(bottom=1)

    ax2 = fig1.add_subplot(122)
    sns.histplot(data=inferred_transfer_pairs_Df, x='sequence identity', kde=False, log_scale=False, ax=ax2, binwidth=1)
    plt.grid(True)
    plt.xlabel('Sequence identity of transferred genes\n across MSA')
    plt.ylim(bottom=1)
    plt.tight_layout()
    plt.show()

    # take subset of all the transfers for further analyses because of above analyses showing that we should not consider very small genes and also not very low sequence identity between gene pairs
    minGeneSize = 100
    # minSeqID = minseqID

    print("Number of transfers that fulfil the subset criteria is {}, \n out of a total of {} gene pairs identified as potential transfer pairs, \n which is {:.3f} of the total".format(len(inferred_transfer_pairs_Df[(inferred_transfer_pairs_Df['aa length of smaller gene']>=minGeneSize) & (inferred_transfer_pairs_Df['sequence identity']>=minSeqID)]), len(inferred_transfer_pairs_Df), len(inferred_transfer_pairs_Df[(inferred_transfer_pairs_Df['aa length of smaller gene']>=minGeneSize) & (inferred_transfer_pairs_Df['sequence identity']>=minSeqID)])/len(inferred_transfer_pairs_Df)))

    inferred_transfer_pairs_Df_subset = inferred_transfer_pairs_Df[(inferred_transfer_pairs_Df['aa length of smaller gene']>=minGeneSize) & (inferred_transfer_pairs_Df['sequence identity']>=minSeqID)]

    fig2 = plt.figure(figsize=(20,20))
    ax1 = fig2.add_subplot(221)
    sns.histplot(data=inferred_transfer_pairs_Df_subset, x='pairwise alignment substitutions', kde=False, log_scale=False, ax=ax1, binwidth=1)
    plt.grid(True)
    plt.xlabel('Number of substitutions \nacross pairwise alignment of transferred genes')
    plt.ylim(bottom=1)

    ax2 = fig2.add_subplot(222)
    sns.histplot(data=inferred_transfer_pairs_Df_subset, x='pairwise alignment sequence identity', kde=False, log_scale=False, ax=ax2, binwidth=1)
    plt.grid(True)
    plt.xlabel('Sequence identity of transferred genes\n across pairwise alignment')
    plt.ylim(bottom=1)
    plt.tight_layout()

    ax1 = fig2.add_subplot(223)
    sns.histplot(data=inferred_transfer_pairs_Df_subset, x='substitutions', kde=False, log_scale=False, ax=ax1, binwidth=1)
    plt.grid(True)
    plt.xlabel('Number of substitutions \nacross MSA of transferred genes')
    plt.ylim(bottom=1)

    ax2 = fig2.add_subplot(224)
    sns.histplot(data=inferred_transfer_pairs_Df_subset, x='sequence identity', kde=False, log_scale=False, ax=ax2, binwidth=1)
    plt.grid(True)
    plt.xlabel('Sequence identity of transferred genes\n across MSA')
    plt.ylim(bottom=1)
    plt.tight_layout()
    plt.show()

    ppi_identityEquals100_Df, ppi_identityNotEquals100_Df = plot_PPI_correlations_together_across_identity(inferred_transfer_pairs_Df_subset, supplemented_output_Df)
    ppi_identityEquals100_Df, ppi_identityNotEquals100_Df = plot_PPI_correlations_together_across_identity(inferred_transfer_pairs_Df_subset, supplemented_output_Df, logscaling=True)

    median_gene_sizes_identity_equals100_Df, median_gene_sizes_identity_notEquals100_Df = plot_gene_size_correlations_together_pairwise_identity(inferred_transfer_pairs_Df_subset, supplemented_output_Df)
    median_gene_sizes_identity_equals100_Df, median_gene_sizes_identity_notEquals100_Df = plot_gene_size_correlations_together_pairwise_identity(inferred_transfer_pairs_Df_subset, supplemented_output_Df, logscaling=True)
    compare_recent_and_older_rho_values(median_gene_sizes_identity_equals100_Df, median_gene_sizes_identity_notEquals100_Df)

    transfers_with_known_directions_Df = find_cotransfers_among_neighbors_across_identity(inferred_transfer_pairs_Df_subset, chromosome_locations_Df)

    return supplemented_output_Df, chromosome_locations_Df, inferred_transfer_pairs_Df, transfers_with_known_directions_Df