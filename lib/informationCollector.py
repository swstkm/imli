from lib import hgtFinder, directionFinder
import pandas as pd
import numpy as np
from multiprocessing import Pool, cpu_count
import dendropy as dp
import time
import logging
from os import environ, listdir
import json


logger = logging.getLogger(__name__+'gatherlog')

#########################################################################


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

    totalCPUs = cpu_count()
    nCPUs = int(0.8*cpu_count())
    environ['NUMEXPR_MAX_THREADS'] = str(nCPUs)
    processPool = Pool(nCPUs)

    listOfNOGIDsWithSeqIDFiles = [
        i.split('.')[0] for i in listdir(userArgs.SequenceIdentities)]

    # read in the trees
    with open(userArgs.GeneTrees, 'r') as gtFO:
        geneTreeF_original = [i.strip().split() for i in gtFO.readlines()]
        # prepare (NOG_ID, geneTree) tuple for NOGs for which we have seq iD files.
        geneTreeF = [(k[1], k[3]) for k in geneTreeF_original if k[1]
                     in listOfNOGIDsWithSeqIDFiles]   # (NOG_ID, geneTree)

        # log warning for NOGs that weren't there with CSV files of seq ids
        logger.warning('Sequence ID files not found for the following NOGs: ' +
                       str([k[1] for k in geneTreeF_original if not k[1] in listOfNOGIDsWithSeqIDFiles]))
    logger.info('number of gene trees considered is: ' + str(len(geneTreeF)))
    # remove gene trees with less than 4 genes

    ##################################
    # taxa groupings

    # 1. Read file
    # file columns: [0] name ID, [1] name, [2,3] superkingdom, ID, [3,4] phylum, ID, ...
    # continued with always name and the ID in the following column of the next smaller grouping
    taxGroupings_df = pd.read_csv(userArgs.TaxGroupings, sep=",",
                                  index_col=0  # Column to use as the row labels of the DataFrame
                                  )
    # Using ALL the columns here, for possible later uses!
    # Missing info (aka no number or name) is already replaced with NaN

    # 2. Enforce integer values for ID columns
    taxGroupings_df = taxGroupings_df.convert_dtypes()

    # 3. Replace NaNs in ID columns with 0 -> later NaNs are problematic
    taxGroupings_df.iloc[:, 2::2] = taxGroupings_df.iloc[:, 2::2].fillna(0)

    # 2a. Create DataFrame for amounts of individuals per user wished taxonomic rank
    individuals_per_grouping, tax_dict = \
        count_numbers_of_individuals_per_family(
            userArgs.TaxRank, taxGroupings_df)
    ##################################

    ###################################
    # multiprocessing each family for finding HGTs

    # prepare list of family IDs, and iterate over this.
    # For each ID, processPool takes the corresponding tree,
    # the taxonomic grouping table, and reads in the corresponding csv file
    poolInputList = [(i, taxGroupings_df, userArgs,
                      (individuals_per_grouping, tax_dict)) for i in geneTreeF]  # i is (NOG_ID, geneTree)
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
            elif not type(processOut) == str:
                logger.info("process for " + str(processOut[0]) +
                            " finished after " + str(time.time()-chkpt))
                familiesWithHGTs[processOut[0]] = processOut[1]
        except Exception as e:
            if isinstance(e, AttributeError):
                logger.error(e)
                logger.info('processOut is ', processOut)
                raise e

    logger.info('time taken in gather_hgts: ' + str(time.time()-startFn))

    return familiesWithHGTs


def count_numbers_of_individuals_per_family(tax_rank, tax_table):
    """
    Sum up numbers of individuals per taxonomic rank (members and organisms) and create dictionary for specific variant.

    Parameters
    ----------
    tax_rank : (String) 
        Taxonomic rank defined by user for which LGT shall be inferred later.
    tax_table : pandas.DataFrame
        All taxonomic ranks (names and IDs) of each individual gene.

    Returns
    -------
    individuals_per_grouping : pandas.DataFrame
        The number of occurrences of the single groupings in the user wished taxonomic rank: rank ID -> amount.
    tax_dict : dict[int, int]
        Only the amounts of the user wished taxonomic rank with individual ID -> rank ID.
    """

    # 2a. Create numpy array from the tax_table regarding the User Number
    # results in two lists: one with the groupings and one with the total amount of members of these groupings
    list_of_different_taxranks, diff_orgs = np.unique(
        tax_table.loc[:, tax_rank], return_counts=True)

    # 2b. Create placeholder list for the different gene members per ranking
    diff_mems = [-1] * len(diff_orgs)
    diff_mems.extend(diff_orgs)

    # 2c. Prepare Multiindex
    indeks = pd.MultiIndex.from_product([["members", "organisms"], list_of_different_taxranks],
                                        names=['category', 'tax. grouping ID'])

    # 3. Create DataFrame from above info ("how often does a grouping appear in a gene family?")
    individuals_per_grouping = pd.DataFrame(data=diff_mems,  # placeholder + no. of organisms per rank
                                            index=indeks,  # IDs of the ranks x2
                                            columns=["Total"])  # column names

    # 4. Make dictionary from the one wished ranking
    tax_dict = tax_table.loc[:, tax_rank].to_dict()

    return individuals_per_grouping, tax_dict


def process_gene_family(poolArgs):
    """function for process pool of multiprocessing.Pool

    Parameters
    ----------
    poolArgs : tuple
        info of ((familyID, geneTree), taxGroupings_Df, userArgsFromUserInput, (individualsPerTaxonomicGrouping, taxonomyDictForAllTaxaInInput))

    Returns
    -------
    familyID : string
        gene family ID
    thisFamily_Dict : dict
        information of this family with familyID, geneTree, HGT_pairs_in_a_DataFrame, geneMembers, etc
    """

    chkpt1 = time.time()
    geneTreeTuple, taxGroupings_Df, userArgs, taxtableArgs = poolArgs
    individuals_per_grouping, tax_dict = taxtableArgs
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
    pair_df = pd.read_csv(userArgs.SequenceIdentities + "/" + familyID +
                          ".csv",
                          #   names=["family", "gene A", "gene B", "sequence identity",
                          #  "substitutions", "insertions/deletions", "aa length of smaller gene"]
                          )

    logger.debug(pair_df.iloc[:10, :])

    pair_df = hgtFinder.find_HGTs(pair_df, userArgs, familyID, taxGroupings_Df)
    logger.debug('HGTs processed for family ID '+familyID)

    # if no pair has passed a threshold
    if len(pair_df.index) == 0:
        return "no HGTs in "+familyID
    logger.debug('no. of pairs passing the threshold for ' +
                 familyID + ' is '+str(len(pair_df.index)))

    thisFamily_Dict['pairs'] = pair_df
    thisFamily_Dict['members'] = [
        i.taxon.label for i in dpGeneTree.leaf_nodes()]
    thisFamily_Dict['no. members'] = len(thisFamily_Dict['members'])
    thisFamily_Dict['organisms'] = list(
        set([i.taxon.label.split('.')[0] for i in dpGeneTree.leaf_nodes()]))
    thisFamily_Dict['no. organisms'] = len(thisFamily_Dict['organisms'])

    for thr in userArgs.IdentityThreshold:
        # take df at column of thr, only where it is True and sum -> number of passing pairs
        thisFamily_Dict['HEs ' + str(thr)] = pair_df["threshold " + str(
            thr)][pair_df["threshold " + str(thr)] == True].sum(axis=0)

    ##################################################
    individuals_per_grouping = individuals_per_grouping.join([get_rate_of_otu_groupings(
        tax_dict=tax_dict, otu_list=thisFamily_Dict['members'], family=familyID)]).fillna(0, downcast='infer')
    logger.debug('individuals per grouping inferred for family ID '+familyID)

    ##################################################
    # Determine direction of transfers

    tracking_df = create_df_for_case_tracking()
    tracking_df, pair_df = directionFinder.find_directions(full_tree=thisFamily_Dict['tree'],
                                                           pair_df=thisFamily_Dict['pairs'],
                                                           individuals_per_rank=individuals_per_grouping.loc["members", familyID].to_dict(
    ),
        tax_dict=tax_dict,
        track_df=tracking_df
    )
    thisFamily_Dict['tracking df'] = tracking_df
    thisFamily_Dict['pairs big df'] = pair_df
    # note that till here the direction being -1 means gene B is donor, and A is recipient,
    # and vice versa for direction being 1. If direction is 0 then it is unknown.

    logger.debug(familyID+' : pairs have been processed')
    # logger.debug(pair_df.columns)

    # summarize pair_df for this family
    # for every pair, return dict with keys:
    # (direction, donor/geneA, receiver/geneB, highestThresholdPassed)
    thisFamily_Dict['pairs'] = summarize_pairs(thisFamily_Dict['pairs big df'])

    # note that from here onwards if direction is 1 then A is donor,
    # but if direction is 0 then we don't know the direction. There is no direction -1.

    return familyID, thisFamily_Dict


def create_df_for_case_tracking():
    """
    Create a DataFrame to count the amount of certain situations happening in DirectionFinder.

    Returns
    -------
    pandas.DataFrame
        Number of certain situations while determining the direction of HEs.
    """
    # 1a. Prepare table row names
    list_of_steps = ["0a",
                     "1a", "1b", "1c", "1d", "1e", "1f",
                     "2a", "2b", "2c", "2d", "2e",
                     "3a", "3b", "3c", "3d"]
    list_of_rounds = ["r" + str(counter) for counter in range(1, 21)]
    list_of_steps.extend(list_of_rounds)

    # 1b. Prepare the explanation of the abbreviations in list_of_steps
    list_of_explanations = [
        # total: total amount of appearances
        # break: can only happen once per pair, bc it stops the cycle
        # once per pair: total amount less interesting than
        "Error in tree construction",  # total

        # track all 3s separately first and add to df later
        # because the "one old ..." can happen first and then there's a break another round!
        # once per pair -> set to 1 every occurrence & to 0 every of the other
        "No old pair found",
        "Old donor in pair",  # total
        "False positive pair",  # break
        "Acc & ? or ? & ?",  # break
        "One old acc in pair",  # once per pair -> set to 1 every occurrence / like below
        "One old ? in pair",  # total (can only happen once?) / like above

        "Both groups present",  # irrelevant?
        "Both groups absent",  # break
        # break -> if/else in that case to check (with 1e)
        "Only one group present",
        "Acc or ? tried to be acc again",  # break
        # break -> if/else in that case to check (with 1c)
        "Acc or ? got to be donor",

        "Both groups not outside curr subtree",  # break
        "Both groups outside curr subtree - total",  # total
        # once per pair -> set to 1 every occurrence
        "Both groups outside curr subtree - per pair",
        # "break" (if it happens, there will be a stop latest in step 1)
        "Only one group outside curr subtree",

        "Rounds in the Holy Loop"
    ]
    filler = ["-"] * (len(list_of_rounds)-1)
    list_of_explanations.extend(filler)
    cols = pd.MultiIndex.from_product([["0-General"], ["Explanation", "Total"]],
                                      names=['Family', 'Threshold'])

    # 2. Create DataFrame
    track_df = pd.DataFrame(index=list_of_steps,
                            columns=cols)

    # 3. Fill it
    track_df["0-General", "Explanation"] = list_of_explanations
    track_df.fillna(0, inplace=True)

    return track_df


def get_rate_of_otu_groupings(tax_dict, otu_list, family):
    """
    Count how often which grouping appears in the OTUs of a gene family.

    Parameters
    ----------
    tax_dict : dict[int, int]
        The amounts of the user wished taxonomic rank with individual ID -> rank ID.
    otu_list : list[str]
        All individual gene copies of a gene family.
    family : str
        Name of the gene family.

    Returns
    -------
    Series
        Number of members per grouping.
    """
    # 1. Get groupings for all OTUs
    # a) split at dot and take first part aka individual ID -> int(otu.split(".")[0]) // int(), bc keys are no strings
    # b) use tax_dict to get the grouping from the individual ID -> tax_dict[int(a)]
    otu_groups = [tax_dict[int(otu.split(".")[0])]
                  for otu in otu_list]

    # 2. Get groupings for all organisms
    orgs_prep = list(dict.fromkeys(  # every organism counts only once
        [int(otu.split(".")[0]) for otu in otu_list]))  # get every organism per otu
    orgs_groups = [tax_dict[org] for org in orgs_prep]

    # 3. Create numpy array from the lists
    # each results in two lists: one with the groupings and one with the total amount of members of these groupings
    ranks, diff_mems = np.unique(otu_groups, return_counts=True)
    ranks, diff_orgs = np.unique(orgs_groups, return_counts=True)

    # 4. Add lists together
    diff_all = np.append(diff_mems, diff_orgs, 0)

    # 2c. Prepare Multiindex
    indeks = pd.MultiIndex.from_product([["members", "organisms"], ranks],
                                        names=['category', 'tax. grouping ID'])

    # 3. Create Series with Index = possible groupings
    rates = pd.Series(diff_all, index=indeks, name=family)

    return rates


def summarize_pairs(pairs_df):
    """Extract relevant information from each of the pairs of genes considered as potential HGTs in `pairs_df`

    Parameters
    ----------
    pairs_df : pandas.Dataframe

        dataframe with rows for every pair of genes and columns like:

        ("family", "gene A", "gene B", "sequence identity", "threshold 95.0", "threshold 97.0", "threshold 99.0", "taxa A", "taxa B", "groupings", "direction 95.0", "log 95.0", ...)

    Returns
    ----------
    return_dict : pandas.DataFrame
        Df with items for every pair, and every item with columns ['family', 'gene A', 'gene B', 'direction', 'highest threshold passed', 'sequence identity']

    """

    return_dict = {}    # initialise the dict to be returned
    # for index and pair (index is an int)
    for k, v in pairs_df.to_dict('index').items():
        return_dict[k] = {}

        return_dict[k]['family'] = v['family']
        # find highest threshold passed
        highestThresholdPassed = max([float(thr.split()[1]) for thr in v.keys(
        ) if thr.startswith("threshold") and v[thr] == True])
        directionOfHighestThresholdPassed = int(v["direction " +
                                                  str(highestThresholdPassed)])
        logger.debug(v["family"] + " " + str(k) + " " + str(highestThresholdPassed) + " " + str(
            directionOfHighestThresholdPassed) + " | " + json.dumps({k: v for k, v in v.items() if k.startswith("direction")}))

        # swap gene A and B such that in the final dict, if direction is 1 then A is donor,
        # but if direction is 0 then we don't know the direction.
        # Essentially, get rid of direction -1 for ease of use
        if directionOfHighestThresholdPassed == -1:
            return_dict[k]["gene A"] = v["gene B"]
            return_dict[k]["gene B"] = v["gene A"]

            return_dict[k]["taxa A"] = v["taxa B"]
            return_dict[k]["taxa B"] = v["taxa A"]
            directionOfHighestThresholdPassed = 1
        elif directionOfHighestThresholdPassed in [0, 1]:
            return_dict[k]["gene A"] = v["gene A"]
            return_dict[k]["gene B"] = v["gene B"]

            return_dict[k]["taxa A"] = v["taxa A"]
            return_dict[k]["taxa B"] = v["taxa B"]
        elif directionOfHighestThresholdPassed == 2:
            # if direction is 2 that means the direction need not be identified because both taxa have been acceptors of the gene before already and this time it is not a valid HGT event again.

            # remove key from dict and continue
            # return_dict.pop(k, None)
            continue
        else:
            e = 'Something went wrong while processing pairs in `summarize_pairs()`'
            logger.error(e+":\n "+str(directionOfHighestThresholdPassed) +
                         json.dumps({k: v for k, v in v.items() if k.startswith("direction")}))
            raise Exception(e)

        return_dict[k]['direction'] = directionOfHighestThresholdPassed
        return_dict[k]['highest threshold passed'] = highestThresholdPassed
        return_dict[k]['sequence identity'] = v['sequence identity']

        return_dict[k]['substitutions'] = v['substitutions']
        return_dict[k]['insertions'] = v['insertions']
        return_dict[k]['aa length of smaller gene'] = v['aa length of smaller gene']

    return pd.DataFrame.from_dict(return_dict, orient='index', columns=['family', 'gene A', 'gene B', 'taxa A', 'taxa B', 'direction', 'highest threshold passed', 'sequence identity', 'substitutions', 'insertions', 'aa length of smaller gene'])
