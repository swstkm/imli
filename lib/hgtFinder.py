import pandas as pd
import numpy as np
import logging

logger = logging.getLogger(__name__+'gatherlog')

#########################################################################


def find_HGTs(pair_df, userArgs, family, tax_table):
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
    tax_table : pandas.DataFrame
        All taxonomic ranks (names and IDs) of each individual gene.
    """

    thresholds = sorted(userArgs.IdentityThreshold)
    taxaRankIndex = userArgs.TaxRankVariant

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
        [True if simiscore >= threshold else np.NaN  # if score >= threshold put True, else "False"
         for threshold in thresholds]  # do it for all given thresholds
        for simiscore in pair_df["sequence identity"]]  # do it for every pair in the list
    # idea: use different approach bc list is sorted: Find first element smaller than threshold & put True till there?

    # 2b. Drop all rows that have NaNs for all Thresholds
    firstth = "threshold " + str(thresholds[0])  # column of first threshold
    pair_df.dropna(axis=0, subset=[firstth], inplace=True)

    # 2c. Replace NaNs in the higher threshold columns with False
    pair_df.fillna(False, inplace=True)

    ############
    # 3. Get groupings for both members
    # Series is necessary to be able to add while list is shorter, filler: NaN
    # OrderedSet -> if same grouping only one entry, if not the same then two entries -> easy check later on
    # additionally: ordered -> can still map the groupings to the members later
    # check for the grouping via the species ID (which is only the first part of the entry, therefore split)
    pair_df["taxa A"] = pair_df["gene A"].apply(
        lambda x: tax_table.loc[int(x.split(".")[0])][taxaRankIndex])
    pair_df["taxa B"] = pair_df["gene B"].apply(
        lambda x: tax_table.loc[int(x.split(".")[0])][taxaRankIndex])
    # if the field is blank in the CSV file, pandas would have added a 0 there, so drop those pairs.
    pair_df = pair_df.loc[~(pair_df==0).any(axis=1)].copy()
    logger.debug(pair_df.to_string())

    pair_df['groupings'] = list(zip(pair_df['taxa A'], pair_df['taxa B']))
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
