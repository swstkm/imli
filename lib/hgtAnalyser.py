import numpy as np
import pandas as pd
from functools import reduce

# ______________________________________________________________________________________________________________________


def analyze_HE(gene_families, individuals_per_grouping):
    """
    Summarize the data (frequency of grouping to grouping & direction per grouping) on HEs for all families.

    Parameters
    ----------
    gene_families : pandas.DataFrame
        All gene families, their trees, pairs, HEs and logs.
    individuals_per_grouping : pandas.DataFrame
        The number of occurrences of the single groupings in the user wished taxonomic rank: rank ID -> amount.

    Returns
    -------
    analysed_dict : dict[str,pandas.DataFrame]
        Dictionary of every output from the analysis.
    """
    t = TicToc()  # create instance of class
    t.tic()  # Start timer

    # 1. Loop over the families
    # output: [[fam_data, thr_data],[fam_data, thr_data],...] -> [[fam_data, fam_data, ...],[thr_data, thr_data, ...]]
    fam_data, thr_data = np.array([
        forage_family_data(family, pairs, individuals_per_grouping)
        for family, pairs in zip(gene_families.index, gene_families["pairs"])
        ], dtype=object).T.tolist()  # now it's only 2 lists and not n lists of two items
    t.toc("Families analyzed within", restart=True)

    ######

    # 2. Summarize all the data, but don't loose the single family information
    # first line necessary, so indexes of summary are its own!
    summary = pd.DataFrame(columns=fam_data[0].columns.copy(), index=fam_data[0].index.copy()).fillna(0)
    summary.columns.name = "Summary"
    summary = reduce(adding_dfs, fam_data, summary)
    summary["Percent"] = calculate_percentages(summary["Total direction"])["Percent"]
    t.toc("Summary done within", restart=True)

    ######

    # 3. Summarize all data for one threshold each
    # 3a. Transform list so each threshold has it's own list
    # [[trA,trB],[trA,trB],[trA,trB]] -> [[trA,trA,trA],[trB,trB,trB]]
    # thr_data = np.array(thr_data, dtype=object).T.tolist()  # ERROR here for certain (random?) thresholds, like 80,81
    t_thr_data = list(zip(*thr_data))

    # 3b. Sort out empty dfs from the lists
    t_thr_data = [[df for df in tl  # inner list
                  if not df.empty]
                  for tl in t_thr_data]  # outer list]

    # 3c. For each threshold-list get the summary & correct percentages
    thr_summary = [reduce(lambda a, b: a.add(b), thr_list)
                   for thr_list in t_thr_data
                   if thr_list]  # if at least one family passed the threshold -> otherwise error here
    [calculate_percentages_thr_summary(thr_df) for thr_df in thr_summary]

    # 3d. Throw out rows and columns of inactive taxonomic groupings -> more readable & better plots
    for df in [*thr_summary, summary]:
        df[df == 0] = np.nan  # replace zeros with Nan
        df.dropna(axis=0, how="all", inplace=True)  # drop all rows without any numbers
        df.dropna(axis=1, how="all", inplace=True)  # drop all columns without any numbers
    t.toc("Thresholds prepared within", restart=True)

    ######

    # 4. Add info about the amount of members and organisms
    # 4a. for all the summarized thresholds
    thr_columns = [column for column in gene_families["pairs"][0]
                   if column.startswith("t")]
    find_relatives_thrs(thr_columns, thr_summary, individuals_per_grouping, list(gene_families.index),
                        gene_families["pairs"])

    # 4b. For each family: only once here, regardless of thresholds, bc they will be plotted independently
    find_relatives_fam(thr_columns, fam_data, individuals_per_grouping, gene_families["pairs"])

    # 4c. For the summary
    summary = pd.concat([summary, find_relatives_sum(thr_summary)], axis=1, copy=False)
    t.toc("Numbers of members and organsims added within", restart=True)

    # 5. Save stuff in dict for easy transport
    analysed_dict = {"summary": summary, "fam_data": fam_data, "thr_summaries": thr_summary, "thr_data": thr_data}

    return analysed_dict


# ______________________________________________________________________________________________________________________


def find_relatives_sum(thr_summary):
    """
    Get the members and organisms summed over all and append to the summaries.

    Parameters
    ----------
    thr_summary : : list[pandas.DataFrame]
        List of all threshold related Dataframes.

    Returns
    -------

    """
    thr_small = [df["relative"] for df in thr_summary]
    df = reduce(lambda a, b: a.add(b), thr_small)
    df.columns = pd.MultiIndex.from_product([["relative"], df.columns])

    return df


def find_relatives_fam(thr_columns, list_of_df, individuals_per_grouping, pairdf_list):
    """
    Get the members and organisms summed for each family and append to the summaries.

    Parameters
    ----------
    thr_columns : list[str]
        All threshold columns.
    list_of_df : list[pandas.DataFrame]
        List of all family related Dataframes.
    individuals_per_grouping : pandas.DataFrame
        The number of occurrences of the single groupings in the user wished taxonomic rank: rank ID -> amount.
    pairdf_list : pandas.Series
        Points to the pair_dfs of all families.
    """
    for family_df in list_of_df:
        fam = family_df.columns.name
        x = 0
        for column in thr_columns:
            if pairdf_list[fam][column][0]:
                x += 1  # get Series for members per grouping on this family

        double_info = individuals_per_grouping[family_df.columns.name]
        family_df[("relative", "member")] = double_info["members"] * x
        family_df[("relative", "organisms")] = double_info["organisms"] * x


def find_relatives_thrs(thr_columns, list_of_df, individuals_per_grouping, families, pairdf_list):
    """
    Get the members and organisms summarized for each threshold and append to the summaries.

    Parameters
    ----------
    thr_columns : list[str]
        All threshold columns.
    list_of_df : list[pandas.DataFrame]
        List of all threshold related Dataframes.
    individuals_per_grouping : pandas.DataFrame
        The number of occurrences of the single groupings in the user wished taxonomic rank: rank ID -> amount.
    families : list[str]
        List of all families.
    pairdf_list : pandas.Series
        Points to the pair_dfs of all families.
    """
    for column, df in zip(thr_columns, list_of_df):
        x = [  # list of family Series that passed the threshold
            individuals_per_grouping[family]  # get Series for members per grouping
            for family in families  # all remaining families passed something and are part of this
            if pairdf_list[family][column][0]]  # if family has at least one passing pair for this threshold
        double_info = reduce(lambda a, b: a.add(b), x)  # add values of the Series together

        # save in column
        df[("relative", "member")] = double_info["members"]
        df[("relative", "organisms")] = double_info["organisms"]


def adding_dfs(old_df, new_df):
    """
    Sum numbers in two Dataframes onto the first one.

    Parameters
    ----------
    old_df : pandas.DataFrame
        Already summed before (or first).
    new_df : pandas.DataFrame
        DataFrame to add to the first one.

    Returns
    -------
    pandas.DataFrame
        Summary of both input dfs.
    """
    if not new_df.empty:
        return old_df.add(new_df)
    else:
        return old_df


def calculate_percentages(dir_df):
    """
    Calculate the percentages of directions as well as the total involvement of a grouping.

    Parameters
    ----------
    dir_df : pandas.DataFrame
        Summary on directions.

    Returns
    -------
    pandas.Dataframe
        Percentages.
    """
    percent_df = pd.DataFrame()
    percent_df["-1"], percent_df["0"], percent_df["1"] = [(dir_df[column] / dir_df["Total"]) * 100
                                                          for column in dir_df.iloc[:, 0:3]]
    percent_df = percent_df.fillna(0).round(2)
    percent_df["Involvement"] = (dir_df["Total"] / dir_df["Total"].sum()) * 100
    percent_df.columns = pd.MultiIndex.from_product([["Percent"], percent_df.columns])

    return percent_df


def calculate_percentages_thr_summary(thr_df):
    """
    Pass DataFrame to function calculate_percentages().

    Parameters
    ----------
    thr_df : pandas.DataFrame
        Summarized data on one threshold.
    """
    thr_df["Percent"] = calculate_percentages(thr_df["Total direction"])["Percent"]


def forage_family_data(family, pair_df, individuals_per_grouping):
    """
    Summarize the data on HEs for all thresholds of one family.

    Parameters
    ----------
    family : str
        ID of the current gene family.
    pair_df : pandas.DataFrame
        All pairs of one gene family with their properties.
    individuals_per_grouping : pandas.DataFrame
        The number of occurrences of the single groupings in the user wished taxonomic rank: rank ID -> amount.

    Returns
    -------
    family_data : pandas.DataFrame
        Summary of all the data of all the thresholds for this gene family.
    threshold_data : list[pandas.DataFrame]
        List of summaries of the data of single thresholds for this gene family.
    """
    # 1a. Get groupings into separate columns
    pair_df["group A"], pair_df["group B"] = np.array(pair_df["groupings"].tolist()).T
    # pair_df.drop(["groupings"], axis=1, inplace=True)  # not necessary if not for cleaning up

    # 1b. Create additional rows containing "-66" as groups and all three possible directions, in case one is missing
    list66 = [["-66", "-66", -1],
              ["-66", "-66", 0],
              ["-66", "-66", 1]]

    # 1c. The same for all possible groupings
    grouplist = np.concatenate([[["-66", x, 0], [x, "-66", 0]]  # below: flatten the array and get list from array
                                for x in individuals_per_grouping.loc["members", :].index]).tolist()

    # 1d. Create df from the lists
    list66.extend(grouplist)
    df66 = pd.DataFrame(list66, columns=["a", "b", "dir"])
    df66 = df66.astype({"a": "int64", "b": "int64"})

    ######

    # 2. Loop over the thresholds
    # output: [summary_df, summary_df, ...]
    thr_columns = [column for column in pair_df
                   if column.startswith("t")]
    # print(pair_df.loc[pair_df[thr_columns[0]], ["group A", "group B", "direction " + thr_columns[0].split(" ")[1]]])
    threshold_data = [take_threshold_data(pair_df.loc[pair_df[column],  # only rows that passed the threshold
                                                      ["group A", "group B", "direction " + column.split(" ")[1]]],
                                          df66, "".join([family, "_", column.split(" ")[1]]))
                      if pair_df[column][0]  # and there are pairs that passed the threshold
                      else pd.DataFrame()  # put empty df
                      for column in thr_columns]

    ######

    # 2a. Summarize the  individual data into family data
    # first line necessary, so indexes of summary are its own!
    family_data = pd.DataFrame(columns=threshold_data[0].columns.copy(), index=threshold_data[0].index.copy()).fillna(0)
    family_data = reduce(adding_dfs, threshold_data, family_data)
    family_data.columns.name = family  # save family name

    # 2b. Update percent info
    family_data["Percent"] = calculate_percentages(family_data["Total direction"])["Percent"]

    return family_data, threshold_data


def take_threshold_data(s_df, df66, fam_th):
    """
    Summarize the data on HEs for one threshold of one family.

    Parameters
    ----------
    s_df : pandas.DataFrame
        Reduced variant of the pair_df: contains only info about the groupings and the direction.
    df66 : pandas.DataFrame
        Supporting df to append to s_df.
    fam_th : str
        Family ID plus threshold.

    Returns
    -------
    summary_df : pandas.DataFrame
        Summary of all the data of all the thresholds for this gene family.
    """
    # Preparations
    # 1a. Drop rows that have a "2" as direction
    dir_column = s_df.columns[2]
    s_df.drop(s_df.index[s_df[dir_column] == 2], axis=0, inplace=True)  # dir = int

    # 1b. Add rows containing "-66", all groups and all three possible directions, in case one is missing
    df66.columns = s_df.columns.values
    s_df = s_df.append(df66)
    s_df[dir_column] = pd.to_numeric(s_df[dir_column])
    # print("Step 1 done.")

    ######

    # 2a. Call crosstab to get the results into a dataframe
    # Result is nxn matrix with each grouping against each;
    # horizontal 3 matrices behind each other bc 3 directions
    counta = pd.crosstab([s_df["group A"], s_df["group B"]],  # occurrences of grouping pairs...
                         s_df.iloc[:, 2],  # ...with the directions (0:grA, 1:grB, 2:dir)
                         rownames=["group A", "group B"], colnames=["direction"]
                         ).unstack(fill_value=0)  # groups not both vertical but in a matrix now
    # print("Step 2a done.")

    # 2b. Get the transposed version copied: bc data contains a HE only once, not for both directions
    # a) mirror on diagonal, b) put direction back horizontal, c) resort index for direction, not group A,
    # d) switch indexing order of direction & group A, e) if you switch order of groupings, direction also switches
    # f) switch columns to match pattern
    countb = counta.transpose(copy=True).unstack(level=0).sort_index(axis=1, level=[1, 0], sort_remaining=True)\
        .reorder_levels(["direction", "group A"], axis=1).rename(columns={-1: 1, 1: -1})\
        .reindex(columns=[-1, 0, 1], level=0)
    # print("Step 2b done.")

    # 2c. Add both dataframes -> resulting df is complete
    count_both = counta + countb
    # count_both = counta.add(countb)
    # print("Step 2c done.")

    # 2d. Delete the "helping" rows and columns "-66"
    count_both.drop(labels=-66, axis=0, inplace=True)
    count_both.drop(labels=-66, axis=1, level=1, inplace=True)
    # print("Step 2d is done.")

    ######

    # 3a. Count how often a grouping is donor/acceptor/unknown and involved in transfer
    dir_df = count_both.sum(axis=1, level="direction")
    dir_df["Total"] = dir_df.sum(axis=1)
    dir_df.columns = pd.MultiIndex.from_product([["Total direction"], dir_df.columns])

    # 3b. Add Percentages
    percent_df = calculate_percentages(dir_df["Total direction"])
    # print("Step 3 done.")

    ######

    # 4. Count how often a grouping is paired with another grouping
    pairing_df = count_both.sum(axis=1, level="group B")
    pairing_df["Total"] = pairing_df.sum(axis=1)
    pairing_df.columns = pd.MultiIndex.from_product([["Total pairing"], pairing_df.columns])
    # print("Step 4 done.")

    ######

    # 5. Put it all together
    summary_df = pd.concat([count_both, dir_df, percent_df, pairing_df], axis=1, copy=False)
    summary_df.columns.name = fam_th
    # print("Analyzed threshold " + s_df.columns[2].split(" ")[1])

    return summary_df


# ______________________________________________________________________________________________________________________


def main():
    pass


if __name__ == "__main__":
    main()
