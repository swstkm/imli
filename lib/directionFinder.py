import numpy as np
import pandas as pd
from functools import reduce
import logging


logger = logging.getLogger('gatherlog')
# ______________________________________________________________________________________________________________________


def find_directions(full_tree, pair_df,
                    individuals_per_rank,
                    tax_dict,
                    track_df):
    """
    Determine all directions of transfer in found HGT events for a gene family.

    Parameters
    ----------
    full_tree : dendropy.datamodel.treemodel.Tree
        A DendroPy tree.
    pair_df : pandas.DataFrame
        All pairs of one gene family with their properties.
    individuals_per_rank: dict[int, int]
        The amount of the single groupings for the current family in the user wished taxonomic rank: rank ID -> amount.
    tax_dict : dict[int, int]
        The amounts of the user wished taxonomic rank with individual ID -> rank ID.
    track_df : pandas.DataFrame
        Number of certain situations while determining the direction of HEs.

    Returns
    -------
    pandas.DataFrame
        Number of certain situations while determining the direction of HEs.
    """
    # 1a. Prepare a nested dict to later check for already existing pairings
    checked_pairs = {key: {} for key
                     in [*pair_df["gene A"], *pair_df["gene B"]]}  # creates a joined list of the values

    # 1b. Filter columns with thresholds where at least one pair passed
    thr_columns = [column.split(" ")[1] for column in pair_df
                   if column.startswith("threshold") and pair_df[column][0]]
    low_thr = thr_columns[0]

    #################

    # 2a. Do the calculation once for the lowest threshold
    a, b, track_data = np.array([
        find_direction_for_this_pair((geneA, geneB), groups, full_tree, individuals_per_rank,
                                     checked_pairs, tax_dict, track_df)
        for geneA, geneB, groups
        in zip(pair_df["gene A"], pair_df["gene B"], pair_df["groupings"])], dtype=object).T
    # t_thr_data = list(zip(*thr_data))
    # results get transposed so they can be added as columns
    # [(direction, logtext, pair_track), (...), ...] -> [[dir, dir, ...], [log, log, ...], [track, track, ...]]
    all_pair_data = [a, b]
    track_data = track_data.tolist()

    # 2b. Assign data to columns regarding the lowest threshold
    pair_df["direction " + low_thr], pair_df["log " + low_thr] = all_pair_data
    # logger.debug('\n'+pair_df.to_string())
    #################

    # 3. Save tracking
    # 3a. Create tracking columns for this family
    family = full_tree.label
    cols = pd.MultiIndex.from_product(
        [[family], thr_columns + ["Total"]], names=['Family', 'Threshold'])
    track_df = track_df.reindex(columns=cols, fill_value=0)

    # 3b. Sum up data on lowest threshold
    if len(track_data) > 1:
        track_df[family, low_thr] = reduce(lambda x, y: x.add(y), track_data)
    else:
        track_df[family, low_thr] = track_data[0]

    #################

    # 4. Loop over the rest of the thresholds
    # "direction" & "log" columns as well as tracking are filled in called method; sum tracks over all thresholds
    if len(thr_columns) > 1:
        [combine_directions_for_this_threshold(len(pair_df.index), pair_df["threshold " + thr],
                                               all_pair_data, pair_df, track_df, track_data)
         for thr in thr_columns[1:]]
    track_df[family, "Total"] = track_df[family].sum(axis=1)

    return track_df, pair_df


def combine_directions_for_this_threshold(len_all, thr_column, all_pair_data, pair_df, track_df, track_data):
    """
    Combine threshold data for a second or further threshold from the first and prepared "empty" information.

    Parameters
    ----------
    len_all : int
        Length of the pair DataFrame.
    thr_column : Series
        The column from the pair_df containing the info if a pair passed the threshold or not
    all_pair_data : list[list[int], list[str]]
        List of a) directions and b) logs from the lowest threshold.
    pair_df : pandas.DataFrame
        All pairs of one gene family with their properties.
    track_df : pandas.DataFrame
        Number of certain situations while determining the direction of HEs.
    track_data : list[Series]
        Tracking data on the pair.
    """
    # 0. Preparations
    thr = thr_column.name.split(" ")[1]
    family = pair_df.index.name

    # 1. Get length of the passing pairs list of this threshold
    try:
        len_passed = list(thr_column).index(False)

    # in this case the same pairs passed
    except ValueError:
        pair_df["direction " + thr] = all_pair_data[0]
        pair_df["log " + thr] = all_pair_data[1]
        track_df[family, thr] = track_df.iloc[:, -1]
        return

    # 2. Get the difference of the whole length and the passed one
    len_diff = len_all - len_passed

    # 3. Create list with the filler
    filler_list_dir = [0] * len_diff
    filler_list_log = ["This pair did not pass the threshold."] * len_diff

    # 4. Combine data
    all_dir = [*all_pair_data[0][:len_passed],
               *filler_list_dir]  # [dir, dir, ...]
    all_log = [*all_pair_data[1][:len_passed],
               *filler_list_log]  # [log, log, ...]

    # 5. Save data
    pair_df["direction " + thr] = all_dir
    pair_df["log " + thr] = all_log

    # 6. Save tracking in family's threshold column
    track_data = track_data[:len_passed]

    if len(track_data) > 1:
        track_df[family, thr] = reduce(lambda a, b: a.add(b), track_data)
    elif len(track_data) == 1:
        track_df[family, thr] = track_data[0]


def find_direction_for_this_pair(pair, groups, full_tree, individuals_per_rank, checked_pairs, tax_dict, tracking_df):
    """
    Determine the direction of transfer for one pair.

    Parameters
    ----------
    pair : (str, str)
        Both pair members names.
    groups : (str, str)
        Both pair members groupings.
    full_tree : dendropy.datamodel.treemodel.Tree
        A DendroPy tree.
    individuals_per_rank : dict[int, int]
        The amount of the single groupings for the current family in the user wished taxonomic rank: rank ID -> amount.
    checked_pairs : dict[str, dict[str, int]]
        Nested dict of every pair member with second key filled if a pair with this one was checked and their direction.
    tax_dict : dict[int, int]
        The amounts of the user wished taxonomic rank with individual ID -> rank ID.
    tracking_df : pandas.DataFrame
        Number of certain situations while determining the direction of HEs.

    Returns
    -------
    direction: int
        Direction of transfer.
    log: str
        Log of results.
    pair_track : Series
        Tracking data on this pair.
    """
    # A) Preparations
    log = ""
    tracking_dict = {key: 0 for key in tracking_df.index.tolist()}
    holy_count = 1
    direction = None  # In case the circle breaks before reaching some direction output

    # grows for every circle -> does not need to be checked again in step 3
    old_inleaves = set()
    outleaves = []  # necessary input in circle, but does not exist for first round

    # saves if a member was already an acceptor before
    acceptor_dict = {pair[0]: 0, pair[1]: 0}
    # saves if a member was already involved in an unknown transfer
    unknown_dict = {pair[0]: 0, pair[1]: 0}
    acc_checker = 0  # negative = member a // positive = member b; closer to 0 = unknown, further = was acceptor
    #                  -> was (potentially) already acceptor -> not possible again!

    #################

    # B) The Holy Loop
    while holy_count < 20:
        count = str(holy_count)
        log = "".join([log, "\nRound ", count])

        # 0. Make bigger subtree: += next outgroup;
        go_on, log, inleaves, outleaves = make_subtree(
            full_tree, pair, outleaves, log, tracking_dict)
        if not go_on:
            # text = "".join(["                               Tree creation failed in the ", count, ". round after"])
            break  # error in tree construction

        ######

        # 3. Check if there is already a pair consisting of a pair member and a leaf of the ingroup.
        go_on, log, direction, acc_checker = \
            check_for_existing_pairing(pair, inleaves, old_inleaves, checked_pairs, acceptor_dict, unknown_dict,
                                       log, tracking_dict)
        if not go_on:
            # text = "".join(["                               Old pairs finished in the ", count, ". round after"])
            break  # found both members being acc or unknown in old pairs

        ######

        # 1. Check if outgroup determines direction
        go_on, log, direction = check_outgroup(
            pair, groups, tax_dict, outleaves, acc_checker, log, tracking_dict)
        if not go_on:
            # text = "".join(["                               Outgroup finished in the ", count, ". round after"])
            break  # some kind of result exists
            # possible results for go_on, direction:
            # True, None       -> Both have members in the outgroup
            # False, direction -> Either dir found from member whose grouping is present in the outgroup to sole member
            #                     Or none has members in outgroup and could generate false dirs later

        ######

        # 2. How often do the groupings of the pair members appear outside the subtree:
        # a) Both NOT outside the subtree? -> STOP, can't determine: further loops won't give an outgroup as well
        # b) One outside, one not
        # b1) could be a) and outsider is only another HGT
        # b2) outsider could either be future outgroup or unrelated
        # c) Both also appear outside the current subtree -> continue, further steps may help
        go_on, log, direction = check_grouping_members(groups, individuals_per_rank, tax_dict,
                                                       inleaves, outleaves, log, tracking_dict)
        if not go_on:
            # text = "".join(["                               Groupings outside the subtree finished in the ", count,
            #                 ". round after"])
            break  # see above

        ######

        # Follow-up
        old_inleaves.update(inleaves)  # adds the new inleaves from this round
        holy_count += 1

    #################

    # C) If the direction value should still be None, fill with 0 and add log text
    if direction is None:
        direction = 0
        log += "No result or Break."
        # text = "".join(["                               Pair finished without result after round ", count, " after"])

    # D) Add the finished pair to the dictionary of already checked pairs
    checked_pairs[pair[0]][pair[1]] = direction
    # if order is turned, direction needs to be turned, too
    checked_pairs[pair[1]][pair[0]] = direction * -1

    #################

    # E) Log the tracking data
    # 1. count rounds in the loop
    tracking_dict["r" + str(holy_count)] = 1

    # 2. Save tracking data
    pair_track = pd.Series(tracking_dict)  # Create Series from dict

    return [direction, log, pair_track]


def make_subtree(full_tree, pair, old_outleaves, log, tracking_dict):
    """
    Create a subtree for a pair and extract the inleaves and outleaves.

    Parameters
    ----------
    full_tree : dendropy.datamodel.treemodel.Tree
        A DendroPy tree.
    pair : (str, str)
        Both pair members names.
    old_outleaves : list[str]
        All previous outleaves.
    log : str
        Log of results.
    tracking_dict : dict[str, int]
        Number of certain situations while determining the direction of HEs.

    Returns
    -------
    go_on : bool
        Should the process continue? False if there are problems constructing the tree.
    log : str
        Log of results.
    inleaves : list[str]
        All inleaves of the current subtree.
    outleaves : list[str]
        All outleaves of the current subtree.
    """
    go_on = True
    inleaves = []
    outleaves = []
    reference = list(pair)

    # 0. First subtree or subsequent one?
    if old_outleaves:  # then subsequent subtree
        # add a current outleaf to the pair -> we can get the next higher up subtree
        reference.append(old_outleaves[0])

    # 1. Get parent node for the pair = MRCA (most recent common ancestor)
    mrca = full_tree.mrca(taxon_labels=reference)  # node

    # 2. Save inleaves
    [inleaves.append(leaf.taxon.label) for leaf
     in mrca.leaf_iter(filter_fn=lambda x: x.taxon.label not in pair)]  # save if this is not a pair member

    # 3. Save outleaves or take error route
    try:
        siblings = mrca.sibling_nodes()
        [outleaves.append(leaf.taxon.label)
         for sibling in siblings for leaf in sibling.leaf_iter()]

    # mrca is root:
    except AttributeError:  # as error:
        go_on = False
        log += "\n0 - subtree\tERROR while making the subtree for this pair: MRCA is root."
        tracking_dict["0a"] += 1

    return go_on, log, inleaves, outleaves


def check_for_existing_pairing(pair, inleaves, old_inleaves, checked_pairs, acceptor_dict, unknown_dict, log,
                               tracking_dict):
    """
    Check if there is already a pair consisting of a pair member and a leave of the ingroup.

    Parameters
    ----------
    pair : (str, str)
        Both pair members names.
    inleaves : list[str]
        All inleaves of the current subtree.
    old_inleaves : set[str]
        The older subtrees inleaves (subset of 'inleaves').
    checked_pairs : dict[str, dict[str, int]]
        Nested dict of every pair member with second key filled if a pair with this one was checked and their direction.
    acceptor_dict : dict[str, int]
        Saves if a member was already an acceptor before.
    unknown_dict : dict[str, int]
        Saves if a member was already involved in an unknown transfer.
    log : str
        Log of results.
    tracking_dict : dict[str, int]
        Number of certain situations while determining the direction of HEs.

    Returns
    -------
    go_on : bool
        Should the process continue? False if there are problems constructing the tree.
    log : str
        Log of results.
    direction : int
        Direction of transfer -> 0 for undeterminable if critical old pair exists.
    acc_checker: int
        If one of the members was already involved as (potential) acceptor in another pairing.
    """
    # 0. Preparation
    log += "\n1 - ex pair\t"
    acc_checker = 0

    # 1. Prepare list so only the new inleaves are checked (no double work over the loops!)
    leaves = set(inleaves).difference(old_inleaves)

    # 2. Search the checked_pairs-dict if a current member hits
    # No list comp here bc sudden breaks need to be possible
    for member in pair:
        if member in checked_pairs:

            # If a member hits, check the nested-dict for keys containing a leaf
            for leaf in leaves:
                old_direction = checked_pairs[member].get(leaf)

                # 0. Not found
                if old_direction is None:
                    break

                # 1. Does a direction exist: yes, good. no: problem -> save and exit
                # the member found to have an unknown old pair needs to be donor or it's unknown, bc we don't know if
                # it was a donor or acceptor before and the latter can't happen twice
                if old_direction == 0:
                    unknown_dict[member] += 1

                # 2. check if the match for the current pair member was the acceptor aka the one from somewhere else
                elif old_direction == -1:  # match is acceptor
                    acceptor_dict[member] += 1

                # 3. else it was the donor = from the current area aka could have donated another time here
                # -> no problem -> go on
                else:
                    log = "".join([log, "Found old pair where the current member ", member,
                                   " was already a donor to ", leaf, ".\n"])
                    tracking_dict["1b"] += 1
                    # if already set to 1 in earlier round
                    tracking_dict["1a"] = 0

    ######

    # 3a. Check for members who were an acceptor before
    # a. Both pair members were already acceptors -> false positive pair -> needs to be deleted -> dir = 2
    # b. Both either unknown or mix of unknown and acceptor -> can't tell -> dir = 0
    # c. If only one was an acceptor OR unknown, it needs to be the donor -> save in acc_checker -> dir = None
    if acceptor_dict[pair[0]] > 0:
        if acceptor_dict[pair[1]] > 0:
            log = "".join(
                [log, "Both were already acceptors. This pair is a false positive."])
            tracking_dict["1c"] += 1
            tracking_dict["1a"] = 0  # if already set to 1 in earlier round
            return False, log, 2, acc_checker

        elif unknown_dict[pair[1]] > 0:
            log = "".join(
                [log, "One was acceptor, one maybe. This direction is unclear."])
            tracking_dict["1d"] += 1
            tracking_dict["1a"] = 0  # if already set to 1 in earlier round
            return False, log, 0, acc_checker

        else:
            log = "".join(
                [log, pair[0], " was already an acceptor and can't be it again."])
            acc_checker = -2
            tracking_dict["1e"] = 1
            tracking_dict["1a"] = 0  # if already set to 1 in earlier round
            return True, log, None, acc_checker

    elif unknown_dict[pair[0]] > 0:
        if acceptor_dict[pair[1]] > 0:
            log = "".join(
                [log, "One was acceptor, one maybe. This direction is unclear."])
            tracking_dict["1d"] += 1
            tracking_dict["1a"] = 0  # if already set to 1 in earlier round
            return False, log, 0, acc_checker

        elif unknown_dict[pair[1]] > 0:
            log = "".join(
                [log, "Both were already involved. This direction is unclear."])
            tracking_dict["1d"] += 1
            tracking_dict["1a"] = 0  # if already set to 1 in earlier round
            return False, log, 0, acc_checker

        else:
            log = "".join(
                [log, pair[0], " was potentially an acceptor before and can't be it again."])
            acc_checker = -1
            tracking_dict["1f"] = 1
            tracking_dict["1a"] = 0  # if already set to 1 in earlier round
            return True, log, None, acc_checker

    elif acceptor_dict[pair[1]] > 0:
        log = "".join(
            [log, pair[1], " was already an acceptor and can't be it again."])
        acc_checker = 2
        tracking_dict["1e"] = 1
        tracking_dict["1a"] = 0  # if already set to 1 in earlier round
        return True, log, None, acc_checker

    elif unknown_dict[pair[1]] > 0:
        log = "".join(
            [log, pair[1], " was potentially an acceptor before and can't be it again."])
        acc_checker = 1
        tracking_dict["1f"] = 1
        tracking_dict["1a"] = 0  # if already set to 1 in earlier round
        return True, log, None, acc_checker

    ######

    # If through and no return so far -> No hit (anymore)
    # log += "No complications."
    tracking_dict["1a"] = 1
    return True, log, None, acc_checker


def check_outgroup(pair, groups, tax_dict, outleaves, acc_checker, log, tracking_dict):
    """
    Check if outgroup determines direction.

    Compare groupings in outgroup to groupings of pair members: if both are present or absent then there is no valuable
    info. If only one has grouping members in the outgroup and the other does not: direction found from the grouper to
    the loner.

    Parameters
    ----------
    pair : (str, str)
        Both pair members names.
    groups : (str, str)
        Both pair members groupings.
    tax_dict : dict[int, int]
        The amounts of the user wished taxonomic rank with individual ID -> rank ID.
    outleaves : list[str]
        All outleaves of the current subtree.
    acc_checker : int
        If one of the members was already involved as (potential) acceptor in another pairing.
    log : str
        Log of results.
    tracking_dict : dict[str, int]
        Number of certain situations while determining the direction of HEs.

    Returns
    -------
    go_on : bool
        Should the process continue? False if there are problems constructing the tree.
    log : str
        Log of results.
    direction : int
        The direction of the transfer.
    """
    log += "\n2 - outgroup\t"

    # 1. Get groupings of outgroup members. Set -> every group only once. Number of app. doesn't matter here
    outgroup = set([tax_dict[int(leaf.split('.')[0])] for leaf in outleaves])

    # 2. compare to pair:
    a = False
    b = False

    if groups[0] in outgroup:
        a = True
    if groups[1] in outgroup:
        b = True

        # if both member groupings are present: useless info; continue with next step in holy circle
        if a and b:
            # log += "Both groupings are in outgroup."
            tracking_dict["2a"] += 1
            return True, log, None

    # if both are absent: no helpful info here
    # add.: could generate false dirs if later one grouping is found to be outside, but in fact it is just another HGT!
    if not a and not b:
        log += "No grouping is in outgroup."
        tracking_dict["2b"] += 1
        return False, log, 0

    # if only one member grouping is present: direction found from that one to the sole one; break
    # EXCEPT if this is not the first round and the current acceptor was already a (potential) acceptor
    # acc_checker: negative = member a // positive = member b; closer to 0 = unknown, further = was acceptor
    if a:
        # member b was already an (potential) acceptor, can't be again
        if acc_checker == 1:
            log = "".join(
                [log, pair[1], " tried to be acceptor, but maybe was it before."])
            tracking_dict["2d"] += 1
            return False, log, 0
        elif acc_checker == 2:
            log = "".join([log, pair[1], " tried to be an acceptor again."])
            tracking_dict["2d"] += 1
            return False, log, 0

        else:  # either a was (potential) acceptor before or none of them
            direction = 1
            log = "".join([log, pair[0], " -> ", pair[1]])
            # a was acceptor or donor and it turned out the "right" way
            if any(acc_checker == i for i in [-1, -2]):
                tracking_dict["2e"] += 1
            else:
                tracking_dict["2c"] += 1
    else:
        # member b was already an (potential) acceptor, can't be again
        if acc_checker == -1:
            log = "".join(
                [log, pair[0], " tried to be acceptor, but maybe was it before."])
            tracking_dict["2d"] += 1
            return False, log, 0
        elif acc_checker == -2:
            log = "".join([log, pair[0], " tried to be an acceptor again."])
            tracking_dict["2d"] += 1
            return False, log, 0

        else:  # either b was (potential) acceptor before or none of them
            direction = -1
            log = "".join([log, pair[1], " -> ", pair[0]])
            # b was acceptor or donor and it turned out the "right" way
            if any(acc_checker == i for i in [1, 2]):
                tracking_dict["2e"] += 1
            else:
                tracking_dict["2c"] += 1

    return False, log, direction


def check_grouping_members(groups, individuals_per_rank, tax_dict, inleaves, outleaves, log, tracking_dict):
    """
    Check how often the groupings of the pair members appear outside the subtree.

    Premise here is a failed result in the previous outgroup-step. So if both only appear in the subtree, further loops
    won't give an outgroup as well. Therefore the direction can't be determined.

    Parameters
    ----------
    groups : (str, str)
        Both pair members groupings.
    individuals_per_rank : dict[int, int]
        The amount of the single groupings for the current family in the user wished taxonomic rank: rank ID -> amount.
    tax_dict : dict[int, int]
        The amounts of the user wished taxonomic rank with individual ID -> rank ID.
    inleaves : list[str]
        All inleaves of the current subtree.
    outleaves : list[str]
        All outleaves of the current subtree.
    log : str
        Log of results.
    tracking_dict : dict[str, int]
        Number of certain situations while determining the direction of HEs.

    Returns
    -------
    go_on : bool
        Should the process continue? False if there are problems constructing the tree.
    log : str
        Log of results.
    direction : int
        The direction of the transfer.
    """
    log += "\n3 - more?\t"

    # 1. Check number for grouping in individuals_per_rank -> how many appearances in gene family?
    # name is outside_tree, bc from 4 on only the occurrences outside the subtree are registered
    outside_tree = [individuals_per_rank[int(group)] for group in groups]

    # 2. Get grouping from out- and ingroup leaves
    leaf_gr = [tax_dict[int(leaf.split('.')[0])]
               for leaf in inleaves + outleaves]

    # 3. save how often the member groupings appear within the leaves
    leaf_gr = [leaf_gr.count(int(group)) for group in groups]

    # 4. Deduct amount of subtree leaves plus the pair itself from whole amount
    # now the list only contains the appearance outside the current subtree
    outside_tree[0] -= leaf_gr[0] + 1
    outside_tree[1] -= leaf_gr[1] + 1
    # if int == 0 -> the grouping appears not outside the subtree
    # if int > 0  -> the grouping appears outside the subtree

    #############

    # A) Both NOT outside the subtree?
    # -> STOP, can't determine: further loops won't give an outgroup as well
    # For some: Perhaps there wasn't even a transfer, maybe only neighbors with close similarity

    if outside_tree[0] == 0:        # geneAs group does not appear outside the subtree S
        if outside_tree[1] == 0:    # groupB not outside S
            log += "Both appear on same levels -> direction can't be determined."
            tracking_dict["3a"] += 1
            return False, log, 0  # go_on, log, direction

        #########

        # B) One outside, one not
        # original thought: one has other group members with whom it is NOT grouped, so the other one HAS to be the
        #                   donor and is surely the outgroup in a few steps
        # BUT what if it is actually case A) and that one outside is unrelated, i.e. just another HGT?

        # -> to prevent this: go another round of the circle to see if the outsider is now in the outgroup
        # If yes: it is the donor. If no (aka both absent): it is either an HGT itself or more complicated -> 0

        # What about OLD fucked up situations like E&C alone, A in other group: E->A, A->C; Program: C->A

        else:                       # groupB outside S
            # log = "".join([log, "Only ", str(groups[1]), " is outside the subtree."])
            tracking_dict["3b"] += 1
            tracking_dict["3c"] = 1
            return True, log, None  # go_on, log, direction

    else:                           # groupA outside S
        if outside_tree[1] == 0:    # groupB not outside S
            # log = "".join([log, "Only ", str(groups[0]), " is outside the subtree."])
            tracking_dict["3b"] += 1
            tracking_dict["3c"] = 1
            return True, log, None  # go_on, log, direction

        #########

        # C) Both also appear outside the current subtree -> continue, further steps may help

        else:                       # groupB outside S
            # log += "Both groupings exist outside the current subtree."
            tracking_dict["3d"] += 1
            return True, log, None  # go_on, log, direction


# ______________________________________________________________________________________________________________________


def main():
    pass


if __name__ == "__main__":
    main()
