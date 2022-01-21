#!/usr/bin/env python3

from lib import informationCollector, hgtAnalyser
import argparse
from pathlib import Path
import time
import logging
import pandas as pd
import pickle


###############################

def main():

    # timer start
    start_time = time.time()

    # A. Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser()
    # General stuff
    parser.add_argument('--Mode', '-m', required=True,  # expected result: ["g", "a", "s", "p"] or subversion
                        type=lambda x: sorted([mode for mode in x.split(',')]),
                        help="Modus of the program. 'g' = gather and calculate pair data."
                             "'a' = analyze the pair data. 's' = supplement add info. 'p' = plot.")
    parser.add_argument('--ProjectName', '-name', required=False, default="Test", type=str,
                        help="Name of the project aka the name, the results folder should have.")
    parser.add_argument('--logginglevel', '-log', required=False, default="10", type=int,
                        help="Logging level. Choose from:\
                             0:verbose level,\
                              10:debug level (default),\
                              20:info level")
    # Mode g = gather
    parser.add_argument('--GeneTrees', '-gt', required=False, type=str, default="data/ExampleData/Trees.tsv",
                        help="Path to the gene tree file (in TSV format with family-ID and newick tree as the only two columns). Mode 'g' required.")
    parser.add_argument('--Range', '-r', required=False, default=[0, -1],
                        type=lambda r: [int(number)
                                        for number in r.split(',')],
                        help="Start and end indices of gene families to work on. Only mode g.")
    parser.add_argument('--TaxGroupings', '-tg', required=False, type=str, default="data/ExampleData/TaxaGroupings.csv",
                        help="Path to the CSV file with taxonomic groupings for the OTU members represented in the "
                             "gene trees. Only mode g.")
    parser.add_argument('--TaxRankVariant', '-tr', required=False, type=int, default=14,
                        help="(Integer) Which rank variant from the taxonomic groupings file is to be taken"
                             "(see documentation for formatting required for taxonomic groupings file)."
                             "Required for mode g.")
    parser.add_argument('--SequenceIdentities', '-si', required=False, type=str,
                        default="data/ExampleData/33958_sequenceIdentities",
                        help="Path to the dir with files containing the sequence identities for every pair in every gene tree: one CSV file per tree/family."
                             " Only mode g.")
    parser.add_argument('--IdentityThreshold', '-sit', required=False, default=[95.0, 97.0, 99.0],
                        type=lambda st: sorted(
                            [float(number) for number in st.split(',')]),
                        help="List of thresholds to determine if an alignment is similar enough for possible HGT events"
                             ". Input only relevant for mode g.")
    parser.add_argument('--SizeGroup', '-sg', required=False, type=int,
                        help="(Integer) Only calculate on families of a certain family size. Value must be out of "
                             "0-20.")
    # Mode s = supplement
    parser.add_argument('--Mapping', '-map', required=False, type=str, default="data/ExampleData/Mapping.txt",
                        help="Path to the mapping file in text format. Only mode s.")
    parser.add_argument('--Interaction', '-ia', required=False, type=str, default="data/ExampleData/Interaction.txt",
                        help="Path to the combined association scores file in text format. Only mode s.")
    parser.add_argument('--InteractionThreshold', '-iat', required=False, type=int, default=900,
                        help="(Integer) Threshold to determine if an association score is high enough to count."
                             "Given between 0-1000, represents probability.")
    parser.add_argument('--ChromosomePosition', '-cp', required=False, type=str,
                        default="data/ExampleData/ChromosomeLocalisations.tsv",
                        help="Path to the gene chromosome position file in TSV format. Only mode s.")
    parser.add_argument('--NeighborDistance', '-nd', required=False, type=int, default=1000,
                        help="(Integer) Distance in base pairs to determine if two genes on the same chromosome can be "
                             "regarded as neighbors. Only mode s.")
    # Mode p = plot
    parser.add_argument('--PlotPart', '-pp', required=False, default=["general", "basics", "thresholds", "supplements"],
                        type=lambda x: sorted([n for n in x.split(',')]),
                        help="What should be plotted? By default everything. general = Some general aspects. "
                             "basics = The basics of the program aka the general part of the HE analysis. "
                             "thresholds = Include the threshold specific basics. No effect without 'basics'."
                             "supplements = The supplementary data (if existing).")

    # -> hand down the args object containing all the information
    args = parser.parse_args()

    # Folder to save results in
    folder = Path("./results", args.ProjectName)
    folder_g = folder / "gatheredData"
    folder_a = folder / "analyzedData"
    folder_s = folder / "supplementedData"
    folder_p = folder / "plottedData"

    # ensure folder structure exists
    # parents=True: creates parents if necessary
    folder.mkdir(parents=True, exist_ok=True)

    # set up logger
    logger = logging.getLogger(__name__)

    logging.basicConfig(level=args.logginglevel,
                        format='%(asctime)s %(name)-12s %(levelname)-8s %(message)s',
                        datefmt='%d %m %H:%M:%S',
                        filename=Path(folder, args.ProjectName + '.log'),
                        filemode='w')
    # define a Handler which writes INFO messages or higher to the sys.stderr
    console = logging.StreamHandler()
    console.setLevel(20)    # console only get logging.INFO level logs
    # set a format which is simpler for console use
    formatter = logging.Formatter(
        '%(asctime)s %(name)-12s %(levelname)-8s %(message)s')
    # tell the handler to use this format
    console.setFormatter(formatter)
    # add the handler to the root logger
    logger.addHandler(console)

    ######

    # B. If program should gather the data
    if 'g' in args.Mode:

        logger.info('starting "gather" mode processes')

        gatheredHGTs = informationCollector.gather_hgts(args)
        with open(Path(folder, args.ProjectName + '.transfers'), 'w') as transfersFO:
            transfersFO.write(pd.concat(
                [v['pairs'] for k, v in gatheredHGTs.items()]).to_csv(index=False))
        with open(Path(folder, args.ProjectName + '.allGatheredInfo.pickle'), 'wb') as gatherPickleFO:
            pickle.dump(gatheredHGTs, gatherPickleFO)

    # C. If program should analyse data
    if "a" in args.Mode:
        if "g" not in args.Mode:
            with open(Path(folder, args.ProjectName + '.allGatheredInfo.pickle'), 'rb') as pickledFO:
                gatheredHGTs = pickle.load(pickledFO)
        analyzedHGTs, coTransfersDfs = hgtAnalyser.analyseHGTs(args, folder, gatheredHGTs)
        with open(Path(folder, args.ProjectName + '.allAnalysed.pickle'), 'wb') as analysedPickleFO:
            pickle.dump(analyzedHGTs, analysedPickleFO)
        with open(Path(folder, args.ProjectName + '.cotransfers.pickle'), 'wb') as cotransfersPickleFO:
            pickle.dump(coTransfersDfs, cotransfersPickleFO)



if __name__ == '__main__':

    main()
