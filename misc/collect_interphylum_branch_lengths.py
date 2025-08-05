import warnings
import multiprocessing as mp
import pandas as pd
from itertools import combinations
from tqdm import tqdm
import argparse
import numpy as np
from loguru import logger

# ignore UserWarning about taxid being translated from x to y because of NCBI replacements
warnings.filterwarnings("ignore", category=UserWarning, message=".*taxid .* was translated into .*")
# ignore syntaxwarnings of ete3
warnings.filterwarnings("ignore", category=SyntaxWarning)
import ete3
ncbi = ete3.NCBITaxa()

def get_taxonomic_level(taxid, level):
    """Get the taxonomic name for a given taxid and level."""
    try:
        lineage = ncbi.get_lineage(taxid)
        ranks = ncbi.get_rank(lineage)
        taxid_to_name = ncbi.get_taxid_translator(lineage)
        for tax in lineage:
            if ranks.get(tax) == level:
                return taxid_to_name.get(tax, None)
    except Exception as e:
        logger.info(f"Error retrieving taxonomic level for {taxid} at {level}: {e}")
        return None


def process_tree(tree_nwk):
    try:
        tree = ete3.Tree(tree_nwk, format=1)
        branch_lengths = []
        num_pairs_tested = 0

        # Get all leaves and precompute taxon-phylum mappings
        leaves = tree.get_leaves()
        taxon_phylum_map = {leaf.name: all_taxa_phyla_dict.get(leaf.name.split('.')[0]) for leaf in leaves}

        leaf_combinations = combinations(tree.get_leaves(), 2)  # Use combinations to avoid duplicate pairs
        if len(list(combinations(tree.get_leaves(), 2))) > 1e8:
            # informative logging if there are too many pairs
            logger.info(f"Processing tree with {len(tree.get_leaves())} leaves, which is {len(list(combinations(tree.get_leaves(), 2)))} unique pairs. This may take a while.")

        # Use itertools.combinations to iterate over all unique pairs of leaves
        for leaf1, leaf2 in combinations(tree.get_leaves(), 2):
            # Get the gene names and their corresponding taxa
            geneA, geneB = leaf1.name, leaf2.name
            taxonA, taxonB = geneA.split('.')[0], geneB.split('.')[0]

            # Check if the taxa are from different phyla
            if taxon_phylum_map[geneA] != taxon_phylum_map[geneB]:
                # Get the branch length between the two genes
                branch_length = tree.get_distance(leaf1, leaf2)
                branch_lengths.append(branch_length)
                num_pairs_tested += 1

        return (0, branch_lengths, num_pairs_tested)
    except Exception as e:
        logger.error(f"Error processing tree: {e}")
        return (1, [], 0)

# set up loguru
logger.add("/root/imli/notebooks/interphylum_branch_lengths.log", rotation="10 MB", level="INFO")
# errors will be logged to a separate file
logger.add("/root/imli/notebooks/interphylum_branch_lengths.err", rotation="10 MB", level="ERROR")
logger.info("Starting interphylum branch length calculation")

members_tsv_file = "/root/2_Bacteria_202210/min10TaxaMax2000Genes/2_members_subset.tsv"
members_df = pd.read_csv(members_tsv_file, sep='\t', header=0, usecols=[1, 2, 3, 5], names=['family', 'number of genes', 'number of taxa', 'comma_separated_taxa_list'])
trees_nwks_file = "/root/2_Bacteria_202210/min10TaxaMax2000Genes/2.trees_subset.nwk.rooted"

# first extract lineages of all the taxa in the members_df
members_df['taxa'] = members_df['comma_separated_taxa_list'].apply(lambda x: x.split(',') if isinstance(x, str) else [])
all_taxa_list = members_df['taxa'].explode().unique().tolist()
logger.info(f"Extracted {len(all_taxa_list)} unique taxa from members_df")
# get the phylum info of all taxa
all_taxa_phyla_dict = {taxon: get_taxonomic_level(taxon, 'phylum') for taxon in all_taxa_list if taxon}

# read the trees file
with open(trees_nwks_file, 'r') as f:
    trees_nwk = f.readlines()
logger.info(f"Loaded {len(trees_nwk)} trees from {trees_nwks_file}")

# use multiprocessing to process the trees in parallel
with mp.Pool(processes=500) as pool:
    results = list(tqdm(pool.imap(process_tree, trees_nwk), total=len(trees_nwk), desc="Processing trees"))

# number of trees where exception was raised
num_exceptions = sum(1 for result in results if result[0] != 0)
logger.info(f"Number of trees where exception was raised: {num_exceptions}")

# calculate FWER
# collect all branch lengths from successful results
branch_lengths = [length for status, lengths, _ in results if status == 0 for length in lengths]
num_pairs_tested = sum(num for status, _, num in results if status == 0)
logger.info(f"Total number of gene pairs tested across all trees: {num_pairs_tested}")
average_branch_length = np.mean(branch_lengths) if branch_lengths else 0
logger.info(f"Average branch length across all trees: {average_branch_length:.4f} substitutions per AA site")

# save branch lengths to a text file
with open("/root/imli/notebooks/interphylum_branch_lengths.txt", 'w') as f:
    f.write("\n".join(map(str, branch_lengths)))

logger.info("Branch lengths saved to /root/imli/notebooks/interphylum_branch_lengths.txt")