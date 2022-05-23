#!/usr/bin/env python
# coding: utf-8

""" Calculate pairwise identities from multiple alignments:
"""

from Bio import AlignIO
from io import StringIO
import csv
import multiprocessing as mp
import sys
import argparse
import logging
from os.path import basename
from os import makedirs
import time
from datetime import timedelta, datetime


def findSeqIdentities(alignment_in):
    seqIdentities = []
    NOGID = basename(alignment_in).split('.')[0]    # with eggNOG, the MSA file has the NOGID as the first field if the filename is considered as a period-separated string
    logger.debug('NOG ID is '+str(NOGID))
    alignment = AlignIO.read(alignment_in, "fasta")   # read the alignment from the MSA filepath which is `alignment_in`

    with open('monitorProgress_tempdir/' + str(NOGID)+'.templog', 'w') as templogFO:

        # for all aligned sequence pairs
        # (lower matrix triangle, change for j loop if full matrix is needed):
        for i in range(len(alignment)):
            alnseq1 = alignment[i]
            id1 = alnseq1.id
            seq1 = alnseq1.seq
            templogFO.write(str(datetime.now()) + ': processing pairs where first id is: '+str(id1) + '\n')
            templogFO.write(str(datetime.now()) + ': number of pairs will be: ' + str(len(range(i+1, len(alignment)))) + '\n')
            for j in range(i+1, len(alignment)):
                
                alnseq2 = alignment[j]
                id2 = alnseq2.id
                seq2 = alnseq2.seq
                

                # calculate pairwise identity
                ident = 0    # identical amino acid
                sub=0    # substitutions
                ins=0    # insertions/deletions
                for k in range(len(seq1)):
                    if (seq1[k] != '-') or (seq2[k] != '-') : # if either character is non gap
                        if (seq1[k] == seq2[k]) : # if characters are identical (can't both be gaps)
                            ident += 1
                        # if characters are non-identical, then either either it's an insertion, deletion, or substitution of an amino acid residue
                        elif (seq1[k] != seq2[k]):
                            sub += 1    # all insertions/deletions are counted as substitutions also
                            if '-' in [seq1[k],seq2[k]]:    # if either of characters are gaps
                                ins += 1    # count it as insertion/deletion
                            # print(seq1[k], '->', seq2[k])
                    

                # calculate percentage sequence identity w.r.t the len of shorter sequence
                # plus insertions and deletion (internal gaps)
                ident = 100 * ident / (min([len(str(seq1).replace('-','')), len(str(seq2).replace('-',''))]) + ins) 

                seqIdentities.append((NOGID, id1, id2, ident, sub, ins, min([len(str(seq1).replace('-','')), len(str(seq2).replace('-',''))])))
            templogFO.write(str(datetime.now()) + ': processed pairs where first id is: '+str(id1) + '\n')

    return seqIdentities


if __name__ == '__main__':

    start_time = time.time()
    # Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser()
    # General stuff
    parser.add_argument('--Input', '-i', required=True, type=str,
                        help="file with full-filepaths to trimmed fasta MSA files from eggNOG \n\
                        For example for taxonomy ID 1224, this is created by doing `tail -n +1 *trimmed*` in the directory `1224` after decompressing `1224_trimmed_algs.tar` in the downloaded data from eggNOG")
    parser.add_argument('--Output', '-o', required=True, type=str,
                        help="output dir, to contain files with columns `family, gene A, gene B, sequence identity, substitutions insertions and deletions, insertions, aa length of smaller gene`")

    args = parser.parse_args()

    # set up logger
    logger = logging.getLogger(__name__)

    logging.basicConfig(level=logging.DEBUG,
                        format='%(asctime)s %(name)-12s %(levelname)-8s %(message)s',
                        datefmt='%d %m %H:%M:%S',
                        filename=args.Output + '.log',
                        filemode='w')
    # define a Handler which writes INFO messages or higher to the sys.stderr
    console = logging.StreamHandler()
    console.setLevel(logging.INFO)
    # set a format which is simpler for console use
    formatter = logging.Formatter('%(name)-12s: %(levelname)-8s %(message)s')
    # tell the handler to use this format
    console.setFormatter(formatter)
    # add the handler to the root logger
    logger.addHandler(console)

    # add additional temporary logging directory for monitoring progress
    makedirs('monitorProgress_tempdir', exist_ok=True)

    # file with concatenated trimmed fasta files
    # created by doing `tail -n +1 *trimmed*` in the directory `1224` after decompressing `1224_trimmed_algs.tar`
    # 1224 is taxonomy ID of proteobacteria family
    concatenatedFPath = args.Input

    with open(concatenatedFPath, 'r') as concatAllFObj:
        # concatF is just a list of all (full)filepaths to the MSA files to be used for finding sequence identities
        concatF = [i.strip() for i in concatAllFObj.readlines()]
    logger.info(str(len(concatF)) +
                ' is the number of alignment files being used')

    # multiprocessing settings
    # set fraction threads as max number of threads to be used for multiprocessing
    maxThreads = int(mp.cpu_count()*0.9)
    if maxThreads == 0:
        maxThreads = 1   # at least use one thread

    # pooled worker processes to be used for multiprocessing
    pool = mp.Pool(processes=maxThreads)
    logger.info(str(maxThreads) + ' is the number of threads to be used')

    for seqIdentitiesL in pool.imap(findSeqIdentities, concatF):
        foutName = args.Output + '/' + seqIdentitiesL[0][0] + ".csv"
        with open(foutName, 'w') as seqIdentitiesFObj:
            outF = csv.writer(seqIdentitiesFObj, quoting=csv.QUOTE_ALL)
            logger.info('outF is ' + str(outF) + ' with filename: ' + foutName)
            outF.writerow(("family", "gene A", "gene B", "sequence identity", "substitutions insertions and deletions", "insertions", "aa length of smaller gene"))
            outF.writerows(seqIdentitiesL)
            logger.info('finished till ' + str(seqIdentitiesL[0][0]))

    logger.info('Process time taken from start to finish: ' +
                str(timedelta(seconds=time.time() - start_time)) )
