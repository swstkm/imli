#!/usr/bin/env python3
# coding: utf-8

""" Calculate pairwise identities from multiple alignments:
"""

from Bio import AlignIO
from io import StringIO
import csv
import multiprocessing as mp
import sys
import argparse
from os.path import basename
from os import makedirs
import time
from datetime import timedelta, datetime

from loguru import logger
logger.remove()

def findSeqIdentities(input_args):
    alignment_in, seqIDThreshold, outputDir = input_args
    seqIdentities = []
    # with eggNOG, the MSA file has the NOGID as the first field if the filename is considered as a period-separated string
    NOGID = basename(alignment_in).split('.')[0]
    logger.debug('NOG ID '+str(NOGID) + ' is now being processed')
    # read the alignment from the MSA filepath which is `alignment_in`
    alignment = AlignIO.read(alignment_in, "fasta")

    with open('monitorProgress_tempdir/' + str(NOGID)+'.templog', 'w') as templogFO:

        # for all aligned sequence pairs
        # (lower matrix triangle, change for j loop if full matrix is needed):
        for i in range(len(alignment)):
            alnseq1 = alignment[i]
            id1 = alnseq1.id
            seq1 = alnseq1.seq
            templogFO.write(
                str(datetime.now()) + ': processing pairs where first id is: '+str(id1) + '\n')
            templogFO.write(str(datetime.now()) + ': number of pairs will be: ' +
                            str(len(range(i+1, len(alignment)))) + '\n')
            for j in range(i+1, len(alignment)):

                alnseq2 = alignment[j]
                id2 = alnseq2.id
                seq2 = alnseq2.seq

                # calculate pairwise identity
                seqZip = list(zip(seq1._data, seq2._data))

                # calculate pairwise identity
                # identical amino acid
                ident = len([i for i in seqZip if (
                    i[0] == i[1]) and i[0] != '-'])
                indel = len([i for i in seqZip if (i[0] != i[1])
                            and ('-' in i)])    # insertion/deletion

                # calculate percentage sequence identity w.r.t the len of shorter sequence
                # plus insertions and deletion (internal gaps)
                ident = 100 * ident / \
                    (min([len(str(seq1).replace('-', '')),
                     len(str(seq2).replace('-', ''))]) + indel)

                if ident >= seqIDThreshold:
                    # substitutions
                    sub = len([i for i in seqZip if (i[0] != i[1])
                              and i[0] != '-' and i[1] != '-'])
                    # append data
                    seqIdentities.append((NOGID, id1, id2, ident, sub, indel, min(
                        [len(str(seq1).replace('-', '')), len(str(seq2).replace('-', ''))])))
                else:
                    continue
            templogFO.write(
                str(datetime.now()) + ': processed pairs where first id is: '+str(id1) + '\n')

    if seqIdentities == []:
        logger.debug(
            NOGID + ' has no pairs above threshold. Skipping this gene family.')
        return (NOGID, 88)
    else:
        foutName = outputDir + '/' + NOGID + ".csv"
        with open(foutName, 'w') as seqIdentitiesFObj:
            outF = csv.writer(seqIdentitiesFObj, quoting=csv.QUOTE_ALL)
            logger.debug('Writing output for ' + NOGID +
                        ' to filename: ' + foutName)
            outF.writerow(("family", "gene A", "gene B", "sequence identity",
                          "substitutions", "insertions", "aa length of smaller gene"))
            outF.writerows(seqIdentities)
            logger.debug('finished writing CSV file for ' + str(NOGID))

    return (NOGID, 0)


if __name__ == '__main__':

    start_time = time.time()
    # Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser()
    # General stuff
    parser.add_argument('--Input', '-i', required=True, type=str,
                        help="file with full-filepaths to trimmed fasta MSA files from eggNOG \n\
                        For example for taxonomy ID 1224, this is created by doing `tail -n +1 *trimmed*` in the directory `1224` after decompressing `1224_trimmed_algs.tar` in the downloaded data from eggNOG")
    parser.add_argument('--Thr', '-t', default=80, required=False, type=int,
                        help="threshold integer value for percentage sequence identity, such that gene pairs below this percentage sequence identity value are not written out to the file")
    parser.add_argument('--Output', '-o', required=True, type=str,
                        help="output dir, to contain files with columns `family, gene A, gene B, sequence identity, substitutions, insertions, aa length of smaller gene`")
    parser.add_argument('--Threads', '-thr', required=True, type=int,
                        help="(Integer) Number of threads to use for subprocesses. Each subprocess calculates the HGTs for a single gene family.")
    
    args = parser.parse_args()

    logger.add(args.Output + '.log', level=10, mode='w', enqueue=True)
    logger.add(sys.stdout, level=20)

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
    # add the additional arguments to be given to the multiprocessing pool, along with concatF
    argumentsForPool = list(
        zip(concatF, [args.Thr]*len(concatF), [args.Output]*len(concatF)))

    # multiprocessing settings
    # set fraction threads as max number of threads to be used for multiprocessing
    maxThreads = int(args.Threads)
    if maxThreads == 0:
        sys.exit(0)

    # pooled worker processes to be used for multiprocessing
    pool = mp.Pool(processes=maxThreads)
    logger.info(str(maxThreads) + ' is the number of threads to be used')

    for returnedValue in pool.imap(findSeqIdentities, argumentsForPool):
        nogID, exitCode = returnedValue
        if exitCode == 0:
            logger.debug('Processed '+str(nogID)+' :successful')
        elif exitCode == 88:
            logger.debug('Processed '+str(nogID) +
                        ' :skipped writing out because of threshold')
        else:
            raise Exception(
                'incorrect exit code from worker process for ID: '+nogID)

    logger.info('Process time taken from start to finish: ' +
                str(timedelta(seconds=time.time() - start_time)))
