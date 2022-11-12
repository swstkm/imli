#!/usr/bin/env python3

from subprocess import CalledProcessError, Popen
import time
from datetime import timedelta, datetime
import argparse
import glob

# Yield successive n-sized
# chunks from list l.
def divide_chunks(l, n):
      
    # looping till length l
    for i in range(0, len(l), n): 
        yield l[i:i + n]

def runMADInParallel(inputFilePath, madExecutable, nLines):

    # read in treesF
    with open(inputFilePath, 'r') as treesFO:
        treesF = treesFO.readlines()
        treesF = [i.strip() for i in treesF]

    lenTreesF = len(treesF)

    # split the list of treesF into chunks of 2000 lines each
    split_treesF = list(divide_chunks(treesF, nLines))

    # write out these split trees into two files each: 
    # one with first three columns and the other with just the fourth column that has the trees
    nwkSplitFiles = []
    infoSplitFiles = []
    nwkLogFilePaths = []
    for i, splitTreeLines in enumerate(split_treesF):
        # with open(inputFilePath+'.split.info.'+str(i+1), 'w') as splitOutFO:
        #     splitOutFO.write('\n'.join(['\t'.join(i.split()[:3]) for i in splitTreeLines]) + '\n')
        # infoSplitFiles.append(inputFilePath+'.split.info.'+str(i+1))   # track the filenames

        splitFilePath = inputFilePath+'.split.nwk.'+str(i+1)
        with open(splitFilePath, 'w') as splitOutFO:
            splitOutFO.write('\n'.join([i.split()[3] for i in splitTreeLines]) + '\n')
        nwkSplitFiles.append(splitFilePath)    # track the filenames
        nwkLogFilePaths.append(splitFilePath+'.stdout')
    
    # open file objects to write log to, for all the nwk split files
    nwkLogFileObjects = []
    for nwkLogFilePath in nwkLogFilePaths:
        nwkLogFileObjects.append(open(nwkLogFilePath, 'w'))
    # using subprocess.Popen, call MAD on all of these split newick files
    # `mad -n trees.nwk.1`
    commands = [([madExecutable, '-n', splitFilePath],nwkLogFileObjects[splitIndex]) for splitIndex, splitFilePath in enumerate(nwkSplitFiles)]
    # subprocess.Popen automatically runs in parallel since it calls all the commands separately at the same time
    childrenProcesses = [Popen(cmd, stdout=logFileObject, universal_newlines=True) for cmd, logFileObject in commands]
    # wait for them to complete, raise an exception if any of subprocesses fail
    print('MAD rooting just started')
    for process, cmd in zip(childrenProcesses, [i[0] for i in commands]):
        if process.wait() != 0:
           raise CalledProcessError(process.returncode, cmd)
    print('MAD rooting is finished')
    # close log file objects:
    for nwkLogFileObject in nwkLogFileObjects:
        nwkLogFileObject.close()

    # mad adds a `.rooted` at the end of the input filename, as the output filename
    outputFilenames = [i+'.rooted' for i in nwkSplitFiles]
    # combine the columns from the info files with the nwk.rooted files to prepare the final output file
    rootedSplitTreesF = []
    for i, splitTreeLines in enumerate(split_treesF):
        # read in the corresponding split nwk.rooted file
        with open(inputFilePath+'.split.nwk.'+str(i+1)+'.rooted', 'r') as rootedSplitFO:
            rootedSplitF = [i.strip() for i in rootedSplitFO.readlines()]
        # replace the fourth column (which contains the unrooted trees) with the rooted trees
        newsplitTreeLines = ['\t'.join(smline.split()[:3])+'\t'+rootedSplitF[lineIndex] for lineIndex, smline in enumerate(splitTreeLines)]
        rootedSplitTreesF.append('\n'.join(newsplitTreeLines))
    
    with open(inputFilePath + '.rooted', 'w') as rootedOutputFO:
        rootedOutputFO.write('\n'.join(rootedSplitTreesF) + '\n')
    # clean up the temporary files created during the process
    for splitFilePath in glob.glob('*split*'):
        p = Popen(['rm', splitFilePath])
        p.wait()


if __name__ == '__main__':

    start_time = time.time()
    # Catches and interprets the user input from the command line.
    parser = argparse.ArgumentParser()
    # General stuff
    parser.add_argument('--Input', '-i', required=True, type=str,
                        help="path to input file which should be in the eggNOG `_trees.tsv` format")
    parser.add_argument('--mad', '-m', required=False, type=str, default='mad',
                        help="path to MAD executable. Assumes mad is within $PATH by default, if this argument is not provided.")
    parser.add_argument('--nlines', '-n', required=False, type=int, default=500,
                        help="(Int) default=500. Number of lines that the input file will be split into for each split file. The smaller this number, the more number of processes that will be run in parallel, since each split file gets its own process")
    
    # parser.add_argument('--Output', '-o', required=True, type=str,
    #                     help="path to output files")

    args = parser.parse_args()

    runMADInParallel(args.Input, args.mad, args.nlines)

    print('Process time taken from start to finish: ' +
                str(timedelta(seconds=time.time() - start_time)) )