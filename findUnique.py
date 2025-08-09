#!/usr/bin/env python3
# Name: Vibha Rao (vrajeshr)
# Group Members: Penetha Jayakumar, Brandon Wong, Tim Lee
import sequenceAnalysis
'''
    Unique subset finder class for tRNA sequences

    getPowerSet() : find powerset of sequence
    getUnique() : find unique subsets by removing union of all powersets except this one
    getEssential() : compare all unique subsets and find minimum subsets
'''

class UniqueFinder:
    '''holds all power sets'''
    tRnaSets = []  # List to hold all power sets of tRNA sequences

    def __init__(self, sequence=""):
        self.sequence = sequence  # Initialize the sequence attribute

    
    def addSequence(self, newSequence):
        ''' Remove alignment characters from the input sequence '''
        newSequence = newSequence.replace("_", "").replace("-", "").replace(".", "")
        self.sequence = newSequence 
    def getPowerSet(self):
        '''Generate the power set of the sequence'''
        powerSet = set()  # Initialize an empty set to hold the power set
        for i in range(len(self.sequence)):
            for j in range(i + 1, len(self.sequence) + 1):
                powerSet.add(self.sequence[i:j])  # Add all substrings to the power set
        if powerSet not in self.tRnaSets:
            self.tRnaSets.append(powerSet)  # Add the power set to the list of tRNA sets
        return powerSet  

    def getUnique(self):
        ''' find unique subsets by removing the union of all other power sets '''
        allPowerSets = self.tRnaSets.copy()  # Make a copy of all power sets
        allPowerSets.remove(self.getPowerSet())  # Remove the current power set
        uniqueSequence = set(self.getPowerSet()).difference(*allPowerSets)  # Find unique subsets
        return uniqueSequence 

    '''find the essential subsets in unique ones'''
    def getEssentials(self):
        '''Find the essential subsets in unique ones'''
        nonEssential = set()  # Initialize an empty set to hold non-essential subsets
        uniqueSet = self.getUnique()  # Get the unique subsets

        for subset in uniqueSet:
            for seq in uniqueSet:
                if subset != seq and subset in seq:
                    nonEssential.add(seq)  # Add non-essential subsets to the set

        return uniqueSet - nonEssential  # Return essential subsets


def allindices(string, sub):
    '''Find all indexes for essential subsets'''
    i = 0  # Initialize the index counter
    listIndex = []  # Initialize an empty list to hold indexes
    while i <= len(string):
        index = string.find(sub, i)  # Find the next occurrence of the substring
        if index == -1:  # If no more occurrences are found, break the loop
            break
        if index not in listIndex:
            listIndex.append(index)  # Add the index to the list if it's not already present
        i += 1  # Move to the next index
    return listIndex 

def findUnique():
    '''Save all powersets, find essentials of each sequence, sort and print in correct format'''
    fastaReader = sequenceAnalysis.FastAreader()  
    uniqueFinder = UniqueFinder() 
    organizedFile = []  # Initialize an empty list to hold organized data

    for header, sequence in fastaReader.readFasta():
        # Iterate through each header and sequence pair from the FastA file
        organizedFile.append((header[8:11], header, sequence))  # Append organized data to the list
        uniqueFinder.addSequence(sequence)  # Add the sequence to the UniqueFinder object
        uniqueFinder.getPowerSet()  # Get the power set of the sequence
    organizedFile.sort()  

    for aa, header, sequence in organizedFile: # Iterate through each organized entry
        essentials = []  # Initialize an empty list to hold essential subsets
        uniqueFinder.addSequence(sequence)  # Add the sequence to the UniqueFinder object
        print(header)  
        print(uniqueFinder.sequence)  

        for essential in uniqueFinder.getEssentials(): # Iterate through each essential subset
            match = allindices(uniqueFinder.sequence, essential)  # Find all indexes of the essential subset
            for pos in match:
                tup = (essential, pos)  # Create a tuple with the essential subset and its position
                essentials.append(tup)  # Append the tuple to the list of essentials
        essentials.sort(key=lambda tup: tup[1])  # Sort the list of essentials by position
        for sub in essentials:
            print("{0}{1}".format(sub[1]*".", sub[0]))  # Print the essential subset with alignment characters

def main():
    findUnique()  # Call the findUnique function

if __name__ == "__main__":
    main()  # Execute the main function if the script is executed directly
