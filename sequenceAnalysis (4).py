class NucParams:
    """
    Analyzes nucleotide, codon, and amino acid compositions
    based on the input sequence. For each codon, if it is found in the codon dictionary, 
    it is converted to amino acid and both the codon and amino acid counts are updated.
    """

    rnaCodonTable = {
    # RNA codon table
    # U
    'UUU': 'F', 'UCU': 'S', 'UAU': 'Y', 'UGU': 'C',  # UxU
    'UUC': 'F', 'UCC': 'S', 'UAC': 'Y', 'UGC': 'C',  # UxC
    'UUA': 'L', 'UCA': 'S', 'UAA': '-', 'UGA': '-',  # UxA
    'UUG': 'L', 'UCG': 'S', 'UAG': '-', 'UGG': 'W',  # UxG
    # C
    'CUU': 'L', 'CCU': 'P', 'CAU': 'H', 'CGU': 'R',  # CxU
    'CUC': 'L', 'CCC': 'P', 'CAC': 'H', 'CGC': 'R',  # CxC
    'CUA': 'L', 'CCA': 'P', 'CAA': 'Q', 'CGA': 'R',  # CxA
    'CUG': 'L', 'CCG': 'P', 'CAG': 'Q', 'CGG': 'R',  # CxG
    # A
    'AUU': 'I', 'ACU': 'T', 'AAU': 'N', 'AGU': 'S',  # AxU
    'AUC': 'I', 'ACC': 'T', 'AAC': 'N', 'AGC': 'S',  # AxC
    'AUA': 'I', 'ACA': 'T', 'AAA': 'K', 'AGA': 'R',  # AxA
    'AUG': 'M', 'ACG': 'T', 'AAG': 'K', 'AGG': 'R',  # AxG
    # G
    'GUU': 'V', 'GCU': 'A', 'GAU': 'D', 'GGU': 'G',  # GxU
    'GUC': 'V', 'GCC': 'A', 'GAC': 'D', 'GGC': 'G',  # GxC
    'GUA': 'V', 'GCA': 'A', 'GAA': 'E', 'GGA': 'G',  # GxA
    'GUG': 'V', 'GCG': 'A', 'GAG': 'E', 'GGG': 'G'   # GxG
    }

    dnaCodonTable = {key.replace('U', 'T'): value for key, value in rnaCodonTable.items()} # DNA codon table

    def __init__(self, inString=''):
        ''' Initializes dictionaries and adds the input sequence. '''
        self.nucCompDict = {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'U': 0, 'N': 0} # Dictionary to store nucleotide composition
        self.aaCompDict = {aa: 0 for aa in self.rnaCodonTable.values()} # Dictionary to store amino acid composition
        self.codonCompDict = {codon: 0 for codon in self.rnaCodonTable.keys()} # Dictionary to store codon composition
        self.addSequence(inString) # Add input sequence to the instance

    def addSequence(self, inSeq):
        '''  Adds a DNA or RNA sequence to the NucParams object and 
        updates the nucleotide, amino acid, and codon compositions.'''

        seq = ''.join(inSeq.split()).upper() # Remove spaces and convert to uppercase
        
        # Iterate through the sequence and update nucleotide composition dictionary
        for base in seq:
            if base in self.nucCompDict:
                self.nucCompDict[base] += 1 
                
        # Extract codons from the sequence and update codon and amino acid composition dictionaries
        aminoAcid = []
        newAA =  [seq[i:i+3] for i in range(0, len(seq), 3)]  # Create a list of codons by iterating over the sequence with a step of 3
        for codons in newAA:
            codons = codons.replace('T','U') # Convert 'T' to 'U' to get RNA codon
            if codons in self.codonCompDict: # Check if the codon is present in the codon composition dictionary
                self.codonCompDict[codons] += 1

                aa = self.rnaCodonTable[codons] # Retrieve the corresponding amino acid for the codon
                self.aaCompDict[aa] += 1 # Update the count for the amino acid in the amino acid composition dictionary


    def aaComposition(self):
        ''' Returns the amino acid composition of the analyzed sequence as a dictionary.'''
        return self.aaCompDict

    def nucComposition(self):
        ''' Returns the nucleotide composition of the analyzed sequence as a dictionary.'''
        return self.nucCompDict

    def codonComposition(self):
        ''' Returns the codon composition of the analyzed sequence as a dictionary.'''
        return self.codonCompDict

    def nucCount(self):
        '''  Returns the total number of nucleotides in the analyzed sequence.'''
        return sum(self.nucCompDict.values())

class ProteinParam :
    ''' 
    Calculates various parameters for a given protein sequence.
    Input: Protein sequence
    Output: amino acid count, molecular weight, molar extinction coefficient, mass extinction coefficient, theoretical pI, 
    and amino acid composition.
    
    '''
    
    def __init__ (self, protein):
        ''' Initializes a ProteinParam object with the given protein sequence.'''  
        self.protein = protein.upper() #Stores the protein sequence as a string
        self.aaCompositionDict = {aa:0 for aa in "ACDEFGHIKLMNPQRSTVWY"} #Dictionary to count amino acid occurrences
        for aa in self.protein:
            if aa in 'ACDEFGHILKMNPQRSTVYW': # Count only valid amino acids
                self.aaCompositionDict[aa] = self.protein.count(aa)

    def aaCount (self):
        ''' Counts the number of amino acids in the protein sequence.'''
        count = 0
        for aa in self.protein:
            if aa in 'ACDEFGHILKMNPQRSTVYW': # Count only valid amino acids
                count+=1
        return count
                
    def _charge_ (self,pH):
        ''' Computes the net charge of the protein at a given pH.'''
        aa2chargePos = {'K': 10.5, 'R':12.4, 'H':6} #pKa of positively charged Amino Acids
        aa2chargeNeg = {'D': 3.86, 'E': 4.25, 'C': 8.33, 'Y': 10} #pKa of negatively charged Amino acids
        aaNterm = 9.69 #pKa of the N termini
        aaCterm = 2.34 #pKa of the C termini

        # Initialize variables to store net positive and negative charges
        netPosCharge = 0
        netNegCharge = 0
        for aa in "".join(set(self.protein)): # Iterate over unique amino acids in the protein sequence
                if aa in aa2chargePos and aa in self.aaCompositionDict.keys():
                    pKaPos = aa2chargePos[aa] # Get the pKa for the positively charged state
                    netPosCharge += (self.aaCompositionDict[aa]*(10**pKaPos/(10**pKaPos + 10**pH)))
                elif aa in aa2chargeNeg and aa in self.aaCompositionDict.keys():
                    pKaNeg = aa2chargeNeg[aa] # Get the pKa for the negatively charged state
                    netNegCharge += (self.aaCompositionDict[aa]*(10**pH/(10**pKaNeg + 10**pH)))
                    
        # Contributions of N-terminus and C-terminus           
        netPosCharge += (10**aaNterm / (10**aaNterm + 10**pH))
        netNegCharge += (10**pH / (10**aaCterm + 10**pH))

        netCharge = netPosCharge - netNegCharge # Calculate the net charge by subtracting negative charge from positive charge
        return netCharge
           
    def pI (self):
        ''' 
        Calculates the theoretical isoelectric point (pI) of the protein. This method finds the pH 
        where the net charge is closest to zero by iteratively calculating the net charge at different pH values.
        '''
        bestpH = 0 # Initialize a variable to store the pH with the closest net charge to zero
        closestDist = float('inf') # Initialize a variable to track the closest distance to zero charge
        for pH in range(0, 1401): # Iterate through pH values from 0 to 14 in increments of 0.01
            charge = self._charge_(pH / 100) # Calculate the net charge at the current pH
            if abs(charge) < abs(closestDist):
                bestpH = pH/100
                closestDist = charge
        return round(bestpH,2)  # Round the best pH to two decimal places

    def aaComposition (self) :
        ''' Returns a dictionary containing the count of each amino acid in the protein.'''
        return self.aaCompositionDict

    def molarExtinction (self,Cystine=True):
        ''' Calculates the molar extinction coefficient of the protein at 280 nm.'''
        aa2abs280= {'Y':1490, 'W': 5500, 'C': 125} #  Dictionary containing molar extinction coefficients at 280 nm for Y, W, and C
        YFactor = self.aaCompositionDict['Y'] * aa2abs280['Y'] # Calculate the contribution of tyrosine residues
        WFactor = self.aaCompositionDict['W'] * aa2abs280['W'] # Calculate the contribution of tryptophan residues
        CFactor = self.aaCompositionDict['C'] * aa2abs280['C'] # Calculate the contribution of cysteine residues
        extinctionCoeff = YFactor + WFactor + CFactor # Sum the contributions to get the total extinction coefficient
        
        if Cystine == True:
            extinctionCoeff = YFactor + WFactor + CFactor
        else:
            extinctionCoeff = YFactor + WFactor
        return extinctionCoeff
    
    def massExtinction (self,Cystine=True):
        '''  Calculates the mass extinction coefficient of the protein.'''
        myMW =  self.molecularWeight()
        return self.molarExtinction(Cystine=True) / myMW if myMW else 0.0

    def molecularWeight (self):
        ''' Calculates the molecular weight of the protein.'''
        aa2mw = {
        'A': 89.093,  'G': 75.067,  'M': 149.211, 'S': 105.093, 'C': 121.158,
        'H': 155.155, 'N': 132.118, 'T': 119.119, 'D': 133.103, 'I': 131.173,
        'P': 115.131, 'V': 117.146, 'E': 147.129, 'K': 146.188, 'Q': 146.145,
        'W': 204.225,  'F': 165.189, 'L': 131.173, 'R': 174.201, 'Y': 181.189
        } #molecular weight of amino acids
        mwH2O = 18.015 # mol. weight of H2O (mwH2O)
        molWt = mwH2O
        for aa in "".join(set(self.protein)): # Iterate through unique amino acids in the protein sequence
            if aa in 'ACDEFGHILKMNPQRSTVYW':
                # Add the contribution of each amino acid, adjusted for water loss
                molWt = molWt + (self.protein.count(aa) * (aa2mw[aa] - mwH2O))
        return molWt

import sys
class FastAreader :
    ''' 
    Define objects to read FastA files.
    
    instantiation: 
    thisReader = FastAreader ('testTiny.fa')
    usage:
    for head, seq in thisReader.readFasta():
        print (head,seq)
    '''
    def __init__ (self, fname=None):
        '''contructor: saves attribute fname '''
        self.fname = fname
            
    def doOpen (self):
        ''' Handle file opens, allowing STDIN.'''
        if self.fname is None:
            return sys.stdin
        else:
            return open(self.fname)
        
    def readFasta (self):
        ''' Read an entire FastA record and return the sequence header/sequence'''
        header = ''
        sequence = ''
        
        with self.doOpen() as fileH:
            
            header = ''
            sequence = ''
            
            # skip to first fasta header
            line = fileH.readline()
            while not line.startswith('>') :
                line = fileH.readline()
            header = line[1:].rstrip()

            for line in fileH:
                if line.startswith ('>'):
                    yield header,sequence
                    header = line[1:].rstrip()
                    sequence = ''
                else :
                    sequence += ''.join(line.rstrip().split()).upper()

        yield header,sequence
