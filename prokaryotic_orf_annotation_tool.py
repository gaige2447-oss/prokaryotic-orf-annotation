#!/usr/bin/env python3
import argparse
import Bio.SeqIO
import Bio.Seq
import subprocess
import csv
#Input and parsing
parser = argparse.ArgumentParser(description="Prokaryotic annotation tool for prokaryotes")
parser.add_argument("fasta", type=str, nargs="+", help="One or more FASTA files for intput")
parser.add_argument("--start","-s",action="store_true",help="Optional choice of only taking ORFs that begin with a start codon and end with a stop codon")
parser.add_argument("--min_length","-m",default=100,type=int,help="Optional choice of minimum size of sequence length of an ORF. Default is 100")
parser.add_argument("--seq_type","-t", nargs="+", type=str, required=True, help="Required definition of sequence type. use dna, or rna.")
parser.add_argument("--data_base","-d", type=str, required=True, help="Required reference file to create a BLASTp database")
parser.add_argument("--translation_table","-tt", type=int, default=1, help="Select translation table. Default is 1")
args = parser.parse_args()
#check if each sequence type has been specified
if len(args.fasta) != len(args.seq_type):
    print("Error: You must specify sequence type for each FASTA file")
    exit()
#create list to organize sequences aand headers based on sequence type.
dna_seq_list =[]
dna_headers = []
rna_headers = []
rna_seq_list = []
#Using Bio.SeqIO, read each fasta file, store headers in seq_headers, and sequences inside of seq_list. Corresponding headers and sequences will have matching indices.
for idx, fasta_file in enumerate(args.fasta):
    seq_type = args.seq_type[idx]
    try:
        for record in Bio.SeqIO.parse(fasta_file, "fasta"):
            if seq_type.lower() == "dna":
                dna_headers.append(record.description)
                dna_seq_list.append(record.seq)
            elif seq_type.lower() == "rna":
                rna_headers.append(record.description)
                rna_seq_list.append(record.seq)
    except IOError:
        print("Error reading {0}".format(fasta_file))
#Sequence validation. Assuming common IUPAC sequence alphabets. Invalid seqeunces will not be further processed and reported.
def validate_sequence(sequence,seq_type):
    valid_dna = set("ACGTRYSWKMBDHVN")
    valid_rna = set("ACGURYSWKMBDHVN")
    if seq_type.lower() == "dna":
        invalid = set(sequence.upper()).difference(valid_dna)
        if len(invalid) > 0:
            return False
        else:
            return True
    elif seq_type.lower() == "rna":
        invalid = set(sequence.upper()).difference(valid_rna)
        if len(invalid) > 0:
            return False
        else:
            return True
    else:
        return False
valid_dna_sequences = []
valid_dna_headers = []
valid_rna_sequences = []
valid_rna_headers = []
invalid_dna_sequences = []
invalid_dna_headers = []
invalid_rna_sequences = []
invalid_rna_headers = []
#seperate headers and sequences into valid and invalid list. valid list will be further processed, and invalid list will be reported.
for idx, seq in enumerate(dna_seq_list):
    if validate_sequence(seq, "dna") == True:
        valid_dna_sequences.append(seq)
        valid_dna_headers.append(dna_headers[idx])
    else:
        invalid_dna_sequences.append(seq)
        invalid_dna_headers.append(dna_headers[idx])
for idx, seq in enumerate(rna_seq_list):
    if validate_sequence(seq, "rna") == True:
        valid_rna_sequences.append(seq)
        valid_rna_headers.append(rna_headers[idx])
    else:
        invalid_rna_sequences.append(seq)
        invalid_rna_headers.append(rna_headers[idx])
#Validation Summary
print("DNA:\n\tValid sequences: {0}\n\tInvalid sequences: {1}".format(len(valid_dna_sequences), len(invalid_dna_sequences)))
print("RNA:\n\tValid sequences: {0}\n\tInvalid sequences: {1}".format(len(valid_rna_sequences), len(invalid_rna_sequences)))
if len(invalid_dna_headers) + len(invalid_rna_headers) > 0:
    print("Invalid records:")
for header in invalid_dna_headers:
    print("\tDNA: {0}".format(header))
for header in invalid_rna_headers:
    print("\tRNA: {0}".format(header))

#ORF class to further organize details about each ORF. Class Composition --> sources will be listed. primarily used https://www.geeksforgeeks.org/python/inheritance-and-composition-in-python/
class ORF:
    def __init__(self,header,sequence, start, end, frame, strand):
        self.header = header
        self.sequence = sequence
        self.start = start
        self.end = end
        self.frame = frame
        self.strand = strand
        self.protein_sequence = None
        self.annotation = None
        self.evalue = None
        self.gen_start = None
        self.gen_end = None
        self.id = None
    #Instance method to translate ORF sequence and populate self.protein_sequence, and to remove "*" at the end.
    def translate_orfs(self):
        self.protein_sequence = Bio.Seq.Seq(self.sequence).translate(table=args.translation_table).rstrip("*")
        return self.protein_sequence
#SequenceRecord class to keep data organized and to easily conceptualize.
class SequenceRecord:
    def __init__(self, header, sequence, sequence_type):
        self.header = header
        self.sequence = sequence
        self.sequence_type = sequence_type
        self.reading_frames = []
        self.orfs = []
        self.sequence_length = len(self.sequence)
    #Instance method to generate reading frames for every instance of SequenceRecord.
    def generate_reading_frames(self):
        sequence = self.sequence
        frame_1 = sequence
        frame_2 = sequence[1:]
        frame_3 = sequence[2:]
        if self.sequence_type.lower() == "dna":
            rev_comp = Bio.Seq.Seq(sequence).reverse_complement()
        if self.sequence_type.lower() == "rna":
            rev_comp = Bio.Seq.Seq(sequence).reverse_complement_rna()
        frame_4 = rev_comp
        frame_5 = rev_comp[1:]
        frame_6 = rev_comp[2:]
        self.reading_frames = [frame_1,frame_2,frame_3,frame_4,frame_5,frame_6]
        return self.reading_frames

    #Instance method to find ORFs in each reading frame.
    def find_orfs(self, min_length, require_start):
        self.orfs = []
        #using common start/stop codons
        start_codons = ["ATG","AUG"]
        stop_codons = ["TAA","TAG","TGA","UAA","UAG","UGA"]
        sequences = self.reading_frames
        #iterate through each sequence of self.reading_frames
        for idx, sequence in enumerate(sequences):
            sequence = sequence.upper()
            #identifying frame number and strand
            frame_number = idx + 1
            strand = "+" if frame_number <= 3 else "-"
            #find ORF coordinates if a start codon is required in the ORF
            start_pos = []
            stop_pos = []
            orf_pos = []
            if require_start == True:
                #len(sequence)-2 will set the stopping point for the loop so that the last codon will have 3 nucleotides.
                for pos in range(0,len(sequence)-2,3):
                    codon = sequence[pos:pos+3]
                    if codon in start_codons:
                        start_pos.append(pos)
                    if codon in stop_codons:
                        stop_pos.append(pos)
                for start in start_pos:
                    for stop in stop_pos:
                        if stop > start:
                            orf_pos.append((start,stop+3))
                            break
            #find ORF coordinates if a start codon is not required in the ORF.
            else:
                start = 0
                for pos in range(0,len(sequence)-2,3):
                    codon = sequence[pos:pos+3]
                    if codon in stop_codons:
                        orf_pos.append((start, pos + 3))
                        start = pos + 3
                #Include trailing nucleotides after the last stop codon.
                if start < len(sequence):
                    end = len(sequence) - ((len(sequence) - start) % 3)
                    orf_pos.append((start,end))
            #Filter out positions that dont meet the required minimum length. orf_pos is a list of tuples.
            valid_orf_pos = []
            for coordinate in orf_pos:
                if coordinate[1] - coordinate[0] >= min_length:
                    valid_orf_pos.append(coordinate)
            #Extract sequences using the filtered coordinates
            orf_sequences = []
            for coordinate in valid_orf_pos:
                start = coordinate[0]
                end = coordinate[1]
                orf_sequences.append(sequence[start:end])
            #Instantiate each orf as instance of ORF and append the objects self.orfs
            for idx_2, seq in enumerate(orf_sequences):
                orf = ORF(self.header,seq,valid_orf_pos[idx_2][0],valid_orf_pos[idx_2][1],frame_number,strand)
                self.orfs.append(orf)
    #Instance method to convert frame coordinates to genomic coordinates for the GFF file. Look at notes for coordinate conversion for each frame.
    def convert_coordinates(self):
        length = self.sequence_length
        for orf in self.orfs:
            if orf.frame == 1:
                orf.gen_start = orf.start + 1
                orf.gen_end = orf.end
            elif orf.frame == 2:
                orf.gen_start = orf.start + 2
                orf.gen_end = orf.end + 1
            elif orf.frame == 3:
                orf.gen_start = orf.start + 3
                orf.gen_end = orf.end + 2
            elif orf.frame == 4:
                orf.gen_start = length - orf.end + 1
                orf.gen_end = length - orf.start
            elif orf.frame == 5:
                orf.gen_start = length - orf.end
                orf.gen_end = length - orf.start - 1
            else:
                orf.gen_start = length - orf.end - 1
                orf.gen_end = length - orf.start - 2

#Instantiate each valid FASTA header as an instance of class SequenceRecord and store into an associated sequence type list.
valid_dna_records = []
valid_rna_records = []
for idx, seq in enumerate(valid_dna_sequences):
    record = SequenceRecord(valid_dna_headers[idx],seq,"dna")
    valid_dna_records.append(record)
for idx, seq in enumerate(valid_rna_sequences):
    record = SequenceRecord(valid_rna_headers[idx],seq,"rna")
    valid_rna_records.append(record)
#Call the generate_reading_frames() instance method on each instance
for record in valid_dna_records:
    record.generate_reading_frames()
for record in valid_rna_records:
    record.generate_reading_frames()
#Call the find_orfs() instance method on each instance
for record in valid_dna_records:
    record.find_orfs(args.min_length,args.start)
for record in valid_rna_records:
    record.find_orfs(args.min_length,args.start)
#Call the convert_coordinates instance method on each SequenceRecord
for record in valid_dna_records:
    record.convert_coordinates()
for record in valid_rna_records:
    record.convert_coordinates()
#Call the translate_orfs() instance method on each orf object and append them to a new list if they are not empty.
translated_orfs = []
for record in valid_dna_records:
    for orf in record.orfs:
        orf.translate_orfs()
        if orf.protein_sequence:
            translated_orfs.append(orf)
for record in valid_rna_records:
    for orf in record.orfs:
        orf.translate_orfs()
        if orf.protein_sequence:
            translated_orfs.append(orf)
#Write proteins onto a file in fasta format. #ID should look something like NC_000913.3_ORF1_frame1_+ and description should be the header. Also create a dictionary for later processing
records = []
orf_lookup = {}
for idx,orf in enumerate(translated_orfs):
    identification = orf.header.split()
    orf.id = "{0}_ORF{1}_Frame{2}_{3}".format(identification[0],idx + 1,orf.frame,orf.strand)
    protein_record = Bio.SeqRecord.SeqRecord(id = orf.id, seq = orf.protein_sequence, description = orf.header)
    records.append(protein_record)
    orf_lookup[orf.id] = orf
print("Number of ORFs found:",len(translated_orfs))
Bio.SeqIO.write(records,"blastp_query.fasta", "fasta")
#Use subprocess to create a blastp database.
blastp_create_db = subprocess.run("makeblastdb -in {0} -dbtype prot -out reference_db".format(args.data_base), shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
if blastp_create_db.returncode == 0:
    print("BLAST database created successfully")
    print("Running BLASTp")
else:
    print(blastp_create_db.stderr.decode("ascii"))
#Use subprocess to run blastp on file(s) of interest, using "-outfmt 6" to get the results in tabular format for later processing using csv.
run_blastp = subprocess.run("blastp -query blastp_query.fasta -db reference_db -evalue 1e-6 -out blastp_results.tsv -outfmt 6", shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
if run_blastp.returncode == 0:
    print("BLASTp succesfully ran!")
else:
    print(run_blastp.stderr.decode("ascii"))
#Extract important information from blastp_results.tsv and store inside of best_hits
best_hits = {}
try:
    with open("blastp_results.tsv", "r") as file:
        reader = csv.reader(file, delimiter = "\t")
        for row in reader:
            query_id = row[0]
            subject_id = row[1]
            evalue = float(row[10])
            if query_id not in best_hits:
                best_hits[query_id] = [subject_id, evalue]
            else:
                if evalue < best_hits[query_id][1]:
                    best_hits[query_id] = [subject_id, evalue]
except IOError:
    print("Error reading file")
#Instantiate orf.annotation and orf.evalue using the best_hits and orf_lookup dictionaries
for query in best_hits:
    orf = orf_lookup[query]
    subject_id = best_hits[query][0]
    evalue = best_hits[query][1]
    orf.annotation = subject_id
    orf.evalue = evalue
#Write the GFF file
sequence_records = valid_dna_records
sequence_records.extend(valid_rna_records)
try:
    with open("annotated_orfs.gff", "w") as file:
        file.write("##gff-version 3\n")
        for record in sequence_records:
            for orf in record.orfs:
                if orf.annotation != None:
                    details = "ID={0};protein_id={1};evalue={2}".format(orf.id,orf.annotation,orf.evalue)
                    file.write("{0}\tBLASTp\tCDS\t{1}\t{2}\t.\t{3}\t0\t{4}\n".format(record.header.split()[0],orf.gen_start,orf.gen_end,orf.strand,details))
    print("Processing complete. Saved results as annotated_orfs.gff")
except IOError:
    print("Error writing annotated_orfs.gff")
#Write summary details
try:
    with open("orf_summary.tsv", "w") as file:
        file.write("ORF Summary Report\n")
        for record in sequence_records:
            for orf in record.orfs:
                file.write("Sequence_ID: {0}\tORF_ID: {1}\tStart: {2}\tEnd: {3}\tStrand: {4}\tReading_Frame: {5}\tORF_Length: {6}\tProtein_Length: {7}\tAnnotation: {8}\tEvalue: {9}\n".format(record.header.split()[0],orf.id,orf.gen_start,orf.gen_end,orf.strand,orf.frame,len(orf.sequence),len(orf.protein_sequence),orf.annotation,orf.evalue))
except IOError:
    print("Error writing orf_summary.tsv")

try:
    with open("run_summary.txt", "w") as file:
        file.write("Run Summary Report\n")
        file.write("Input Sequences: {0}\nTotal ORFs predicted: {1}\nORFs with BLASTp hits: {2}\nORFs without hits: {3}\nAnnotation rate: {4}".format(len(args.fasta),len(translated_orfs),len(best_hits),len(translated_orfs) - len(best_hits),float(len(best_hits)/len(translated_orfs))))
except IOError:
    print("Error writing run_summary.txt")



