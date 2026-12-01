import os
import sys
import shlex
import statistics
import argparse
import re
import subprocess
import tempfile
import shutil
import Bio
from Bio import SeqIO, AlignIO
from Bio.Align import AlignInfo, MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd
import numpy as np

# Biopython >= 1.79 replaced Seq.ungap("-") with Seq.replace("-", "")
_bio_version = tuple(int(x) for x in re.findall(r'\d+', Bio.__version__)[:2])
_bio_modern = _bio_version >= (1, 79)
parser = argparse.ArgumentParser()
parser.add_argument('-i', '--in_seq', type=str, required=True,
                    help='Input MSA to be trimmed')
parser.add_argument('-n', '--iteration', type=str, required=True,
                    help='iteration number')
parser.add_argument('-d', '--directory', type=str, required=True,
                    help='Output directory')
parser.add_argument('-t', '--threads', type=str,
                    help='Threads to use', default=1)
parser.add_argument('-f', '--flank', type=int,
                    help='Length of flanks used', default=1000)
parser.add_argument('-D', '--debug', type=str,
                    help='Print debug messages', default='FALSE')
parser.add_argument('-w', '--window', type=int,
                    help='Window size for blocks', default=5)
parser.add_argument('-m', '--minimum_seq', type=int,
                    help='Minimum sequences required for MSA', default=3)
mafft_mode = parser.add_mutually_exclusive_group()
mafft_mode.add_argument('--large', action='store_true',
                        help='Use MAFFT disk-backed pairwise alignment')
mafft_mode.add_argument('--fast', action='store_true',
                        help='Use MAFFT progressive alignment instead of local pairwise alignment')

args = parser.parse_args()

# function for removing single base pair insertions
# Keeps columns with more than one non-gap base. Vectorised over a (rows x cols)
# char array so the whole alignment is built once instead of concatenating a new
# MultipleSeqAlignment per kept column (the old approach was O(length^2)).
def single_trim(aln_in):
  if len(aln_in) == 0:
    return aln_in
  arr = np.frombuffer(b''.join(str(rec.seq).encode('ascii') for rec in aln_in),
                      dtype=np.uint8).reshape(len(aln_in), aln_in.get_alignment_length())
  keep = (arr != ord('-')).sum(axis=0) > 1
  records = [SeqRecord(Seq(arr[i, keep].tobytes().decode('ascii')),
                       id=r.id, name=r.name, description=r.description)
             for i, r in enumerate(aln_in)]
  return MultipleSeqAlignment(records)
# function for making first consensus from alignment
# Emits a base only for columns with more than two non-gap characters; ties
# between A/T/C/G (including all-zero columns) become 'n', otherwise the most
# frequent base (A,T,C,G order) is used. Vectorised equivalent of the per-column
# loop.
def con_maker(aln_in):
  if len(aln_in) == 0:
    return Seq("")
  arru = np.frombuffer(b''.join(str(rec.seq).upper().encode('ascii') for rec in aln_in),
                       dtype=np.uint8).reshape(len(aln_in), aln_in.get_alignment_length())
  bases = np.array([ord('A'), ord('T'), ord('C'), ord('G')], dtype=np.uint8)
  counts = np.stack([(arru == b).sum(axis=0) for b in bases])
  nongap = len(aln_in) - (arru == ord('-')).sum(axis=0)
  keep = nongap > 2
  maxc = counts.max(axis=0)
  chosen = np.where((counts == maxc).sum(axis=0) > 1, ord('n'), bases[counts.argmax(axis=0)])
  return Seq(chosen[keep].astype(np.uint8).tobytes().decode('ascii'))
# set names
seq_name=re.sub('.*/', '', args.in_seq)
run_dir=args.directory+'/run_'+args.iteration
in_seq_path=args.directory+'/run_'+args.iteration+'/mafft/'+seq_name
# record families that were retained unchanged because of empty sequence data
def flag_for_check(reason):
  with open(args.directory+'/sequences_to_check.tsv', 'a') as log:
    log.write(seq_name+'\trun_'+args.iteration+'\t'+reason+'\n')
  print(seq_name+': '+reason+'; retaining original consensus and flagging for review', file=sys.stderr)
out_seq_path=args.directory+'/run_'+args.iteration+'/TEtrim/'+seq_name
# read sequence
if args.debug == 'TRUE':
  print('Reading og alignment')
align = AlignIO.read(in_seq_path, "fasta")
# get name of first sequence (the consensus)
final_id = align[0].id
if args.debug == 'TRUE':
  print(final_id)
if _bio_modern:
  og_con = SeqRecord(seq= align[0].seq.replace("-", ""), id=align[0].id, name=align[0].id)
else:
  og_con = SeqRecord(seq= align[0].seq.ungap("-"), id=align[0].id, name=align[0].id)
if not og_con.seq:
  # nothing usable in the alignment: keep the raw input consensus and flag it
  flag_for_check('original consensus has no sequence data')
  shutil.copyfile(run_dir+'/raw/'+seq_name, run_dir+'/TEtrim_complete/'+seq_name)
  sys.exit()
SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_con/og_'+seq_name),"fasta")
align = align[1:]

# cancel if less than minimum_seq sequences, write to file for troubleshooting
if args.debug == 'TRUE':
  print('Reading determining number of sequences '+str(len(align)))
if(len(align)<args.minimum_seq):
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit((seq_name+" contains less than "+str(args.minimum_seq)+" sequences"))
  else:
    sys.exit()
if args.debug == 'TRUE':
  print(seq_name+" contains at least "+args.minimum_seq+" sequences")

# single bp trim
bp_trimmed=single_trim(align)
SeqIO.write(bp_trimmed, (args.directory+'/run_'+args.iteration+'/TEtrim_bp/trimmed_'+seq_name),"fasta")
del align, bp_trimmed
# create unaligned sequences
if args.debug == 'TRUE':
  print('Creating unaligned sequences')
nonempty_sequences = 0
with open((args.directory+'/run_'+args.iteration+'/TEtrim_unaln/temp_'+seq_name), "w") as o:
  for record in SeqIO.parse((args.directory+'/run_'+args.iteration+'/TEtrim_bp/trimmed_'+seq_name), "fasta"):
    if _bio_modern:
      record.seq = record.seq.replace("-", "")
    else:
      record.seq = record.seq.ungap("-")
    if record.seq:
      SeqIO.write(record, o, "fasta-2line")
      nonempty_sequences += 1
if nonempty_sequences < args.minimum_seq:
  flag_for_check('too few non-empty sequences after trimming')
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  sys.exit()

### run blast ###
if args.debug == 'TRUE':
  print('Determining number of sequences')
subprocess.run('set -o pipefail; blastn -query '+shlex.quote(run_dir+'/TEtrim_con/og_'+seq_name)+' -subject '+shlex.quote(run_dir+'/TEtrim_unaln/temp_'+seq_name)+' -outfmt "6 qseqid sseqid qcovs" -task blastn | uniq > '+shlex.quote(run_dir+'/TEtrim_blast/'+seq_name+'.tsv'), shell=True, executable='/bin/bash', check=True)
# read initial blast, determine acceptable passed on coverage >50% mean of coverage
if args.debug == 'TRUE':
  print('Reading initial blast')
df = pd.read_table((args.directory+'/run_'+args.iteration+'/TEtrim_blast/'+seq_name+'.tsv'), names=['qseqid', 'sseqid', 'qcovs'])
if df.empty:
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit(('New consensus of '+seq_name+" has no homology to original sequence"))
  else:
    sys.exit()
mean_covs=(statistics.mean(df.qcovs)/2)
acceptable=list(df.query("(qcovs>@mean_covs) or (qcovs>50)")['sseqid'])

# Check at least minimum_seq
if len(acceptable) < args.minimum_seq:
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit((seq_name+" contains less than "+str(args.minimum_seq)+" acceptable sequences"))
  else:
    sys.exit()

# create unaligned fasta of acceptables
if args.debug == 'TRUE':
  print('Creating list of unaligned acceptable sequences')
with open((args.directory+'/run_'+args.iteration+'/TEtrim_unaln/unaln_'+seq_name), "w") as o:
  for record in SeqIO.parse((args.directory+'/run_'+args.iteration+'/TEtrim_unaln/temp_'+seq_name), "fasta-2line"):
    if record.id in acceptable:
      SeqIO.write(record, o, "fasta-2line")
### run mafft ###
if args.debug == 'TRUE':
  print('Running initial mafft')
mafft_command = ['mafft', '--quiet', '--thread', str(args.threads)]
if args.fast:
  mafft_command.extend(['--6merpair', '--memsave'])
else:
  mafft_command.append('--localpair')
if args.large:
  mafft_command.append('--large')
mafft_command.append(run_dir+'/TEtrim_unaln/unaln_'+seq_name)
mafft_output = run_dir+'/TEtrim_mafft/mafft_'+seq_name
with tempfile.NamedTemporaryFile(mode='w', dir=os.path.dirname(mafft_output), delete=False) as output:
  temp_output = output.name
  try:
    subprocess.run(mafft_command, stdout=output, check=True)
    output.flush()
    if os.path.getsize(temp_output) == 0:
      raise RuntimeError('MAFFT produced an empty alignment for '+seq_name)
  except (OSError, subprocess.SubprocessError, RuntimeError):
    os.unlink(temp_output)
    raise
os.replace(temp_output, mafft_output)
# read new alignment, make consensus
if args.debug == 'TRUE':
  print('Reading new alignment and making consensus')
align_2=AlignIO.read((args.directory+'/run_'+args.iteration+'/TEtrim_mafft/mafft_'+seq_name), "fasta")
con_2=SeqRecord(con_maker(align_2),id=final_id,description=final_id)
SeqIO.write(con_2, (args.directory+'/run_'+args.iteration+'/TEtrim_con/cleaned_'+seq_name),"fasta")
if not con_2.seq:
  flag_for_check('new consensus is empty')
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  sys.exit()
# Run final blast
if args.debug == 'TRUE':
  print('Final blast')
subprocess.run(['blastn', '-query', run_dir+'/TEtrim_con/og_'+seq_name, '-subject', run_dir+'/TEtrim_con/cleaned_'+seq_name, '-outfmt', '6 length qlen slen qcovs', '-task', 'dc-megablast', '-out', run_dir+'/TEtrim_blast/check_'+seq_name+'.tsv'], check=True)
if os.path.getsize(args.directory+'/run_'+args.iteration+'/TEtrim_blast/check_'+seq_name+'.tsv') == 0:
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit(('New consensus of '+seq_name+" has no homology to original sequence"))
  else:
    sys.exit()
# read in first line of blast
df2 = pd.read_table((args.directory+'/run_'+args.iteration+'/TEtrim_blast/check_'+seq_name+'.tsv'), names=['length', 'qlen', 'slen', 'qcovs']).head(1)
# determine values from blast table
length=df2.values[0,0]
qlen=df2.values[0,1]
slen=df2.values[0,2]
qcovs=df2.values[0,3]
if qcovs <= 80:
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit(('New consensus of '+seq_name+" covers < 80% than original sequence"))
elif (slen <= (0.9 * qlen)):
  SeqIO.write(og_con, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit(('New consensus of '+seq_name+" is shorter than original sequence"))
elif ((slen - qlen) <= (0.5 * args.flank)):
  SeqIO.write(con_2, (args.directory+'/run_'+args.iteration+'/TEtrim_complete/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit(('New consensus of '+seq_name+" is good, no further work needed"))
else:
  SeqIO.write(con_2, (args.directory+'/run_'+args.iteration+'/TEtrim_further/'+seq_name),"fasta")
  if args.debug == 'TRUE':
    sys.exit(('New consensus of '+seq_name+" is good, needs further extension."))
