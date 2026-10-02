#!/bin/bash

# Bioinformatics HW1
# Genome assembly of a bacterium from PE and MP reads

set -e

SEED=514

N_PE=5000000
N_MP=1500000

# -------------------------
# 1. Subsampling
# -------------------------

seqtk sample -s${SEED} \
    oil_R1.fastq ${N_PE} > pe_R1.fq

seqtk sample -s${SEED} \
    oil_R2.fastq ${N_PE} > pe_R2.fq

seqtk sample -s${SEED} \
    oilMP_S4_L001_R1_001.fastq ${N_MP} > mp_R1.fq

seqtk sample -s${SEED} \
    oilMP_S4_L001_R2_001.fastq ${N_MP} > mp_R2.fq


# -------------------------
# 2. QC before trimming
# -------------------------

fastqc -t 1 \
    pe_R1.fq pe_R2.fq \
    mp_R1.fq mp_R2.fq \
    -o qc_raw

multiqc qc_raw \
    -o qc_raw/multiqc


# -------------------------
# 3. Trimming
# -------------------------

platanus_trim \
    pe_R1.fq pe_R2.fq

platanus_internal_trim \
    mp_R1.fq mp_R2.fq


# -------------------------
# 4. QC after trimming
# -------------------------

fastqc -t 1 \
    pe_R1.fq.trimmed \
    pe_R2.fq.trimmed \
    mp_R1.fq.int_trimmed \
    mp_R2.fq.int_trimmed \
    -o qc_trim

multiqc qc_trim \
    -o qc_trim/multiqc


# -------------------------
# 5. Contig assembly
# -------------------------

platanus assemble \
    -o oil \
    -f pe_R1.fq.trimmed pe_R2.fq.trimmed \
    -t 1 \
    -m 8


# -------------------------
# 6. Scaffolding
# -------------------------

platanus scaffold \
    -o oil \
    -c oil_contig.fa \
    -b oil_contigBubble.fa \
    -IP1 pe_R1.fq.trimmed pe_R2.fq.trimmed \
    -OP2 mp_R1.fq.int_trimmed mp_R2.fq.int_trimmed \
    -t 1


# -------------------------
# 7. Gap closing
# -------------------------

platanus gap_close \
    -o oil \
    -c oil_scaffold.fa \
    -IP1 pe_R1.fq.trimmed pe_R2.fq.trimmed \
    -OP2 mp_R1.fq.int_trimmed mp_R2.fq.int_trimmed \
    -t 1


# -------------------------
# 8. Assembly statistics
# -------------------------

python src/assembly_stats.py \
    oil_contig.fa \
    oil_scaffold.fa \
    oil_gapClosed.fa
