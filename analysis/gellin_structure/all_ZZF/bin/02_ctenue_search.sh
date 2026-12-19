#!/usr/bin/bash -l
# Search C. replicatum gellin candidates against C. tenue (BFD F2B5954F + NCBI GCA_026954515.1).
# NCBI FTP (ftp.ncbi.nlm.nih.gov) refuses connections from compute nodes; the Datasets API works.
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/../GCA_026954515
cd $D
curl -sSf -o ds.zip "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_026954515.1/download?include_annotation_type=PROT_FASTA"
python3.12 -I -c "import zipfile;z=zipfile.ZipFile('ds.zip');open('GCA_026954515.1_protein.faa','wb').write(z.read('ncbi_dataset/data/GCA_026954515.1/protein.faa'))"
module load diamond/2.1.12
module load hmmer/3.4
# crep_cands.faa = F3B19FD7_{013580,002675,011026}-T1 ; ctenue_targets.faa = BFD F2B5954F + NCBI proteome (31,453 seqs)
diamond makedb --in ctenue_targets.faa -d ctenue --quiet
diamond blastp -q crep_cands.faa -d ctenue -o ct_hits.tsv --evalue 1e-3 --very-sensitive --max-target-seqs 15 --threads 4 --quiet \
  -f 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore
diamond blastp -q crep_cands.faa -d ctenue -o ct_hits_e10.tsv --evalue 10 --ultra-sensitive --max-target-seqs 5 --threads 4 --quiet \
  -f 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore
phmmer --cpu 4 --noali -E 1e-3 --tblout ph013580.tbl q013580.faa ctenue_targets.faa > /dev/null            # 0 hits
phmmer --cpu 4 --noali -E 1e-3 --tblout ph_ctrl.tbl  q013580.faa bfd_cladochytriales.faa > /dev/null        # positive control
