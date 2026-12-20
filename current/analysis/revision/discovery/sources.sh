cd raw
for a in PRJEB36534 PRJEB52014;do
 curl -fsSL --max-time 100 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$a&result=read_run&fields=run_accession,sample_alias,sample_title,fastq_ftp,fastq_md5,fastq_bytes,read_count&format=tsv" -o $a.tsv &
done
curl -fsSL --max-time 100 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB36534&result=analysis&format=tsv' -o analysis.tsv &
curl -fsSL --max-time 100 'https://www.ebi.ac.uk/ena/portal/api/search?result=assembly&query=study_accession%3D%22PRJEB36534%22&format=tsv&fields=accession,assembly_name,sample_accession,scientific_name' -o assembly.tsv &
for i in 3 4 5 6 7 9;do
 f=41467_2024_46920_MOESM${i}_ESM.xlsx
 if [ "$i" = 3 ]; then f=${f%xlsx}pdf;fi
 curl -fsSL --max-time 120 "https://pmc-oa-opendata.s3.amazonaws.com/PMC11519504.1/$f" -o "$f" &
done
wait
