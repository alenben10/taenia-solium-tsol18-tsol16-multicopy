# Código para Blasteo

Source: Notion page 25057309ac5c42aca10486c13599ca3b

- Instalaciones previas

sudo apt update

sudo apt install ncbi-blast+

- Convertir la Base de Datos en formato FASTA

makeblastdb -in archivo_filtrado.fasta -dbtype prot

- Correr el BLAST del genoma VS la BdD convertida

blastx -query taenia_solium.PRJNA170813.WBPS18.CDS_transcripts.fa -db archivo_filtrado.fasta -out resultado_blast_transcriptoma_CDS.xml -outfmt 5 -num_threads 7

Leyenda:

Parámetros a modificar

- Si se quiere hacer de manera remota, copiar un archivo a otra pc:

scp taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa rosenblatt@192.168.2.225:~/Taenia/

- Ingresar a Rosenblatt:

ssh -X rosenblatt@192.168.2.225

blastx -query taenia_solium.PRJNA170813.WBPS18.mRNA_transcripts.fa -db archivo_filtrado.fasta -out resultado_blast_transcriptoma_ARN.xml -outfmt 5 -num_threads 7

#En el número de threads, asignar uno menos que el máximo de la computadora utilizada

