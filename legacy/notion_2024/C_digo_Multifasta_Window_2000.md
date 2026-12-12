# Código Multifasta_Window_2000 

Source: Notion page 707b8b7c699446839ae9a89ebaa5b15c

#### Código terminal

```python
python multifasta_window_2000.py
```

#### Código Python

```python
import csv
from Bio.Blast import NCBIXML
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Definición de familias y ventana de secuencia
families = ["Fibronectin"]
seq_window_size = 2000
genome_position_limit = 180000

# Función para generar nombres de archivos multifasta
def generate_multifasta_filename(family, start, end):
    return f"{family.lower()}_{start}_{end}.fasta"

#Acá se debe modificar el nombre del archivo objetivo a leer por el código Multifasta_wINDOW_2000
with open("resultados_blastx_mexico.xml") as blast_file:
    blast_records = NCBIXML.parse(blast_file)
    hsps_by_family = {family: [] for family in families}

    for blast_record in blast_records:
        for alignment in blast_record.alignments:
            found_families = [family for family in families if family.lower() in alignment.hit_def.lower()]

            if not found_families:
                continue

            # Filtrar HSPs
            filtered_hsps = []
            for hsp in alignment.hsps:
                identity_percent = (hsp.identities / hsp.align_length) * 100
                if hsp.align_length > 50 and hsp.expect <= 1e-10 and identity_percent > 30:
                    filtered_hsps.append(hsp)

            # Eliminar HSPs anidados
            non_nested_hsps = []
            for hsp in filtered_hsps:
                is_nested = any(other_hsp.query_start < hsp.query_start < other_hsp.query_end or
                                other_hsp.query_start < hsp.query_end < other_hsp.query_end
                                for other_hsp in non_nested_hsps)
                if not is_nested:
                    non_nested_hsps.append(hsp)

            for hsp in non_nested_hsps:
                if hsp.query_start <= genome_position_limit:
                    for family in found_families:
                        hsps_by_family[family].append((alignment, hsp))

# Procesar y guardar secuencias en archivos multifasta
for family, data in hsps_by_family.items():
    for start_pos in range(0, genome_position_limit, seq_window_size):
        end_pos = min(start_pos + seq_window_size, genome_position_limit)
        seq_records = []

        for alignment, hsp in data:
            if start_pos <= hsp.query_start < end_pos:
                sequence = Seq(hsp.sbjct)
                seq_record = SeqRecord(sequence, id=alignment.hit_def, description="")
                seq_records.append(seq_record)

        if seq_records:
            filename = generate_multifasta_filename(family, start_pos, end_pos)
            SeqIO.write(seq_records, filename, "fasta")
```

[alias]

