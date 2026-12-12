# Genómica_coordenadas

Source: Notion page 9c068e8d397d443886d6dba1acbb8431

```python
import csv
from Bio.Blast import NCBIXML

# Define las familias de proteínas
families = ["Adhesin", "Cadherin", "Catenin", "Collagen", "Fibronectin", 
            "Alpha catulin", "Adhesion", "Claudin", "GAIN domain", "Immunoglobulin",
            "Integrin", "Intercellular adhesion molecule", "Invasin", "Laminin", 
            "Lectin", "Plekstrin Homology Domain", "Selectin", "Triple Helix Repeat",
            "Vimentin", "Protocadherin", "Dystrophin", "Cell-cell adhesion",
            "Bacteria adhesin", "Aggrecan", "Adhesion GPCr"]

with open("resultados_blastx_mexico.xml") as blast_file:
    blast_records = NCBIXML.parse(blast_file)
    hsps_by_family = {family: [] for family in families}

    for blast_record in blast_records:
        for alignment in blast_record.alignments:
            found_families = []
            for family in families:
                if family.lower() in alignment.hit_def.lower():
                    found_families.append(family)

            if not found_families:
                continue

            # Almacenar información de los HSPs de cada hit
            filtered_hsps = []
            for hsp in alignment.hsps:
                identity_percent = (hsp.identities / hsp.align_length) * 100
                if hsp.align_length > 50 and hsp.expect <= 1e-10 and identity_percent > 30:
                    filtered_hsps.append(hsp)

            non_nested_hsps = []
            for hsp in filtered_hsps:
                is_nested = any(other_hsp.query_start < hsp.query_start < other_hsp.query_end or
                                other_hsp.query_start < hsp.query_end < other_hsp.query_end
                                for other_hsp in non_nested_hsps)
                if not is_nested:
                    non_nested_hsps.append(hsp)

            if non_nested_hsps:
                if len(non_nested_hsps) == 1:
                    hsp_info = (alignment.hit_def, non_nested_hsps[0])
                else:
                    first_hsp = min(non_nested_hsps, key=lambda x: x.query_start)
                    last_hsp = max(non_nested_hsps, key=lambda x: x.query_end)
                    hsp_info = (alignment.hit_def, first_hsp, last_hsp)

                # Agregar la información de HSP a todas las familias encontradas
                for family in found_families:
                    hsps_by_family[family].append(hsp_info)

# Escribir los resultados en archivos CSV separados por familia
for family in families:
    filename = f'resultados_{family.replace(" ", "_").lower()}_first_last.csv'
    with open(filename, 'w', newline='') as csvfile:
        fieldnames = ['Hit_Name', 'Window_Coords', 'Query_Start', 'Query_End', 'Sbjct_Start', 'Sbjct_End']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()

        for entry in hsps_by_family[family]:
            if len(entry) == 2:
                # Manejar el caso de un solo HSP
                hit_name, hsp = entry
                hsp_list = [hsp]
            else:
                # Manejar el caso de dos HSPs (primero y último)
                hit_name, first_hsp, last_hsp = entry
                hsp_list = [first_hsp, last_hsp]

            for hsp in hsp_list:
                hsp_info = {
                    'Hit_Name': hit_name,
                    'Window_Coords': f"{(hsp.query_start // 2000) * 2000}-{((hsp.query_start // 2000) * 2000) + 2000}",
                    'Query_Start': hsp.query_start,
                    'Query_End': hsp.query_end,
                    'Sbjct_Start': hsp.sbjct_start,
                    'Sbjct_End': hsp.sbjct_end,
                }
                writer.writerow(hsp_info)
        print(f"Los resultados para la familia {family} han sido guardados en '{filename}'.")
```
