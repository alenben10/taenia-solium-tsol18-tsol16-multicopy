# total_Hsps.py

Source: Notion page 6b0f9ba4d99a4cda84973d82eb39aa12

#### Terminal

```python
python total_Hsps.py -i resultado_blast_huancayo.xml
```

#### Código

```python
import xml.etree.ElementTree as ET
import pandas as pd
import argparse
import re

# def get_protein_family(hit_def):
#     families = ["Adhesin", "Cadherin", "Catenin", "Collagen", "Fibronectin", 
#     "Alpha catulin", "Adhesion", "Claudin", "GAIN domain", "Immunoglobulin",
#     "Integrin", "Intercellular adhesion molecule", "Invasin", "Laminin", 
#     "Lectin", "Plekstrin Homology Domain", "Selectin", "Triple Helix Repeat",
#     "Vimentin", "Protocadherin", "Dystrophin", "Cell-cell adhesion",
#     "Bacteria adhesin", "Aggrecan", "Adhesion GPCr"]
#     for family in families:
#         if re.search(family, hit_def, re.IGNORECASE):
#             return family
#     return None

def parse_args():
    parser = argparse.ArgumentParser(description='Parse BLAST XML results and generate summary table.')
    parser.add_argument('-i', '--input', required=True, help='Input BLAST XML file.')
    parser.add_argument('-o', '--output', default='output.csv', help='Output CSV file. Default name is output.csv')
    return parser.parse_args()

def get_protein_family(hit_description, protein_families):
    families_found = []
    for family in protein_families:
        if family == "Adhesion":
            # Use \b to enforce that we only get whole word matches
            pattern = rf"\b{family.lower()}s?\b" # \badhesions?\b
        else:
            pattern = r'\b' + re.escape(family.lower()) + r'\b'

        # Checking if a pattern (family) was found
        if re.search(pattern, hit_description.lower()):
            families_found.append(family)
    return families_found

# Arguments
args = parse_args()

# Parse XML file
tree = ET.parse('resultado_blast_huancayo.xml')
root = tree.getroot()

# Variables
families = ["Adhesin", "Cadherin", "Catenin", "Collagen", "Fibronectin", 
"Alpha catulin", "Adhesion", "Claudin", "GAIN domain", "Immunoglobulin",
"Integrin", "Intercellular adhesion molecule", "Invasin", "Laminin", 
"Lectin", "Plekstrin Homology Domain", "Selectin", "Triple Helix Repeat",
"Vimentin", "Protocadherin", "Dystrophin", "Cell-cell adhesion",
"Bacteria adhesin", "Aggrecan", "Adhesion GPCr"]

# Dictionary to hold counts of Hit_HSPs for each protein family
hit_hsps_counts = {family: 0 for family in families}

# Loop through XML elements to count hits per protein family
for hit in root.findall(".//Hit"):
    hit_def = hit.find("Hit_def").text
    protein_families = get_protein_family(hit_def, families)
    
    for family in protein_families:
        if family in hit_hsps_counts:
            hit_hsps_counts[family] += len(hit.findall(".//Hsp"))

# Save hit_id_counts to CSV
df = pd.DataFrame(list(hit_hsps_counts.items()), columns=["Protein_Family", "Hit_HSPs"])
df.to_csv("HSPs_MEX.csv", index=False)

# Display dataframe
print()
print(df.to_string(index=False))
print()
```

#### Resultado esperado

```python
                 Protein_Family  Hit_HSPs
                        Adhesin     12560
                       Cadherin    101480
                        Catenin     13067
                       Collagen     49009
                    Fibronectin    146089
                  Alpha catulin         0
                       Adhesion     85518
                        Claudin      1163
                    GAIN domain        32
                 Immunoglobulin     87977
                       Integrin     60421
Intercellular adhesion molecule       119
                        Invasin       114
                        Laminin     62451
                         Lectin    109472
      Plekstrin Homology Domain         1
                       Selectin       398
            Triple Helix Repeat       763
                       Vimentin      1673
                  Protocadherin     78679
                     Dystrophin     20130
             Cell-cell adhesion         3
               Bacteria adhesin         0
                       Aggrecan      1049
                  Adhesion GPCr         9
```

