# total_Hit_IDs

Source: Notion page 29cbee9452e74381bdf4e15ee8def334

#### Terminal

```python
python total_Hit_IDs.py -i resultado_blast_huancayo.xml
```

#### Código

```python
#!/usr/bin/env python3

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
tree = ET.parse(args.input)
root = tree.getroot()

# Variables
families = ["Adhesin", "Cadherin", "Catenin", "Collagen", "Fibronectin", 
"Alpha catulin", "Adhesion", "Claudin", "GAIN domain", "Immunoglobulin",
"Integrin", "Intercellular adhesion molecule", "Invasin", "Laminin", 
"Lectin", "Plekstrin Homology Domain", "Selectin", "Triple Helix Repeat",
"Vimentin", "Protocadherin", "Dystrophin", "Cell-cell adhesion",
"Bacteria adhesin", "Aggrecan", "Adhesion GPCr"]

# Dictionary to hold counts of Hit_IDs for each protein family
hit_id_counts = {family: 0 for family in families}

# Loop through XML elements to count hits per protein family
for hit in root.findall(".//Hit"):
    hit_def = hit.find("Hit_def").text
    protein_families = get_protein_family(hit_def, families)
    
    for family in protein_families:
        if family in hit_id_counts:
            hit_id_counts[family] += 1

# Save hit_id_counts to CSV
df = pd.DataFrame(list(hit_id_counts.items()), columns=["Protein_Family", "Hit_IDs"])
df.to_csv(args.output, index=False)

# Display dataframe
print()
print(df.to_string(index=False))
print()
```


#### Resultado esperado

```python
                   Protein_Family  Hit_IDs
                        Adhesin     7038
                       Cadherin    24425
                        Catenin     5433
                       Collagen    22401
                    Fibronectin    44290
                  Alpha catulin        0
                       Adhesion    47110
                        Claudin      869
                    GAIN domain       23
                 Immunoglobulin    23729
                       Integrin    36926
Intercellular adhesion molecule      111
                        Invasin       88
                        Laminin     9157
                         Lectin    59998
      Plekstrin Homology Domain        1
                       Selectin      141
            Triple Helix Repeat      289
                       Vimentin      647
                  Protocadherin    18513
                     Dystrophin    11441
             Cell-cell adhesion        3
               Bacteria adhesin        0
                       Aggrecan      492
                  Adhesion GPCr        2
```



